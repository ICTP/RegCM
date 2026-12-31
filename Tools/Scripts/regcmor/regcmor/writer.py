"""
CMOR output.

One job writes the variables of one recipe group (one variable, or the
variables read together, as all the pressure levels of ta) at one
frequency for one archive chunk:

    sub-daily (1hr, 3hr, 6hr): one year
    day:  five years, starting with the years ending in 1 or 6
    mon:  ten years, starting with the years ending in 1
    fx:   one file

CMOR keeps its state in the process, so each job runs in a process of its
own. The dataset attributes are written once per run in the work
directory (dataset.json) together with the CV generated from esgvoc and
links to the CMOR tables of the project.
"""

import json
import logging
import os
import re
import warnings

import numpy as np

from . import cv as cvmod
from . import grid as gridmod
from . import recipes as rec
from .digits import significant_digits
from .regcm import TIME_UNITS, RegcmFile, RegcmSeries

LOGGER = logging.getLogger(__name__)

MISSING = 1.0e20


def chunk_years(year, freq):
    if freq == 'mon':
        start = year - (year - 1) % 10
        return start, start + 9
    if freq == 'day':
        start = year - (year - 1) % 5
        return start, start + 4
    return year, year


def _cmor():
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        import cmor
    return cmor


# Run preparation (parent process) -----------------------------------------

def prepare(config):
    """
    Work directory with the tables, the generated CV and the dataset json.
    Returns the work directory.
    """
    project = config['project']
    prefix = cvmod.table_prefix(project)
    workdir = config['output'].get('workdir') or os.path.join(
        config['output']['directory'], '.regcmor')
    tables = os.path.join(workdir, 'tables')
    os.makedirs(tables, exist_ok=True)
    source = os.path.abspath(config['tables'])
    for name in os.listdir(source):
        if not name.endswith('.json') or name.endswith('_CV.json'):
            continue
        link = os.path.join(tables, name)
        if os.path.lexists(link):
            os.remove(link)
        os.symlink(os.path.join(source, name), link)
    official = os.path.join(source, f'{prefix}_CV.json')
    cv = cvmod.generate_cv(project, official)
    cvmod.write_cv(cv, os.path.join(tables, f'{prefix}_CV.json'))
    for line in cvmod.diff_cv(cv, official):
        LOGGER.debug('CV esgvoc vs tables: %s', line)
    errors = cvmod.check_dataset(project, config['dataset'])
    if errors:
        raise ValueError('Dataset attributes not in the vocabulary:\n  '
                         + '\n  '.join(errors))
    dataset = dataset_attributes(config, cv)
    with open(os.path.join(workdir, 'dataset.json'), 'w') as f:
        json.dump(dataset, f, indent=1)
    return workdir


def dataset_attributes(config, cv):
    """The CMOR dataset json from the configuration and the CV."""
    project = config['project']
    prefix = cvmod.table_prefix(project)
    d = config['dataset']
    cvd = cv['CV']
    source = cvd['source_id'][d['source_id']]
    driving = cvd['driving_source_id'][d['driving_source_id']]
    experiment = cvd['driving_experiment_id'][d['driving_experiment_id']]
    domain = cvd['domain_id'][d['domain_id']]
    template = cvd['DRS']
    attrs = {
        'project_id': prefix,
        'activity_id': d['activity_id'],
        'experiment_id': d['driving_experiment_id'],
        'driving_experiment_id': d['driving_experiment_id'],
        'driving_experiment': experiment['driving_experiment'],
        'driving_institution_id': driving['driving_institution_id'][0],
        'driving_source_id': d['driving_source_id'],
        'driving_variant_label': d['driving_variant_label'],
        'domain_id': d['domain_id'],
        'domain': domain['domain'],
        'institution_id': d['institution_id'],
        'source_id': d['source_id'],
        'source': d.get('source') or source['source'][0],
        'source_type': source.get('source_type', 'ARCM'),
        'version_realization': d['version_realization'],
        'contact': d['contact'],
        'comment': d.get('comment', ''),
        'references': d.get('references', ''),
        'license': cvd['license'][0],
        'outpath': os.path.abspath(config['output']['directory']),
        'tracking_prefix': d['tracking_prefix'],
        'title': d.get('title') or (
            f"{d['institution_id']} {d['source_id']} downscaling of "
            f"{d['driving_source_id']} {d['driving_experiment_id']} "
            f"for {prefix} {d['domain_id']}"),
        '_controlled_vocabulary_file': f'{prefix}_CV.json',
        '_AXIS_ENTRY_FILE': f'{prefix}_coordinate.json',
        '_FORMULA_VAR_FILE': f'{prefix}_formula_terms.json',
        '_history_template': '%s ;CMOR rewrote data to be consistent '
                             'with <project_id> for variable '
                             '<variable_id> found in table <table_id>.',
        'output_path_template': template['directory_path_template'],
        'output_file_template': template['filename_template'],
    }
    for key in ('version_realization_info', 'run_variant'):
        if d.get(key):
            attrs[key] = d[key]
    if d.get('version'):
        attrs['_version'] = d['version']
    return attrs


def table_entries(tables, prefix, freq):
    with open(os.path.join(tables, f'{prefix}_{freq}.json')) as f:
        return json.load(f)['variable_entry']


def _spec(entry):
    dims = entry.get('dimensions', '').split()
    return rec.parse_cell_methods(entry.get('cell_methods', ''),
                                  any(d.startswith('time') for d in dims))


def requested(config):
    """(name, freq) pairs asked for; 'all' expands to the tables."""
    prefix = cvmod.table_prefix(config['project'])
    pairs = []
    only = config.get('_only')
    for name, freqs in config['variables'].items():
        if name == 'all':
            for freq in freqs:
                for vname in table_entries(config['tables'], prefix, freq):
                    if only is None or vname in only:
                        pairs.append((vname, freq, False))
        else:
            for freq in freqs:
                pairs.append((name, freq, True))
    return pairs


def plan_jobs(config, files, catalog):
    """
    Jobs and the variables that cannot be made. A job is a dict: the
    group key, the frequency, the chunk years, the input files and the
    CORDEX names it writes.
    """
    prefix = cvmod.table_prefix(config['project'])
    years_only = config['input'].get('years')
    by_stream = {}
    for f in files:
        by_stream.setdefault(f.stream, []).append(f)
    skipped = []
    pairs = requested(config)
    known = None
    if not config['output'].get('allow_unbranded', False):
        known = cvmod.known_variables(config['project'])
    if known is not None:
        kept = []
        for name, freq, explicit in pairs:
            if (freq, name) in known:
                kept.append((name, freq, explicit))
            else:
                skipped.append((name, freq, ('not a known branded '
                                             'variable of the project')))
        pairs = kept
    groups = rec.candidate_groups(catalog, {n for n, _, _ in pairs})
    entries = {}
    bundles = {}
    fx_jobs = []
    for name, freq, explicit in pairs:
        if freq not in entries:
            entries[freq] = table_entries(config['tables'], prefix, freq)
        entry = entries[freq].get(name)
        if entry is None:
            skipped.append((name, freq, f'not in the {freq} table'))
            continue
        if freq == 'fx':
            fx = rec.FX.get(name)
            if fx is None:
                skipped.append((name, freq, 'no source in the model output'))
            elif (fx.original.startswith('PCT_')
                  and not config['input'].get('clm_surface')):
                skipped.append((name, freq, 'needs input.clm_surface'))
            else:
                fx_jobs.append({'key': name, 'freq': 'fx', 'start': None,
                                'end': None, 'paths': [files[0].path],
                                'names': [name], 'how': fx.comment})
            continue
        spec = _spec(entry)
        group = rec.select(groups, catalog, name, freq, spec)
        if group is None:
            skipped.append((name, freq, 'no source in the model output'))
            continue
        bundle = bundles.setdefault(
            (group.key, freq, spec),
            {'group': group, 'names': [], 'spec': spec})
        bundle['names'].append(name)
    jobs = list(fx_jobs)
    for (key, freq, spec), bundle in sorted(
            bundles.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        group = bundle['group']
        how = rec.describe_source(group, catalog, freq, spec)
        stream_files = by_stream.get(group.stream, [])
        chunks = {}
        for i, f in enumerate(stream_files):
            years = chunk_years(f.year, freq)
            if years not in chunks:
                # The file before the chunk holds its first record when
                # the records are at the end of the intervals (00:00 of
                # 1 January is in the December file).
                chunks[years] = ([stream_files[i - 1].path] if i > 0
                                 else [])
            chunks[years].append(f.path)
        for (start, end), paths in sorted(chunks.items()):
            if years_only is not None:
                # Only the selected years of the chunk: one file per
                # selected part (the rest of the chunk in other runs)
                start = max(start, years_only[0])
                end = min(end, years_only[1])
                if start > end:
                    continue
                # their files and the one before (first record)
                inside = [i for i, f in enumerate(stream_files)
                          if start <= f.year <= end]
                paths = [stream_files[i].path for i in
                         range(max(inside[0] - 1, 0), inside[-1] + 1)]
            jobs.append({'key': key, 'freq': freq, 'start': start,
                         'end': end, 'paths': paths,
                         'names': bundle['names'], 'how': how})
    return jobs, skipped


# Job (child process) ------------------------------------------------------

def _setup_grid(cmor, prefix, g):
    cmor.load_table(f'{prefix}_grids.json')
    y = cmor.axis(table_entry=g.y_entry, units=g.y_units, coord_vals=g.y,
                  cell_bounds=g.cell_bounds(g.y))
    x = cmor.axis(table_entry=g.x_entry, units=g.x_units, coord_vals=g.x,
                  cell_bounds=g.cell_bounds(g.x))
    gid = cmor.grid(axis_ids=[y, x], latitude=g.latitude,
                    longitude=g.longitude,
                    latitude_vertices=g.latitude_vertices,
                    longitude_vertices=g.longitude_vertices)
    params = {}
    for key, value in g.parameters.items():
        unit = 'degrees' if ('itude' in key or 'parallel' in key
                             or 'azimuth' in key) else ''
        if key in ('false_easting', 'false_northing', 'earth_radius'):
            unit = 'm'
        params[key] = [float(value), unit]
    if 'crs_wkt' in g.extra:
        params['crs_wkt'] = g.extra['crs_wkt']
    cmor.set_crs(gid, g.mapping, params)
    return gid


def _soil_axis(cmor, f):
    depth = np.asarray(f.ds.variables['soil_layer'][:], dtype=np.float64)
    bname = getattr(f.ds.variables['soil_layer'], 'bounds', 'soil_bounds')
    bounds = None
    if bname in f.ds.variables:
        bounds = np.asarray(f.ds.variables[bname][:], dtype=np.float64)
    return cmor.axis(table_entry='sdepth', units='m', coord_vals=depth,
                     cell_bounds=bounds), len(depth)


def job_tag(job):
    tag = '_'.join(job['names'][:2]) + ('_etc' if len(job['names']) > 2
                                        else '')
    tag += f"_{job['freq']}"
    if job['start']:
        tag += f"_{job['start']}-{job['end']}"
    return tag


def run_job(workdir, config, catalog, job):
    """Write the CMOR files of a job; returns their paths."""
    cmor = _cmor()
    prefix = cvmod.table_prefix(config['project'])
    freq = job['freq']
    entries = table_entries(os.path.join(workdir, 'tables'), prefix, freq)
    logdir = os.path.join(workdir, 'logs')
    os.makedirs(logdir, exist_ok=True)
    cmor.setup(inpath=os.path.join(workdir, 'tables'),
               netcdf_file_action=cmor.CMOR_REPLACE_4,
               set_verbosity=cmor.CMOR_NORMAL,
               exit_control=cmor.CMOR_NORMAL,
               logfile=os.path.join(logdir, f'cmor_{job_tag(job)}.log'),
               create_subdirectories=1)
    cmor.dataset_json(os.path.join(workdir, 'dataset.json'))
    with RegcmFile(job['paths'][-1]) as first:
        calendar = first.calendar
        # Same dates after 1582, the calendar CORDEX recommends
        out_calendar = ('proleptic_gregorian' if calendar == 'standard'
                        else calendar)
        cmor.set_cur_dataset_attribute('calendar', out_calendar)
        g = gridmod.read_grid(first.ds)
        cmor.set_cur_dataset_attribute('grid', g.description)
        gid = _setup_grid(cmor, prefix, g)
        mask = first.read('mask')
        cmor.load_table(f'{prefix}_{freq}.json')
        if freq == 'fx':
            name = job['names'][0]
            fx = rec.FX[name]
            spec = _spec(entries[name])
            extra = {'comment': fx.comment} if fx.comment else {}
            var = cmor.variable(name, fx.units, [gid],
                                missing_value=MISSING,
                                original_name=fx.original, **extra)
            _compress(cmor, var, name, config)
            data = rec.apply_where(fx.read(first, config), spec, mask)
            cmor.write(var, _fill(data))
            return [finish(cmor.close(var, file_name=True), name, config)]
        groups = rec.candidate_groups(catalog, job['names'])
        group = next(gr for gr in groups if gr.key == job['key'])
        zid = nz = None
        if group.zaxis == 'sdepth':
            zid, nz = _soil_axis(cmor, first)
    spec = _spec(entries[job['names'][0]])
    tid = cmor.axis(table_entry='time1' if spec.kind == 'point' else 'time',
                    units=TIME_UNITS)
    axes = [tid] + ([zid] if zid is not None else []) + [gid]
    # At least 4 MiB per chunk (CORDEX internal packing): whole fields,
    # enough records along time
    nbytes = 4 * g.shape[0] * g.shape[1] * (nz or 1)
    ntime = max(1, -(-4 * 2**20 // nbytes))
    chunking = [ntime] + ([nz] if nz else []) + list(g.shape)
    variables = {}
    for name in job['names']:
        entry = entries[name]
        comment = ' '.join(x for x in (
            group.comment, f"Computed as the {job['how']}.") if x)
        kwargs = {'original_name': group.original, 'comment': comment}
        if entry.get('positive'):
            kwargs['positive'] = entry['positive']
        var = cmor.variable(name, group.units[name] or entry['units'],
                            axes, missing_value=MISSING, **kwargs)
        _compress(cmor, var, name, config)
        if hasattr(cmor, 'set_chunking'):
            # not in CMOR 3.13: there the h5repack step sets the chunks
            cmor.set_chunking(var, chunking)
        variables[name] = var
    written = 0
    # The files as one series: periods may span two files
    with RegcmSeries(job['paths']) as f:
        for data, times, bnds in rec.blocks(
                f, group, catalog, job['names'], freq, spec, calendar):
            years = _years(times, calendar)
            keep = (years >= job['start']) & (years <= job['end'])
            if not np.any(keep):
                continue
            kwargs = {'time_vals': times[keep]}
            if bnds is not None:
                kwargs['time_bnds'] = bnds[keep]
            for name, var in variables.items():
                values = rec.apply_where(data[name][keep], spec, mask)
                cmor.write(var, _fill(values), int(keep.sum()), **kwargs)
            written += int(keep.sum())
    if written == 0:
        LOGGER.warning('%s: nothing written', job_tag(job))
        return []
    return [finish(cmor.close(var, file_name=True), name, config)
            for name, var in variables.items()]


# Quantization algorithm (netCDF NC_QUANTIZE_BITGROOM), and the attribute
# the netCDF library adds: not a CF name, and CMOR writes the same number
# in quantization_nsd
BITGROOM = 1
BITGROOM_ATTRIBUTE = '_QuantizeBitGroomNumberOfSignificantDigits'

# CF-1.11 units_metadata CMOR does not write
TEMPERATURE_UNITS = ('K', 'degC', 'Celsius')


def finish(path, name, config=None):
    """Attributes added to the closed CMOR file, then the repack."""
    import netCDF4
    single = []
    with netCDF4.Dataset(path, 'a') as ds:
        if 'time' in ds.variables:
            time = ds.variables['time']
            time.setncattr('units_metadata', 'leap_seconds: none')
            for v in (time, ds.variables.get(getattr(time, 'bounds', ''))):
                if v is None:
                    continue
                chunks = v.chunking()
                if chunks != 'contiguous' and any(
                        c < n for c, n in zip(chunks, v.shape)):
                    single.append((v.name, v.shape))
        var = ds.variables[name]
        if BITGROOM_ATTRIBUTE in var.ncattrs():
            var.delncattr(BITGROOM_ATTRIBUTE)
        if (getattr(var, 'units', '') in TEMPERATURE_UNITS
                and 'temperature' in getattr(var, 'standard_name', '')):
            var.setncattr('units_metadata', 'temperature: on_scale')
    if config is None or config['output'].get('repack', True):
        level = int((config or {}).get('output', {}).get('deflate', 1))
        repack(path, single, max(level, 1))
    return path


def repack(path, single, level=1):
    """
    HDF5 internal packing of the CORDEX archive specifications, as
    cmip7repack (NCAS-CMS) does: the file metadata consolidated in one
    block at the start of the file, and the variables in single (the time
    coordinate and its bounds, when in more than one chunk) in one chunk.
    Needs h5stat and h5repack (HDF5 tools).
    """
    import shutil
    import subprocess
    if shutil.which('h5repack') is None or shutil.which('h5stat') is None:
        LOGGER.warning('h5repack/h5stat not found: %s not repacked', path)
        return
    out = subprocess.run(['h5stat', '-S', path], check=True,
                         capture_output=True, text=True).stdout
    m = re.search(r'File metadata:\s*(\d+)\s*bytes', out)
    if m is None:
        raise RuntimeError(f'h5stat gave no metadata size for {path}')
    cmd = ['h5repack', f'--metadata_block_size={m.group(1)}']
    for vname, shape in single:
        cmd += ['-f', f'/{vname}:SHUF', '-f', f'/{vname}:GZIP={level}',
                '-l', f'/{vname}:CHUNK=' + 'x'.join(str(n) for n in shape)]
    tmp = os.path.join(os.path.dirname(path),
                       '.' + os.path.basename(path) + '.repack')
    subprocess.run([*cmd, path, tmp], check=True, capture_output=True)
    os.replace(tmp, path)


def _compress(cmor, var, name, config):
    level = int(config['output'].get('deflate', 1))
    if level > 0:
        cmor.set_deflate(var, 1, 1, level)
    else:
        cmor.set_deflate(var, 0, 0, 0)
    if config['output'].get('quantize', True):
        if hasattr(cmor, 'set_quantize'):
            cmor.set_quantize(var, BITGROOM, significant_digits(name))
        else:
            LOGGER.warning('%s: this CMOR has no set_quantize, all the '
                           'digits are kept', name)


def remove_partial(outdir, names, freq):
    """
    Remove the files CMOR leaves under a temporary name (the final name
    followed by random characters and the process id) when a job fails.
    The two dates of the range have the same number of digits: a free
    count would let a finished file (..._19790801-19791231.nc) match,
    with the last digits of its range taken for the random characters.
    """
    alternatives = '|'.join(re.escape(n) for n in names)
    dates = '|'.join(rf'[0-9]{{{n}}}-[0-9]{{{n}}}' for n in (4, 6, 8, 10, 12))
    pattern = re.compile(
        rf'^({alternatives})_.*_{re.escape(freq)}'
        rf'(_({dates}))?[A-Za-z0-9]{{6}}[0-9]+\.nc$')
    removed = []
    for root, _, fnames in os.walk(outdir):
        for fname in fnames:
            if pattern.match(fname):
                os.remove(os.path.join(root, fname))
                removed.append(fname)
    return removed


def _years(times, calendar):
    import cftime
    dates = cftime.num2date(times, TIME_UNITS, calendar)
    return np.array([d.year for d in dates])


def _fill(data):
    data = np.asarray(data, dtype=np.float32)
    return np.where(np.isfinite(data), data, np.float32(MISSING))
