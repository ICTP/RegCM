"""
Recipes: how the CORDEX variables are made from the RegCM output.

The variables are made in groups: a group reads its RegCM fields once and
returns one or more CORDEX variables (all the pressure levels of ta, the
two components of a rotated wind, ...). A CORDEX variable with the name of
a RegCM variable needs no recipe: any stream that has it is a source.

Which stream is used for a variable at a frequency is decided from what
the run wrote (the catalog, read from the first file of every stream) and
the cell_methods of the CMOR table:

    time: point        instantaneous records at the output times
    time: <stat>       aggregation of the records of each period;
                       an exact source (records of the same statistic, as
                       the STS daily statistics) is preferred, then the
                       instantaneous records (the finest available)
    time: <a> within days|hours time: <b> over days|hours
                       <a> over each day (hour), <b> of those over the
                       period

Interval records (with time bounds) belong to the period that holds their
middle, instantaneous records to the period that holds their time, the
end of a period included (the 24:00 record belongs to its day). The mean
of instantaneous records is the trapezoidal mean over the period (the
records at its start and end with half weight). Only the periods with all
their records are written.
"""

import logging
import re
from dataclasses import dataclass, field

import cftime
import numpy as np

from . import grid as gridmod
from .regcm import TIME_UNITS, RegcmFile

LOGGER = logging.getLogger(__name__)

SUBDAILY_HOURS = {'1hr': 1, '3hr': 3, '6hr': 6}
EPS = 1.0e-6

# Physical constants as in RegCM (Share/mod_constants)
P00 = 1.0e5
CPOVR = 3.5
EGRAV = 9.80665
RGAS = 287.05823
LRATE = 0.0065
RGLROG = RGAS * LRATE / EGRAV

# RegCM land mask: 0 water, 1 lake, 2 land
LAND = 2.0

# CORDEX names made from a RegCM variable of another name, candidates
# (the selection prefers the exact statistics among them)
ALIASES = {
    'ps': ('psavg', 'ps'),
    'prhmax': ('pr',),
    'capemax': ('cape',),
    'cinmax': ('cin',),
    'limax': ('li',),
    'tos': ('ts',),
    'od550aer': ('aod',),
}

# What an alias is, for the comment of the variable
ALIAS_COMMENTS = {
    'tos': 'Surface temperature of the model over the sea points.',
    'od550aer': 'Aerosol optical depth in the visible band of the '
                'radiation scheme of the model.',
}

# Grid relative vector pairs, rotated to eastward/northward
VECTORS = (
    ('uas', 'vas'),
    ('ua50m', 'va50m'),
    ('ua100m', 'va100m'),
    ('ua150m', 'va150m'),
    ('tauu', 'tauv'),
)

_PLEV = re.compile(r'^(ta|ua|va|hus|wa|zg)(\d+)$')
_3D_GROUPS = ('ta_plev', 'hus_plev', 'wa_plev', 'wind_plev', 'zg_plev')


class RecipeError(ValueError):
    pass


# Time methods of the tables ------------------------------------------------

@dataclass(frozen=True)
class TimeSpec:
    kind: str                  # fx, point, stat
    over: str = None           # statistic over the period
    within: str = None         # statistic within sub periods
    sub: str = None            # 'hours' or 'days'
    where: str = None          # 'land', 'sea' or None


_STAT = r'(mean|maximum|minimum|sum|point)'


def parse_cell_methods(cell, has_time):
    where = None
    m = re.search(r'where (land|sea)\b', cell)
    if m and 'sea_ice' not in cell:
        where = m.group(1)
    if not has_time:
        return TimeSpec('fx', where=where)
    m = re.search(rf'time: {_STAT} within (hours|days) time: {_STAT} '
                  r'over (hours|days)', cell)
    if m:
        return TimeSpec('stat', over=m.group(3), within=m.group(1),
                        sub=m.group(2), where=where)
    m = re.search(rf'time: {_STAT}', cell)
    if m is None:
        raise RecipeError(f'Cannot read the time method from {cell!r}')
    if m.group(1) == 'point':
        return TimeSpec('point', where=where)
    return TimeSpec('stat', over=m.group(1), within=m.group(1),
                    where=where)


# The catalog of a run ------------------------------------------------------

@dataclass
class StreamInfo:
    stream: str
    path: str
    step: float                                 # days between records
    stats: dict = field(default_factory=dict)   # name -> stat or 'point'
    units: dict = field(default_factory=dict)
    dims: dict = field(default_factory=dict)


_INTERVAL = re.compile(r'time:\s*(mean|maximum|minimum|sum)')


def read_catalog(files):
    """StreamInfo of every stream, from the first file of each."""
    first = {}
    for f in files:
        first.setdefault(f.stream, f.path)
    catalog = {}
    for stream, path in sorted(first.items()):
        with RegcmFile(path) as f:
            if len(f.times) == 0:
                LOGGER.warning('%s: no records, stream %s ignored', path,
                               stream)
                continue
            if f.bounds is not None:
                step = float(np.median(f.bounds[:, 1] - f.bounds[:, 0]))
            elif len(f.times) > 1:
                step = float(np.median(np.diff(f.times)))
            else:
                LOGGER.warning('%s: one record, step unknown', path)
                continue
            info = StreamInfo(stream, path, step)
            for name, var in f.ds.variables.items():
                if 'time' not in var.dimensions or name.startswith('time'):
                    continue
                m = _INTERVAL.search(getattr(var, 'cell_methods', ''))
                info.stats[name] = (m.group(1) if m and f.bounds is not None
                                    else 'point')
                info.units[name] = getattr(var, 'units', '')
                info.dims[name] = var.dimensions
            catalog[stream] = info
    return catalog


# Groups ----------------------------------------------------------------------

@dataclass
class Group:
    """
    A reader of RegCM fields giving CORDEX variables. read(f, records,
    names) returns {name: array (n, [z,] y, x)} for the records (a slice).
    """
    key: str
    stream: str
    needs: tuple                 # RegCM variables (first: time statistic)
    provides: tuple              # CORDEX variable names
    read: object
    units: dict
    comment: str = ''
    original: str = ''
    zaxis: str = None            # 'sdepth' for soil variables

    def stat(self, catalog):
        return catalog[self.stream].stats[self.needs[0]]


def _plain_group(stream, cname, rname, info):
    def read(f, records, names):
        return {cname: f.read(rname, records)}
    zaxis = 'sdepth' if 'soil_layer' in info.dims[rname] else None
    return Group(f'{cname}:{stream}:{rname}', stream, (rname,), (cname,),
                 read, {cname: info.units[rname]},
                 comment=ALIAS_COMMENTS.get(cname, ''), original=rname,
                 zaxis=zaxis)


class _AngleCache:
    def __init__(self):
        self.key = None
        self.angle = None

    def get(self, f):
        if self.key != f.path:
            g = gridmod.read_grid(f.ds)
            self.angle = gridmod.grid_angle(g.latitude, g.longitude)
            self.key = f.path
        return self.angle


def _vector_group(stream, uname, vname, info):
    angle = _AngleCache()

    def read(f, records, names):
        u = f.read(uname, records)
        v = f.read(vname, records)
        east, north = gridmod.rotate_winds(u, v, angle.get(f))
        return {uname: east, vname: north}
    units = info.units[uname]
    return Group(f'{uname}+{vname}:{stream}', stream, (uname, vname),
                 (uname, vname), read, {uname: units, vname: units},
                 comment='Rotated from the model grid directions to the '
                         'geographical eastward and northward directions.',
                 original=f'{uname}, {vname}')


def interpolate_pressure(field_, logp, target, below='constant',
                         temperature=None):
    """
    Linear in log(p) interpolation of field_ (n, k, y, x) at the pressure
    target (Pa); logp is the log of the pressure of the levels, which
    increases with k. Above the top level the result is missing. Below
    the lowest level:
        constant     the lowest level value
        temperature  the lowest level value extrapolated with the
                     standard lapse rate (6.5 K/km)
        height       hydrostatic extrapolation of the height with the
                     temperature of the lowest level (temperature
                     needed) and the standard lapse rate
    """
    logt = np.log(target)
    nk = logp.shape[1]
    nabove = np.sum(logp < logt, axis=1)
    k1 = np.clip(nabove - 1, 0, nk - 1)[:, None]
    k2 = np.clip(nabove, 0, nk - 1)[:, None]
    f1 = np.take_along_axis(field_, k1, axis=1)[:, 0]
    f2 = np.take_along_axis(field_, k2, axis=1)[:, 0]
    p1 = np.take_along_axis(logp, k1, axis=1)[:, 0]
    p2 = np.take_along_axis(logp, k2, axis=1)[:, 0]
    with np.errstate(divide='ignore', invalid='ignore'):
        w = np.where(k1[:, 0] == k2[:, 0], 0.0, (logt - p1) / (p2 - p1))
    out = f1 + w * (f2 - f1)
    out = np.where(nabove == 0, np.nan, out)
    low = nabove == nk
    if np.any(low):
        f0 = field_[:, -1]
        ratio = np.exp(RGLROG * (logt - logp[:, -1]))
        if below == 'temperature':
            ext = f0 * ratio
        elif below == 'height':
            ext = f0 - temperature[:, -1] / LRATE * (ratio - 1.0)
        else:
            ext = f0
        out = np.where(low, ext, out)
    return out.astype(np.float32)


def _level(name):
    return int(_PLEV.match(name).group(2))


def _plev_groups(info, wanted):
    """Pressure level groups from the 3-D fields of a stream."""
    have = info.stats
    if 'pai' not in have:
        return []
    levels = {}
    for name in wanted:
        m = _PLEV.match(name)
        if m:
            levels.setdefault(m.group(1), set()).add(int(m.group(2)))
    groups = []
    common = ('Interpolated linearly in log(p) from the model levels; '
              'missing above the model top. ')

    def make(key, bases, needs, compute, units, comment):
        names = tuple(f'{b}{p}' for b in bases
                      for p in sorted(levels.get(b, ())))
        if not names or not all(n in have for n in needs):
            return

        def read(f, records, wanted_names):
            logp = np.log(P00) + CPOVR * np.log(
                f.read('pai', records).astype(np.float64))
            return compute(f, records, logp, wanted_names)
        groups.append(Group(
            f'{key}_plev:{info.stream}', info.stream, ('pai', *needs),
            names, read, {n: units for n in names},
            comment=common + comment, original=', '.join(needs)))

    for base in ('ta', 'hus', 'wa'):
        below = 'temperature' if base == 'ta' else 'constant'

        def compute(f, records, logp, names, base=base, below=below):
            data = f.read(base, records)
            return {n: interpolate_pressure(data, logp, 100.0 * _level(n),
                                            below) for n in names}
        make(base, (base,), (base,), compute, info.units.get(base, ''),
             'Below the surface extrapolated with the standard lapse '
             'rate.' if base == 'ta' else
             'Below the surface the value of the lowest model level.')

    angle = _AngleCache()

    def compute_wind(f, records, logp, names):
        u = f.read('ua', records)
        v = f.read('va', records)
        rot = angle.get(f)
        out = {}
        for p in sorted({_level(n) for n in names}):
            up = interpolate_pressure(u, logp, 100.0 * p)
            vp = interpolate_pressure(v, logp, 100.0 * p)
            out[f'ua{p}'], out[f'va{p}'] = gridmod.rotate_winds(up, vp, rot)
        return {n: out[n] for n in names}
    make('wind', ('ua', 'va'), ('ua', 'va'), compute_wind,
         info.units.get('ua', ''),
         'Rotated from the model grid to the geographical directions. '
         'Below the surface the value of the lowest model level.')

    def compute_zg(f, records, logp, names):
        t = f.read('ta', records)
        a = np.asarray(f.ds.variables['a'][:], dtype=np.float64)
        b = np.asarray(f.ds.variables['b'][:], dtype=np.float64)
        topo = f.read('topo').astype(np.float64)
        z = np.broadcast_to(a[:, None, None] + b[:, None, None] * topo,
                            t.shape)
        return {n: interpolate_pressure(z, logp, 100.0 * _level(n),
                                        'height', temperature=t)
                for n in names}
    make('zg', ('zg',), ('ta',), compute_zg, 'm',
         'Height of the model levels from the hybrid height coordinate '
         '(z = a + b * orography); below the surface hydrostatic '
         'extrapolation with the standard lapse rate.')
    return groups


def candidate_groups(catalog, wanted):
    """All the groups the run can make for the wanted CORDEX names."""
    groups = []
    wanted = set(wanted)
    vector_names = {n for pair in VECTORS for n in pair}
    for stream, info in catalog.items():
        have = info.stats
        for name in sorted(wanted):
            if name in vector_names or _PLEV.match(name):
                continue
            for rname in ALIASES.get(name, (name,)):
                if rname in have:
                    groups.append(_plain_group(stream, name, rname, info))
        for u, v in VECTORS:
            if (u in wanted or v in wanted) and u in have and v in have:
                groups.append(_vector_group(stream, u, v, info))
        groups.extend(_plev_groups(info, wanted))
    return groups


# Fixed fields ----------------------------------------------------------------

@dataclass
class FxRecipe:
    name: str
    read: object                  # read(f, config) -> (iy, jx)
    units: str
    original: str
    comment: str = ''


def _clm_surface(config, f, name):
    """A field of the CLM4.5 surface file on the model grid (0 on water)."""
    import netCDF4
    path = config['input'].get('clm_surface')
    if not path:
        raise RecipeError('input.clm_surface (the CLM4.5 surface file of '
                          'the domain) is needed')
    lat = np.asarray(f.ds.variables['xlat'][:], dtype=np.float64)
    lon = np.asarray(f.ds.variables['xlon'][:], dtype=np.float64)
    out = np.zeros(lat.shape, dtype=np.float32)
    with netCDF4.Dataset(path) as s:
        data = np.asarray(s.variables[name][:], dtype=np.float32)
        if data.ndim == 2:              # PCT_URBAN(numurbl, gridcell)
            data = data.sum(axis=0)
        iy = np.asarray(s.variables['iy2d'][:]) - 1
        jx = np.asarray(s.variables['jx2d'][:]) - 1
        slat = np.asarray(s.variables['xlat'][:], dtype=np.float64)
        slon = np.asarray(s.variables['xlon'][:], dtype=np.float64)
    # The model output is the domain without (part of) its boundary
    # frame: find where it starts in the domain of the surface file
    ny, nx = lat.shape
    for oi in range(slat.shape[0] - ny + 1):
        for oj in range(slat.shape[1] - nx + 1):
            if (np.allclose(slat[oi:oi + ny, oj:oj + nx], lat, atol=1e-3)
                    and np.allclose(slon[oi:oi + ny, oj:oj + nx], lon,
                                    atol=1e-3)):
                iy, jx = iy - oi, jx - oj
                inside = (iy >= 0) & (iy < ny) & (jx >= 0) & (jx < nx)
                out[iy[inside], jx[inside]] = data[inside]
                return out
    raise RecipeError(f'{path} is not on the grid of the model output')


FX = {
    'orog': FxRecipe('orog', lambda f, c: f.read('topo'), 'm', 'topo'),
    'areacella': FxRecipe('areacella', lambda f, c: f.read('areacella'),
                          'm2', 'areacella'),
    'sftlf': FxRecipe(
        'sftlf', lambda f, c: np.where(f.read('mask') == LAND, 100.0, 0.0),
        '%', 'mask',
        'From the land mask of the model: land cells 100, water and lake '
        'cells 0 (the model has no fractional land).'),
    'sftlaf': FxRecipe(
        'sftlaf', lambda f, c: _clm_surface(c, f, 'PCT_LAKE'), '%',
        'PCT_LAKE', 'Lake fraction of the CLM4.5 surface data.'),
    'sfturf': FxRecipe(
        'sfturf', lambda f, c: _clm_surface(c, f, 'PCT_URBAN'), '%',
        'PCT_URBAN', 'Urban fraction (all density classes) of the CLM4.5 '
        'surface data.'),
    'sftgif': FxRecipe(
        'sftgif', lambda f, c: _clm_surface(c, f, 'PCT_GLACIER'), '%',
        'PCT_GLACIER', 'Glacier fraction of the CLM4.5 surface data.'),
}


# Source selection ------------------------------------------------------------

def period_days(freq):
    if freq in SUBDAILY_HOURS:
        return SUBDAILY_HOURS[freq] / 24.0
    return {'day': 1.0, 'mon': 28.0}[freq]


def _multiple(a, b):
    """a is an integer multiple of b (days)."""
    r = a / b
    return abs(r - round(r)) < 1.0e-4 and round(r) >= 1


def rank(group, catalog, freq, spec):
    """
    Rank of a group as source for freq/spec, smaller is better; None if
    it cannot be used.
    """
    info = catalog[group.stream]
    stat = group.stat(catalog)
    step = info.step
    if spec.kind == 'point':
        if stat != 'point' or freq not in SUBDAILY_HOURS:
            return None
        if not _multiple(period_days(freq), step):
            return None
        return (0, -step)
    period = period_days(freq)
    if freq != 'mon' and not _multiple(period, step):
        return None
    if spec.sub:
        sub = 1.0 / 24.0 if spec.sub == 'hours' else 1.0
        if not _multiple(sub, step):
            return None
        if stat == spec.within:
            return (0, -step)
        if stat == 'point' and sub < MIN_SAMPLES * step - 1.0e-6:
            return None
        if stat == 'point' and spec.within == 'mean':
            return (1, step)
        if stat == 'point' and spec.within in ('maximum', 'minimum'):
            return (2, step)
        return None
    if step > period + 1.0e-6:
        return None
    if stat == spec.over:
        return (0, -step)
    if stat == 'point' and period < MIN_SAMPLES * step - 1.0e-6:
        return None
    if stat == 'point' and spec.over == 'mean':
        return (1, step)
    if stat == 'point' and spec.over in ('maximum', 'minimum'):
        return (2, step)
    return None


# A statistic of instantaneous records needs this many in each period
MIN_SAMPLES = 3

# Preferred stream when two are equally good sources
STREAM_ORDER = ('SRF', 'STS', 'SHF', 'ATM', 'RAD', 'SUB', 'LAK', 'OPT',
                'CHE')


def select(groups, catalog, name, freq, spec):
    best = None
    for g in groups:
        if name not in g.provides:
            continue
        r = rank(g, catalog, freq, spec)
        if r is None:
            continue
        order = (STREAM_ORDER.index(g.stream) if g.stream in STREAM_ORDER
                 else len(STREAM_ORDER))
        r = (*r, order)
        if best is None or r < best[0]:
            best = (r, g)
    return None if best is None else best[1]


def describe_source(group, catalog, freq, spec):
    """How the variable is made, for the log and the comment."""
    stat = group.stat(catalog)
    step = catalog[group.stream].step * 24.0
    src = f'{group.original} of {group.stream} ({stat}, {step:g} h)'
    if spec.kind == 'point':
        return f'sampled from {src}'

    def what(s):
        return 'trapezoidal mean' if (s == 'mean' and stat == 'point') else s
    if spec.sub:
        if abs(step / 24.0 - (1.0 if spec.sub == 'days' else 1 / 24)) < 1e-6:
            return f'{spec.over} over {spec.sub} of {src}'
        return (f'{spec.over} over {spec.sub} of the '
                f'{what(spec.within)} of {src}')
    return f'{what(spec.over)} of {src}'


# Time processing ---------------------------------------------------------------

def _period_keys(t, freq, calendar):
    """Integer key of the period of each time (days since 1950)."""
    if freq in SUBDAILY_HOURS:
        return np.floor(t * 24.0 / SUBDAILY_HOURS[freq]).astype(np.int64)
    if freq in ('day', 'days'):
        return np.floor(t).astype(np.int64)
    if freq == 'hours':
        return np.floor(t * 24.0).astype(np.int64)
    if freq == 'mon':
        dates = cftime.num2date(t, TIME_UNITS, calendar)
        return np.array([d.year * 12 + d.month - 1 for d in dates],
                        dtype=np.int64)
    raise RecipeError(f'Frequency {freq} has no periods')


def period_bounds(key, freq, calendar):
    if freq in SUBDAILY_HOURS:
        h = SUBDAILY_HOURS[freq] / 24.0
        return key * h, (key + 1) * h
    if freq == 'day':
        return float(key), float(key + 1)
    year, month = divmod(int(key), 12)
    start = cftime.datetime(year, month + 1, 1, calendar=calendar)
    year2, month2 = divmod(int(key) + 1, 12)
    end = cftime.datetime(year2, month2 + 1, 1, calendar=calendar)
    return (float(cftime.date2num(start, TIME_UNITS, calendar)),
            float(cftime.date2num(end, TIME_UNITS, calendar)))


class _Accumulator:
    """Running statistic of fields along the first axis, NaN ignored."""

    def __init__(self, stat):
        self.stat = stat
        self.value = None
        self.count = None

    def add(self, data, weights=None):
        data = np.asarray(data, dtype=np.float64)
        valid = np.isfinite(data)
        if self.stat in ('mean', 'sum'):
            w = (np.ones(data.shape[0]) if weights is None
                 else np.asarray(weights, dtype=np.float64))
            w = w.reshape((-1,) + (1,) * (data.ndim - 1))
            part = np.where(valid, data * w, 0.0).sum(axis=0)
            count = (valid * w).sum(axis=0)
            combine = np.add
        elif self.stat == 'maximum':
            part = np.where(valid, data, -np.inf).max(axis=0)
            count = valid.sum(axis=0)
            combine = np.maximum
        elif self.stat == 'minimum':
            part = np.where(valid, data, np.inf).min(axis=0)
            count = valid.sum(axis=0)
            combine = np.minimum
        else:
            raise RecipeError(f'Statistic {self.stat} is not supported')
        if self.value is None:
            self.value, self.count = part, count
        else:
            self.value = combine(self.value, part)
            self.count = self.count + count

    def result(self):
        with np.errstate(invalid='ignore', divide='ignore'):
            out = (self.value / self.count if self.stat == 'mean'
                   else self.value)
        return np.where(self.count > 0, out, np.nan)


def _record_times(f, group, catalog):
    if group.stat(catalog) != 'point':
        return 0.5 * (f.bounds[:, 0] + f.bounds[:, 1])
    return f.times - EPS


def _runs(idx):
    """Contiguous runs of sorted indices, as (start, stop)."""
    if len(idx) == 0:
        return []
    cuts = np.nonzero(np.diff(idx) != 1)[0] + 1
    return [(int(r[0]), int(r[-1]) + 1) for r in np.split(idx, cuts)]


def _read_chunks(group, f, idx, names, chunk):
    for start, stop in _runs(idx):
        for i in range(start, stop, chunk):
            yield group.read(f, slice(i, min(i + chunk, stop)), names)


def _accumulate(accs, group, f, idx, names, chunk, weights=None):
    """Add the records idx (sorted) to the accumulators of names."""
    pos = 0
    for part in _read_chunks(group, f, idx, names, chunk):
        n = next(iter(part.values())).shape[0]
        w = None if weights is None else weights[pos:pos + n]
        pos += n
        for name in names:
            accs[name].add(part[name], w)


def _records(f, idx, lo, hi, stat, point):
    """
    Records and weights of a period [lo, hi] (days). The mean of
    instantaneous records is the trapezoidal mean: the records at the two
    ends of the period, the first taken from the previous period, with
    half weight; at the start of the series, where there is no previous
    record, the plain mean. None if a record at an end is missing.
    """
    if not (point and stat == 'mean'):
        return idx, None
    if abs(f.times[idx[-1]] - hi) > 1.0e-5:
        return None
    p = idx[0] - 1
    if p < 0:
        # Start of the series (of the simulation): the plain mean
        LOGGER.info('%s: first period, plain mean of its %d records',
                    f.path, len(idx))
        return idx, None
    if abs(f.times[p] - lo) > 1.0e-5:
        return None
    full = np.concatenate([[p], idx])
    weights = np.ones(len(full))
    weights[0] = weights[-1] = 0.5
    return full, weights


def blocks(f, group, catalog, names, freq, spec, calendar, block=24):
    """
    Yield ({name: data}, times, bounds) for the output frequency from a
    RegCM file or series. bounds is None for point output.
    """
    chunk = 4 if group.key.split(':')[0] in _3D_GROUPS else 24
    info = catalog[group.stream]
    if spec.kind == 'point':
        hours = f.times * 24.0
        step = SUBDAILY_HOURS[freq]
        sel = np.nonzero(np.abs(hours / step - np.round(hours / step))
                         < 1.0e-4)[0]
        for i in range(0, len(sel), block):
            idx = sel[i:i + block]
            parts = list(_read_chunks(group, f, idx, names, chunk))
            yield ({n: np.concatenate([p[n] for p in parts])
                    for n in names}, f.times[idx], None)
        return
    point = group.stat(catalog) == 'point'
    t = _record_times(f, group, catalog)
    keys = _period_keys(t, freq, calendar)
    sub_days = None
    if spec.sub:
        sub_days = 1.0 if spec.sub == 'days' else 1.0 / 24.0
        if abs(info.step - sub_days) < 1.0e-6:
            sub_days = None             # the records are the sub periods
    out = {n: [] for n in names}
    times, bnds = [], []
    for key in np.unique(keys):
        idx = np.nonzero(keys == key)[0]
        lo, hi = period_bounds(key, freq, calendar)
        start = cftime.num2date(lo, TIME_UNITS, calendar)
        expected = round((hi - lo) / info.step)
        if len(idx) != expected:
            LOGGER.warning('%s: %s period starting %s has %d of %d '
                           'records, skipped', f.path, freq, start,
                           len(idx), expected)
            continue
        over = {n: _Accumulator(spec.over) for n in names}
        complete = True
        if sub_days is not None:
            subkeys = _period_keys(t[idx], spec.sub, calendar)
            for sk in np.unique(subkeys):
                use = _records(f, idx[subkeys == sk], sk * sub_days,
                               (sk + 1) * sub_days, spec.within, point)
                if use is None:
                    complete = False
                    break
                within = {n: _Accumulator(spec.within) for n in names}
                _accumulate(within, group, f, use[0], names, chunk, use[1])
                for n in names:
                    over[n].add(within[n].result()[None])
        else:
            use = _records(f, idx, lo, hi, spec.over, point)
            if use is None:
                complete = False
            else:
                _accumulate(over, group, f, use[0], names, chunk, use[1])
        if not complete:
            LOGGER.warning('%s: %s period starting %s has no record at '
                           'its start, skipped', f.path, freq, start)
            continue
        for n in names:
            out[n].append(over[n].result().astype(np.float32))
        times.append(0.5 * (lo + hi))
        bnds.append((lo, hi))
        if len(times) == block:
            yield ({n: np.stack(out[n]) for n in names}, np.array(times),
                   np.array(bnds))
            out = {n: [] for n in names}
            times, bnds = [], []
    if times:
        yield ({n: np.stack(out[n]) for n in names}, np.array(times),
               np.array(bnds))


def apply_where(data, spec, mask):
    if spec.where == 'land':
        return np.where(mask == LAND, data, np.nan)
    if spec.where == 'sea':
        return np.where(mask == 0.0, data, np.nan)
    return data
