"""
Quantization of archive files already written with all their digits.

    python -m regcmor.shave [--workers N] [--dry-run] path [path ...]

Each path is a file or a directory (searched for *.nc files). The files are
rewritten as regcmor writes them with output.quantize: the variable keeps
the digits of digits.py, everything else is copied. The new file is checked
against the original, and only then replaces it. Files already quantized
are skipped. The digits removed cannot be recovered. The tracking_id is
kept: a published file needs a new version instead.
"""

import argparse
import logging
import os
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from .digits import significant_digits
from .writer import BITGROOM_ATTRIBUTE, finish

LOGGER = logging.getLogger(__name__)

# Bytes of a variable read at a time
BLOCK = 256 * 2**20


class ShaveError(RuntimeError):
    pass


def _open(path, *args, **kwargs):
    import netCDF4
    ds = netCDF4.Dataset(path, *args, **kwargs)
    ds.set_auto_maskandscale(False)
    ds.set_auto_chartostring(False)
    return ds


def _attributes(obj):
    return {k: obj.getncattr(k) for k in obj.ncattrs()}


def _blocks(var):
    """Slices of the first dimension, whole chunks of at most BLOCK bytes."""
    if var.ndim == 0:
        return [Ellipsis]
    chunks = var.chunking()
    step = chunks[0] if isinstance(chunks, (list, tuple)) else 1
    record = max(1, int(np.prod(var.shape[1:], dtype=np.int64))
                 * np.dtype(var.dtype).itemsize)
    n = step * max(1, BLOCK // (record * step))
    size = var.shape[0]
    return [slice(i, min(i + n, size)) for i in range(0, size, n)]


def target(ds):
    """
    Name of the variable to quantize, or None and the reason to skip the
    file.
    """
    name = getattr(ds, 'variable_id', None)
    if name is None or name not in ds.variables:
        return None, 'no variable_id variable'
    var = ds.variables[name]
    if 'quantization_nsd' in var.ncattrs():
        return None, 'already quantized'
    if BITGROOM_ATTRIBUTE in var.ncattrs():
        return None, 'already quantized'
    if var.dtype != np.float32:
        return None, f'{name} is not single precision'
    return name, None


def rewrite(src, dst, name):
    """Copy the file with the variable name quantized."""
    import netCDF4
    nsd = significant_digits(name)
    with _open(src) as a, _open(dst, 'w', format=a.data_model) as b:
        b.setncatts(_attributes(a))
        for dname, dim in a.dimensions.items():
            b.createDimension(dname, None if dim.isunlimited() else len(dim))
        for vname, x in a.variables.items():
            atts = _attributes(x)
            kwargs = {'fill_value': atts.pop('_FillValue', None)}
            chunks = x.chunking()
            if isinstance(chunks, (list, tuple)):
                filters = x.filters()
                kwargs['chunksizes'] = chunks
                if filters['zlib']:
                    kwargs.update(compression='zlib',
                                  complevel=filters['complevel'])
                kwargs['shuffle'] = filters['shuffle']
            if vname == name:
                kwargs.update(significant_digits=nsd,
                              quantize_mode='BitGroom')
                atts.update(quantization='quantization_info',
                            quantization_nsd=np.int32(nsd))
            y = b.createVariable(vname, x.dtype, x.dimensions, **kwargs)
            y.set_auto_maskandscale(False)
            y.set_auto_chartostring(False)
            y.setncatts(atts)
            for s in _blocks(x):
                y[s] = x[s]
        info = b.createVariable('quantization_info', 'S1', ())
        info.algorithm = 'bitgroom'
        info.implementation = (
            f'libnetcdf version {netCDF4.__netcdf4libversion__}')


def _same(a, b):
    return np.array_equal(np.asarray(a), np.asarray(b))


def verify(src, dst, name):
    """Raise ShaveError unless dst is src with name quantized."""
    nsd = significant_digits(name)
    # units_metadata: written by finish, if not already there
    added = {'units_metadata'}
    with _open(src) as a, _open(dst) as b:
        if set(b.variables) - set(a.variables) != {'quantization_info'}:
            raise ShaveError('different variables')
        ga, gb = _attributes(a), _attributes(b)
        if ga.keys() != gb.keys() or not all(
                _same(ga[k], gb[k]) for k in ga):
            raise ShaveError('different global attributes')
        for vname, x in a.variables.items():
            y = b.variables[vname]
            if (x.dtype, x.dimensions, x.shape) != (
                    y.dtype, y.dimensions, y.shape):
                raise ShaveError(f'{vname}: different shape or type')
            xa, ya = _attributes(x), _attributes(y)
            new = set(ya) - set(xa)
            if vname == name:
                new -= {'quantization', 'quantization_nsd'}
            if new - added:
                raise ShaveError(f'{vname}: new attributes {new}')
            ya = {k: v for k, v in ya.items() if k in xa}
            if xa.keys() != ya.keys() or not all(
                    _same(xa[k], ya[k]) for k in xa):
                raise ShaveError(f'{vname}: different attributes')
            fill = xa.get('_FillValue')
            for s in _blocks(x):
                u, v = np.asarray(x[s]), np.asarray(y[s])
                if vname != name:
                    if u.tobytes() != v.tobytes():
                        raise ShaveError(f'{vname}: different values')
                    continue
                check_values(u, v, fill, nsd)


def check_values(old, new, fill, nsd):
    """
    Same missing values, and the others within half a unit of the last
    digit kept.
    """
    special = ~np.isfinite(old)
    if fill is not None:
        special |= old == fill
    if not np.array_equal(old[special], new[special], equal_nan=True):
        raise ShaveError('missing values changed')
    old = old[~special].astype(np.float64)
    new = new[~special].astype(np.float64)
    if fill is not None and np.any(new == fill):
        raise ShaveError('new missing values')
    if not np.all(abs(new - old) <= 0.5 * 10.0**(1 - nsd) * abs(old)):
        raise ShaveError(f'error larger than {nsd} digits')


def shave(path, dry_run=False):
    """
    Quantize one file in place. Returns (reason skipped or None, old size,
    new size).
    """
    size = os.path.getsize(path)
    with _open(path) as ds:
        name, reason = target(ds)
    if name is None or dry_run:
        return reason, size, size
    tmp = os.path.join(os.path.dirname(path) or '.',
                       f'.{os.path.basename(path)}.shave')
    try:
        rewrite(path, tmp, name)
        finish(tmp, name)
        verify(path, tmp, name)
        shutil.copymode(path, tmp)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return None, size, os.path.getsize(path)


def find_files(paths):
    files = []
    for path in paths:
        if os.path.isdir(path):
            files += [os.path.join(root, f)
                      for root, _, names in os.walk(path) for f in names
                      if f.endswith('.nc') and not f.startswith('.')]
        elif os.path.isfile(path):
            files.append(path)
        else:
            raise FileNotFoundError(path)
    # The same file once: two processes must not rewrite it together
    return sorted({os.path.realpath(f) for f in files})


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog='regcmor.shave', description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('paths', nargs='+', metavar='path')
    parser.add_argument('--workers', type=int, default=1,
                        help='files processed in parallel (default 1)')
    parser.add_argument('--dry-run', action='store_true',
                        help='only count the files to quantize')
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')
    done = skipped = failed = old = new = 0
    files = find_files(args.paths)
    with ProcessPoolExecutor(max(1, args.workers)) as pool:
        jobs = {pool.submit(shave, f, args.dry_run): f for f in files}
        for job in as_completed(jobs):
            path = jobs[job]
            try:
                reason, before, after = job.result()
            except Exception as err:  # noqa: BLE001 (the others go on)
                failed += 1
                LOGGER.error('%s: %s: %s (original kept)', path,
                             type(err).__name__, err)
                continue
            if reason is not None:
                skipped += 1
                LOGGER.info('skipped %s: %s', path, reason)
                continue
            done += 1
            old += before
            new += after
            if not args.dry_run:
                LOGGER.info('%s %.1f -> %.1f MB', path, before / 1e6,
                            after / 1e6)
    if args.dry_run:
        LOGGER.info('%d files to quantize (%.1f MB), %d skipped, %d failed',
                    done, old / 1e6, skipped, failed)
    else:
        LOGGER.info('%d files quantized (%.1f -> %.1f MB), %d skipped, '
                    '%d failed', done, old / 1e6, new / 1e6, skipped, failed)
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
