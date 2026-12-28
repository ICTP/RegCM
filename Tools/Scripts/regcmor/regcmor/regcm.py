"""
RegCM output files written with ifcordex.

A run writes one file per stream and month, named

    <prefix>_<STREAM>.<YYYYMMDDHH>.nc

(the date is the start of the file). The streams used here are SRF (hourly
surface), STS (daily statistics), ATM (6-hourly 3-D) and RAD (hourly
radiation). Every file carries the grid (crs, xlat, xlon and their cell
corners), topo, mask and areacella.

Times are read in days since 1950-01-01 in the calendar of the file. A
variable is an interval average (or extreme) when its cell_methods say
"time: mean/maximum/minimum/sum" and the file has time bounds; otherwise
it is an instantaneous value at the time of the record.
"""

import glob
import os
import re
import warnings
from dataclasses import dataclass

import cftime
import netCDF4
import numpy as np

TIME_UNITS = 'days since 1950-01-01 00:00:00'
_NAME = re.compile(r'^(?P<prefix>.+)_(?P<stream>[A-Z0-9]+)\.'
                   r'(?P<date>\d{10})\.nc$')
_INTERVAL = re.compile(r'time:\s*(mean|maximum|minimum|sum)')
# Restart files of the run, written next to the output: not output
_NOT_OUTPUT = ('SAV',)

CALENDARS = {
    'gregorian': 'standard',
    'standard': 'standard',
    'proleptic_gregorian': 'proleptic_gregorian',
    'noleap': 'noleap',
    '365_day': '365_day',
    '360_day': '360_day',
}


@dataclass(frozen=True)
class InputFile:
    path: str
    stream: str
    year: int
    month: int
    date: str = ''


def find_files(directory, prefix, stream=None):
    """All RegCM files of a run, sorted by date, optionally one stream."""
    pattern = f'{prefix}_{stream or "*"}.??????????.nc'
    found = []
    for path in glob.glob(os.path.join(directory, pattern)):
        match = _NAME.match(os.path.basename(path))
        if (match is None or match['prefix'] != prefix
                or match['stream'] in _NOT_OUTPUT):
            continue
        date = match['date']
        found.append(InputFile(path, match['stream'],
                               int(date[0:4]), int(date[4:6]), date))
    return sorted(found, key=lambda f: (f.stream, f.date))


class RegcmFile:
    """An open RegCM file with its time axis in days since 1950."""

    def __init__(self, path):
        self.path = path
        self.ds = netCDF4.Dataset(path)
        self.ds.set_auto_mask(True)
        time = self.ds.variables['time']
        self.calendar = CALENDARS.get(
            getattr(time, 'calendar', 'standard').lower(), 'standard')
        self.times = self._to_days(time[:], time.units)
        self.bounds = None
        bname = getattr(time, 'bounds', 'time_bnds')
        if bname in self.ds.variables:
            self.bounds = self._to_days(
                self.ds.variables[bname][:], time.units)

    def _to_days(self, values, units):
        values = np.asarray(values, dtype=np.float64)
        if values.size == 0:
            return values
        dates = cftime.num2date(values, units, self.calendar)
        return np.asarray(cftime.date2num(dates, TIME_UNITS, self.calendar),
                          dtype=np.float64)

    def close(self):
        self.ds.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def __contains__(self, name):
        return name in self.ds.variables

    def variable(self, name):
        return self.ds.variables[name]

    def is_interval(self, name):
        cell = getattr(self.ds.variables[name], 'cell_methods', '')
        return self.bounds is not None and bool(_INTERVAL.search(cell))

    def read(self, name, records=None):
        """
        Records of a variable as float32 with NaN for missing values; a
        singleton level dimension (m2, m10) is removed.
        """
        var = self.ds.variables[name]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            if records is None or 'time' not in var.dimensions:
                data = var[:]
            else:
                data = var[records]
        data = np.ma.filled(np.ma.asarray(data, dtype=np.float32), np.nan)
        dims = list(var.dimensions)
        for k in range(len(dims) - 1, -1, -1):
            if (dims[k] not in ('time', 'iy', 'jx')
                    and data.shape[k] == 1 and len(dims) > 3):
                data = np.take(data, 0, axis=k)
                dims.pop(k)
        return data

    def global_attribute(self, name, default=None):
        return getattr(self.ds, name, default)


class RegcmSeries:
    """
    The files of a stream read as one time series (same interface as
    RegcmFile): records repeated in two files are taken once, from the
    first. Fields without time are read from the first file.
    """

    def __init__(self, paths):
        self.files = [RegcmFile(p) for p in paths]
        self.files.sort(key=lambda f: f.times[0] if len(f.times) else 0.0)
        first = self.files[0]
        self.path = first.path
        self.ds = first.ds
        self.calendar = first.calendar
        times, bounds, where = [], [], []
        last = -np.inf
        for i, f in enumerate(self.files):
            if len(f.times) == 0:
                continue
            keep = np.nonzero(f.times > last + 1.0e-6)[0]
            if len(keep) == 0:
                continue
            times.append(f.times[keep])
            if f.bounds is not None:
                bounds.append(f.bounds[keep])
            where.extend((i, int(k)) for k in keep)
            last = f.times[keep][-1]
        if not times:
            raise ValueError(f'No records in {paths}')
        self.times = np.concatenate(times)
        self.bounds = (np.concatenate(bounds)
                       if len(bounds) == len(times) and bounds else None)
        self._where = where

    def close(self):
        for f in self.files:
            f.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def __contains__(self, name):
        return name in self.ds.variables

    def is_interval(self, name):
        return self.files[0].is_interval(name)

    def read(self, name, records=None):
        var = self.ds.variables[name]
        if records is None or 'time' not in var.dimensions:
            return self.files[0].read(name, records)
        start, stop, _ = records.indices(len(self._where))
        parts = []
        i = start
        while i < stop:
            fi, k0 = self._where[i]
            j = i
            while (j + 1 < stop and self._where[j + 1][0] == fi
                   and self._where[j + 1][1] == self._where[j][1] + 1):
                j += 1
            parts.append(self.files[fi].read(
                name, slice(k0, self._where[j][1] + 1)))
            i = j + 1
        return np.concatenate(parts)
