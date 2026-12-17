#!/usr/bin/env python3
"""Summer convection case of scm_coupled over the Inn Valley (TEAMx
summer EOP, July 2025): one column at Kolsass from the radiosounding
at the start, hourly ERA5 forcing, and the observations of the window.

Initial state: the Kolsass sounding of the start time, on the levels of
make_teamx_case.py (20 m deep at the ground, to 12 km, then 20 log
pressure layers to 1 hPa).

Forcing (hourly, linear in time in scm_coupled): ERA5 pressure levels,
mean over the 5 x 5 points (1 degree, about 100 km) centred on the grid
point nearest to Kolsass, the scale of the column the schemes represent
(at a single point ERA5 has a local orographic afternoon ascent). Omega;
horizontal advection of T and q, -u.grad, from centred differences on
the 0.25 degree grid. In the valley, below the ERA5 ground (the lowest
pressure level above the ERA5 surface pressure at every point of the
box), the advection is zero and omega goes linearly to zero at the
ground. The
targets (T, q, u, v; with tauwind the winds relax to them) are ERA5
above its ground; below it the lowest valid ERA5 wind, and T and q of
the Kolsass soundings, linear in time between the launches (the
nearest one before the first and after the last). A 1D column does not
warm as the valley, whose smaller volume the same surface flux heats
two to three times faster, nor vents its moisture as the slope flows:
with taurelax and a negative zrelax (scm_coupled) T and q relax to the
soundings in the valley only. Surface, bilinear at Kolsass: ERA5
sensible and latent heat fluxes
(hourly accumulations, the mean of the two hours around the record),
and the ERA5 skin temperature, moved to the valley floor height with
6.5 K/km, as ground temperature of the radiation.

Observations (PREFIX_obs.txt): every sounding in the window (T, q on
its layers), and hourly: Kolsass ceilometer cloud fraction and cloud
base, Schlitters and Radfeld downward long wave and short wave, ERA5 at
Kolsass (total and convective rain, CAPE, total, low, medium, high
cloud cover, cloud base height, boundary layer height), the Kolsass
Doppler lidar wind (VAD, u and v in 100-500, 500-1000, 1000-1800 m above
ground).

Usage: make_teamx_conv.py START HOURS [--era5 DIR] [--teamx DIR]
       [--out PREFIX]
START yyyymmddhh of a sounding, e.g. 2025070905 (9-11 July: 60 hours)
"""
import argparse
import datetime as dt
import glob
import os
import sys
import zipfile

import netCDF4 as nc
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from make_teamx_case import (G, Station, ceilometer_cloud, column,  # noqa
                             read_sonde, std_tables)

KLAT, KLON = 47.3053, 11.6222
LAPSE = 6.5e-3
REARTH = 6.371e6


def era5_open(era5):
    """Pressure level variables and surface file, by short name."""
    pl = {}
    for f in sorted(glob.glob(os.path.join(era5, 'plev_*_202507_*.nc'))):
        d = nc.Dataset(f)
        name = [v for v in d.variables if d[v].ndim == 4][0]
        pl.setdefault(name, []).append(d)
    # the CDS sends the single levels as a zip of two files when they
    # mix instantaneous and accumulated fields: unpack it
    f = os.path.join(era5, 'sfc_202507.nc')
    if zipfile.is_zipfile(f):
        dz = os.path.join(era5, 'sfc_202507')
        with zipfile.ZipFile(f) as z:
            z.extractall(dz)
        sfc = [nc.Dataset(g) for g in sorted(glob.glob(os.path.join(dz,
                                                                  '*.nc')))]
    else:
        sfc = [nc.Dataset(f)]
    return pl, sfc


def times_of(d):
    tv = d['valid_time']
    return np.array(nc.num2date(tv[:], tv.units,
                                only_use_cftime_datetimes=False,
                                only_use_python_datetimes=True))


class Era5:
    def __init__(self, era5):
        pl, sfc = era5_open(era5)
        d0 = pl['t'][0]
        self.lat = np.asarray(d0['latitude'][:], float)
        self.lon = np.asarray(d0['longitude'][:], float)
        self.plev = np.asarray(d0['pressure_level'][:], float) * 100.0
        # every variable with its own times (the weeks come as separate
        # files, not all of them may be there)
        self.pl = {}
        self.ptime = {}
        for k, ds in pl.items():
            tt = np.concatenate([times_of(d) for d in ds])
            a = np.concatenate([np.asarray(d[k][:], float) for d in ds])
            o = np.argsort(tt)
            self.pl[k] = a[o]
            self.ptime[k] = tt[o]
        self.stime = times_of(sfc[0])
        self.sfc = {}
        for d in sfc:
            if not np.array_equal(times_of(d), self.stime):
                sys.exit('ERA5 single level files with different times')
            self.sfc.update({k: np.asarray(d[k][:], float)
                             for k in d.variables if d[k].ndim == 3})
        if self.sfc['z'].ndim == 3:
            self.zsfc = self.sfc['z'][0] / G
        # bilinear weights at Kolsass
        self.j = np.searchsorted(-self.lat, -KLAT) - 1
        self.i = np.searchsorted(self.lon, KLON) - 1
        fy = (self.lat[self.j] - KLAT) / (self.lat[self.j] - self.lat[self.j + 1])
        fx = (KLON - self.lon[self.i]) / (self.lon[self.i + 1] - self.lon[self.i])
        self.w = np.array([[(1 - fy) * (1 - fx), (1 - fy) * fx],
                           [fy * (1 - fx), fy * fx]])
        # nearest grid point, centre of the forcing box
        self.jb = int(np.argmin(np.abs(self.lat - KLAT)))
        self.ib = int(np.argmin(np.abs(self.lon - KLON)))

    def at(self, a):
        """bilinear at Kolsass of the last two dimensions"""
        b = a[..., self.j:self.j + 2, self.i:self.i + 2]
        return (b * self.w).sum(axis=(-2, -1))

    def plev_at(self, k, t):
        """pressure level field k at time t"""
        n = np.where(self.ptime[k] == t)[0]
        if len(n) == 0:
            sys.exit('ERA5 %s missing at %s' % (k, t))
        return self.pl[k][int(n[0])]

    def hour(self, t):
        m = np.where(self.stime == t)[0]
        if len(m) == 0:
            sys.exit('ERA5 single levels missing at %s' % t)
        return int(m[0])

    def box(self, a):
        """mean of the last two dimensions over the 5 x 5 points (1 degree)
        around the grid point nearest to Kolsass"""
        return a[..., self.jb - 2:self.jb + 3,
                 self.ib - 2:self.ib + 3].mean(axis=(-2, -1))

    def profile(self, t):
        """ERA5 1 degree box mean around Kolsass at time t: dict of
        profiles on self.plev, with the levels above the ground of all the
        points of the box (valid)."""
        m = self.hour(t)
        sp = self.sfc['sp'][m]
        blk = sp[self.jb - 2:self.jb + 3, self.ib - 2:self.ib + 3]
        valid = self.plev < blk.min() - 500.0
        dy = np.radians(0.25) * REARTH
        dx = dy * np.cos(np.radians(KLAT))
        u = self.plev_at('u', t)
        v = self.plev_at('v', t)
        out = {}
        for k in ('t', 'q'):
            a = self.plev_at(k, t)
            # latitude decreasing with the index
            gy = -np.gradient(a, axis=1) / dy
            gx = np.gradient(a, axis=2) / dx
            out[k + 'adv'] = self.box(-(u * gx + v * gy))
            out[k] = self.box(a)
        for k in ('u', 'v', 'w'):
            out[k] = self.box(self.plev_at(k, t))
        out['valid'] = valid
        return out

    def surface(self, t):
        m = self.hour(t)
        m1 = min(m + 1, len(self.stime) - 1)
        shf = -0.5 * (self.sfc['sshf'][m] + self.sfc['sshf'][m1]) / 3600.0
        lhf = -0.5 * (self.sfc['slhf'][m] + self.sfc['slhf'][m1]) / 3600.0
        zera = self.at(self.zsfc)
        skt = self.at(self.sfc['skt'][m]) + LAPSE * (zera - 545.0)
        return self.at(shf), self.at(lhf), skt

    def hourly(self, t):
        """ERA5 diagnostics at Kolsass at hour t"""
        m = self.hour(t)
        g = {k: float(self.at(self.sfc[k][m])) for k in
             ('tp', 'cp', 'cape', 'tcc', 'lcc', 'mcc', 'hcc', 'blh')}
        g['tp'] *= 1000.0
        g['cp'] *= 1000.0
        cbh = self.sfc['cbh'][m][self.j:self.j + 2, self.i:self.i + 2]
        g['cbh'] = float(np.nanmean(np.where(cbh > 1e10, np.nan, cbh))) \
            if np.isfinite(cbh).any() else np.nan
        return g


LIDAR_LAYERS = ((100.0, 500.0), (500.0, 1000.0), (1000.0, 1800.0))


def lidar_wind(teamx, t, minutes=30):
    """Kolsass DLR Windcube VAD lidar: mean u, v (m/s) within minutes of
    t in the layers of LIDAR_LAYERS (m above ground), NaN without data."""
    out = [np.nan] * (2 * len(LIDAR_LAYERS))
    f = os.path.join(teamx, 'vad_kolsass', 'teamx_dlr_dlid86_l2_00_%s.nc' %
                     t.strftime('%Y%m%d000000'))
    if not os.path.isfile(f):
        return out
    d = nc.Dataset(f)
    tt = np.asarray(d['time'][:], dtype=float)
    t0 = (t - dt.datetime(1970, 1, 1)).total_seconds()
    m = np.abs(tt - t0) <= minutes * 60.0
    if not m.any():
        return out
    z = np.asarray(d['Z'][:], dtype=float)
    ws = np.ma.filled(d['WSPD'][m, :], np.nan).astype(float)
    wd = np.radians(np.ma.filled(d['WDIR'][m, :], np.nan).astype(float))
    u = -ws * np.sin(wd)
    v = -ws * np.cos(wd)
    for n, (z1, z2) in enumerate(LIDAR_LAYERS):
        k = (z >= z1) & (z < z2)
        if np.isfinite(u[:, k]).sum() >= 10:
            out[2 * n] = float(np.nanmean(u[:, k]))
            out[2 * n + 1] = float(np.nanmean(v[:, k]))
    return out


def to_column(e, pa, ps):
    """ERA5 profile at Kolsass on the column full levels pa (top to
    bottom), ps column surface pressure."""
    p = ERA.plev
    valid = e['valid']
    lpv = np.log(p[valid])
    oo = np.argsort(lpv)
    plow = p[valid].max()
    klow = int(np.where(p == plow)[0][0])
    res = {}
    for k in ('t', 'q', 'u', 'v', 'w', 'tadv', 'qadv'):
        res[k] = np.interp(np.log(pa), lpv[oo], e[k][valid][oo])
    below = pa > plow
    res['tadv'][below] = 0.0
    res['qadv'][below] = 0.0
    res['w'][below] = e['w'][klow] * (ps - pa[below]) / (ps - plow)
    # T on a 6.5 K/km lapse rate below the ERA5 ground (hydrostatic),
    # where no sounding replaces it
    res['t'][below] = e['t'][klow] * (pa[below] / plow) ** \
        (287.04 * LAPSE / G)
    for k in ('q', 'u', 'v'):
        res[k][below] = e[k][klow]
    res['below'] = below
    return res


def sonde_targets(sondes, t, pa):
    """T, q (specific) of the Kolsass soundings at the column levels pa,
    linear in time between the launches around t (the nearest one
    outside them); levels above a sounding top are NaN."""
    times = [x[0] for x in sondes]
    if t <= times[0]:
        pair = [(sondes[0], 1.0)]
    elif t >= times[-1]:
        pair = [(sondes[-1], 1.0)]
    else:
        n = max(i for i, x in enumerate(times) if x <= t)
        w = (t - times[n]).total_seconds() / \
            (times[n + 1] - times[n]).total_seconds()
        pair = [(sondes[n], 1.0 - w), (sondes[n + 1], w)]
    tt = np.zeros(len(pa))
    qq = np.zeros(len(pa))
    for (_, v), w in pair:
        lp = np.log(v['air_pressure'])[::-1]
        ok = np.log(pa) >= lp[0]
        ts = np.interp(np.log(pa), lp, v['air_temperature'][::-1])
        r = np.interp(np.log(pa), lp, v['humidity_mixing_ratio'][::-1])
        tt += w * np.where(ok, ts, np.nan)
        qq += w * np.where(ok, r / (1.0 + r), np.nan)
    return tt, qq


ERA = None


def main():
    global ERA
    ap = argparse.ArgumentParser()
    ap.add_argument('start')
    ap.add_argument('hours', type=int)
    ap.add_argument('--era5', default='/scratch/claude/teamx/era5')
    ap.add_argument('--teamx', default='/home/clima-archive-b/ggiulian/TEAMx')
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    out = a.out or os.path.join(HERE, 'scm_teamx_conv_' + a.start[:8])
    t0 = dt.datetime.strptime(a.start, '%Y%m%d%H')
    sdir = os.path.join(a.teamx, 'SEOP')
    f0 = os.path.join(sdir, 'raso_teamx_sEOP_kolsass_%s_ascent.nc' % a.start)
    v0 = read_sonde(f0)
    c = column(v0, t0.month, std_tables())
    pa, ps = c['pa'], c['pf'][-1]
    nk = len(pa)
    ERA = Era5(a.era5)
    name = 'K' + a.start
    # soundings of the window and the ones around it: in the valley,
    # below the ERA5 ground, the T and q targets
    t1 = t0 + dt.timedelta(hours=a.hours)
    sondes = []
    for f in sorted(glob.glob(os.path.join(
            sdir, 'raso_teamx_sEOP_kolsass_*_ascent.nc'))):
        ts = dt.datetime.strptime(os.path.basename(f).split('_')[4],
                                  '%Y%m%d%H')
        if t0 - dt.timedelta(hours=24) <= ts <= t1 + dt.timedelta(hours=24):
            v = read_sonde(f)
            if len(v['Z']) >= 100:
                sondes.append((ts, v))
    with open(out + '.txt', 'w') as o:
        o.write('# RegCM coupled single column case, TEAMx Kolsass summer '
                'convection from %s, %d hours, built by make_teamx_conv.py\n'
                % (a.start, a.hours))
        o.write('# per column: name lat lon land date ps(Pa) shf lhf zpbl '
                'cape conv_rain (unused) orography(m) sst(K, 0 for land)\n')
        o.write('# then kz lines top to bottom: z(m above ground) p(Pa) T(K) '
                'q(kg/kg) u v(m/s) omega(Pa/s) tten(K/s) qten(kg/kg/s)\n')
        o.write('# then kz+1 half levels: z(m above ground) p(Pa)\n')
        o.write('1 %d\n' % nk)
        e = to_column(ERA.profile(t0), pa, ps)
        shf, lhf, _ = ERA.surface(t0)
        o.write('%s %.4f %.4f 1 %s %.2f %.2f %.2f 0.0 0.0 0.0 545.0 0.0\n' %
                (name, KLAT, KLON, a.start, ps, shf, lhf))
        for k in range(nk):
            o.write('%10.2f %10.2f %8.3f %12.5e %8.3f %8.3f %12.5e 0.0 0.0\n'
                    % (c['za'][k], pa[k], c['ta'][k], c['qa'][k],
                       c['ua'][k], c['va'][k], e['w'][k]))
        for k in range(nk + 1):
            o.write('%10.2f %10.2f\n' % (c['zf'][k], c['pf'][k]))
    with open(out + '_forcing.txt', 'w') as o:
        o.write('# RegCM coupled single column forcing, ERA5 at Kolsass '
                'from %s, built by make_teamx_conv.py\n' % a.start)
        o.write('# ntimes nk interval(s), then per time: ground T(K) shf '
                'lhf (W/m2), date\n')
        o.write('# then nk lines top to bottom: omega(Pa/s) tadv(K/s) '
                'qadv(kg/kg/s) T(K) q(kg/kg) u v(m/s)\n')
        o.write('%d %d 3600.0\n' % (a.hours + 1, nk))
        for h in range(a.hours + 1):
            t = t0 + dt.timedelta(hours=h)
            e = to_column(ERA.profile(t), pa, ps)
            ts, qs = sonde_targets(sondes, t, pa)
            sel = e['below'] & np.isfinite(ts)
            e['t'][sel] = ts[sel]
            e['q'][sel] = qs[sel]
            shf, lhf, skt = ERA.surface(t)
            o.write('%.3f %.3f %.3f %s\n' % (skt, shf, lhf,
                                             t.strftime('%Y%m%d%H')))
            for k in range(nk):
                o.write('%12.5e %12.5e %12.5e %8.3f %12.5e %8.3f %8.3f\n' %
                        (e['w'][k], e['tadv'][k], e['qadv'][k], e['t'][k],
                         e['q'][k], e['u'][k], e['v'][k]))
    stations = [Station(f) for f in sorted(glob.glob(
        os.path.join(a.teamx, 'WEOP', '891*_v1.nc')))]
    with open(out + '_obs.txt', 'w') as o:
        o.write('# observations of the TEAMx Kolsass convection case from '
                '%s, %d hours\n' % (a.start, a.hours))
        o.write('# SONDE date hours_from_start nlev, then nlev lines p(Pa) '
                'T(K) q(kg/kg), top to bottom\n')
        names = ['ceil_cf', 'ceil_base']
        for s in stations:
            names += ['%s_lwdn' % s.name, '%s_swdn' % s.name]
        names += ['tp', 'cp', 'cape', 'tcc', 'lcc', 'mcc', 'hcc', 'cbh',
                  'blh']
        for n in range(len(LIDAR_LAYERS)):
            names += ['lid_u%d' % (n + 1), 'lid_v%d' % (n + 1)]
        o.write('# units: ceil_cf Kolsass ceilometer cloud fraction, '
                'ceil_base lowest cloud base (m above ground); station '
                'lwdn, swdn (W/m2); ERA5 at Kolsass: tp, cp (mm/h), cape '
                '(J/kg), tcc lcc mcc hcc (0-1), cbh blh (m); lid_u, lid_v '
                'Kolsass lidar wind (m/s) in %s m above ground\n' %
                ', '.join('%d-%d' % lay for lay in LIDAR_LAYERS))
        o.write('# HOUR date hours_from_start ' + ' '.join(names) + '\n')
        for f in sorted(glob.glob(os.path.join(
                sdir, 'raso_teamx_sEOP_kolsass_*_ascent.nc'))):
            ds = os.path.basename(f).split('_')[4]
            t = dt.datetime.strptime(ds, '%Y%m%d%H')
            if t < t0 or t > t1:
                continue
            v = read_sonde(f)
            if len(v['Z']) < 100:
                continue
            cs = column(v, t.month, std_tables())
            top = cs['pa'] >= v['air_pressure'][-1]
            o.write('SONDE %s %.1f %d\n' % (ds, (t - t0).total_seconds()
                                            / 3600.0, top.sum()))
            for k in np.where(top)[0]:
                o.write('%10.2f %8.3f %12.5e\n' % (cs['pa'][k], cs['ta'][k],
                                                   cs['qa'][k]))
        for h in range(a.hours + 1):
            t = t0 + dt.timedelta(hours=h)
            cf, cb = ceilometer_cloud(a.teamx, t)
            row = [cf, cb]
            for s in stations:
                w, _ = s.window(t)
                row += [w['lw_in'], w['sw_in']]
            g = ERA.hourly(t)
            row += [g[k] for k in ('tp', 'cp', 'cape', 'tcc', 'lcc', 'mcc',
                                   'hcc', 'cbh', 'blh')]
            row += lidar_wind(a.teamx, t)
            o.write('HOUR %s %d ' % (t.strftime('%Y%m%d%H'), h) +
                    ' '.join('%.3f' % x for x in row) + '\n')
    print('wrote %s.txt, %s_forcing.txt, %s_obs.txt (%d levels)' %
          (out, out, out, nk))


if __name__ == '__main__':
    main()
