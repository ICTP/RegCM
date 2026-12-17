#!/usr/bin/env python3
"""Surface radiation case of scm_coupled from the TEAMx Inn Valley data.

Every Kolsass radiosonde (TEAMx winter and summer EOP) is one column of
the case, on the hour of its file name, from the ground to 1 hPa: the
sounding up to its top, above it the McClatchey mid latitude winter
(October to March) or summer table of Share/mod_stdatm.F90, shifted to
the temperature of the top of the sounding, with 3e-6 kg/kg water vapour.
Levels: 20 m deep at the ground, deepening upwards (12 % per layer, at
most 1 km) to 12 km, then 20 evenly spaced in log pressure to 1 hPa.
Soundings that do not reach 12.5 km above the ground are left out.

Surface of the columns (sfc file) and observations (obs file) from the
GeoSphere stations of the valley floor (Schlitters, Radfeld): 10 minute
records within 15 minutes of the hour. Ground temperature from the long
wave radiation, (lw_out - (1-e) lw_in)/(e sigma), with emissivity 0.98
on snow (albedo above 0.4), else 0.96; albedo of the day, short wave out
over in when the incoming short wave exceeds 100 W/m2 (0.2 when the day
has none). Both from Schlitters, the closest to Kolsass.

The column is marked clear when the sounding has relative humidity below
95 % with respect to water and below 100 % with respect to ice (below
0 C) at every level: cloud free as far as the sonde can tell, thin cirrus
above its top or between its samples are not excluded, nor clouds or fog
at the stations (15 to 25 km away). The obs file also has the
precipitable water of the column and the 2 m temperature of the
stations, for the clear sky test of scm_teamx_rad.py at the stations.

Usage: make_teamx_case.py [--teamx DIR] [--out PREFIX]
writes PREFIX.txt (columns), PREFIX_sfc.txt, PREFIX_obs.txt
"""
import argparse
import datetime as dt
import glob
import os
import re

import netCDF4 as nc
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STDATM = os.path.join(HERE, '..', '..', 'Share', 'mod_stdatm.F90')
SIGMA = 5.67e-8
RD = 287.04
G = 9.80665
EPS = 0.622


def std_tables():
    """McClatchey tables of mod_stdatm: zone x level x (z km, p hPa, T K)."""
    src = open(STDATM).read()
    blk = src[src.index('parameter :: stdatm = reshape('):]
    blk = blk[:blk.index('], &')]
    nums = [float(x.replace('_rk8', '')) for x in
            re.findall(r'[-0-9.]+(?:e[-+][0-9]+)?_rk8', blk)]
    return np.array(nums).reshape(5, 31, 6)


def half_heights():
    """Half level heights above ground (m) up to 12 km."""
    z = [0.0]
    dz = 20.0
    while z[-1] + dz <= 12000.0:
        z.append(z[-1] + dz)
        dz = min(dz * 1.12, 1000.0)
    return np.array(z)


NUP = 20     # log pressure layers from 12 km to 1 hPa


def esat_w(t):
    return 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65))


def esat_i(t):
    return 611.2 * np.exp(22.46 * (t - 273.15) / (t - 0.53))


def read_sonde(f):
    d = nc.Dataset(f)
    v = {k: np.asarray(d[k][:].filled(np.nan), dtype=float) for k in
         ('Z', 'air_pressure', 'air_temperature', 'humidity_mixing_ratio',
          'u_wind', 'v_wind', 'elapsed_time')}
    ok = np.all([np.isfinite(v[k]) for k in ('Z', 'air_pressure',
                 'air_temperature', 'humidity_mixing_ratio')], axis=0)
    for k in v:
        v[k] = v[k][ok]
    o = np.argsort(v['elapsed_time'])
    for k in v:
        v[k] = v[k][o]
    # keep the ascending part only (pressure decreasing)
    keep = np.r_[True, np.diff(np.minimum.accumulate(v['air_pressure'])) < 0]
    for k in v:
        v[k] = v[k][keep]
    for k in ('u_wind', 'v_wind'):
        v[k] = np.where(np.isfinite(v[k]), v[k], 0.0)
    v['zsfc'] = float(d.altitude)
    v['lat'] = float(d.latitude)
    v['lon'] = float(d.longitude)
    return v


def column(v, month, tab):
    """Full and half levels of one sounding, ground to 1 hPa."""
    zag = v['Z'] - v['zsfc']
    p, t, r = v['air_pressure'], v['air_temperature'], \
        v['humidity_mixing_ratio']
    zh = half_heights()
    ph = np.exp(np.interp(zh, zag, np.log(p)))
    ph[0] = p[0] * np.exp(-zag[0] * G / (RD * t[0])) if zag[0] > 0 else p[0]
    # standard atmosphere above the sounding, log pressure levels
    zone = 2 if month in (10, 11, 12, 1, 2, 3) else 1
    sp, st = tab[zone, :, 1] * 100.0, tab[zone, :, 2]
    ptop = ph[-1]
    pup = np.exp(np.linspace(np.log(ptop), np.log(100.0), NUP + 1))[1:]
    pf = np.r_[ph, pup]
    # full levels: layer means of the sounding, the table above its top
    lnp_s = np.log(p)[::-1]
    off = t[-1] - np.interp(np.log(p[-1]), np.log(sp)[::-1], st[::-1])
    nk = len(pf) - 1
    pa = np.sqrt(pf[:-1] * pf[1:])
    ta = np.empty(nk)
    qa = np.empty(nk)
    ua = np.zeros(nk)
    va = np.zeros(nk)
    for k in range(nk):
        lo, hi = np.log(pf[k + 1]), np.log(pf[k])
        sel = (np.log(p) <= hi) & (np.log(p) >= lo)
        if pa[k] >= p[-1] and sel.sum() >= 1:
            ta[k] = t[sel].mean()
            rr = r[sel].mean()
            ua[k] = v['u_wind'][sel].mean()
            va[k] = v['v_wind'][sel].mean()
        elif pa[k] >= p[-1]:
            ta[k] = np.interp(np.log(pa[k]), lnp_s, t[::-1])
            rr = np.interp(np.log(pa[k]), lnp_s, r[::-1])
        else:
            ta[k] = np.interp(np.log(pa[k]), np.log(sp)[::-1], st[::-1]) + off
            rr = 3.0e-6
        qa[k] = rr / (1.0 + rr)
    # heights of the half levels (hypsometric) and of the full levels
    zf = np.zeros(nk + 1)
    for k in range(nk):
        tv = ta[k] * (1.0 + 0.608 * qa[k])
        zf[k + 1] = zf[k] + RD * tv / G * np.log(pf[k] / pf[k + 1])
    za = 0.5 * (zf[:-1] + zf[1:])
    # top to bottom, as the column files
    return dict(pa=pa[::-1], ta=ta[::-1], qa=qa[::-1], ua=ua[::-1],
                va=va[::-1], za=za[::-1], zf=zf[::-1], pf=pf[::-1])


def sonde_clear(v):
    p, t, r = v['air_pressure'], v['air_temperature'], \
        v['humidity_mixing_ratio']
    e = p * r / (EPS + r)
    rhw = e / esat_w(t)
    rhi = np.where(t < 273.15, e / esat_i(t), 0.0)
    return bool(np.all(rhw < 0.95) and np.all(rhi < 1.0))


def ceilometer_cloud(teamx, t, minutes=30):
    """Kolsass SkyVue8 ceilometer: fraction of the profiles within
    minutes of t with a cloud (attenuated backscatter above 5e-5 /sr/m
    in three consecutive gates, more than 150 m above the instrument)
    and the median of their lowest cloud base (m above ground). NaN when
    there are no data."""
    f = os.path.join(teamx, 'SEOP', 'kolsass_skyvue8_%s.nc' %
                     t.strftime('%Y-%m-%d'))
    if not os.path.isfile(f):
        return np.nan, np.nan
    d = nc.Dataset(f)
    th = np.asarray(d['time'][:], dtype=float)
    hr = t.hour + t.minute / 60.0
    m = np.abs(th - hr) <= minutes / 60.0
    if m.sum() < 10:
        return np.nan, np.nan
    z = np.asarray(d['range'][:], dtype=float)
    k0 = np.searchsorted(z, 150.0)
    b = np.ma.filled(d['beta'][m, k0:], 0.0) > 5.0e-5
    c3 = b[:, :-2] & b[:, 1:-1] & b[:, 2:]
    cloudy = c3.any(axis=1)
    if not cloudy.any():
        return 0.0, np.nan
    base = z[k0 + np.argmax(c3[cloudy], axis=1)]
    return float(cloudy.mean()), float(np.median(base))


class Station:
    def __init__(self, f):
        d = nc.Dataset(f)
        units = d['time_utc'].units
        t0 = dt.datetime.strptime(units.split('since ')[1], '%Y-%m-%d %H:%M:%S')
        self.time = np.array([t0 + dt.timedelta(minutes=int(m))
                              for m in d['time_utc'][:]])
        self.v = {k: np.asarray(d[k][:].filled(np.nan) if
                                hasattr(d[k][:], 'filled') else d[k][:],
                                dtype=float)
                  for k in ('lw_in', 'lw_out', 'sw_in', 'sw_out', 't2m')}
        self.name = d.getncattr('station name')

    def window(self, t, minutes=15):
        m = (self.time >= t - dt.timedelta(minutes=minutes)) & \
            (self.time <= t + dt.timedelta(minutes=minutes))
        return {k: np.nanmean(a[m]) if m.any() else np.nan
                for k, a in self.v.items()}, \
            (np.nanstd(self.v['sw_in'][m]) if m.sum() > 1 else np.nan)

    def albedo(self, day):
        m = np.array([x.date() == day for x in self.time]) & \
            (self.v['sw_in'] > 100.0)
        if m.sum() < 3:
            return np.nan
        return float(np.nansum(self.v['sw_out'][m]) /
                     np.nansum(self.v['sw_in'][m]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--teamx', default='/home/clima-archive-b/ggiulian/TEAMx')
    ap.add_argument('--out', default=os.path.join(HERE, 'scm_teamx_rad'))
    a = ap.parse_args()
    tab = std_tables()
    sondes = sorted(glob.glob(os.path.join(a.teamx, '*EOP',
                                           'raso_teamx_*_ascent.nc')))
    stations = [Station(f) for f in sorted(glob.glob(
        os.path.join(a.teamx, 'WEOP', '891*_v1.nc')))]
    ref = [s for s in stations if s.name == 'Schlitters'][0]
    cols, sfc, obs = [], [], []
    for f in sondes:
        b = os.path.basename(f).split('_')
        date = b[4]
        t = dt.datetime.strptime(date, '%Y%m%d%H')
        v = read_sonde(f)
        if len(v['Z']) < 100 or v['Z'][-1] - v['zsfc'] < 12500.0:
            continue
        w, _ = ref.window(t)
        if not np.isfinite(w['lw_in']) or not np.isfinite(w['lw_out']):
            continue
        alb = ref.albedo(t.date())
        alb = 0.2 if not np.isfinite(alb) else alb
        emis = 0.98 if alb > 0.4 else 0.96
        tg = ((w['lw_out'] - (1.0 - emis) * w['lw_in']) /
              (emis * SIGMA)) ** 0.25
        name = 'K' + date
        c = column(v, t.month, tab)
        cols.append((name, v, date, c))
        sfc.append((name, tg, alb, emis))
        pwv = float(np.sum(c['qa'] * np.diff(c['pf'])) / G)
        cf, cb = ceilometer_cloud(a.teamx, t)
        row = [name, date, b[2], int(sonde_clear(v)), pwv, cf, cb]
        for s in stations:
            ws, sd = s.window(t)
            row += [ws['lw_in'], ws['lw_out'], ws['sw_in'], ws['sw_out'], sd,
                    ws['t2m']]
        obs.append(row)
    nk = len(cols[0][3]['pa'])
    with open(a.out + '.txt', 'w') as o:
        o.write('# RegCM coupled single column case, TEAMx Kolsass radio'
                'soundings (winter and summer EOP 2025), built by '
                'make_teamx_case.py\n')
        o.write('# per column: name lat lon land date ps(Pa) shf lhf zpbl '
                'cape conv_rain (unused) orography(m) sst(K, 0 for land)\n')
        o.write('# then kz lines top to bottom: z(m above ground) p(Pa) T(K) '
                'q(kg/kg) u v(m/s) omega(Pa/s) tten(K/s) qten(kg/kg/s)\n')
        o.write('# then kz+1 half levels: z(m above ground) p(Pa)\n')
        o.write('%d %d\n' % (len(cols), nk))
        for name, v, date, c in cols:
            o.write('%s %.4f %.4f 1 %s %.2f 0.0 0.0 0.0 0.0 0.0 %.1f 0.0\n' %
                    (name, v['lat'], v['lon'], date, c['pf'][-1], v['zsfc']))
            for k in range(nk):
                o.write('%10.2f %10.2f %8.3f %12.5e %8.3f %8.3f 0.0 0.0 0.0\n'
                        % (c['za'][k], c['pa'][k], c['ta'][k], c['qa'][k],
                           c['ua'][k], c['va'][k]))
            for k in range(nk + 1):
                o.write('%10.2f %10.2f\n' % (c['zf'][k], c['pf'][k]))
    with open(a.out + '_sfc.txt', 'w') as o:
        o.write('# surface of the columns of %s.txt: name tg(K) albedo '
                'emissivity (Schlitters)\n' % os.path.basename(a.out))
        for r in sfc:
            o.write('%s %.2f %.3f %.2f\n' % r)
    with open(a.out + '_obs.txt', 'w') as o:
        o.write('# observed radiation (W/m2) and 2 m temperature (C) '
                'within 15 min of the hour; clear: 1 if the sounding is '
                'cloud free (RH < 95 %, RHi < 100 %); pwv: precipitable '
                'water of the column (mm)\n')
        o.write('# ceil_cf, ceil_base: Kolsass ceilometer cloud fraction '
                'within 30 min of the hour and median lowest cloud base (m '
                'above ground), nan without data\n')
        o.write('# column date eop clear pwv ceil_cf ceil_base  ' +
                '  '.join(
            '%s: lwdn lwup swdn swup sd_swdn t2m' % s.name for s in stations)
            + '\n')
        for r in obs:
            o.write('%s %s %s %d ' % tuple(r[:4]) +
                    ' '.join('%.2f' % x for x in r[4:]) + '\n')
    print('%d columns, %d levels; %d clear' %
          (len(cols), nk, sum(r[3] for r in obs)))


if __name__ == '__main__':
    main()
