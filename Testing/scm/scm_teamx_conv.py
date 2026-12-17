#!/usr/bin/env python3
#
#    This file is part of ICTP RegCM.
#
#    Use of this source code is governed by an MIT-style license that can
#    be found in the LICENSE file or at
#
#         https://opensource.org/licenses/MIT.
#
#    ICTP RegCM is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
#
# TEAMx Inn Valley summer convection case of the coupled single column
# test (scm_coupled with the hourly ERA5 forcing of make_teamx_conv.py).
#
# Runs the Fortran program from the Kolsass sounding at the start with
# the ERA5 omega and horizontal advection, the ERA5 surface fluxes and
# skin temperature, interactive radiation, the winds relaxed to ERA5
# (tauwind 3 hours), temperature and humidity free (taurelax 1e12), and
# compares with the observations of the window:
#   - temperature and humidity against every Kolsass sounding (bias and
#     rmse in the layers ground-700, 700-400, 400-200 hPa);
#   - hourly rain against ERA5 at Kolsass (total, convective fraction,
#     correlation, hour of the largest rain);
#   - cloud: cover (maximum overlap of the radiation cloud fraction) and
#     the lowest cloud base (cloud fraction above 0.2) against the
#     Kolsass ceilometer, the low, middle and high cover against ERA5;
#   - surface downward long wave and short wave against Schlitters and
#     Radfeld;
#   - boundary layer height against ERA5 (daytime, 9 to 15 UTC);
#   - the wind in 100-500, 500-1000, 1000-1800 m above ground against the
#     Kolsass Doppler lidar (VAD).
#
# Examples (files of make_teamx_conv.py in the current directory):
#   scm_teamx_conv.py --case scm_teamx_conv_20250709
#   scm_teamx_conv.py --case scm_teamx_conv_20250718 \
#       --set cumulus=kain-fritsch
#   scm_teamx_conv.py --case scm_teamx_conv_20250709 \
#       --sweep cumulus=tiedtke,kain-fritsch,grell,emanuel
#
# Only the standard library is needed.

import argparse
import math
import os
import sys

import scm_coupled as sc

sc.GROUPS['scmparam'].append('frcfile')
sc.GROUP_OF['frcfile'] = 'scmparam'

LAYERS = ((1100.0, 700.0), (700.0, 400.0), (400.0, 200.0))
LIDAR_LAYERS = ((100.0, 500.0), (500.0, 1000.0), (1000.0, 1800.0))


def nan_mean(x):
    x = [v for v in x if v == v]
    return sum(x) / len(x) if x else float('nan')


def corr(a, b):
    ab = [(x, y) for x, y in zip(a, b) if x == x and y == y]
    if len(ab) < 3:
        return float('nan')
    ma = sum(x for x, _ in ab) / len(ab)
    mb = sum(y for _, y in ab) / len(ab)
    sab = sum((x - ma) * (y - mb) for x, y in ab)
    saa = sum((x - ma) ** 2 for x, _ in ab)
    sbb = sum((y - mb) ** 2 for _, y in ab)
    return sab / math.sqrt(saa * sbb) if saa > 0 and sbb > 0 \
        else float('nan')


def read_obs(path):
    sondes, hours, names = [], [], []
    with open(path) as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines):
        w = lines[i].split()
        i += 1
        if lines[i - 1].startswith('# HOUR'):
            names = w[4:]
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'SONDE':
            n = int(w[3])
            prof = [tuple(float(x) for x in lines[i + k].split())
                    for k in range(n)]
            i += n
            sondes.append((w[1], float(w[2]), prof))
        elif w[0] == 'HOUR':
            hours.append(dict(zip(names, [float(x) for x in w[3:]]),
                              date=w[1], h=int(w[2])))
    return sondes, hours


def interp_logp(p, x, pt):
    """x(p) at pt, p any order"""
    pairs = sorted(zip(p, x))
    ps = [math.log(a) for a, _ in pairs]
    xs = [b for _, b in pairs]
    lp = math.log(pt)
    if lp <= ps[0]:
        return xs[0]
    if lp >= ps[-1]:
        return float('nan')
    for k in range(1, len(ps)):
        if lp <= ps[k]:
            w = (lp - ps[k - 1]) / (ps[k] - ps[k - 1])
            return xs[k - 1] + w * (xs[k] - xs[k - 1])
    return float('nan')


def cover(lev, pmin, pmax):
    c = [cf for p, cf in zip(lev['p'], lev['cldf']) if pmin <= p < pmax]
    return max(c) if c else 0.0


def evaluate(steps, sondes, hours):
    r = {}
    byh = {int(round(s['time'])): s for s in steps
           if abs(s['time'] - round(s['time'])) < 1.0e-3}
    # soundings
    r['sonde'] = []
    for date, h, prof in sondes:
        s = byh.get(int(round(h)))
        if s is None or h == 0.0:
            continue
        lev = s['levels']
        dt = {lay: [] for lay in LAYERS}
        dq = {lay: [] for lay in LAYERS}
        for p, t, q in prof:
            ph = p / 100.0
            tm = interp_logp(lev['p'], lev['T'], ph)
            qm = interp_logp(lev['p'], lev['q'], ph)
            for lay in LAYERS:
                if lay[1] < ph <= lay[0]:
                    dt[lay].append(tm - t)
                    dq[lay].append(qm - q * 1000.0)
        r['sonde'].append((date, h, {lay: (nan_mean(dt[lay]),
                                          nan_mean(dq[lay]))
                                     for lay in LAYERS}))
    # rain
    acc = {h: s['rainc_acc'] + s['rainl_acc'] for h, s in byh.items()}
    accc = {h: s['rainc_acc'] for h, s in byh.items()}
    hm, ho = [], []
    conv = 0.0
    for o in hours:
        h = o['h']
        if h == 0 or h not in acc or h - 1 not in acc:
            continue
        hm.append(acc[h] - acc[h - 1])
        ho.append(o['tp'])
        conv += accc[h] - accc[h - 1]
    r['rain'] = sum(hm)
    r['rain_era5'] = sum(ho)
    r['conv_frac'] = conv / r['rain'] if r['rain'] > 0 else float('nan')
    r['conv_era5'] = sum(o['cp'] for o in hours if o['h'] > 0) / \
        r['rain_era5'] if r['rain_era5'] > 0 else float('nan')
    r['rain_corr'] = corr(hm, ho)
    r['rain_peak'] = (hours[1 + hm.index(max(hm))]['date'] if hm and
                      max(hm) > 0 else '-')
    r['rain_peak_era5'] = (hours[1 + ho.index(max(ho))]['date'] if ho and
                           max(ho) > 0 else '-')
    # cloud and radiation, hourly
    cm, co, bm, bo = [], [], [], []
    lowm, midm, him, lowo, mido, hio = [], [], [], [], [], []
    rad = {}
    pblm, pblo = [], []
    wind = {n: [] for n in range(len(LIDAR_LAYERS))}
    for o in hours:
        s = byh.get(o['h'])
        if s is None:
            continue
        lev = s['levels']
        tot = max(lev['cldf'])
        cm.append(tot)
        co.append(o['ceil_cf'])
        base = [z for z, cf in zip(lev['z'], lev['cldf']) if cf > 0.2]
        bm.append(min(base) if base else float('nan'))
        bo.append(o['ceil_base'])
        lowm.append(cover(lev, 680.0, 2000.0))
        midm.append(cover(lev, 440.0, 680.0))
        him.append(cover(lev, 0.0, 440.0))
        lowo.append(o['lcc'])
        mido.append(o['mcc'])
        hio.append(o['hcc'])
        for st in ('Schlitters', 'Radfeld'):
            for k, m in (('lwdn', 'rlds'), ('swdn', 'rsds')):
                x = o.get('%s_%s' % (st, k), float('nan'))
                if s['time'] == 0.0:
                    continue
                rad.setdefault((st, k), []).append((s[m], x))
        for n, (z1, z2) in enumerate(LIDAR_LAYERS):
            ou = o.get('lid_u%d' % (n + 1), float('nan'))
            ov = o.get('lid_v%d' % (n + 1), float('nan'))
            ks = [k for k, z in enumerate(lev['z']) if z1 <= z < z2]
            if ou == ou and ov == ov and ks and s['time'] > 0.0:
                mu = nan_mean([lev['u'][k] for k in ks])
                mv = nan_mean([lev['v'][k] for k in ks])
                wind[n].append((mu, mv, ou, ov))
        utc = int(o['date'][8:10])
        if 9 <= utc <= 15:
            pblm.append(s['zpbl'])
            pblo.append(o['blh'])
    ok = [(a, b) for a, b in zip(cm, co) if b == b]
    r['cover'] = (nan_mean([a for a, _ in ok]), nan_mean([b for _, b in ok]),
                  len(ok))
    hit = [(a > 0.5) == (b > 0.5) for a, b in ok]
    r['cover_agree'] = sum(hit) / len(hit) if hit else float('nan')
    both = [(a, b) for a, b in zip(bm, bo) if a == a and b == b]
    r['base'] = (nan_mean([a for a, _ in both]),
                 nan_mean([b for _, b in both]), len(both))
    r['layers'] = [(nan_mean(m), nan_mean(o)) for m, o in
                   ((lowm, lowo), (midm, mido), (him, hio))]
    r['rad'] = {}
    for key, v in rad.items():
        v = [(a, b) for a, b in v if b == b]
        if not v:
            continue
        d = [a - b for a, b in v]
        r['rad'][key] = (nan_mean([b for _, b in v]), nan_mean(d),
                         math.sqrt(nan_mean([x * x for x in d])),
                         corr([a for a, _ in v], [b for _, b in v]), len(v))
    r['pbl'] = (nan_mean(pblm), nan_mean(pblo), len(pblm))
    r['wind'] = []
    for n in range(len(LIDAR_LAYERS)):
        w = wind[n]
        if not w:
            r['wind'].append(None)
            continue
        du = nan_mean([a[0] - a[2] for a in w])
        dv = nan_mean([a[1] - a[3] for a in w])
        rv = math.sqrt(nan_mean([(a[0] - a[2]) ** 2 + (a[1] - a[3]) ** 2
                                 for a in w]))
        ws = nan_mean([math.hypot(a[2], a[3]) for a in w])
        r['wind'].append((du, dv, rv, ws, len(w)))
    return r


def report(r, title):
    print('== %s' % title)
    print('  rain (mm) %6.1f  ERA5 %6.1f  convective %3.0f %% (ERA5 %3.0f %%)'
          '  hourly corr %5.2f  peak %s (ERA5 %s)' % (
              r['rain'], r['rain_era5'], 100.0 * r['conv_frac'],
              100.0 * r['conv_era5'], r['rain_corr'], r['rain_peak'],
              r['rain_peak_era5']))
    c = r['cover']
    b = r['base']
    print('  cloud cover %4.2f ceilometer %4.2f (n %d, agree %3.0f %%)  '
          'lowest base (m) %6.0f ceilometer %6.0f (n %d)' % (
              c[0], c[1], c[2], 100.0 * r['cover_agree'], b[0], b[1], b[2]))
    print('  low/mid/high cover %4.2f/%4.2f/%4.2f  ERA5 %4.2f/%4.2f/%4.2f' %
          tuple([x[0] for x in r['layers']] + [x[1] for x in r['layers']]))
    for (st, k), v in sorted(r['rad'].items()):
        print('  %-10s %s obs %6.1f  bias %+6.1f  rmsd %5.1f  corr %5.2f '
              '(n %d)' % ((st, k) + v))
    print('  PBL height 9-15 UTC (m) %6.0f  ERA5 %6.0f (n %d)' % r['pbl'])
    for (z1, z2), w in zip(LIDAR_LAYERS, r['wind']):
        if w is None:
            continue
        print('  wind %4d-%4d m vs Kolsass lidar: bias u %+5.1f v %+5.1f  '
              'vector rmse %4.1f (lidar mean speed %4.1f m/s, n %d)' %
              ((z1, z2) + w))
    print('  soundings: T bias (K), q bias (g/kg) in ground-700, 700-400, '
          '400-200 hPa')
    for date, h, d in r['sonde']:
        print('    %s +%4.0fh ' % (date, h) + '  '.join(
            '%+5.1f %+5.2f' % d[lay] for lay in LAYERS))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.
                                 RawDescriptionHelpFormatter)
    ap.add_argument('--case', required=True,
                    help='prefix of the make_teamx_conv.py files')
    ap.add_argument('--set', action='append', default=[],
                    help='name=value, as in the namelist')
    ap.add_argument('--sweep', help='name=v1,v2,...')
    ap.add_argument('--exe', help='scm_coupled program')
    ap.add_argument('--keep', help='directory to keep the run in')
    a = ap.parse_args()

    prof = os.path.abspath(a.case + '.txt')
    frc = os.path.abspath(a.case + '_forcing.txt')
    obsf = os.path.abspath(a.case + '_obs.txt')
    for f in (prof, frc, obsf):
        if not os.path.isfile(f):
            sys.exit('%s not found: build it with make_teamx_conv.py' % f)
    with open(frc) as f:
        for line in f:
            if not line.startswith('#'):
                nt, _, dtf = line.split()
                break
    hours = (int(nt) - 1) * float(dtf) / 3600.0
    sondes, obs = read_obs(obsf)
    settings = {'frcfile': frc, 'taurelax': '1.0e12', 'tauwind': '10800.0',
                'irad': '1', 'albland': '0.18',
                'ndays': '%.4f' % (hours / 24.0)}
    for s in a.set:
        k, v = s.split('=', 1)
        settings[k.strip()] = v.strip()
    exe = sc.find_exe(a.exe)
    runs = [(None, settings)]
    if a.sweep:
        k, vs = a.sweep.split('=', 1)
        runs = []
        for v in vs.split(','):
            s = dict(settings)
            s[k.strip()] = v.strip()
            runs.append(('%s=%s' % (k, v), s))
    for label, s in runs:
        keep = None
        if a.keep:
            keep = a.keep if label is None else os.path.join(
                a.keep, label.replace('=', '_'))
        (header, cols), out, work = sc.run(exe, s, prof, keep)
        steps = list(cols.values())[0]
        report(evaluate(steps, sondes, obs),
               label or 'TEAMx Kolsass %s' % os.path.basename(a.case))


if __name__ == '__main__':
    main()
