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
# TOGA COARE case of the coupled single column test (scm_coupled with a
# time series forcing, files of make_toga_case.py).
#
# Runs the Fortran program forced by the observed omega and horizontal
# advection of the Intensive Flux Array, with interactive radiation, the
# ocean fluxes of the model on the observed SST and the winds relaxed to
# the observed ones (tauwind 3 hours), temperature and humidity free
# (taurelax 1e12), and compares with the observed budget (first day
# skipped):
#   - rain against the budget precipitation P0: mean, daily correlation
#     and rmse, the convective fraction;
#   - surface sensible and latent heat flux against the buoys;
#   - the apparent heat source Q1 (cumulus + boundary layer +
#     microphysics + radiation) and moisture sink Q2 (-L/cp of the
#     humidity tendencies of the same schemes) against the observed ones;
#   - the drift of temperature and humidity from the observed state
#     (mean, and temperature over the last day).
#
# Examples (files built in the current directory by make_toga_case.py):
#   scm_toga.py                             whole IOP, scm_toga_iop*
#   scm_toga.py --case scm_toga --set ndays=3
#   scm_toga.py --set cumulus=kain-fritsch
#   scm_toga.py --sweep cumulus=tiedtke,kain-fritsch,grell,emanuel
#   scm_toga.py --set taurelax=86400        with T, q relaxation (1 day)
#
# Only the standard library is needed.

import argparse
import math
import os
import sys

import scm_coupled as sc

sc.GROUPS['scmparam'].append('frcfile')
sc.GROUP_OF['frcfile'] = 'scmparam'

LV = 2.5e6
CPD = 1004.6
QFAC = LV / CPD / 1000.0          # g/kg/day of humidity to K/day
MMDAY = LV / 86400.0              # W/m2 per mm/day
PLEV = (850.0, 700.0, 500.0, 300.0, 200.0)


def read_forcing(path):
    """per time: T, q (g/kg) profiles of the observed state"""
    lines = [x for x in open(path).read().splitlines()
             if not x.startswith('#')]
    nt, nk, dt = lines[0].split()
    nt, nk = int(nt), int(nk)
    obs = []
    i = 1
    for _ in range(nt):
        i += 1
        t, q = [], []
        for k in range(nk):
            v = lines[i + k].split()
            t.append(float(v[3]))
            q.append(float(v[4]) * 1000.0)
        obs.append((t, q))
        i += nk
    return obs, float(dt)


def read_obs(path):
    """per time: P0 E0 SH QR (mm/day) and Q1, Q2 profiles"""
    lines = [x for x in open(path).read().splitlines()
             if not x.startswith('#')]
    nt, nk = (int(x) for x in lines[0].split()[:2])
    obs = []
    i = 1
    for _ in range(nt):
        w = lines[i].split()
        o = {'date': w[0], 'P0': float(w[1]), 'E0': float(w[2]),
             'SH': float(w[3]), 'QR': float(w[4]), 'p': [], 'Q1': [],
             'Q2': []}
        for k in range(nk):
            v = lines[i + 1 + k].split()
            o['p'].append(float(v[0]))
            o['Q1'].append(float(v[1]))
            o['Q2'].append(float(v[2]))
        obs.append(o)
        i += nk + 1
    return obs


def mean(x):
    x = [v for v in x if v is not None and v > -998.0]
    return sum(x) / len(x) if x else float('nan')


def corr(a, b):
    ma, mb = mean(a), mean(b)
    sab = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    sa = math.sqrt(sum((x - ma) ** 2 for x in a))
    sb = math.sqrt(sum((y - mb) ** 2 for y in b))
    return sab / (sa * sb) if sa > 0 and sb > 0 else float('nan')


def nearest(p, plist):
    return min(range(len(plist)), key=lambda k: abs(plist[k] - p))


def evaluate(steps, fobs, dtfrc, obs, skip=1.0):
    """statistics of one run (list of output steps of the column)"""
    r = {}
    t0 = skip * 24.0
    nobs = len(obs)
    # 6 hourly model rain centred on the observation times, from the
    # accumulated rain
    acc = [(s['time'], s['rainc_acc'] + s['rainl_acc'], s['rainc_acc'])
           for s in steps]

    def acc_at(h):
        best = min(acc, key=lambda a: abs(a[0] - h))
        return best if abs(best[0] - h) < 1.0e-3 else None

    day_m, day_o, conv, tot = {}, {}, 0.0, 0.0
    for n in range(nobs):
        h = n * dtfrc / 3600.0
        a = acc_at(h - 3.0)
        b = acc_at(h + 3.0)
        if a is None or b is None or h - 3.0 < t0:
            continue
        rate = (b[1] - a[1]) * 4.0               # mm/day
        if obs[n]['P0'] < -998.0:
            continue
        d = int(h // 24)
        day_m.setdefault(d, []).append(rate)
        day_o.setdefault(d, []).append(obs[n]['P0'])
        conv += b[2] - a[2]
        tot += b[1] - a[1]
    days = sorted(d for d in day_m if len(day_m[d]) == 4)
    pm = [mean(day_m[d]) for d in days]
    po = [mean(day_o[d]) for d in days]
    r['days'] = len(days)
    r['rain'] = mean(pm)
    r['rain_obs'] = mean(po)
    r['rain_corr'] = corr(pm, po)
    r['rain_rmse'] = math.sqrt(mean([(a - b) ** 2 for a, b in zip(pm, po)])) \
        if days else float('nan')
    r['conv_frac'] = conv / tot if tot > 0 else float('nan')
    use = [s for s in steps if s['time'] >= t0]
    r['shf'] = mean([s['shf'] for s in use])
    r['lhf'] = mean([s['lhf'] for s in use])
    oi = [n for n in range(nobs) if n * dtfrc / 3600.0 >= t0 and
          n * dtfrc / 3600.0 <= steps[-1]['time']]
    r['shf_obs'] = mean([obs[n]['SH'] * MMDAY for n in oi])
    r['lhf_obs'] = mean([obs[n]['E0'] * MMDAY for n in oi])
    # mean profiles
    p = use[0]['levels']['p']
    nk = len(p)
    q1 = [mean([s['levels']['dTcu'][k] + s['levels']['dTpbl'][k] +
                s['levels']['dTmic'][k] + s['levels']['dTrad'][k]
                for s in use]) for k in range(nk)]
    q2 = [mean([-(s['levels']['dqcu'][k] + s['levels']['dqpbl'][k] +
                  s['levels']['dqmic'][k]) * QFAC for s in use])
          for k in range(nk)]
    qr = [mean([s['levels']['dTrad'][k] for s in use]) for k in range(nk)]
    q1o = [mean([obs[n]['Q1'][k] for n in oi]) for k in range(nk)]
    q2o = [mean([obs[n]['Q2'][k] for n in oi]) for k in range(nk)]
    # drift: model state against the observed state at the same time
    dT = [[] for _ in range(nk)]
    dq = [[] for _ in range(nk)]
    for s in use:
        n = int(round(s['time'] * 3600.0 / dtfrc))
        if n >= len(fobs) or abs(n * dtfrc / 3600.0 - s['time']) > 1.0e-3:
            continue
        for k in range(nk):
            dT[k].append(s['levels']['T'][k] - fobs[n][0][k])
            dq[k].append(s['levels']['q'][k] - fobs[n][1][k])
    r['prof'] = {}
    for pl in PLEV:
        k = nearest(pl, p)
        r['prof'][pl] = (p[k], q1[k], q1o[k], q2[k], q2o[k], qr[k],
                         mean(dT[k]), mean(dq[k]))
    # drift over the last day of the run
    tend = steps[-1]['time'] - 24.0
    r['final_dT'] = {}
    for pl in PLEV:
        k = nearest(pl, p)
        x = []
        for s in steps:
            n = int(round(s['time'] * 3600.0 / dtfrc))
            if s['time'] > tend and n < len(fobs) and \
                    abs(n * dtfrc / 3600.0 - s['time']) < 1.0e-3:
                x.append(s['levels']['T'][k] - fobs[n][0][k])
        r['final_dT'][pl] = mean(x)
    return r


def report(r, title):
    print('== %s' % title)
    print('  rain (mm/day) %6.2f  obs P0 %6.2f  daily corr %5.2f  '
          'rmse %5.2f  convective %3.0f %%  (%d days)' % (
              r['rain'], r['rain_obs'], r['rain_corr'], r['rain_rmse'],
              100.0 * r['conv_frac'], r['days']))
    print('  surface fluxes (W/m2): SH %6.1f obs %6.1f   LH %6.1f obs %6.1f'
          % (r['shf'], r['shf_obs'], r['lhf'], r['lhf_obs']))
    print('  level(hPa)   Q1  obs   Q2  obs (K/day)   QR   mean dT(K) '
          'dq(g/kg)  last day dT')
    for pl in PLEV:
        p, q1, q1o, q2, q2o, qr, dT, dq = r['prof'][pl]
        print('  %7.1f %6.2f %5.2f %5.2f %5.2f %10.2f %9.2f %8.2f %9.2f' % (
            p, q1, q1o, q2, q2o, qr, dT, dq, r['final_dT'][pl]))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.
                                 RawDescriptionHelpFormatter)
    ap.add_argument('--case', default='scm_toga_iop',
                    help='prefix of the make_toga_case.py files')
    ap.add_argument('--set', action='append', default=[],
                    help='name=value, as in the namelist')
    ap.add_argument('--sweep', help='name=v1,v2,...')
    ap.add_argument('--skip', type=float, default=1.0,
                    help='days skipped at the start (default 1)')
    ap.add_argument('--exe', help='scm_coupled program')
    ap.add_argument('--keep', help='directory to keep the run in')
    a = ap.parse_args()

    prof = os.path.abspath(a.case + '.txt')
    frc = os.path.abspath(a.case + '_forcing.txt')
    obsf = os.path.abspath(a.case + '_obs.txt')
    for f in (prof, frc, obsf):
        if not os.path.isfile(f):
            sys.exit('%s not found: build it with make_toga_case.py' % f)
    fobs, dtfrc = read_forcing(frc)
    obs = read_obs(obsf)
    settings = {'frcfile': frc, 'taurelax': '1.0e12', 'tauwind': '10800.0',
                'irad': '1', 'ocean_flux': 'zeng',
                'ndays': '%.4f' % ((len(fobs) - 1) * dtfrc / 86400.0)}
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
        r = evaluate(steps, fobs, dtfrc, obs, a.skip)
        report(r, label or 'TOGA COARE IFA %s' % os.path.basename(a.case))


if __name__ == '__main__':
    main()
