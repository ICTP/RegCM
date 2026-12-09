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
# Python wrapper of the Tiedtke single column test (scm_tiedtke).
#
# Runs the Fortran program on the test profiles with namelist settings
# given on the command line, prints a summary per column, optionally
# plots the profiles, sweeps a parameter over a list of values, or
# compares an output with a reference.
#
# Examples:
#   scm_tiedtke.py                              run with the RegCM defaults
#   scm_tiedtke.py --list                       show the parameters
#   scm_tiedtke.py --set entrpen_ocn=1.0e-3 --set lmfwstar=.true.
#   scm_tiedtke.py --sweep entshalp=1,2,3       one run per value
#   scm_tiedtke.py --plot tiedtke.png           profiles (needs matplotlib)
#   scm_tiedtke.py --save run.out --compare reference/scm_tiedtke.out
#   scm_tiedtke.py --check test.out reference/scm_tiedtke.out
#   scm_tiedtke.py --profiles scm_gate.txt --gate scm_gate_obs.txt
#                                               GATE semi-prognostic test
#
# The GATE test is one call of the scheme on each observed sounding: the
# CAPE closure removes the observed CAPE without the column adjusting,
# so it is not a test of the heating in equilibrium. The observed budget
# does not close with the assumed surface fluxes: the column integrals
# give <Q1> - <Q2> - <QR> = SH + LE about twice the assumed 135 W/m2, so
# the budget precipitation of the Q2 side (E + <Q2>/L, the listed one)
# is lower than that of the Q1 side ((<Q1-QR> - SH)/L), and an energy
# conserving scheme cannot match both. Both are printed, with the column
# integrals and the energy and water residuals of the scheme.
#
# The program is looked for in --exe, $SCM_TIEDTKE, the current directory
# and the directory of this script. Only the standard library is needed,
# except for --plot.

import argparse
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

# namelist group of every parameter the program reads
GROUPS = {
    'scmparam': ['dtcum', 'dxkm'],
    'tiedtkeparam': ['entrdd', 'entrpen_lnd', 'entrpen_ocn', 'detrpen_lnd',
                     'detrpen_ocn', 'entshalp', 'rcuc_lnd', 'rcuc_ocn',
                     'rcpec_lnd', 'rcpec_ocn', 'rhebc_lnd', 'rhebc_ocn',
                     'rprc_ocn', 'rprc_lnd',
                     'lmfpen', 'lmfmid', 'lmfdd', 'lepcld', 'lmfdudv',
                     'lmfscv', 'lmfuvdis', 'lmftrac', 'lmfsmooth',
                     'lmfwstar', 'lmfcapebl', 'rtaufac',
                     'rcapqadv'],
    'cldparam': ['kfac_deep', 'kfac_shal', 'k2_const', 'iconvcf'],
}
GROUP_OF = {v: g for g, vs in GROUPS.items() for v in vs}

LEVEL_FIELDS = ['z', 'p', 'mfu', 'dT', 'dq', 'dqc', 'dqi', 'du', 'dv',
                'cldfrc', 'qdetr', 'cldlwc']
COLUMN_FIELDS = ['land', 'ktype', 'kctop', 'kcbot', 'rain', 'snow', 'heat',
                 'moist', 'era5_cape', 'era5_crr']
KTYPE = {0: '-', 1: 'deep', 2: 'shallow', 3: 'midlevel'}


def find_exe(exe):
    for c in (exe, os.environ.get('SCM_TIEDTKE'),
              os.path.join(os.getcwd(), 'scm_tiedtke'),
              os.path.join(HERE, 'scm_tiedtke')):
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return os.path.abspath(c)
    sys.exit('scm_tiedtke program not found: build it with "make check" '
             'in Testing/scm or give --exe')


def fortran_value(v):
    s = v.strip()
    if s.lower() in ('.true.', '.false.', 't', 'f', 'true', 'false'):
        return '.true.' if s.lower() in ('.true.', 't', 'true') else '.false.'
    try:
        float(s.replace('d', 'e').replace('D', 'e'))
        return s
    except ValueError:
        return "'%s'" % s


def write_namelist(path, settings, infile, outfile):
    groups = {g: {} for g in GROUPS}
    groups['scmparam']['infile'] = "'%s'" % infile
    groups['scmparam']['outfile'] = "'%s'" % outfile
    for k, v in settings.items():
        if k not in GROUP_OF:
            sys.exit('unknown parameter %s (see --list)' % k)
        groups[GROUP_OF[k]][k] = fortran_value(v)
    with open(path, 'w') as f:
        for g, vals in groups.items():
            f.write(' &%s\n' % g)
            for k, v in vals.items():
                f.write('  %s = %s,\n' % (k, v))
            f.write(' /\n')


def parse_output(path):
    """header namelist text, list of columns (dict with levels)"""
    header, cols = [], []
    with open(path) as f:
        lines = f.read().splitlines()
    i = 0
    while not lines[i].startswith('NCOL'):
        header.append(lines[i]); i += 1
    ncol, nk = map(int, lines[i].split()[1:3]); i += 1
    for _ in range(ncol):
        w = lines[i].split(); i += 1
        c = {'name': w[1]}
        for n, x in zip(COLUMN_FIELDS, w[2:]):
            c[n] = int(x) if n in ('land', 'ktype', 'kctop', 'kcbot') \
                else float(x)
        c['levels'] = {n: [] for n in LEVEL_FIELDS}
        for _ in range(nk):
            for n, x in zip(LEVEL_FIELDS, lines[i].split()):
                c['levels'][n].append(float(x))
            i += 1
        cols.append(c)
    return header, cols


def run(exe, settings, profiles, keep=None):
    work = os.path.abspath(keep or tempfile.mkdtemp(prefix='scm_tiedtke_'))
    os.makedirs(work, exist_ok=True)
    out = os.path.join(work, 'scm_tiedtke.out')
    nml = os.path.join(work, 'scm_tiedtke.in')
    write_namelist(nml, settings, os.path.abspath(profiles), out)
    r = subprocess.run([exe, nml], cwd=work, capture_output=True, text=True)
    if r.returncode != 0 or not os.path.isfile(out):
        sys.exit('scm_tiedtke failed:\n' + r.stdout + r.stderr)
    res = parse_output(out)
    return res, out, work


def cloud_height(c, k):
    if k <= 0:
        return '    -'
    return '%5.0f' % c['levels']['z'][k - 1]


def summary(cols, title=None):
    if title:
        print(title)
    print('%-20s %4s %-8s %5s %5s %8s %9s %9s %8s %7s %6s' % (
        'column', 'land', 'type', 'base', 'top', 'mfu_max', 'rain',
        'heating', 'moisten', 'ERA5', 'ERA5'))
    print('%-20s %4s %-8s %5s %5s %8s %9s %9s %8s %7s %6s' % (
        '', '', '', '(m)', '(m)', 'kg/m2/s', 'mm/day', 'W/m2', 'W/m2',
        'CAPE', 'crr'))
    for c in cols:
        print('%-20s %4d %-8s %5s %5s %8.4f %9.3f %9.1f %8.1f %7.0f %6.1f'
              % (c['name'], c['land'], KTYPE.get(c['ktype'], '?'),
                 cloud_height(c, c['kcbot']), cloud_height(c, c['kctop']),
                 max(c['levels']['mfu']), c['rain'] + c['snow'], c['heat'],
                 c['moist'], c['era5_cape'], c['era5_crr']))


def compare(test, ref, rtol, atol_frac):
    """compare two outputs: integers exactly, reals within tolerance
    (rtol relative, plus atol_frac times the largest magnitude of the
    field in the reference column); returns the list of failures"""
    _, a = parse_output(test)
    _, b = parse_output(ref)
    fails = []
    if [c['name'] for c in a] != [c['name'] for c in b]:
        return ['different columns']
    for ca, cb in zip(a, b):
        for n in ('ktype', 'kctop', 'kcbot'):
            if ca[n] != cb[n]:
                fails.append('%s %s %d != %d' % (ca['name'], n, ca[n], cb[n]))
        for n in ('rain', 'snow', 'heat', 'moist'):
            if abs(ca[n] - cb[n]) > rtol * abs(cb[n]) + 1e-12 + \
               atol_frac * abs(cb[n]):
                fails.append('%s %s %g != %g' % (ca['name'], n, ca[n], cb[n]))
        for n in LEVEL_FIELDS:
            xa, xb = ca['levels'][n], cb['levels'][n]
            scale = max(abs(x) for x in xb)
            for k, (u, v) in enumerate(zip(xa, xb)):
                if abs(u - v) > rtol * abs(v) + atol_frac * scale + 1e-30:
                    fails.append('%s level %d %s %g != %g' %
                                 (ca['name'], k + 1, n, u, v))
                    break
    return fails


def read_gate_obs(path):
    """observed Q1, Q2, QR (K/day) and budget precipitation per column"""
    with open(path) as f:
        lines = [x for x in f.read().splitlines() if not x.startswith('#')]
    ncol, nk = map(int, lines[0].split())
    i, obs = 1, []
    for _ in range(ncol):
        w = lines[i].split(); i += 1
        c = {'name': w[0], 'prec': float(w[2]),
             'p': [], 'Q1': [], 'Q2': [], 'QR': []}
        for _ in range(nk):
            for n, x in zip(('p', 'Q1', 'Q2', 'QR'), lines[i].split()):
                c[n].append(float(x))
            i += 1
        obs.append(c)
    return obs


def read_gate_columns(path):
    """per column of a make_gate_profiles.py file: surface fluxes
    (W/m2), half level pressures (Pa) and specific humidity (kg/kg)"""
    with open(path) as f:
        lines = [x for x in f.read().splitlines() if not x.startswith('#')]
    ncol, nk = map(int, lines[0].split())
    i, cols = 1, []
    for _ in range(ncol):
        w = lines[i].split(); i += 1
        q = [float(lines[i + k].split()[3]) for k in range(nk)]; i += nk
        ph = [float(lines[i + k].split()[1]) for k in range(nk + 1)]
        i += nk + 1
        cols.append({'shf': float(w[6]), 'lhf': float(w[7]),
                     'ph': ph, 'q': q})
    return cols


def corr(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    sab = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    saa = sum((x - ma) ** 2 for x in a)
    sbb = sum((y - mb) ** 2 for y in b)
    return sab / (saa * sbb) ** 0.5 if saa > 0 and sbb > 0 else 0.0


def gate_compare(cols, obsfile, profiles):
    """scheme heating and drying against the observed apparent heat source
    minus radiation (Q1-QR) and moisture sink (Q2). The detrained
    condensate is taken as evaporated, as it is in the observed budget:
    heating dT - L/cp (dqc+dqi), drying -L/cp (dq+dqc+dqi).
    Column integrals (W/m2) of the observed and scheme terms, the rain
    of the Q1 and Q2 sides of the observed budget, and the residuals of
    the scheme: frozen moist static energy cp<dT> + Lv<dq> - Lf<dqi> -
    Lf snow and water <dq+dqc+dqi> + rain (the tendencies of mixing
    ratios integrated over the dry air mass)."""
    obs = read_gate_obs(obsfile)
    prof = read_gate_columns(profiles)
    if [c['name'] for c in cols] != [c['name'] for c in obs]:
        sys.exit('the columns of %s do not match the run' % obsfile)
    lc = 2.501e6 / 1004.64 * 1.0e-3      # g/kg/day to K/day
    nk = len(obs[0]['p'])
    heat, dry, q1r, q2 = [], [], [], []
    for c, o in zip(cols, obs):
        lv = c['levels']
        heat.append([lv['dT'][k] - lc * (lv['dqc'][k] + lv['dqi'][k])
                     for k in range(nk)])
        dry.append([-lc * (lv['dq'][k] + lv['dqc'][k] + lv['dqi'][k])
                    for k in range(nk)])
        q1r.append([o['Q1'][k] - o['QR'][k] for k in range(nk)])
        q2.append(o['Q2'])
    flat = lambda x: [v for row in x for v in row]
    rms = lambda a, b: (sum((x - y) ** 2 for x, y in
                            zip(flat(a), flat(b))) / len(flat(a))) ** 0.5
    rain = [c['rain'] + c['snow'] for c in cols]
    prec = [o['prec'] for o in obs]
    n = len(cols)
    mean = lambda x: sum(x) / len(x)
    std = lambda x: (sum((v - mean(x)) ** 2 for v in x) / len(x)) ** 0.5
    print('GATE: %d soundings' % n)
    print('  rain (mm/day)   scheme mean %6.2f std %6.2f   budget mean '
          '%6.2f std %6.2f   corr %5.2f' % (mean(rain), std(rain),
                                            mean(prec), std(prec),
                                            corr(rain, prec)))
    # column integrals (W/m2) and residuals
    cp, lv, lf, g = 1004.64, 2.501e6, 3.337e5, 9.80665
    kd = cp / g / 86400.0
    iq1r, iq2, iheat, idry, p1, eres, wres = [], [], [], [], [], [], []
    for c, o, pr, h, d, x1, x2 in zip(cols, obs, prof, heat, dry, q1r, q2):
        dp = [pr['ph'][k + 1] - pr['ph'][k] for k in range(nk)]
        dpd = [dp[k] * (1.0 - pr['q'][k]) for k in range(nk)]
        iq1r.append(kd * sum(a * b for a, b in zip(x1, dp)))
        iq2.append(kd * sum(a * b for a, b in zip(x2, dp)))
        iheat.append(kd * sum(a * b for a, b in zip(h, dp)))
        idry.append(kd * sum(a * b for a, b in zip(d, dpd)))
        p1.append((iq1r[-1] - pr['shf']) / lv * 86400.0)
        lv_ = c['levels']
        e = sum((cp * lv_['dT'][k] * dp[k] +
                 1.0e-3 * (lv * lv_['dq'][k] - lf * lv_['dqi'][k]) *
                 dpd[k]) for k in range(nk)) / (g * 86400.0)
        eres.append(e - lf * c['snow'] / 86400.0)
        wres.append(sum(1.0e-3 * (lv_['dq'][k] + lv_['dqc'][k] +
                                  lv_['dqi'][k]) * dpd[k]
                        for k in range(nk)) / g + c['rain'])
    flux = mean([pr['shf'] + pr['lhf'] for pr in prof])
    print('  observed budget   <Q1-QR> %6.1f  <Q2> %6.1f W/m2: '
          'SH+LE implied %6.1f, assumed %6.1f' % (
              mean(iq1r), mean(iq2), mean(iq1r) - mean(iq2), flux))
    print('  budget rain (mm/day)   Q2 side %6.2f   Q1 side %6.2f' %
          (mean(prec), mean(p1)))
    print('  scheme   <heating> %6.1f  <drying> %6.1f W/m2   residuals: '
          'energy %6.2f W/m2, water %6.3f mm/day' % (
              mean(iheat), mean(idry), mean(eres), mean(wres)))
    print('  heating vs Q1-QR  corr %5.2f  rms %6.2f K/day' %
          (corr(flat(heat), flat(q1r)), rms(heat, q1r)))
    print('  drying  vs Q2     corr %5.2f  rms %6.2f K/day' %
          (corr(flat(dry), flat(q2)), rms(dry, q2)))
    print('  mean profiles (K/day)')
    print('  %7s %8s %8s %8s %8s' % ('p(hPa)', 'heating', 'Q1-QR',
                                     'drying', 'Q2'))
    for k in range(nk):
        print('  %7.0f %8.2f %8.2f %8.2f %8.2f' % (
            obs[0]['p'][k], mean([h[k] for h in heat]),
            mean([x[k] for x in q1r]), mean([d[k] for d in dry]),
            mean([x[k] for x in q2])))


def plot(cols, png):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    n = len(cols)
    nx = 4
    ny = (n + nx - 1) // nx
    fig, axs = plt.subplots(ny, nx, figsize=(4 * nx, 3.6 * ny),
                            squeeze=False)
    for ax, c in zip(axs.flat, cols):
        z = [x / 1000.0 for x in c['levels']['z']]
        ax.plot(c['levels']['dT'], z, label='dT (K/day)')
        ax.plot([2.5 * x for x in c['levels']['dq']], z,
                label='L/cp dq (K/day)')
        ax2 = ax.twiny()
        ax2.plot(c['levels']['mfu'], z, 'k--', lw=0.8, label='mfu')
        ax2.set_xlabel('mfu (kg/m2/s)', fontsize=7)
        ax2.tick_params(labelsize=7)
        ax.axvline(0, color='grey', lw=0.5)
        ax.set_ylim(0, 16)
        ax.set_title('%s: %s, %.2f mm/day' % (
            c['name'], KTYPE.get(c['ktype'], '?'), c['rain'] + c['snow']),
            fontsize=8)
        ax.tick_params(labelsize=7)
        ax.set_ylabel('z (km)', fontsize=7)
    for ax in list(axs.flat)[n:]:
        ax.axis('off')
    axs.flat[0].legend(fontsize=7, loc='upper right')
    fig.tight_layout()
    fig.savefig(png, dpi=110)
    print('plot written to %s' % png)


def main():
    ap = argparse.ArgumentParser(
        description='Tiedtke single column test (RegCM)',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='Parameters: ' + ', '.join(sorted(GROUP_OF)))
    ap.add_argument('--exe', help='scm_tiedtke program')
    ap.add_argument('--profiles', default=os.path.join(HERE,
                                                       'scm_profiles.txt'))
    ap.add_argument('--set', action='append', default=[],
                    metavar='NAME=VALUE', help='namelist setting')
    ap.add_argument('--sweep', metavar='NAME=V1,V2,...',
                    help='one run per value, summary table per value')
    ap.add_argument('--list', action='store_true',
                    help='print the parameters and their values')
    ap.add_argument('--plot', metavar='PNG', help='plot the profiles')
    ap.add_argument('--save', metavar='FILE', help='keep the output file')
    ap.add_argument('--keep', metavar='DIR', help='working directory')
    ap.add_argument('--compare', metavar='REF',
                    help='compare the run with a reference output')
    ap.add_argument('--gate', metavar='OBS',
                    help='compare with the observed GATE Q1, Q2 file '
                         '(with --profiles from make_gate_profiles.py)')
    ap.add_argument('--check', nargs=2, metavar=('TEST', 'REF'),
                    help='only compare two output files')
    ap.add_argument('--rtol', type=float,
                    default=float(os.environ.get('SCM_RTOL', '1e-4')))
    ap.add_argument('--atol', type=float,
                    default=float(os.environ.get('SCM_ATOL', '1e-5')),
                    help='absolute tolerance as a fraction of the '
                         'largest value of the field in the column')
    a = ap.parse_args()

    if a.check:
        fails = compare(a.check[0], a.check[1], a.rtol, a.atol)
        for x in fails[:20]:
            print('DIFF: %s' % x)
        print('FAIL' if fails else 'PASS', ': %d differences' % len(fails))
        sys.exit(1 if fails else 0)

    exe = find_exe(a.exe)
    settings = dict(s.split('=', 1) for s in a.set)
    if a.sweep:
        name, values = a.sweep.split('=', 1)
        for v in values.split(','):
            s = dict(settings); s[name] = v
            (_, cols), _, work = run(exe, s, a.profiles)
            summary(cols, '\n== %s = %s' % (name, v))
            shutil.rmtree(work, ignore_errors=True)
        return
    (header, cols), out, work = run(exe, settings, a.profiles, a.keep)
    if a.list:
        print('\n'.join(header))
    elif a.gate:
        gate_compare(cols, a.gate, a.profiles)
    else:
        summary(cols)
    if a.plot:
        plot(cols, a.plot)
    status = 0
    if a.compare:
        fails = compare(out, a.compare, a.rtol, a.atol)
        for x in fails[:20]:
            print('DIFF: %s' % x)
        print('compare with %s: %s (%d differences)' % (
            a.compare, 'FAIL' if fails else 'PASS', len(fails)))
        status = 1 if fails else 0
    if a.save:
        shutil.copy(out, a.save)
    if not a.keep:
        shutil.rmtree(work, ignore_errors=True)
    sys.exit(status)


if __name__ == '__main__':
    main()
