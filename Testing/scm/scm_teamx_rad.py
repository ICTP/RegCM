#!/usr/bin/env python3
"""Clear sky surface radiation of CCM and RRTMG against the Inn Valley
stations (TEAMx case of make_teamx_case.py, lradsfc mode of scm_coupled).

Clear sky at a station: cloud free sounding (clear = 1 in the obs file)
and observed downward long wave at most maxratio (default 1.05) times the
clear sky formula
of Dilley and O'Brien (1998, QJRMS 124, 1391-1401) with the 2 m
temperature of the station and the precipitable water of the sounding,
which leaves out the fog and low cloud of the station that the sounding
15 to 25 km away does not see. Downward long wave: clear columns, by EOP
and by night or day. Downward short wave: clear columns with the sun
above 10 degrees and a steady incoming short wave at the station
(standard deviation of the 10 minute records within 15 minutes of the
hour below 20 W/m2). Where the Kolsass ceilometer has data (22 June to
2 August 2025), it must also see no cloud within 30 minutes. Bias (model minus station), root mean square
difference and number of columns, for Schlitters and Radfeld.

Usage: scm_teamx_rad.py RADSFC_FILE OBS_FILE [MAXRATIO]
"""
import sys

import numpy as np


def load(radsfc, obsf):
    mod = {}
    for line in open(radsfc):
        if line.startswith('#'):
            continue
        w = line.split()
        mod[w[0]] = dict(cosz=float(w[2]),
                         ccm=np.array(w[6:11], float),
                         rrtmg=np.array(w[11:16], float))
    hdr = [line for line in open(obsf) if line.startswith('# column')][0]
    names = [x.rstrip(':') for x in hdr.split() if x.endswith(':')]
    rows = []
    for line in open(obsf):
        if line.startswith('#'):
            continue
        w = line.split()
        if w[0] not in mod:
            continue
        st = {}
        for i, n in enumerate(names):
            v = np.array(w[7 + 6 * i:13 + 6 * i], float)
            st[n] = dict(lwdn=v[0], lwup=v[1], swdn=v[2], swup=v[3], sd=v[4],
                         t2m=v[5])
        rows.append(dict(name=w[0], eop=w[2], clear=int(w[3]),
                         pwv=float(w[4]), ceil_cf=float(w[5]),
                         obs=st, **mod[w[0]]))
    return rows, names


def dilley_obrien(t2m, pwv):
    """Clear sky downward long wave (W/m2), t2m in C, pwv in mm."""
    return 59.38 + 113.7 * ((t2m + 273.16) / 273.16) ** 6 + \
        96.96 * np.sqrt(pwv / 25.0)


MAXRATIO = float(sys.argv[3]) if len(sys.argv) > 3 else 1.05


def clear_at(r, station):
    o = r['obs'][station]
    return bool(r['clear'] and np.isfinite(o['lwdn']) and
                o['lwdn'] <= MAXRATIO * dilley_obrien(o['t2m'], r['pwv'])
                and not r['ceil_cf'] > 0.0)


def stats(rows, station, key, idx):
    d = {s: [] for s in ('ccm', 'rrtmg')}
    o = []
    for r in rows:
        x = r['obs'][station][key]
        if not np.isfinite(x):
            continue
        o.append(x)
        for s in d:
            d[s].append(r[s][idx])
    o = np.array(o)
    out = '%4d' % len(o)
    if len(o) == 0:
        return out
    out += '  obs %6.1f' % o.mean()
    for s in d:
        m = np.array(d[s])
        out += '  %s %6.1f bias %+6.1f rmsd %5.1f' % (
            s.upper(), m.mean(), (m - o).mean(),
            np.sqrt(((m - o) ** 2).mean()))
    return out


def main():
    rows, names = load(sys.argv[1], sys.argv[2])
    print('%d columns, %d with a cloud free sounding; clear at %s' %
          (len(rows), sum(r['clear'] for r in rows), ', '.join(
              '%s %d' % (st, sum(clear_at(r, st) for r in rows))
              for st in names)))
    print('\nDownward long wave at the surface (W/m2), clear columns')
    for st in names:
        clear = [r for r in rows if clear_at(r, st)]
        for lab, sel in (('all', clear),
                         ('winter', [r for r in clear if r['eop'] == 'wEOP']),
                         ('summer', [r for r in clear if r['eop'] == 'sEOP']),
                         ('night', [r for r in clear if r['cosz'] <= 0.0]),
                         ('day', [r for r in clear if r['cosz'] > 0.0])):
            print('  %-10s %-6s n %s' % (st, lab, stats(sel, st, 'lwdn', 0)))
    print('\nDownward long wave at the surface (W/m2), columns not clear '
          '(model clear sky)')
    for st in names:
        cl = [r for r in rows if not clear_at(r, st)]
        print('  %-10s %-6s n %s' % (st, 'all', stats(cl, st, 'lwdn', 0)))
    print('\nDownward short wave at the surface (W/m2), clear columns, '
          'sun above 10 deg, steady pyranometer')
    for st in names:
        clear = [r for r in rows if clear_at(r, st)]
        sel = [r for r in clear if r['cosz'] > np.sin(np.radians(10.0))
               and r['obs'][st]['sd'] < 20.0]
        for lab, ss in (('all', sel),
                        ('winter', [r for r in sel if r['eop'] == 'wEOP']),
                        ('summer', [r for r in sel if r['eop'] == 'sEOP'])):
            print('  %-10s %-6s n %s' % (st, lab, stats(ss, st, 'swdn', 2)))


if __name__ == '__main__':
    main()
