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
# Build the TOGA COARE case of scm_coupled from the Intensive Flux Array
# (IFA) averages of the CSU objective analysis (Lin and Johnson 1996,
# Ciesielski et al. 2003): 480 six-hourly times from 1 November 1992 00
# UTC to 28 February 1993 18 UTC, on 41 pressure levels (surface, 1000 to
# 25 hPa every 25 hPa). The four files of the IFA directory are:
#
#   basic_flds.ifa  p(hPa) z(m) T(C) q(g/kg) RH(%) u v(m/s)
#   deriv_flds.ifa  p(hPa) divergence(1e-6/s) omega(hPa/h) Q1 Q2(K/day)
#                   (Q1, Q2 missing at the surface and at the first and
#                   last times)
#   lsf_flds.ifa    p(hPa) h(T) v(T)(K/s) h(q) v(q)(kg/kg/s): advection
#                   terms u.grad f and omega df/dp (the tendency is minus
#                   them)
#   misc_flds.ifa   yy mm dd hh, IR brightness temperature(C), SST(C),
#                   then in mm/day (latent heat units): sensible heat
#                   flux, evaporation E0, budget precipitation
#                   P0 = E0 + cp/(g L) int Q2 dp, and the column
#                   radiative heating (Q1 - L P0 - SH)
#
# each time a line "yy mm dd hh" followed by the 41 levels. The column
# meaning was checked on the data: Q1 is closed by dT/dt + h(T) +
# omega (dT/dp - R T/(cp p)) within 0.2 K/day, P0 - E0 equals the Q2
# integral within 0.05 mm/day.
#
# Writes, for the window --start to --end:
#   <name>.txt           the profile file of scm_coupled (one column, the
#                        levels of scm_itcz.txt below the top of the data,
#                        initial state of the first time, SST)
#   <name>_forcing.txt   the time series forcing (frcfile of scm_coupled):
#                        per time SST(K), sensible and latent heat flux
#                        (W/m2), then per level omega(Pa/s), the
#                        horizontal advection tendencies of T(K/s) and
#                        q(kg/kg/s), and the observed T(K), q(kg/kg), u, v
#   <name>_obs.txt       observations per time for scm_toga.py: date,
#                        P0, E0, SH, QR (mm/day), then per level Q1, Q2
#                        (K/day, -999 where missing)
#
# The pressure of the levels is the IOP mean of the analysis at their
# height; the profiles of each time are interpolated in log pressure,
# held constant below the lowest analysis level.
#
# Examples:
#   make_toga_case.py --ifa DIR                       whole IOP (scm_toga_iop)
#   make_toga_case.py --ifa DIR --start 1992122000 --end 1992122300 \
#                     --name scm_toga                 the "make check" window

import argparse
import os
import sys

import numpy as np

LV = 2.5e6
MMDAY = LV/86400.0   # W/m2 per mm/day of latent heat


def read_blocks(path, nlev=41):
    lines = open(path).read().splitlines()
    dates = []
    data = []
    i = 0
    while i < len(lines):
        yy, mm, dd, hh = (int(x) for x in lines[i].split()[:4])
        yyyy = 1900 + yy
        dates.append('%04d%02d%02d%02d' % (yyyy, mm, dd, hh))
        data.append([[float(x) for x in s.split()]
                     for s in lines[i+1:i+1+nlev]])
        i += 1 + nlev
    return dates, np.array(data)


def read_misc(path):
    dates = []
    rows = []
    for s in open(path):
        v = s.split()
        yy, mm, dd, hh = (int(x) for x in v[:4])
        dates.append('%04d%02d%02d%02d' % (1900 + yy, mm, dd, hh))
        rows.append([float(x) for x in v[4:]])
    return dates, np.array(rows)


def fill_missing(x):
    """Replace missing values (< -998) with the nearest valid time."""
    x = x.copy()
    bad = x < -998.0
    if not bad.any():
        return x
    good = np.where(~bad)[0]
    for i in np.where(bad)[0]:
        x[i] = x[good[np.argmin(abs(good - i))]]
    return x


def model_levels(itcz):
    """Full and half level heights of the first column of scm_itcz.txt."""
    lines = [s for s in open(itcz) if not s.startswith('#')]
    ncol, nk = (int(x) for x in lines[0].split())
    za = np.array([float(s.split()[0]) for s in lines[2:2+nk]])
    zf = np.array([float(s.split()[0]) for s in lines[2+nk:3+2*nk]])
    return za, zf


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ifa', required=True,
                    help='directory of the four IFA files')
    ap.add_argument('--start', default='1992110100',
                    help='first time, yyyymmddhh (default IOP start)')
    ap.add_argument('--end', default='1993022818',
                    help='last time, yyyymmddhh (default IOP end)')
    ap.add_argument('--name', default='scm_toga_iop',
                    help='output name (default scm_toga_iop)')
    ap.add_argument('--levels', default=os.path.join(here, 'scm_itcz.txt'),
                    help='profile file whose levels are used')
    a = ap.parse_args()

    dates, basic = read_blocks(os.path.join(a.ifa, 'basic_flds.ifa'))
    d2, deriv = read_blocks(os.path.join(a.ifa, 'deriv_flds.ifa'))
    d3, lsf = read_blocks(os.path.join(a.ifa, 'lsf_flds.ifa'))
    d4, misc = read_misc(os.path.join(a.ifa, 'misc_flds.ifa'))
    if not (dates == d2 == d3 == d4):
        sys.exit('the IFA files have different times')
    if a.start not in dates or a.end not in dates:
        sys.exit('start or end not in the IOP (6 hourly, 1992110100 to '
                 '1993022818)')
    i0 = dates.index(a.start)
    i1 = dates.index(a.end) + 1
    if i1 - i0 < 2:
        sys.exit('the window needs at least two times')

    # analysis pressure (Pa), IOP mean height of each pressure level
    pifa = basic[0, :, 0]*100.0
    zmean = basic[:, :, 1].mean(axis=0)
    ztop = zmean[-1]
    za, zf = model_levels(a.levels)
    keep = zf[:-1] <= ztop          # half level above inside the data
    k0 = np.argmax(keep)
    za = za[k0:]
    zf = zf[k0:]
    nk = len(za)
    lnp = np.log(pifa)

    def p_at(z):
        # log pressure linear in height, extrapolated below the lowest
        # analysis level with the slope of the lowest layer
        slope = (lnp[1] - lnp[0])/(zmean[1] - zmean[0])
        return np.exp(np.where(z >= zmean[0], np.interp(z, zmean, lnp),
                               lnp[0] + (z - zmean[0])*slope))

    pa = p_at(za)
    pf = p_at(zf)
    # interpolation in log pressure, increasing order for np.interp
    xi = np.log(pa)[::-1]
    xp = lnp[::-1]

    def interp(f):
        return np.interp(xi, xp, f[::-1])[::-1]

    def column(t):
        b = basic[t]
        d = deriv[t]
        l = lsf[t]
        tk = interp(b[:, 2] + 273.15)
        # no humidity above 100 hPa in the analysis: a stratospheric
        # floor
        q = np.maximum(interp(b[:, 3]*1.0e-3), 2.5e-6)
        u = interp(b[:, 5])
        v = interp(b[:, 6])
        om = interp(d[:, 2]*100.0/3600.0)
        tadv = -interp(l[:, 1])
        qadv = -interp(l[:, 3])
        return tk, q, u, v, om, tadv, qadv

    def qprof(t, c):
        x = deriv[t, :, c]
        ok = x > -998.0
        if ok.sum() < 5:
            return np.full(nk, -999.0)
        y = np.interp(xi, xp[ok[::-1]], x[::-1][ok[::-1]])[::-1]
        y[pa > pifa[ok].max()] = -999.0
        return y

    sst = fill_missing(misc[:, 1]) + 273.15
    shf = fill_missing(misc[:, 2])*MMDAY
    lhf = fill_missing(misc[:, 3])*MMDAY
    win = range(i0, i1)
    head = ('# RegCM coupled single column test case, TOGA COARE IFA '
            '(CSU analysis) %s to %s, built by make_toga_case.py\n'
            % (a.start, a.end))

    tk, q, u, v, om, tadv, qadv = column(i0)
    with open(a.name + '.txt', 'w') as f:
        f.write(head)
        f.write('# per column: name lat lon land date ps(Pa) shf lhf '
                '(W/m2) zpbl cape conv_rain (unused) orography(m) sst(K)\n'
                '# then kz lines top to bottom: z(m above ground) p(Pa) '
                'T(K) q(kg/kg) u v(m/s) omega(Pa/s) tten(K/s) '
                'qten(kg/kg/s)\n'
                '# then kz+1 half levels: z(m above ground) p(Pa)\n')
        f.write('1 %d\n' % nk)
        f.write('TOGA_IFA -2.00 156.00 0 %s %.2f %.3f %.3f 0.0 0.0 0.000 '
                '0.0 %.2f\n' % (a.start, pf[-1], shf[i0], lhf[i0],
                                sst[i0]))
        for k in range(nk):
            f.write('%10.2f %10.2f %8.3f %12.5e %8.3f %8.3f %12.5e '
                    '%12.5e %12.5e\n' % (za[k], pa[k], tk[k], q[k], u[k],
                                         v[k], om[k], 0.0, 0.0))
        for k in range(nk + 1):
            f.write('%10.2f %10.2f\n' % (zf[k], pf[k]))

    with open(a.name + '_forcing.txt', 'w') as f:
        f.write(head)
        f.write('# ntimes nk interval(s), then per time: SST(K) shf lhf '
                '(W/m2), date\n'
                '# then nk lines top to bottom: omega(Pa/s) '
                'tadv(K/s) qadv(kg/kg/s) T(K) q(kg/kg) u v(m/s)\n')
        f.write('%d %d %.1f\n' % (i1 - i0, nk, 21600.0))
        for t in win:
            tk, q, u, v, om, tadv, qadv = column(t)
            f.write('%.3f %.3f %.3f %s\n' % (sst[t], shf[t], lhf[t],
                                             dates[t]))
            for k in range(nk):
                f.write('%12.5e %12.5e %12.5e %8.3f %12.5e %8.3f %8.3f\n'
                        % (om[k], tadv[k], qadv[k], tk[k], q[k], u[k],
                           v[k]))

    with open(a.name + '_obs.txt', 'w') as f:
        f.write(head)
        f.write('# ntimes nk interval(s), then per time: date P0 E0 SH QR '
                '(mm/day, -999 missing)\n'
                '# then nk lines top to bottom: p(hPa) Q1 Q2 (K/day, '
                '-999 missing)\n')
        f.write('%d %d %.1f\n' % (i1 - i0, nk, 21600.0))
        for t in win:
            f.write('%s %8.2f %8.2f %8.2f %8.2f\n' % (
                dates[t], misc[t, 4], misc[t, 3], misc[t, 2], misc[t, 5]))
            q1 = qprof(t, 3)
            q2 = qprof(t, 4)
            for k in range(nk):
                f.write('%8.2f %8.2f %8.2f\n' % (pa[k]/100.0, q1[k], q2[k]))
    print('%s: %d times, %d levels, %s to %s' % (a.name, i1 - i0, nk,
                                                 a.start, a.end))


if __name__ == '__main__':
    main()
