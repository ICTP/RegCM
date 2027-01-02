#!/usr/bin/env python3
"""
Check whether a RegCM domain (namelist file) covers a CORDEX domain.

The CORDEX domains are those of the WCRP-CORDEX domain tables
(https://github.com/WCRP-CORDEX/domain-tables):

* the boundaries table: the corners, the middle points of the sides and
  the centre of each region, in geographical coordinates;
* the grids table: the reference rotated pole (or regular) grid of each
  region at each resolution.

The part of the RegCM domain that counts is the one outside the lateral
relaxation zone. RegCM computes the cross points 1..jx-1 and 1..iy-1 of
the grid with jx x iy points of the namelist, writes 2..jx-2 and 2..iy-2,
and the relaxation acts on nspgx-1 rows on every side, so the first
nspgx-2 written rows are boundary affected. The usable grid points are
nspgx..jx-nspgx and nspgx..iy-nspgx. A CORDEX domain is covered when all
the points of its outline are within the usable points (so the CORDEX
fields can be interpolated from the model without extrapolation).

The grid is computed with the RegCM formulas (Share/mod_projections.F90)
for all the RegCM projections (ROTLLR, ROTMER, LAMCON, POLSTR, NORMER).
If the domain does not cover the CORDEX domain, or covers it with a large
margin, the script suggests the number of points (same centre and
resolution), a new centre with the smallest number of points, and the
resolution with which the present number of points is enough. For the
ROTLLR projection it also gives the namelist which puts the usable model
points exactly on the CORDEX reference grid.

The boundaries table is the domain definition. Some reference grids of
the tables do not cover it (CAS, MNA and SEA, older grids of the
regions whose boundaries were updated): the script warns about them, and
with --cmip CMIP6 (the default) it extends them, on the same rotated
pole, spacing and grid points, by the whole rows and columns needed to
cover the CMIP6 boundaries. The output on the extended grid contains the
published reference grid as a subset.

For East Asia the grids table has the rotated pole of an older domain
(77.61N, 64.78W). The pole of the domain is 61.0N, 63.7W (296.3E,
https://cordex.org/domains/region-7-east-asia/): with it the points of
the boundaries table are a rectangle, the one of the EAS-25 grid of the
table. The script uses this pole, and takes the grids at the other
resolutions from the same rectangle.

    cordex_domain_check.py regcm.in [--domain MED-12] [--tables DIR]
"""

import argparse
import csv
import io
import itertools
import math
import os
import re
import sys
import urllib.request

import numpy as np

EARTH_RADIUS = 6.371229e6
TABLES_URL = ('https://raw.githubusercontent.com/WCRP-CORDEX/'
              'domain-tables/main/')
# Boundaries table code -> grids table code where they differ
REGION_ALIASES = {'SAS': 'WAS'}
# Wrong rotated poles (longitude, latitude) of the grids table: region ->
# pole in the table, pole of the domain, grid whose other values are right
POLE_FIXES = {'EAS': ((-64.78, 77.61), (-63.7, 61.0), 'EAS-25')}
OUTLINE = ('tlc', 'cnb', 'trc', 'ceb', 'brc', 'csb', 'blc', 'cwb')
NSEG = 64


# ---------------------------------------------------------------- namelist

def _value(text):
    text = text.strip()
    if text[:1] in '\'"':
        return text[1:-1].strip()
    low = text.lower()
    if low in ('.true.', 't', '.t.'):
        return True
    if low in ('.false.', 'f', '.f.'):
        return False
    try:
        return int(text)
    except ValueError:
        pass
    try:
        return float(low.replace('d', 'e'))
    except ValueError:
        return text


def read_namelist(path):
    """
    Scalar values of all the groups of a Fortran namelist file, as
    {group: {name: value}} with lower case names.
    """
    with open(path, encoding='utf-8', errors='replace') as f:
        raw = f.readlines()
    lines = []
    for line in raw:
        out, quote = [], None
        for c in line:
            if quote:
                if c == quote:
                    quote = None
            elif c in '\'"':
                quote = c
            elif c == '!':
                break
            out.append(c)
        lines.append(''.join(out))
    text = '\n'.join(lines)
    groups = {}
    for m in re.finditer(r'&(\w+)(.*?)(?:^\s*/|&end)', text,
                         re.DOTALL | re.MULTILINE | re.IGNORECASE):
        values = {}
        for v in re.finditer(r'(\w+)\s*=\s*(\'[^\']*\'|"[^"]*"|[^,\n]+)',
                             m.group(2)):
            values[v.group(1).lower()] = _value(v.group(2))
        groups[m.group(1).lower()] = values
    return groups


class Domain:
    """The RegCM domain parameters, as RegCM sets them."""

    def __init__(self, nml):
        dim = nml.get('dimparam', {})
        geo = nml.get('geoparam', {})
        bdy = nml.get('boundaryparam', {})
        core = nml.get('coreparam', {})
        self.jx = int(dim['jx'])
        self.iy = int(dim['iy'])
        self.iproj = str(geo.get('iproj', 'LAMCON')).upper()
        ds = float(geo['ds'])
        self.ds_degrees = ds < 0
        self.ds = -ds * math.pi / 180.0 * EARTH_RADIUS * 1e-3 if ds < 0 \
            else ds
        self.clat = float(geo['clat'])
        self.clon = float(geo['clon'])
        self.plat = float(geo.get('plat', 0.0))
        self.plon = float(geo.get('plon', 0.0))
        self.truelatl = float(geo.get('truelatl', 0.0))
        self.truelath = float(geo.get('truelath', 0.0))
        self.domname = str(next((g['domname'] for g in nml.values()
                                 if 'domname' in g), ''))
        self.nspgx_namelist = bdy.get('nspgx')
        self.lehmann = bool(bdy.get('bdy_use_lehmann', False))
        self.idynamic = int(core.get('idynamic', 1))
        self.old_centre = False
        if self.ds_degrees and self.iproj != 'ROTLLR':
            raise SystemExit('Grid size in degrees only for ROTLLR')

    def copy(self, **changes):
        d = Domain.__new__(Domain)
        d.__dict__.update(self.__dict__)
        d.__dict__.update(changes)
        return d

    def nspgx(self):
        """Relaxation zone width, as Share/mod_dynparam.F90 sets it."""
        if self.nspgx_namelist is None:
            n = max(min(max(int(6 * 50 / self.ds), 6),
                        min(self.jx, self.iy) // 4), 6)
        else:
            n = max(int(self.nspgx_namelist), 6)
        if self.idynamic == 3 and self.lehmann:
            n = min(max(n, round(20.0 * self.ds ** -0.35) + 1), 34)
            isp = 1
            while isp < n - 2:
                isp *= 2
            n = isp + 2
        return n

    def usable(self):
        """First and last usable cross point index in x and y."""
        n = self.nspgx()
        return n, self.jx - n, n, self.iy - n

    def ds_text(self, ds=None):
        ds = self.ds if ds is None else ds
        if self.ds_degrees:
            deg = ds * 1e3 / EARTH_RADIUS * 180.0 / math.pi
            return f'{-deg:.4f}'
        return f'{ds:.3f}'


# ------------------------------------------------------------- projections

def _equator(plat, plon):
    """Rotated frame origin from the pole (RegCM get_equator, radians)."""
    elon = plon + math.pi if plon < 0 else plon - math.pi
    elat = math.pi / 2 - plat if plat > 0 else \
        -(math.pi / 2 + plat) if plat < 0 else 0.0
    return elat, elon


def geo_to_rotated(phi0, lam0, phi, lam):
    if abs(phi0) <= 1e-7:
        return phi, lam
    x = (np.cos(phi0) * np.cos(phi) * np.cos(lam - lam0)
         + np.sin(phi0) * np.sin(phi))
    y = np.cos(phi) * np.sin(lam - lam0)
    z = (-np.sin(phi0) * np.cos(phi) * np.cos(lam - lam0)
         + np.cos(phi0) * np.sin(phi))
    return np.arcsin(np.clip(z, -1, 1)), np.arctan2(y, x)


def rotated_to_geo(phi0, lam0, rlat, rlon):
    if abs(phi0) <= 1e-7:
        return rlat, rlon
    x = (np.cos(phi0) * np.cos(rlat) * np.cos(rlon)
         - np.sin(phi0) * np.sin(rlat))
    y = np.cos(rlat) * np.sin(rlon)
    z = (np.sin(phi0) * np.cos(rlat) * np.cos(rlon)
         + np.cos(phi0) * np.sin(rlat))
    return np.arcsin(np.clip(z, -1, 1)), lam0 + np.arctan2(y, x)


def _wrap(dlon):
    return (dlon + 180.0) % 360.0 - 180.0


class Grid:
    """
    Grid index (x along jx, y along iy, 1 based, cross points of the jx x
    iy grid of Terrain) of geographical points, with the formulas of
    Share/mod_projections.F90.
    """

    def __init__(self, d):
        self.d = d
        ds = d.ds * 1e3
        # Centre (clat, clon) at the cross index jx/2, iy/2 (the middle of
        # the cross points 1..jx-1 the model uses); RegCM before 2026-12-18
        # put it at (jx+1)/2, (iy+1)/2
        shift = 0.5 if d.old_centre else 0.0
        ci = d.jx * 0.5 - 1.0 + shift
        cj = d.iy * 0.5 - 1.0 + shift
        ci1, cj1 = ci + 1, cj + 1
        rad = math.pi / 180.0
        p = self.p = {}
        if d.iproj == 'ROTLLR':
            p['dlon'] = ds / EARTH_RADIUS / rad
            phi0, lam0 = _equator(d.plat * rad, d.plon * rad)
            p['phi0'], p['lam0'] = phi0, lam0
            rlat, rlon = geo_to_rotated(phi0, lam0, d.clat * rad,
                                        d.clon * rad)
            p['xoff'] = float(rlon) / rad
            # No wrapping of rlon0 (see the comment in llij)
            p['rlat0'] = float(rlat) / rad - cj * p['dlon']
            p['rlon0'] = p['xoff'] - ci * p['dlon']
        elif d.iproj == 'ROTMER':
            p['dlon'] = ds / EARTH_RADIUS / rad
            p['polei'], p['polej'] = ci1, cj1
            plam = d.plon + 180.0
            if plam > 180.0:
                plam -= 360.0
            p['zlampol'] = plam * rad
            p['zsinpol'] = math.sin((90.0 - d.plat) * rad)
            p['zcospol'] = math.cos((90.0 - d.plat) * rad)
            p['xoff'] = p['yoff'] = 0.0
            x, y = self.llij(np.array([d.clat]), np.array([d.clon]))
            p['xoff'] = (float(x[0]) - ci1) * p['dlon']
            p['yoff'] = (float(y[0]) - cj1) * p['dlon']
        elif d.iproj == 'LAMCON':
            t1, t2 = d.truelatl, d.truelath
            if abs(t1) < 1e-7 and abs(t2) < 1e-7:
                t1 = t2 = d.clat
            p['stdlon'] = d.clon
            p['hemi'] = 1.0 if d.clat > 0 else -1.0
            p['rebydx'] = EARTH_RADIUS / ds
            if abs(t1 - t2) > 0.1:
                cone = ((math.log10(math.cos(t1 * rad))
                         - math.log10(math.cos(t2 * rad)))
                        / (math.log10(math.tan((45 - abs(t1) / 2) * rad))
                           - math.log10(math.tan((45 - abs(t2) / 2) * rad))))
            else:
                cone = math.sin(abs(t1 * rad))
            p['cone'] = cone
            p['ctl1r'] = math.cos(t1 * rad)
            p['xct1'] = math.tan((90 * p['hemi'] - t1) * rad * 0.5)
            rsw = (p['rebydx'] * p['ctl1r'] / cone
                   * (math.tan((90 * p['hemi'] - d.clat) * rad * 0.5)
                      / p['xct1']) ** cone)
            arg = cone * _wrap(d.clon - p['stdlon']) * rad
            p['polei'] = p['hemi'] * ci1 - p['hemi'] * rsw * math.sin(arg)
            p['polej'] = p['hemi'] * cj1 + rsw * math.cos(arg)
        elif d.iproj == 'POLSTR':
            p['hemi'] = 1.0 if d.clat > 0 else -1.0
            p['rebydx'] = EARTH_RADIUS / ds
            p['reflon'] = d.clon + 90.0
            ala1 = d.clat * rad
            alo1 = (d.clon - p['reflon']) * rad
            p['scale_top'] = 1.0 + p['hemi'] * math.sin(ala1)
            rsw = (p['rebydx'] * math.cos(ala1) * p['scale_top']
                   / (1.0 + p['hemi'] * math.sin(ala1)))
            p['polei'] = ci1 - rsw * math.cos(alo1)
            p['polej'] = cj1 - p['hemi'] * rsw * math.sin(alo1)
        elif d.iproj == 'NORMER':
            p['dlon'] = ds / (EARTH_RADIUS * math.cos(d.clat * rad))
            p['rsw'] = 0.0
            if abs(d.clat) > 1e-30:
                p['rsw'] = (math.log(math.tan(0.5 * (d.clat + 90) * rad))
                            / p['dlon'])
            p['polei'], p['polej'] = ci1, cj1
        else:
            raise SystemExit(f'Projection {d.iproj} not supported')

    def llij(self, lat, lon):
        d, p = self.d, self.p
        rad = math.pi / 180.0
        lat = np.asarray(lat, dtype=np.float64)
        lon = np.asarray(lon, dtype=np.float64)
        if d.iproj == 'ROTLLR':
            rlat, rlon = geo_to_rotated(p['phi0'], p['lam0'], lat * rad,
                                        lon * rad)
            rlat, rlon = rlat / rad, rlon / rad
            rlon = p['xoff'] + _wrap(rlon - p['xoff'])
            return ((rlon - p['rlon0']) / p['dlon'] + 1.0,
                    (rlat - p['rlat0']) / p['dlon'] + 1.0)
        if d.iproj == 'ROTMER':
            zphi = lat * rad
            zlam = np.where(lon > 180.0, lon - 360.0, lon) * rad
            dl = zlam - p['zlampol']
            zarg = (p['zcospol'] * np.cos(zphi) * np.cos(dl)
                    + p['zsinpol'] * np.sin(zphi))
            phis = np.log(np.tan(np.arcsin(zarg) * 0.5 + math.pi / 4)) / rad
            zarg1 = -np.sin(dl) * np.cos(zphi)
            zarg2 = (-p['zsinpol'] * np.cos(zphi) * np.cos(dl)
                     + p['zcospol'] * np.sin(zphi))
            lams = np.arctan2(zarg1, zarg2) / rad
            return (p['polei'] + (lams - p['xoff']) / p['dlon'],
                    p['polej'] + (phis - p['yoff']) / p['dlon'])
        if d.iproj == 'LAMCON':
            h = p['hemi']
            rm = (p['rebydx'] * p['ctl1r'] / p['cone']
                  * (np.tan((90 * h - lat) * rad * 0.5) / p['xct1'])
                  ** p['cone'])
            arg = p['cone'] * _wrap(lon - p['stdlon']) * rad
            return (h * (p['polei'] + h * rm * np.sin(arg)),
                    h * (p['polej'] - rm * np.cos(arg)))
        if d.iproj == 'POLSTR':
            alo = _wrap(lon - p['reflon']) * rad
            ala = lat * rad
            rm = (p['rebydx'] * np.cos(ala) * p['scale_top']
                  / (1.0 + p['hemi'] * np.sin(ala)))
            return (p['polei'] + rm * np.cos(alo),
                    p['polej'] + p['hemi'] * rm * np.sin(alo))
        # NORMER
        return (p['polei'] + _wrap(lon - d.clon) * rad / p['dlon'],
                p['polej'] + np.log(np.tan(0.5 * (lat + 90) * rad))
                / p['dlon'] - p['rsw'])

    def ijll(self, x, y):
        """Geographical point of a grid index (Newton on llij)."""
        lat, lon = self.d.clat, self.d.clon
        for _ in range(50):
            x0, y0 = self.llij([lat], [lon])
            fx, fy = float(x0[0]) - x, float(y0[0]) - y
            if abs(fx) + abs(fy) < 1e-9:
                break
            e = 1e-5
            xa, ya = self.llij([lat + e], [lon])
            xb, yb = self.llij([lat], [lon + e])
            jac = np.array([[float(xa[0] - x0[0]), float(xb[0] - x0[0])],
                            [float(ya[0] - y0[0]), float(yb[0] - y0[0])]])
            dlat, dlon = np.linalg.solve(jac / e, [fx, fy])
            lat = max(-89.999, min(89.999, lat - dlat))
            lon = lon - dlon
        return lat, (lon + 180.0) % 360.0 - 180.0


# ----------------------------------------------------------------- tables

def _read_csv(tables, name):
    if tables.startswith(('http://', 'https://')):
        with urllib.request.urlopen(tables + name, timeout=30) as f:
            text = f.read().decode()
    else:
        with open(os.path.join(tables, name), encoding='utf-8') as f:
            text = f.read()
    return list(csv.DictReader(io.StringIO(text)))


class Reference:
    """A CORDEX domain outline (geographical points of a closed line)."""

    def __init__(self, name, lat, lon, kind):
        self.name, self.lat, self.lon, self.kind = name, lat, lon, kind


def _rotation(pole):
    """Rotated frame origin of a CF grid_north_pole (radians)."""
    if pole is None:
        return None
    plon, plat = pole
    if abs(plat - 90.0) < 1e-6:
        return None
    return (math.radians(90.0 - plat),
            math.radians((plon - 180.0 + 180.0) % 360.0 - 180.0))


def _densify(lats, lons, pole):
    """Closed line through the points, straight in the rotated frame."""
    rad = math.pi / 180.0
    rot = _rotation(pole)
    lat = np.radians(np.asarray(lats, dtype=np.float64))
    lon = np.radians(np.asarray(lons, dtype=np.float64))
    if rot is not None:
        lat, lon = geo_to_rotated(rot[0], rot[1], lat, lon)
    lat = np.append(lat, lat[0])
    lon = np.unwrap(np.append(lon, lon[0]))
    t = np.linspace(0.0, 1.0, NSEG, endpoint=False)
    dlat = np.concatenate([a + (b - a) * t
                           for a, b in itertools.pairwise(lat)])
    dlon = np.concatenate([a + (b - a) * t
                           for a, b in itertools.pairwise(lon)])
    if rot is not None:
        dlat, dlon = rotated_to_geo(rot[0], rot[1], dlat, dlon)
    return dlat / rad, dlon / rad


def _grid_pole(row):
    try:
        return (float(row['grid_north_pole_longitude']),
                float(row['grid_north_pole_latitude']))
    except (TypeError, ValueError):
        return None


def grid_outline(row):
    """Outline through the outer cell centres of a reference grid."""
    x0 = float(row['lower_left_longitude'])
    y0 = float(row['lower_left_latitude'])
    dx = float(row['grid_spacing_longitude'])
    dy = float(row['grid_spacing_latitude'])
    x1 = x0 + (int(row['n_longitude']) - 1) * dx
    y1 = y0 + (int(row['n_latitude']) - 1) * dy
    t = np.linspace(0.0, 1.0, 4 * NSEG, endpoint=False)
    rx = np.concatenate([x0 + (x1 - x0) * t, np.full_like(t, x1),
                         x1 - (x1 - x0) * t, np.full_like(t, x0)])
    ry = np.concatenate([np.full_like(t, y0), y0 + (y1 - y0) * t,
                         np.full_like(t, y1), y1 - (y1 - y0) * t])
    rot = _rotation(_grid_pole(row))
    if rot is None:
        return ry, rx
    lat, lon = rotated_to_geo(rot[0], rot[1], np.radians(ry), np.radians(rx))
    return np.degrees(lat), np.degrees(lon)


def _grid_points(row):
    """Geographical latitude, longitude of all the reference grid points."""
    x0 = float(row['lower_left_longitude'])
    y0 = float(row['lower_left_latitude'])
    dx = float(row['grid_spacing_longitude'])
    dy = float(row['grid_spacing_latitude'])
    rx, ry = np.meshgrid(x0 + dx * np.arange(int(row['n_longitude'])),
                         y0 + dy * np.arange(int(row['n_latitude'])))
    rot = _rotation(_grid_pole(row))
    if rot is None:
        return ry, rx
    lat, lon = rotated_to_geo(rot[0], rot[1], np.radians(ry), np.radians(rx))
    return np.degrees(lat), np.degrees(lon)


def grid_margins(row, lat, lon):
    """
    Spare reference grid points W, E, S, N (negative: missing) around the
    geographical points lat, lon (degrees), in the frame of the grid. A
    regular grid global in longitude has no W, E sides (+inf).
    """
    rot = _rotation(_grid_pole(row))
    la = np.radians(np.asarray(lat, dtype=np.float64))
    lo = np.radians(np.asarray(lon, dtype=np.float64))
    if rot is not None:
        la, lo = geo_to_rotated(rot[0], rot[1], la, lo)
    ry, rx = np.degrees(la), np.degrees(lo)
    x0 = float(row['lower_left_longitude'])
    y0 = float(row['lower_left_latitude'])
    dx = float(row['grid_spacing_longitude'])
    dy = float(row['grid_spacing_latitude'])
    nx, ny = int(row['n_longitude']), int(row['n_latitude'])
    xc = x0 + 0.5 * (nx - 1) * dx
    rx = _wrap(rx - xc) + xc
    s = (float((ry.min() - y0) / dy),
         float((y0 + (ny - 1) * dy - ry.max()) / dy))
    if rot is None and nx * dx >= 359.9:
        return (math.inf, math.inf) + s
    return (float((rx.min() - x0) / dx),
            float((x0 + (nx - 1) * dx - rx.max()) / dx)) + s


# Missing reference grid points (any side) which are more than the
# rounding of the table values
GRID_SLACK = 0.5


def extend_grid(row, m):
    """
    The reference grid with the whole rows and columns added on the sides
    missing (margins m from grid_margins) more than GRID_SLACK points.
    """
    add = [math.ceil(-v) if v < -GRID_SLACK else 0 for v in m]
    new = dict(row)
    dx = float(row['grid_spacing_longitude'])
    dy = float(row['grid_spacing_latitude'])
    new['n_longitude'] = str(int(row['n_longitude']) + add[0] + add[1])
    new['n_latitude'] = str(int(row['n_latitude']) + add[2] + add[3])
    new['lower_left_longitude'] = repr(round(
        float(row['lower_left_longitude']) - add[0] * dx, 10))
    new['lower_left_latitude'] = repr(round(
        float(row['lower_left_latitude']) - add[2] * dy, 10))
    return new, add


def fix_poles(rows):
    """
    The grids table rows of a region with the pole of POLE_FIXES, if the
    table has the wrong one. The grids of a resolution other than the one
    of the good grid have the outer cell edges of the good grid (the
    upper and right ones rounded up to a whole cell).
    """
    region = rows[0]['domain_id'].split('-')[0]
    if region not in POLE_FIXES:
        return rows
    wrong, pole, good = POLE_FIXES[region]
    base = next((r for r in rows if r['domain_id'] == good), None)
    if base is None or _grid_pole(base) != wrong:
        return rows
    new = []
    for r in rows:
        if _grid_pole(r) == wrong:
            r = dict(r)
            r['grid_north_pole_longitude'] = repr(pole[0])
            r['grid_north_pole_latitude'] = repr(pole[1])
            for c in ('longitude', 'latitude'):
                d0 = float(base[f'grid_spacing_{c}'])
                d1 = float(r[f'grid_spacing_{c}'])
                edge = float(base[f'lower_left_{c}']) - 0.5 * d0
                n = int(base[f'n_{c}']) * d0 / d1
                r[f'n_{c}'] = str(math.ceil(n - 1e-6))
                r[f'lower_left_{c}'] = repr(round(edge + 0.5 * d1, 10))
        new.append(r)
    print(f'Note: {region} rotated pole {pole[1]}N, {pole[0]}E instead of '
          f'{wrong[1]}N, {wrong[0]}E of the grids table, grids from '
          f'{good}')
    return new


def load_references(tables, cmip, domain_id, ds_km):
    """
    The boundaries outline of the region and the reference grid of the
    domain (resolution from the domain id, else the nearest to ds_km).
    """
    grids = _read_csv(tables, f'CORDEX-{cmip}_grids.csv')
    bounds = _read_csv(tables, f'CORDEX-{cmip}_boundaries.csv')
    key = domain_id.upper()
    region = key.split('-')[0]
    region = REGION_ALIASES.get(region, region)
    rows = [r for r in grids
            if REGION_ALIASES.get(r['domain_id'].split('-')[0],
                                  r['domain_id'].split('-')[0]) == region]
    if not rows:
        raise SystemExit(f'No CORDEX-{cmip} domain {domain_id}')
    rows = fix_poles(rows)
    row = None
    for r in rows:
        if key in (r['domain_id'].upper(),
                   r.get('CORDEX_domain', '').upper()):
            row = r
    if row is None:
        if '-' in key:
            print(f'Note: no {key} in the CORDEX-{cmip} grids table, '
                  f'reference grid of the nearest resolution')
        # Nearest rotated (not 'i') grid in resolution
        rotated = [r for r in rows if _grid_pole(r) is not None] or rows
        row = min(rotated, key=lambda r: abs(
            float(r['grid_spacing_longitude']) * math.pi / 180.0
            * EARTH_RADIUS * 1e-3 - ds_km))
    pole = next((_grid_pole(r) for r in rows
                 if _grid_pole(r) is not None), None)
    refs = []
    for b in bounds:
        code = REGION_ALIASES.get(b['domain_id'], b['domain_id'])
        if code == region:
            lat = [float(b[f'{p}_lat']) for p in OUTLINE]
            lon = [float(b[f'{p}_lon']) for p in OUTLINE]
            dlat, dlon = _densify(lat, lon, pole)
            refs.append(Reference(f'{b["domain_id"]} boundaries table '
                                  f'({b["domain"]})', dlat, dlon,
                                  'boundaries'))
            refs[-1].centre = (float(b['cpd_lat']), float(b['cpd_lon']))
    name = f'{row["domain_id"]} reference grid'
    warning = None
    bref = next((r for r in refs if r.kind == 'boundaries'), None)
    m = None if bref is None else grid_margins(row, bref.lat, bref.lon)
    if m is not None and min(m) < -GRID_SLACK:
        warning = (f'WARNING: the CORDEX-{cmip} {row["domain_id"]} '
                   f'reference grid ({row["n_longitude"]} x '
                   f'{row["n_latitude"]}) does not cover the {region} '
                   f'boundaries table: spare points {_sides(m)}')
        if cmip == 'CMIP6':
            row, add = extend_grid(row, m)
            name = (f'{row["domain_id"]} reference grid extended to the '
                    f'CMIP6 boundaries')
            warning += (f'.\n  Using the CMIP6 domain definition: the '
                        f'grid extended by {_added(add)}, now '
                        f'{row["n_longitude"]} x {row["n_latitude"]} with '
                        f'lower left {row["lower_left_longitude"]}, '
                        f'{row["lower_left_latitude"]} (the published grid '
                        f'is a subset of it)')
        else:
            warning += ('.\n  The CMIP5 reference grid is checked as '
                        'published; the verdict follows the boundaries '
                        'table')
    lat, lon = grid_outline(row)
    refs.append(Reference(name, lat, lon, 'grid'))
    refs[-1].row = row
    refs[-1].warning = warning
    return refs


def _added(add):
    sides = ('W', 'E', 'S', 'N')
    return ', '.join(f'{n} {s}' for n, s in zip(add, sides) if n) or 'none'


# ----------------------------------------------------------------- checks

def margins(d, ref):
    """Spare usable points W, E, S, N (negative: missing) and extremes."""
    x, y = Grid(d).llij(ref.lat, ref.lon)
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y))):
        return None
    x1, x2, y1, y2 = d.usable()
    return (float(x.min() - x1), float(x2 - x.max()),
            float(y.min() - y1), float(y2 - y.max()))


# Coverage tolerance in grid points (namelist values are rounded)
TOLERANCE = 0.01


def covers(d, ref):
    m = margins(d, ref)
    return m is not None and min(m) >= -TOLERANCE


def minimal_size(d, ref):
    """Smallest jx, iy covering ref, same centre and resolution."""
    grid = Grid(d)
    x, y = grid.llij(ref.lat, ref.lon)
    # The usable points nspgx..jx-nspgx are around the centre index c
    c = 0.5 if d.old_centre else 0.0
    xc, yc = d.jx * 0.5 + c, d.iy * 0.5 + c
    w, e = xc - x.min(), x.max() - xc
    s, n = yc - y.min(), y.max() - yc
    jx, iy = 12, 12
    for _ in range(100):
        nsp = d.copy(jx=jx, iy=iy).nspgx()
        njx = max(math.ceil(2 * (w + nsp - c)), math.ceil(2 * (e + nsp + c)))
        niy = max(math.ceil(2 * (s + nsp - c)), math.ceil(2 * (n + nsp + c)))
        if (njx, niy) == (jx, iy):
            break
        jx, iy = max(njx, 12), max(niy, 12)
    while not covers(d.copy(jx=jx, iy=iy), ref):
        jx, iy = jx + 1, iy + 1
    return jx, iy


def recentred(d, ref):
    """Centre of the domain on the outline, with the smallest size."""
    for _ in range(6):
        grid = Grid(d)
        x, y = grid.llij(ref.lat, ref.lon)
        xm = 0.5 * (float(x.min()) + float(x.max()))
        ym = 0.5 * (float(y.min()) + float(y.max()))
        clat, clon = grid.ijll(xm, ym)
        d = d.copy(clat=round(clat, 4), clon=round(clon, 4))
    jx, iy = minimal_size(d, ref)
    return d.copy(jx=jx, iy=iy)


def resolution_for(d, ref):
    """Smallest ds (km) with which the present jx, iy cover ref."""
    lo, hi = d.ds / 20.0, d.ds * 20.0
    if covers(d.copy(ds=lo), ref) or not covers(d.copy(ds=hi), ref):
        return None
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if covers(d.copy(ds=mid), ref):
            hi = mid
        else:
            lo = mid
    return hi


def on_reference_grid(d, row):
    """
    ROTLLR namelist with the usable cross points on the reference grid:
    usable x points nspgx..jx-nspgx = the n_longitude grid columns, so
    jx = n + 2*nspgx - 1, and the centre of the jx points ((jx+1)/2) is
    the centre of the reference grid (half a grid step east and north of
    it with RegCM before 2026-12-18).
    """
    pole = _grid_pole(row)
    dx = float(row['grid_spacing_longitude'])
    nx, ny = int(row['n_longitude']), int(row['n_latitude'])
    x0 = float(row['lower_left_longitude'])
    y0 = float(row['lower_left_latitude'])
    plon, plat = pole if pole is not None else (180.0, 90.0)
    # RegCM before 2026-12-18 (get_equator) took plon = 0 as an origin at
    # longitude 0, not 180 as CF: 360 is the same pole for all versions
    if plon == 0.0:
        plon = 360.0
    ds = dx * math.pi / 180.0 * EARTH_RADIUS * 1e-3
    new = d.copy(iproj='ROTLLR', ds=ds, ds_degrees=True, plat=plat,
                 plon=plon, jx=nx, iy=ny)
    for _ in range(20):
        nsp = new.nspgx()
        jx, iy = nx + 2 * nsp - 1, ny + 2 * nsp - 1
        if (jx, iy) == (new.jx, new.iy):
            break
        new = new.copy(jx=jx, iy=iy)
    half = 0.5 * dx if d.old_centre else 0.0
    rx = x0 + (nx - 1) * 0.5 * dx + half
    ry = y0 + (ny - 1) * 0.5 * dx + half
    rot = _rotation((plon, plat))
    if rot is None:
        clat, clon = ry, rx
    else:
        lat, lon = rotated_to_geo(rot[0], rot[1], math.radians(ry),
                                  math.radians(rx))
        clat, clon = math.degrees(lat), math.degrees(lon)
    clon = (clon + 180.0) % 360.0 - 180.0
    new = new.copy(clat=clat, clon=clon)
    # Check: model point nspgx in x, y on the reference lower left
    n = new.nspgx()
    grid = Grid(new)
    # Check: usable points of the new domain on the reference grid
    x, y = grid.llij(*_grid_points(row))
    error = max(float(np.abs(x - n - np.round(x - n)).max()),
                float(np.abs(y - n - np.round(y - n)).max()),
                float(abs(x.min() - n)), float(abs(y.min() - n)))
    return new, error


# ----------------------------------------------------------------- report

def _namelist(d, nspgx_line=True):
    lines = [f'  iy = {d.iy}, jx = {d.jx},',
             f"  iproj = '{d.iproj}', ds = {d.ds_text()},",
             f'  clat = {d.clat:.6f}, clon = {d.clon:.6f},']
    if d.iproj in ('ROTLLR', 'ROTMER'):
        lines.append(f'  plat = {d.plat:.4f}, plon = {d.plon:.4f},')
    if d.iproj == 'LAMCON':
        lines.append(f'  truelatl = {d.truelatl}, truelath = {d.truelath},')
    if nspgx_line:
        how = 'namelist' if d.nspgx_namelist is not None else 'default'
        lines.append(f'  (nspgx = {d.nspgx()}, {how})')
    return '\n'.join(lines)


def _sides(m):
    return ', '.join(f'{s} {0.0 if abs(v) < 0.05 else v:+.1f}'
                     for s, v in zip('WESN', m))


def report(d, refs, verbose=True):
    x1, x2, y1, y2 = d.usable()
    n = d.nspgx()
    unit = 'degrees' if d.ds_degrees else 'km'
    print(f'RegCM domain: {d.iproj}, jx x iy = {d.jx} x {d.iy}, '
          f'ds = {d.ds_text()} {unit} ({d.ds:.2f} km), '
          f'centre lat {d.clat:.4f} lon {d.clon:.4f}')
    print(f'  output grid {d.jx - 3} x {d.iy - 3}, nspgx = {n} '
          f'({"namelist" if d.nspgx_namelist is not None else "default"}),'
          f' {n - 2} boundary rows removed: usable {x2 - x1 + 1} x '
          f'{y2 - y1 + 1} points')
    ok = True
    for ref in refs:
        m = margins(d, ref)
        print()
        print(f'{ref.name}:')
        if getattr(ref, 'warning', None):
            print(f'  {ref.warning}')
        if m is None:
            print('  outline not representable on this projection')
            ok = ok and ref.kind != 'boundaries'
            continue
        good = min(m) >= -TOLERANCE
        if ref.kind == 'boundaries':
            ok = good
        km = min(m) * d.ds
        km = 0.0 if abs(km) < 0.5 else km
        print(f'  {"COVERED" if good else "NOT COVERED"}; spare usable '
              f'points {_sides(m)} (about {km:+.0f} km at the '
              f'tightest side)')
        if ref.kind == 'grid':
            row = ref.row
            print(f'  grid spacing {row["grid_spacing_longitude"]} degrees'
                  f' ({float(row["grid_spacing_longitude"]) * math.pi / 180 * EARTH_RADIUS * 1e-3:.2f} km)')
        if ref.kind == 'boundaries' and hasattr(ref, 'centre'):
            c0 = 0.5 if d.old_centre else 0.0
            c = Grid(d).llij([ref.centre[0]], [ref.centre[1]])
            print(f'  centre point (cpd) at grid point x {float(c[0][0]):.1f}'
                  f', y {float(c[1][0]):.1f} (grid centre '
                  f'{d.jx / 2 + c0:.1f}, {d.iy / 2 + c0:.1f})')
        if not verbose:
            continue
        sx, sy = minimal_size(d, ref)
        print(f'  same centre and ds: jx = {sx}, iy = {sy} is the smallest'
              f' covering size')
        r = recentred(d, ref)
        print(f'  recentred, same ds: clat = {r.clat:.4f}, clon = '
              f'{r.clon:.4f}, jx = {r.jx}, iy = {r.iy}')
        ds = resolution_for(d, ref)
        if ds is not None:
            print(f'  same jx, iy and centre: covered with ds >= '
                  f'{d.ds_text(ds)} {unit} ({ds:.2f} km)')
    return ok


def main(argv=None):
    ap = argparse.ArgumentParser(
        description='Check a RegCM namelist domain against a CORDEX domain')
    ap.add_argument('namelist')
    ap.add_argument('--domain', help='CORDEX domain, e.g. MED-12 or MED '
                    '(default: from domname)')
    ap.add_argument('--tables', default=os.environ.get(
        'CORDEX_DOMAIN_TABLES', TABLES_URL),
        help='domain-tables directory or URL (default: GitHub, or '
        '$CORDEX_DOMAIN_TABLES)')
    ap.add_argument('--cmip', default='CMIP6', choices=('CMIP5', 'CMIP6'))
    ap.add_argument('--reference-grid', action='store_true',
                    help='also give the ROTLLR namelist on the CORDEX '
                    'reference grid (always for ROTLLR)')
    ap.add_argument('--old-centre', action='store_true',
                    help='RegCM before 2026-12-18: clat, clon at the cross '
                    'index (jx+1)/2 instead of jx/2')
    ap.add_argument('-q', '--quiet', action='store_true',
                    help='only the coverage, no suggestions')
    args = ap.parse_args(argv)
    if args.tables and not args.tables.startswith(('http://', 'https://')):
        args.tables = os.path.abspath(args.tables)
    elif not args.tables.endswith('/'):
        args.tables += '/'

    d = Domain(read_namelist(args.namelist))
    d.old_centre = args.old_centre
    domain = args.domain or re.split(r'[_ ]', d.domname)[0]
    if not domain:
        raise SystemExit('No CORDEX domain: give --domain')
    refs = load_references(args.tables, args.cmip, domain, d.ds)
    ok = report(d, refs, verbose=not args.quiet)

    grid = next(r for r in refs if r.kind == 'grid')
    if (args.reference_grid or d.iproj == 'ROTLLR') and not args.quiet:
        new, error = on_reference_grid(d, grid.row)
        print()
        print(f'ROTLLR namelist with the usable points on the '
              f'{grid.name}:')
        print(_namelist(new))
        if error is not None:
            print(f'  (offset from the reference grid {error:.1e} grid '
                  f'steps)')
        for ref in refs:
            m = margins(new, ref)
            if m is not None:
                print(f'  {ref.name}: spare points {_sides(m)}')
    print()
    print('COMPLIANT' if ok else 'NOT COMPLIANT',
          '(boundaries table domain within the usable points)')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
