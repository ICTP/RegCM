"""
Horizontal grid of the RegCM output for CMOR.

RegCM writes in every output file the grid mapping variable ``crs`` with
the CF attributes of its projection, the 1-D grid axes, the 2-D latitude
and longitude of the cell centres and their cell corners
(``xlat_bnds``, ``xlon_bnds``). This module turns them into the CMOR grid
definition, for all the RegCM projections:

    ROTLLR  rotated_latitude_longitude  axes grid_latitude/grid_longitude
    ROTMER  oblique_mercator            axes y/x (m)
    LAMCON  lambert_conformal_conic     axes y/x (m)
    POLSTR  polar_stereographic         axes y/x (m)
    NORMER  mercator                    axes y/x (m)

The parameters given to CMOR are the ones CMOR accepts for the mapping,
taken from the ``crs`` attributes; the Earth radius and the WKT string
are added, as the CORDEX archive specifications ask for the shape and
size of the Earth.

It also gives the local angle between the grid x axis and the geographical
east, from the latitude and longitude of the cell centres, to turn grid
relative winds into eastward and northward components (any projection).
"""

from dataclasses import dataclass, field

import numpy as np

# CF grid mapping attributes CMOR accepts, per mapping (cmor_grids.c)
MAPPING_PARAMETERS = {
    'rotated_latitude_longitude': (
        'grid_north_pole_latitude', 'grid_north_pole_longitude',
        'north_pole_grid_longitude'),
    'oblique_mercator': (
        'azimuth_of_central_line', 'latitude_of_projection_origin',
        'longitude_of_projection_origin',
        'scale_factor_at_projection_origin', 'false_easting',
        'false_northing'),
    'lambert_conformal_conic': (
        'standard_parallel', 'longitude_of_central_meridian',
        'latitude_of_projection_origin', 'false_easting', 'false_northing'),
    'polar_stereographic': (
        'latitude_of_projection_origin', 'longitude_of_projection_origin',
        'straight_vertical_longitude_from_pole', 'standard_parallel',
        'scale_factor_at_projection_origin', 'false_easting',
        'false_northing'),
    'mercator': (
        'longitude_of_projection_origin', 'standard_parallel',
        'scale_factor_at_projection_origin', 'false_easting',
        'false_northing'),
}

EARTH_RADIUS = 6371229.0


@dataclass
class Grid:
    mapping: str
    parameters: dict
    y_entry: str
    x_entry: str
    y_units: str
    x_units: str
    y: np.ndarray
    x: np.ndarray
    latitude: np.ndarray
    longitude: np.ndarray
    latitude_vertices: np.ndarray
    longitude_vertices: np.ndarray
    description: str = ''
    extra: dict = field(default_factory=dict)

    @property
    def shape(self):
        return self.latitude.shape

    @staticmethod
    def cell_bounds(axis):
        """Bounds of a 1-D grid axis, half way between the points."""
        mid = 0.5 * (axis[1:] + axis[:-1])
        first = axis[0] - (mid[0] - axis[0])
        last = axis[-1] + (axis[-1] - mid[-1])
        edges = np.concatenate(([first], mid, [last]))
        return np.stack([edges[:-1], edges[1:]], axis=-1)


def _attrs(var):
    return {k: var.getncattr(k) for k in var.ncattrs()}


def _axis_variable(ds, dim):
    """The 1-D coordinate variable of a dimension of the RegCM file."""
    if dim in ds.variables and ds.variables[dim].ndim == 1:
        return ds.variables[dim]
    for var in ds.variables.values():
        if var.dimensions == (dim,) and getattr(var, 'axis', '') in 'XY':
            return var
    raise KeyError(f'No coordinate variable for dimension {dim}')


def _vertices(ds, name, shape):
    if name in ds.variables:
        v = np.asarray(ds.variables[name][:], dtype=np.float64)
        if v.shape == (*shape, 4):
            return v
    return None


def _corner_vertices(lat, lon):
    """Cell corners from the centres (when the file has no bounds)."""
    def corners(a):
        p = np.pad(a, 1, mode='reflect', reflect_type='odd')
        c = 0.25 * (p[:-1, :-1] + p[1:, :-1] + p[1:, 1:] + p[:-1, 1:])
        return np.stack([c[:-1, :-1], c[:-1, 1:], c[1:, 1:], c[1:, :-1]],
                        axis=-1)
    return corners(lat), corners(lon)


def _description(ds, mapping):
    names = {
        'rotated_latitude_longitude': 'Rotated-pole latitude-longitude',
        'oblique_mercator': 'Rotated Mercator (oblique Mercator)',
        'lambert_conformal_conic': 'Lambert conformal conic',
        'polar_stereographic': 'Polar stereographic',
        'mercator': 'Mercator',
    }
    text = names.get(mapping, mapping)
    size = getattr(ds, 'grid_size_in_meters', None)
    if mapping == 'rotated_latitude_longitude':
        x = np.asarray(_axis_variable(ds, 'jx')[:], dtype=np.float64)
        step = float(np.round(np.median(np.diff(x)), 4))
        return f'{text} with {step} degree grid spacing'
    if size:
        return f'{text} with {float(size) / 1000.0:.1f} km grid spacing'
    return text


def read_grid(ds):
    """Grid of an open RegCM netCDF file (netCDF4.Dataset)."""
    if 'crs' not in ds.variables:
        raise ValueError('The RegCM file has no crs variable')
    crs = _attrs(ds.variables['crs'])
    mapping = crs['grid_mapping_name']
    if mapping not in MAPPING_PARAMETERS:
        raise ValueError(f'Grid mapping {mapping} is not supported')
    yv = _axis_variable(ds, 'iy')
    xv = _axis_variable(ds, 'jx')
    lat = np.asarray(ds.variables['xlat'][:], dtype=np.float64)
    lon = np.asarray(ds.variables['xlon'][:], dtype=np.float64)
    latv = _vertices(ds, 'xlat_bnds', lat.shape)
    lonv = _vertices(ds, 'xlon_bnds', lat.shape)
    if latv is None or lonv is None:
        latv, lonv = _corner_vertices(lat, lon)
    parameters = {}
    for name in MAPPING_PARAMETERS[mapping]:
        if name in crs:
            value = crs[name]
            if 'longitude' in name or name == 'azimuth_of_central_line':
                # CMOR wants angles in [-180, 180]
                value = (float(value) + 180.0) % 360.0 - 180.0
            parameters[name] = value
    if mapping == 'rotated_latitude_longitude':
        parameters.setdefault('north_pole_grid_longitude', 0.0)
        y_entry, x_entry = 'grid_latitude', 'grid_longitude'
        units = 'degrees'
    else:
        y_entry, x_entry = 'y', 'x'
        units = 'm'
    radius = crs.get('semi_major_axis', crs.get('earth_radius',
                                                EARTH_RADIUS))
    parameters['earth_radius'] = float(radius)
    extra = {}
    if 'crs_wkt' in crs:
        extra['crs_wkt'] = crs['crs_wkt']
    return Grid(
        mapping=mapping,
        parameters=parameters,
        y_entry=y_entry,
        x_entry=x_entry,
        y_units=getattr(yv, 'units', units) if units == 'm' else units,
        x_units=getattr(xv, 'units', units) if units == 'm' else units,
        y=np.asarray(yv[:], dtype=np.float64),
        x=np.asarray(xv[:], dtype=np.float64),
        latitude=lat,
        longitude=lon,
        latitude_vertices=latv,
        longitude_vertices=lonv,
        description=_description(ds, mapping),
        extra=extra,
    )


def grid_angle(lat, lon):
    """
    Angle (radians, counterclockwise) from the geographical east to the
    grid x axis at each cell centre, from centred differences of the
    centre coordinates along x (one sided at the edges). Grid relative
    winds rotate to geographical ones as

        u_east  = u cos(a) - v sin(a)
        v_north = u sin(a) + v cos(a)
    """
    phi = np.radians(lat)
    lam = np.radians(lon)
    dlam = np.gradient(np.unwrap(lam, axis=1), axis=1)
    dphi = np.gradient(phi, axis=1)
    # local east/north components of the step along x
    east = dlam * np.cos(phi)
    north = dphi
    return np.arctan2(north, east)


def rotate_winds(u, v, angle):
    """Grid relative (u, v) -> eastward, northward components."""
    c = np.cos(angle)
    s = np.sin(angle)
    return u * c - v * s, u * s + v * c
