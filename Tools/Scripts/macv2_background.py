#!/usr/bin/env python3
"""
Natural (pre-industrial) background aerosol climatology for RegCM
(iclimaaer = 4, added to the anthropogenic simple plumes).

Source: MPI-M MACv2 aerosol climatology (Kinne 2019, Tellus B 71,
doi:10.1080/16000889.2019.1623639), March 2018 "for_ICON" natural set
used with MACv2-SP in MPI-ESM1.2 and ICON, files (AERGLOB/KINNE):
  aeropt_kinne_sw_b14_coa.nc       coarse mode aod, ssa, asy at the 14
  aeropt_kinne_sw_b14_fin_pre.nc   pre-industrial fine mode   RRTM SW
                                   wavelengths 230 nm ... 8 um
  aeropt_kinne_lw_b16_coa.nc       coarse mode at the 16 RRTM LW
                                   wavelengths 3.6 um ... 90 um
  aeropt_coa_alt_km20.nc           fraction of the coarse/fine aod in
  aeropt_fin_alt_km20.nc           20 layers (m above sea level)
All monthly, 1x1 degree.
Output, latitude ascending:
  aod, ssa, asy (month, wavelength, lat, lon): natural SW properties,
      coarse + fine (aod sum, aod weighted ssa, aod*ssa weighted asy)
  lwabs (month, lwband, lat, lon): coarse mode LW absorption optical
      depth aod*(1-ssa), RRTMG LW band order (band 1 = 10-350 cm-1)
  frac (month, layer, lat, lon): fraction of the column aod in 20 layers
      of height above the ground (bounds zbot, ztop), coarse and fine
      profiles weighted by the 550 nm coarse and fine aod, moved from
      heights above sea level to heights above the MACv2 surface.

Usage: macv2_background.py [KINNE directory] [output file]
"""
import sys
import numpy as np
import netCDF4 as nc

WAVELENGTHS = [230, 300, 400, 550, 700, 1000, 1270, 1460, 1780, 2050,
               2320, 2790, 3470, 8000]
I550 = 3


def to_agl(frac, zbot, ztop, zsur):
    """Move layer fractions (month, lay, lat, lon) from heights above sea
    level to the same layer bounds above the ground, assuming uniform
    extinction within each source layer."""
    nl = zbot.size
    out = np.zeros_like(frac)
    zs = zsur[None, :, :]
    for l in range(nl):
        # part of source layer l above the surface, in metres above ground
        b = np.maximum(zbot[l] - zs, 0.0)
        t = np.maximum(ztop[l] - zs, 0.0)
        thick = t - b
        ok = thick > 0.0
        dens = np.where(ok, frac[:, l] / np.where(ok, thick, 1.0), 0.0)
        for m in range(nl):
            ov = np.maximum(np.minimum(t, ztop[m]) - np.maximum(b, zbot[m]),
                            0.0)
            out[:, m] += dens * ov
    s = out.sum(axis=1, keepdims=True)
    return np.where(s > 0.0, out / np.where(s > 0.0, s, 1.0), 0.0)


def readopt(fname):
    """aod, ssa, asy as (month, record, lat, lon) float64, lat, lon"""
    f = nc.Dataset(fname)
    out = [np.swapaxes(np.array(f[v][:], np.float64), 0, 1)
           for v in ('aod', 'ssa', 'asy')]
    lat = np.array(f['lat'][:])
    lon = np.array(f['lon'][:])
    f.close()
    return out, lat, lon


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else \
        '/home/esp-shared-b/RegCM_Data/AERGLOB/KINNE'
    out = sys.argv[2] if len(sys.argv) > 2 else \
        'MACv2_natural_background.nc'
    (ac, sc, gc), lat, lon = readopt(src + '/aeropt_kinne_sw_b14_coa.nc')
    (af, sf, gf), _, _ = readopt(src + '/aeropt_kinne_sw_b14_fin_pre.nc')
    (al, sl, _), _, _ = readopt(src + '/aeropt_kinne_lw_b16_coa.nc')
    ac = np.maximum(ac, 0.0)
    af = np.maximum(af, 0.0)
    aod = ac + af
    sca = ac * np.clip(sc, 0.0, 1.0) + af * np.clip(sf, 0.0, 1.0)
    asc = ac * np.clip(sc, 0.0, 1.0) * gc + af * np.clip(sf, 0.0, 1.0) * gf
    ssa = np.where(aod > 0.0, sca / np.where(aod > 0.0, aod, 1.0), 1.0)
    asy = np.where(sca > 0.0, asc / np.where(sca > 0.0, sca, 1.0), 0.0)
    # LW file is wavelength ascending: reverse to RRTMG band order
    lwabs = (np.maximum(al, 0.0) * (1.0 - np.clip(sl, 0.0, 1.0)))[:, ::-1]

    fc = nc.Dataset(src + '/aeropt_coa_alt_km20.nc')
    ff = nc.Dataset(src + '/aeropt_fin_alt_km20.nc')
    zbot = np.array(fc['zbot'][:], np.float64)
    ztop = np.array(fc['ztop'][:], np.float64)
    zsur = np.array(fc['asl'][:], np.float64)
    pc = np.array(fc['zkm_aer_coarse_mo'][:], np.float64)
    pf = np.array(ff['zkm_aer_fine_mo'][:], np.float64)
    wc = (ac[:, I550] / np.maximum(aod[:, I550], 1.0e-6))[:, None]
    frac = to_agl(wc * pc + (1.0 - wc) * pf, zbot, ztop, zsur)

    if lat[0] > lat[-1]:
        lat = lat[::-1]
        aod = aod[:, :, ::-1]
        ssa = ssa[:, :, ::-1]
        asy = asy[:, :, ::-1]
        lwabs = lwabs[:, :, ::-1]
        frac = frac[:, :, ::-1]

    with nc.Dataset(out, 'w') as fo:
        fo.createDimension('month', 12)
        fo.createDimension('wavelength', len(WAVELENGTHS))
        fo.createDimension('lwband', lwabs.shape[1])
        fo.createDimension('layer', zbot.size)
        fo.createDimension('lat', lat.size)
        fo.createDimension('lon', lon.size)
        v = fo.createVariable('month', 'i4', ('month',))
        v.long_name = 'month of the year'
        v[:] = np.arange(1, 13)
        v = fo.createVariable('wavelength', 'f4', ('wavelength',))
        v.long_name = 'SW wavelength'
        v.units = 'nm'
        v[:] = WAVELENGTHS
        v = fo.createVariable('zbot', 'f4', ('layer',))
        v.long_name = 'layer bottom height above the ground'
        v.units = 'm'
        v[:] = zbot
        v = fo.createVariable('ztop', 'f4', ('layer',))
        v.long_name = 'layer top height above the ground'
        v.units = 'm'
        v[:] = ztop
        v = fo.createVariable('lat', 'f4', ('lat',))
        v.units = 'degrees_north'
        v[:] = lat
        v = fo.createVariable('lon', 'f4', ('lon',))
        v.units = 'degrees_east'
        v[:] = lon
        for name, x, ln, dims in (
                ('aod', aod, 'natural aerosol optical depth', 'wavelength'),
                ('ssa', ssa, 'natural aerosol single scattering albedo',
                 'wavelength'),
                ('asy', asy, 'natural aerosol asymmetry factor',
                 'wavelength'),
                ('lwabs', lwabs, 'natural (coarse mode) aerosol LW '
                 'absorption optical depth, RRTMG LW bands', 'lwband'),
                ('frac', frac, 'fraction of the column optical depth in '
                 'the layer', 'layer')):
            v = fo.createVariable(name, 'f4', ('month', dims, 'lat', 'lon'),
                                  zlib=True)
            v.long_name = ln
            v.units = '1'
            v[:] = x.astype(np.float32)
        fo.title = 'MACv2 natural (pre-industrial) background aerosol'
        fo.source = ('MPI-M MACv2 aerosol climatology, March 2018 for_ICON '
                     'set: coarse and pre-industrial fine mode optical '
                     'properties at RRTM wavelengths and vertical profiles '
                     '(ftp://ftp-projects.mpimet.mpg.de/aerocom/climatology/'
                     'MACv2_2018/for_ICON/)')
        fo.references = ('Kinne 2019, Tellus B 71, 1623639, '
                         'doi:10.1080/16000889.2019.1623639; Kinne et al. '
                         '2013, JAMES 5, 704, doi:10.1002/jame.20035; '
                         'Stevens et al. 2017, GMD 10, 433, '
                         'doi:10.5194/gmd-10-433-2017')


if __name__ == '__main__':
    main()
