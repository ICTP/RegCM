!::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
!
!    This file is part of ICTP RegCM.
!
!    Use of this source code is governed by an MIT-style license that can
!    be found in the LICENSE file or at
!
!         https://opensource.org/licenses/MIT.
!
!    ICTP RegCM is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!
!::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

module mod_write

  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_dynparam, only : cmip6_experiment, cmip6_grid, cmip6_model, &
    cmip6_variant, dattyp, dirglob, domname, ds, i_band, i_crm, idynamic, iy, &
    jx, kz, kzm1, pmip4_experiment, pmip4_grid, pmip4_model, pmip4_variant, &
    pthsep, ptop, iproj, mo_ztop, mo_h, mo_a0
  use mod_grid, only : dlat, dlat_bnds, dlon, dlon_bnds, dsigma, mask, msfd, &
    msfx, msfu, msfv, topou, topov, pr0, ps0, sigmaf, sigmah, t0, topogm, &
    ulat, ulat_bnds, ulon, &
    ulon_bnds, vlat, vlat_bnds, vlon, vlon_bnds, xlat, xlat_bnds, xlon, &
    xlon_bnds, z0
  use mod_memutil, only : getmem
  use mod_message, only : die
  use mod_ncstream_types, only : cpd, cpovr, d_10, d_1000, d_four, d_one, &
    d_zero, &
    d_r100, d_two, egrav, ep1, ep2, govcp, govr, lrate, nc_output_stream, &
    ncattribute_string, ncoutstream_params, ncvariable2d_mixed, &
    ncvariable3d_mixed, p00, rcm_time_and_date, rgas, rovcp, rtice, rtwat, &
    rtwat_rtice_r, rwat, tochar10, tzero, wlhs, wlhv, assignment(=), &
    operator(+), operator(-), operator(/=), operator(<), operator(<=), &
    operator(==), operator(>), operator(>=)
  use mod_ncstream, only : outstream_addatt, outstream_addrec, &
    outstream_addvar, outstream_addvaratt, outstream_dispose, &
    outstream_enable, outstream_setup, outstream_writevar
  use mod_nhinterp, only : nhinterp, nhpp, nhw
  use mod_vectutil, only : crs2dot, meandiv
  use mod_stdio, only : stderr
  use mod_wavelet, only : wavelet_denoise
  use mod_zita, only : model_zitaf, model_zitah, md_fmz_h, gzita
  use mod_constants, only : d_half
  implicit none

  private

  real(rkx), pointer, contiguous, dimension(:) :: pcoord
  real(rkx), pointer, contiguous, dimension(:,:) :: ps4, ts4, wtop4, psd0, topod
  real(rkx), pointer, contiguous, dimension(:,:) :: pd4
  real(rkx), pointer, contiguous, dimension(:,:) :: pr, ssr, strd, clt
  real(rkx), pointer, contiguous, dimension(:,:,:) :: q4, qc4, qi4
  real(rkx), pointer, contiguous, dimension(:,:,:) :: t4, u4, v4, z4
  real(rkx), pointer, contiguous, dimension(:,:,:) :: pp4, ww4, tv4, tvd4
  real(rkx), pointer, contiguous, dimension(:,:,:) :: pai4, p4, qs

  public :: ps4, pd4, ts4, q4, t4, u4, v4, pp4, ww4
  public :: qc4, qi4, z4, pr, ssr, strd, clt
  public :: init_output, close_output, dispose_output, newfile, writef
  public :: init_houtput, newhfile, writehf
  public :: init_outpgw, newpgwfile, writepgwf

  type(nc_output_stream), save :: ncout
  integer(ik4) :: nvar3d
  integer(ik4) :: nvar2d
  integer(ik4) :: nvar_bnds   ! number of CF cell-bound coordinate variables
  type(ncvariable2d_mixed), allocatable, save, dimension(:) :: v2dvar_icbc
  type(ncvariable3d_mixed), allocatable, save, dimension(:) :: v3dvar_icbc
  type(ncvariable3d_mixed), allocatable, save, dimension(:) :: v3dvar_bnds
  logical :: qli_present = .false.
  logical, parameter :: do_wavelet_denoise = .true.
  integer, parameter :: ntt = 3

  interface gaussian_filter
    module procedure gaussian_filter2
    module procedure gaussian_filter3
  end interface gaussian_filter

  contains

#include <saturation.inc>

  subroutine init_outpgw(plevs)
    implicit none
    real(rkx), pointer, contiguous, dimension(:), intent(in) :: plevs
    integer :: i, nplevs, ierr

    nplevs = size(plevs)
    call getmem(pcoord,1,nplevs,'mod_write:pcoord')
    pcoord = plevs
    call getmem(ps4,1,jx,1,iy,'mod_write:ps4')
    call getmem(ts4,1,jx,1,iy,'mod_write:ts4')
    call getmem(z4,1,jx,1,iy,1,nplevs,'mod_write:z4')
    call getmem(q4,1,jx,1,iy,1,nplevs,'mod_write:q4')
    call getmem(t4,1,jx,1,iy,1,nplevs,'mod_write:t4')
    call getmem(u4,1,jx,1,iy,1,nplevs,'mod_write:u4')
    call getmem(v4,1,jx,1,iy,1,nplevs,'mod_write:v4')
    if ( idynamic == 3 ) then
      nvar2d = 10
      nvar_bnds = 6
    else
      nvar2d = 8
      nvar_bnds = 4
    end if
    nvar3d = 5
    allocate(v2dvar_icbc(nvar2d), v3dvar_icbc(nvar3d), &
             v3dvar_bnds(nvar_bnds), stat=ierr)
    if ( ierr /= 0 ) then
      write(stderr,*) 'Allocation error in init_output'
      call die('icbc','Allocation error',1)
    end if
    v2dvar_icbc(1)%vname = 'xlon'
    v2dvar_icbc(1)%vunit = 'degrees_east'
    v2dvar_icbc(1)%long_name = 'Longitude on Cross Points'
    v2dvar_icbc(1)%standard_name = 'longitude'
    v2dvar_icbc(2)%vname = 'xlat'
    v2dvar_icbc(2)%vunit = 'degrees_north'
    v2dvar_icbc(2)%long_name = 'Latitude on Cross Points'
    v2dvar_icbc(2)%standard_name = 'latitude'
    v2dvar_icbc(3)%vname = 'mask'
    v2dvar_icbc(3)%vunit = '1'
    v2dvar_icbc(3)%long_name = 'Land Mask'
    v2dvar_icbc(3)%standard_name = 'land_binary_mask'
    v2dvar_icbc(4)%vname = 'topo'
    v2dvar_icbc(4)%vunit = 'm'
    v2dvar_icbc(4)%long_name = 'Surface Model Elevation'
    v2dvar_icbc(4)%standard_name = 'surface_altitude'
    v2dvar_icbc(5)%vname = 'ps'
    v2dvar_icbc(5)%vunit = 'hPa'
    v2dvar_icbc(5)%long_name = 'Surface pressure'
    v2dvar_icbc(5)%standard_name = 'surface_air_pressure'
    v2dvar_icbc(5)%lrecords = .true.
    v2dvar_icbc(6)%vname = 'ts'
    v2dvar_icbc(6)%vunit = 'K'
    v2dvar_icbc(6)%long_name = 'Surface Temperature'
    v2dvar_icbc(6)%standard_name = 'surface_temperature'
    v2dvar_icbc(6)%lrecords = .true.
    v3dvar_icbc(1)%vname = 't'
    v3dvar_icbc(1)%vunit = 'K'
    v3dvar_icbc(1)%long_name = 'Temperature'
    v3dvar_icbc(1)%standard_name = 'air_temperature'
    v3dvar_icbc(1)%lrecords = .true.
    v3dvar_icbc(2)%vname = 'qv'
    v3dvar_icbc(2)%vunit = 'kg kg-1'
    v3dvar_icbc(2)%long_name = 'Water vapor mixing ratio'
    v3dvar_icbc(2)%standard_name = 'humidity_mixing_ratio'
    v3dvar_icbc(2)%lrecords = .true.
    v3dvar_icbc(3)%vname = 'u'
    v3dvar_icbc(3)%vunit = 'm s-1'
    v3dvar_icbc(3)%long_name = 'Zonal component (westerly) of wind'
    v3dvar_icbc(3)%standard_name = 'grid_eastward_wind'
    v3dvar_icbc(3)%lrecords = .true.
    v3dvar_icbc(4)%vname = 'v'
    v3dvar_icbc(4)%vunit = 'm s-1'
    v3dvar_icbc(4)%long_name = 'Meridional component (southerly) of wind'
    v3dvar_icbc(4)%standard_name = 'grid_northward_wind'
    v3dvar_icbc(4)%lrecords = .true.
    v3dvar_icbc(5)%vname = 'z'
    v3dvar_icbc(5)%vunit = 'm'
    v3dvar_icbc(5)%long_name = 'Geopotential Height'
    v3dvar_icbc(5)%standard_name = 'geopotential_height'
    v3dvar_icbc(5)%lrecords = .true.
    if ( idynamic == 3 ) then
      v2dvar_icbc(7)%vname = 'ulon'
      v2dvar_icbc(7)%vunit = 'degrees_east'
      v2dvar_icbc(7)%long_name = 'Longitude on U Points'
      v2dvar_icbc(7)%standard_name = 'longitude'
      v2dvar_icbc(8)%vname = 'ulat'
      v2dvar_icbc(8)%vunit = 'degrees_north'
      v2dvar_icbc(8)%long_name = 'Latitude on U Points'
      v2dvar_icbc(8)%standard_name = 'latitude'
      v2dvar_icbc(9)%vname = 'vlon'
      v2dvar_icbc(9)%vunit = 'degrees_east'
      v2dvar_icbc(9)%long_name = 'Longitude on V Points'
      v2dvar_icbc(9)%standard_name = 'longitude'
      v2dvar_icbc(10)%vname = 'vlat'
      v2dvar_icbc(10)%vunit = 'degrees_north'
      v2dvar_icbc(10)%long_name = 'Latitude on V Points'
      v2dvar_icbc(10)%standard_name = 'latitude'
    else
      v2dvar_icbc(7)%vname = 'dlon'
      v2dvar_icbc(7)%vunit = 'degrees_east'
      v2dvar_icbc(7)%long_name = 'Longitude on Dot Points'
      v2dvar_icbc(7)%standard_name = 'longitude'
      v2dvar_icbc(8)%vname = 'dlat'
      v2dvar_icbc(8)%vunit = 'degrees_north'
      v2dvar_icbc(8)%long_name = 'Latitude on Dot Points'
      v2dvar_icbc(8)%standard_name = 'latitude'
    end if
    ! ---- CF cell-boundary coordinate variables (nv=4, jx, iy) ----
    v3dvar_bnds(1)%vname = 'xlon_bnds'
    v3dvar_bnds(1)%vunit = 'degrees_east'
    v3dvar_bnds(1)%long_name = 'Cell corner longitudes on Cross Points'
    v3dvar_bnds(1)%standard_name = 'longitude'
    v3dvar_bnds(1)%axis = 'nxy'
    v3dvar_bnds(2)%vname = 'xlat_bnds'
    v3dvar_bnds(2)%vunit = 'degrees_north'
    v3dvar_bnds(2)%long_name = 'Cell corner latitudes on Cross Points'
    v3dvar_bnds(2)%standard_name = 'latitude'
    v3dvar_bnds(2)%axis = 'nxy'
    if ( idynamic == 3 ) then
      v3dvar_bnds(3)%vname = 'ulon_bnds'
      v3dvar_bnds(3)%vunit = 'degrees_east'
      v3dvar_bnds(3)%long_name = 'Cell corner longitudes on U Points'
      v3dvar_bnds(3)%standard_name = 'longitude'
      v3dvar_bnds(3)%axis = 'nxy'
      v3dvar_bnds(4)%vname = 'ulat_bnds'
      v3dvar_bnds(4)%vunit = 'degrees_north'
      v3dvar_bnds(4)%long_name = 'Cell corner latitudes on U Points'
      v3dvar_bnds(4)%standard_name = 'latitude'
      v3dvar_bnds(4)%axis = 'nxy'
      v3dvar_bnds(5)%vname = 'vlon_bnds'
      v3dvar_bnds(5)%vunit = 'degrees_east'
      v3dvar_bnds(5)%long_name = 'Cell corner longitudes on V Points'
      v3dvar_bnds(5)%standard_name = 'longitude'
      v3dvar_bnds(5)%axis = 'nxy'
      v3dvar_bnds(6)%vname = 'vlat_bnds'
      v3dvar_bnds(6)%vunit = 'degrees_north'
      v3dvar_bnds(6)%long_name = 'Cell corner latitudes on V Points'
      v3dvar_bnds(6)%standard_name = 'latitude'
      v3dvar_bnds(6)%axis = 'nxy'
    else
      v3dvar_bnds(3)%vname = 'dlon_bnds'
      v3dvar_bnds(3)%vunit = 'degrees_east'
      v3dvar_bnds(3)%long_name = 'Cell corner longitudes on Dot Points'
      v3dvar_bnds(3)%standard_name = 'longitude'
      v3dvar_bnds(3)%axis = 'nxy'
      v3dvar_bnds(4)%vname = 'dlat_bnds'
      v3dvar_bnds(4)%vunit = 'degrees_north'
      v3dvar_bnds(4)%long_name = 'Cell corner latitudes on Dot Points'
      v3dvar_bnds(4)%standard_name = 'latitude'
      v3dvar_bnds(4)%axis = 'nxy'
    end if
    do i = 1, nvar_bnds
      v3dvar_bnds(i)%j1 = -1
      v3dvar_bnds(i)%j2 = -1
      v3dvar_bnds(i)%i1 = -1
      v3dvar_bnds(i)%i2 = -1
      v3dvar_bnds(i)%k1 = -1
      v3dvar_bnds(i)%k2 = -1
    end do
  end subroutine init_outpgw

  subroutine init_houtput
    implicit none
    integer(ik4) :: i, ierr
    call getmem(pr,1,jx,1,iy,'mod_write:pr')
    call getmem(ssr,1,jx,1,iy,'mod_write:ssr')
    call getmem(strd,1,jx,1,iy,'mod_write:strd')
    call getmem(clt,1,jx,1,iy,'mod_write:clt')
    nvar2d = 8
    nvar_bnds = 2
    allocate(v2dvar_icbc(nvar2d), stat=ierr)
    allocate(v3dvar_bnds(nvar_bnds), stat=ierr)
    if ( ierr /= 0 ) then
      write(stderr,*) 'Allocation error in init_houtput'
      call die('icbc','Allocation error',1)
    end if
    v2dvar_icbc(1)%vname = 'xlon'
    v2dvar_icbc(1)%vunit = 'degrees_east'
    v2dvar_icbc(1)%long_name = 'Longitude on Cross Points'
    v2dvar_icbc(1)%standard_name = 'longitude'
    v2dvar_icbc(2)%vname = 'xlat'
    v2dvar_icbc(2)%vunit = 'degrees_north'
    v2dvar_icbc(2)%long_name = 'Latitude on Cross Points'
    v2dvar_icbc(2)%standard_name = 'latitude'
    v2dvar_icbc(3)%vname = 'mask'
    v2dvar_icbc(3)%vunit = '1'
    v2dvar_icbc(3)%long_name = 'Land Mask'
    v2dvar_icbc(3)%standard_name = 'land_binary_mask'
    v2dvar_icbc(4)%vname = 'topo'
    v2dvar_icbc(4)%vunit = 'm'
    v2dvar_icbc(4)%long_name = 'Surface Model Elevation'
    v2dvar_icbc(4)%standard_name = 'surface_altitude'
    v2dvar_icbc(5)%vname = 'pr'
    v2dvar_icbc(5)%vunit = 'kg m-2 s-1'
    v2dvar_icbc(5)%long_name = 'Precipitation flux'
    v2dvar_icbc(5)%standard_name = 'precipitation_flux'
    v2dvar_icbc(5)%lrecords = .true.
    v2dvar_icbc(6)%vname = 'ssr'
    v2dvar_icbc(6)%vunit = 'W m-2'
    v2dvar_icbc(6)%long_name = 'Surface Downwelling Shortwave Flux'
    v2dvar_icbc(6)%standard_name = 'surface_downwelling_shortwave_flux_in_air'
    v2dvar_icbc(6)%lrecords = .true.
    v2dvar_icbc(7)%vname = 'strd'
    v2dvar_icbc(7)%vunit = 'W m-2'
    v2dvar_icbc(7)%long_name = 'Surface Downwelling Longwave Flux'
    v2dvar_icbc(7)%standard_name = 'surface_downwelling_longwave_flux_in_air'
    v2dvar_icbc(7)%lrecords = .true.
    v2dvar_icbc(8)%vname = 'clt'
    v2dvar_icbc(8)%vunit = '1'
    v2dvar_icbc(8)%long_name = 'Total Cloud Fraction'
    v2dvar_icbc(8)%standard_name = 'cloud_area_fraction'
    v2dvar_icbc(8)%lrecords = .true.
    v3dvar_bnds(1)%vname = 'xlon_bnds'
    v3dvar_bnds(1)%vunit = 'degrees_east'
    v3dvar_bnds(1)%long_name = 'Cell corner longitudes on Cross Points'
    v3dvar_bnds(1)%standard_name = 'longitude'
    v3dvar_bnds(1)%axis = 'nxy'
    v3dvar_bnds(2)%vname = 'xlat_bnds'
    v3dvar_bnds(2)%vunit = 'degrees_north'
    v3dvar_bnds(2)%long_name = 'Cell corner latitudes on Cross Points'
    v3dvar_bnds(2)%standard_name = 'latitude'
    v3dvar_bnds(2)%axis = 'nxy'
    do i = 1, nvar_bnds
      v3dvar_bnds(i)%j1 = -1
      v3dvar_bnds(i)%j2 = -1
      v3dvar_bnds(i)%i1 = -1
      v3dvar_bnds(i)%i2 = -1
      v3dvar_bnds(i)%k1 = -1
      v3dvar_bnds(i)%k2 = -1
    end do
  end subroutine init_houtput

  subroutine init_output
    implicit none
    integer(ik4) :: ierr, i3i, i
    if ( dattyp == 'FNEST' .or. dattyp == 'IFSXX' ) then
      qli_present = .true.
    else
      qli_present = .false.
    end if
    call getmem(ps4,1,jx,1,iy,'mod_write:ps4')
    call getmem(ts4,1,jx,1,iy,'mod_write:ts4')
    call getmem(q4,1,jx,1,iy,1,kz,'mod_write:q4')
    if ( qli_present ) then
      call getmem(qc4,1,jx,1,iy,1,kz,'mod_write:qc4')
      call getmem(qi4,1,jx,1,iy,1,kz,'mod_write:qi4')
    end if
    call getmem(t4,1,jx,1,iy,1,kz,'mod_write:t4')
    call getmem(u4,1,jx,1,iy,1,kz,'mod_write:u4')
    call getmem(v4,1,jx,1,iy,1,kz,'mod_write:v4')
    if ( idynamic == 1 ) then
      nvar2d = 8
      nvar3d = 4
      nvar_bnds = 4
      call getmem(pd4,1,jx,1,iy,'mod_write:pd4')
    else if ( idynamic == 2 ) then
      nvar2d = 11
      nvar3d = 8
      nvar_bnds = 4
      call getmem(pd4,1,jx,1,iy,'mod_write:pd4')
      call getmem(wtop4,1,jx,1,iy,'mod_write:wtop4')
      call getmem(psd0,1,jx,1,iy,'mod_write:psd0')
      call getmem(topod,1,jx,1,iy,'mod_write:topod')
      call getmem(pp4,1,jx,1,iy,1,kz,'mod_write:pp4')
      call getmem(ww4,1,jx,1,iy,1,kz,'mod_write:ww4')
      call getmem(tv4,1,jx,1,iy,1,kz,'mod_write:tv4')
      call getmem(tvd4,1,jx,1,iy,1,kz,'mod_write:tvd4')
    else if ( idynamic == 3 ) then
      nvar2d = 10
      nvar3d = 6
      nvar_bnds = 6
      call getmem(pai4,1,jx,1,iy,1,kz,'mod_write:pai4')
      call getmem(ww4,1,jx,1,iy,1,kz,'mod_write:ww4')
      call getmem(p4,1,jx,1,iy,1,kz,'mod_write:p4')
      call getmem(qs,1,jx,1,iy,1,kz,'mod_write:qs')
    end if
    if ( qli_present ) then
      nvar3d = nvar3d + 2
    end if
    allocate(v2dvar_icbc(nvar2d), v3dvar_icbc(nvar3d), &
             v3dvar_bnds(nvar_bnds), stat=ierr)
    if ( ierr /= 0 ) then
      write(stderr,*) 'Allocation error in init_output'
      call die('icbc','Allocation error',1)
    end if
    v2dvar_icbc(1)%vname = 'xlon'
    v2dvar_icbc(1)%vunit = 'degrees_east'
    v2dvar_icbc(1)%long_name = 'Longitude on Cross Points'
    v2dvar_icbc(1)%standard_name = 'longitude'
    v2dvar_icbc(2)%vname = 'xlat'
    v2dvar_icbc(2)%vunit = 'degrees_north'
    v2dvar_icbc(2)%long_name = 'Latitude on Cross Points'
    v2dvar_icbc(2)%standard_name = 'latitude'
    v2dvar_icbc(3)%vname = 'mask'
    v2dvar_icbc(3)%vunit = '1'
    v2dvar_icbc(3)%long_name = 'Land Mask'
    v2dvar_icbc(3)%standard_name = 'land_binary_mask'
    v2dvar_icbc(4)%vname = 'topo'
    v2dvar_icbc(4)%vunit = 'm'
    v2dvar_icbc(4)%long_name = 'Surface Model Elevation'
    v2dvar_icbc(4)%standard_name = 'surface_altitude'
    v2dvar_icbc(5)%vname = 'ps'
    v2dvar_icbc(5)%vunit = 'hPa'
    v2dvar_icbc(5)%long_name = 'Surface pressure'
    v2dvar_icbc(5)%standard_name = 'surface_air_pressure'
    v2dvar_icbc(5)%lrecords = .true.
    v2dvar_icbc(6)%vname = 'ts'
    v2dvar_icbc(6)%vunit = 'K'
    v2dvar_icbc(6)%long_name = 'Surface Temperature'
    v2dvar_icbc(6)%standard_name = 'surface_temperature'
    v2dvar_icbc(6)%lrecords = .true.
    v3dvar_icbc(1)%vname = 't'
    v3dvar_icbc(1)%vunit = 'K'
    v3dvar_icbc(1)%long_name = 'Temperature'
    v3dvar_icbc(1)%standard_name = 'air_temperature'
    v3dvar_icbc(1)%lrecords = .true.
    v3dvar_icbc(2)%vname = 'qv'
    v3dvar_icbc(2)%vunit = 'kg kg-1'
    v3dvar_icbc(2)%long_name = 'Water vapor mixing ratio'
    v3dvar_icbc(2)%standard_name = 'humidity_mixing_ratio'
    v3dvar_icbc(2)%lrecords = .true.
    v3dvar_icbc(3)%vname = 'u'
    v3dvar_icbc(3)%vunit = 'm s-1'
    v3dvar_icbc(3)%long_name = 'Zonal component (westerly) of wind'
    v3dvar_icbc(3)%standard_name = 'grid_eastward_wind'
    v3dvar_icbc(3)%lrecords = .true.
    v3dvar_icbc(4)%vname = 'v'
    v3dvar_icbc(4)%vunit = 'm s-1'
    v3dvar_icbc(4)%long_name = 'Meridional component (southerly) of wind'
    v3dvar_icbc(4)%standard_name = 'grid_northward_wind'
    v3dvar_icbc(4)%lrecords = .true.
    if ( qli_present ) then
      v3dvar_icbc(5)%vname = 'qc'
      v3dvar_icbc(5)%vunit = 'kg kg-1'
      v3dvar_icbc(5)%long_name = 'Mass Fraction of Cloud Liquid Water'
      v3dvar_icbc(5)%standard_name = &
                   'mass_fraction_of_cloud_liquid_water_in_air'
      v3dvar_icbc(5)%lrecords = .true.
      v3dvar_icbc(6)%vname = 'qi'
      v3dvar_icbc(6)%vunit = 'kg kg-1'
      v3dvar_icbc(6)%long_name = 'Mass Fraction of Cloud Ice'
      v3dvar_icbc(6)%standard_name = 'mass_fraction_of_cloud_ice_in_air'
      v3dvar_icbc(6)%lrecords = .true.
      i3i = 7
    else
      i3i = 5
    end if
    if ( idynamic == 2 ) then
      v2dvar_icbc(9)%vname = 'wtop'
      v2dvar_icbc(9)%vunit = 'm s-1'
      v2dvar_icbc(9)%long_name = 'Model top vertical velocity'
      v2dvar_icbc(9)%standard_name = 'upward_air_velocity'
      v2dvar_icbc(9)%lrecords = .true.
      v2dvar_icbc(10)%vname = 'xmap'
      v2dvar_icbc(10)%vunit = '1'
      v2dvar_icbc(10)%long_name = 'Map Factor on Cross Points'
      v2dvar_icbc(10)%standard_name = 'map_factor'
      v2dvar_icbc(10)%lrecords = .false.
      v2dvar_icbc(11)%vname = 'ps0'
      v2dvar_icbc(11)%vunit = 'Pa'
      v2dvar_icbc(11)%long_name = 'Surface Reference pressure'
      v2dvar_icbc(11)%standard_name = 'air_presure'
      v2dvar_icbc(11)%lrecords = .false.
      v3dvar_icbc(i3i)%vname = 'p0'
      v3dvar_icbc(i3i)%vunit = 'Pa'
      v3dvar_icbc(i3i)%long_name = 'Reference atmospheric pressure'
      v3dvar_icbc(i3i)%standard_name = 'air_pressure'
      v3dvar_icbc(i3i)%lrecords = .false.
      v3dvar_icbc(i3i+1)%vname = 't0'
      v3dvar_icbc(i3i+1)%vunit = 'K'
      v3dvar_icbc(i3i+1)%long_name = 'Reference atmospheric temperature'
      v3dvar_icbc(i3i+1)%standard_name = 'air_temperature'
      v3dvar_icbc(i3i+1)%lrecords = .false.
      v3dvar_icbc(i3i+2)%vname = 'w'
      v3dvar_icbc(i3i+2)%vunit = 'm s-1'
      v3dvar_icbc(i3i+2)%long_name = 'Vertical wind'
      v3dvar_icbc(i3i+2)%standard_name = 'upward_air_velocity'
      v3dvar_icbc(i3i+2)%lrecords = .true.
      v3dvar_icbc(i3i+3)%vname = 'pp'
      v3dvar_icbc(i3i+3)%vunit = 'Pa'
      v3dvar_icbc(i3i+3)%long_name = 'Pressure perturbation'
      v3dvar_icbc(i3i+3)%standard_name = &
        'difference_of_air_pressure_from_model_reference'
      v3dvar_icbc(i3i+3)%lrecords = .true.
    end if
    if ( idynamic == 3 ) then
      v3dvar_icbc(i3i)%vname = 'pai'
      v3dvar_icbc(i3i)%vunit = '1'
      v3dvar_icbc(i3i)%long_name = 'Exner Function'
      v3dvar_icbc(i3i)%standard_name = 'dimensionless_exner_function'
      v3dvar_icbc(i3i)%lrecords = .true.
      v3dvar_icbc(i3i+1)%vname = 'w'
      v3dvar_icbc(i3i+1)%vunit = 'm s-1'
      v3dvar_icbc(i3i+1)%long_name = &
        'Hydrostatic vertical wind at the layer bottom interface'
      v3dvar_icbc(i3i+1)%standard_name = 'upward_air_velocity'
      v3dvar_icbc(i3i+1)%lrecords = .true.
      v2dvar_icbc(7)%vname = 'ulon'
      v2dvar_icbc(7)%vunit = 'degrees_east'
      v2dvar_icbc(7)%long_name = 'Longitude on U Points'
      v2dvar_icbc(7)%standard_name = 'longitude'
      v2dvar_icbc(8)%vname = 'ulat'
      v2dvar_icbc(8)%vunit = 'degrees_north'
      v2dvar_icbc(8)%long_name = 'Latitude on U Points'
      v2dvar_icbc(8)%standard_name = 'latitude'
      v2dvar_icbc(9)%vname = 'vlon'
      v2dvar_icbc(9)%vunit = 'degrees_east'
      v2dvar_icbc(9)%long_name = 'Longitude on V Points'
      v2dvar_icbc(9)%standard_name = 'longitude'
      v2dvar_icbc(10)%vname = 'vlat'
      v2dvar_icbc(10)%vunit = 'degrees_north'
      v2dvar_icbc(10)%long_name = 'Latitude on V Points'
      v2dvar_icbc(10)%standard_name = 'latitude'
    else
      v2dvar_icbc(7)%vname = 'dlon'
      v2dvar_icbc(7)%vunit = 'degrees_east'
      v2dvar_icbc(7)%long_name = 'Longitude on Dot Points'
      v2dvar_icbc(7)%standard_name = 'longitude'
      v2dvar_icbc(8)%vname = 'dlat'
      v2dvar_icbc(8)%vunit = 'degrees_north'
      v2dvar_icbc(8)%long_name = 'Latitude on Dot Points'
      v2dvar_icbc(8)%standard_name = 'latitude'
    end if
    if ( idynamic == 2 ) then
      call crs2dot(psd0,ps0,jx,iy,i_band,i_crm)
      call crs2dot(topod,topogm,jx,iy,i_band,i_crm)
    end if

    ! ---- CF cell-boundary coordinate variables (nv=4, jx, iy) ----
    v3dvar_bnds(1)%vname = 'xlon_bnds'
    v3dvar_bnds(1)%vunit = 'degrees_east'
    v3dvar_bnds(1)%long_name = 'Cell corner longitudes on Cross Points'
    v3dvar_bnds(1)%standard_name = 'longitude'
    v3dvar_bnds(1)%axis = 'nxy'
    v3dvar_bnds(2)%vname = 'xlat_bnds'
    v3dvar_bnds(2)%vunit = 'degrees_north'
    v3dvar_bnds(2)%long_name = 'Cell corner latitudes on Cross Points'
    v3dvar_bnds(2)%standard_name = 'latitude'
    v3dvar_bnds(2)%axis = 'nxy'
    if ( idynamic == 3 ) then
      v3dvar_bnds(3)%vname = 'ulon_bnds'
      v3dvar_bnds(3)%vunit = 'degrees_east'
      v3dvar_bnds(3)%long_name = 'Cell corner longitudes on U Points'
      v3dvar_bnds(3)%standard_name = 'longitude'
      v3dvar_bnds(3)%axis = 'nxy'
      v3dvar_bnds(4)%vname = 'ulat_bnds'
      v3dvar_bnds(4)%vunit = 'degrees_north'
      v3dvar_bnds(4)%long_name = 'Cell corner latitudes on U Points'
      v3dvar_bnds(4)%standard_name = 'latitude'
      v3dvar_bnds(4)%axis = 'nxy'
      v3dvar_bnds(5)%vname = 'vlon_bnds'
      v3dvar_bnds(5)%vunit = 'degrees_east'
      v3dvar_bnds(5)%long_name = 'Cell corner longitudes on V Points'
      v3dvar_bnds(5)%standard_name = 'longitude'
      v3dvar_bnds(5)%axis = 'nxy'
      v3dvar_bnds(6)%vname = 'vlat_bnds'
      v3dvar_bnds(6)%vunit = 'degrees_north'
      v3dvar_bnds(6)%long_name = 'Cell corner latitudes on V Points'
      v3dvar_bnds(6)%standard_name = 'latitude'
      v3dvar_bnds(6)%axis = 'nxy'
    else
      v3dvar_bnds(3)%vname = 'dlon_bnds'
      v3dvar_bnds(3)%vunit = 'degrees_east'
      v3dvar_bnds(3)%long_name = 'Cell corner longitudes on Dot Points'
      v3dvar_bnds(3)%standard_name = 'longitude'
      v3dvar_bnds(3)%axis = 'nxy'
      v3dvar_bnds(4)%vname = 'dlat_bnds'
      v3dvar_bnds(4)%vunit = 'degrees_north'
      v3dvar_bnds(4)%long_name = 'Cell corner latitudes on Dot Points'
      v3dvar_bnds(4)%standard_name = 'latitude'
      v3dvar_bnds(4)%axis = 'nxy'
    end if
    do i = 1, nvar_bnds
      v3dvar_bnds(i)%j1 = -1
      v3dvar_bnds(i)%j2 = -1
      v3dvar_bnds(i)%i1 = -1
      v3dvar_bnds(i)%i2 = -1
      v3dvar_bnds(i)%k1 = -1
      v3dvar_bnds(i)%k2 = -1
    end do
  end subroutine init_output

  subroutine close_output
    implicit none
    call outstream_dispose(ncout)
  end subroutine close_output

  subroutine dispose_output
    implicit none
    if ( allocated(v2dvar_icbc) ) deallocate(v2dvar_icbc)
    if ( allocated(v3dvar_icbc) ) deallocate(v3dvar_icbc)
    if ( allocated(v3dvar_bnds) ) deallocate(v3dvar_bnds)
  end subroutine dispose_output

  subroutine newhfile(idate1)
    implicit none
    type(rcm_time_and_date), intent(in) :: idate1

    type(ncoutstream_params) :: opar
    integer(ik4) :: ivar
    character(len=256) :: ofname

    call outstream_dispose(ncout)
    write (ofname,'(a,a,a,a,a,a)') trim(dirglob), pthsep, &
      trim(domname), '_SFBC.', trim(tochar10(idate1)), '.nc'
    opar%fname = ofname
    opar%pname = 'clmbc'
    opar%zero_date = idate1
    opar%l_bound = .true.
    call outstream_setup(ncout,opar)
    call outstream_addatt(ncout,ncattribute_string('global_atm_source','ERA5'))
    v2dvar_icbc(1)%rval => xlon
    v2dvar_icbc(2)%rval => xlat
    v2dvar_icbc(3)%rval => mask
    v2dvar_icbc(4)%rval => topogm
    v2dvar_icbc(5)%rval => pr
    v2dvar_icbc(6)%rval => ssr
    v2dvar_icbc(7)%rval => strd
    v2dvar_icbc(8)%rval => clt
    v3dvar_bnds(1)%rval => xlon_bnds
    v3dvar_bnds(2)%rval => xlat_bnds
    do ivar = 1, nvar2d
      call outstream_addvar(ncout,v2dvar_icbc(ivar))
    end do
    do ivar = 1, nvar_bnds
      call outstream_addvar(ncout,v3dvar_bnds(ivar))
    end do
    call outstream_addvaratt(ncout,v2dvar_icbc(1), &
      ncattribute_string('bounds','xlon_bnds'))
    call outstream_addvaratt(ncout,v2dvar_icbc(2), &
      ncattribute_string('bounds','xlat_bnds'))
    call outstream_enable(ncout,sigmah)
    do ivar = 1, 4
      call outstream_writevar(ncout,v2dvar_icbc(ivar))
    end do
    do ivar = 1, nvar_bnds
      call outstream_writevar(ncout,v3dvar_bnds(ivar))
    end do
  end subroutine newhfile

  subroutine newpgwfile(idate1)
    implicit none
    type(rcm_time_and_date), intent(in) :: idate1
    type(ncoutstream_params) :: opar
    integer(ik4) :: ivar
    character(len=256) :: ofname

    call outstream_dispose(ncout)
    write (ofname,'(a,a,a,a)') trim(dirglob), pthsep, &
      trim(domname), '_PGWBC.nc'

    opar%pname = 'PGWBC'
    opar%fname = ofname
    opar%zero_date = idate1
    opar%l_bound = .true.
    opar%l_plev = .true.
    call outstream_setup(ncout,opar)

    v2dvar_icbc(1)%rval => xlon
    v2dvar_icbc(2)%rval => xlat
    v2dvar_icbc(3)%rval => mask
    v2dvar_icbc(4)%rval => topogm
    v2dvar_icbc(5)%rval => ps4
    v2dvar_icbc(6)%rval => ts4
    v3dvar_icbc(1)%rval => t4
    v3dvar_icbc(2)%rval => q4
    v3dvar_icbc(3)%rval => u4
    v3dvar_icbc(4)%rval => v4
    v3dvar_icbc(5)%rval => z4
    v3dvar_bnds(1)%rval => xlon_bnds
    v3dvar_bnds(2)%rval => xlat_bnds
    if ( idynamic == 3 ) then
      v2dvar_icbc(7)%rval => ulon
      v2dvar_icbc(8)%rval => ulat
      v2dvar_icbc(9)%rval => vlon
      v2dvar_icbc(10)%rval => vlat
      v3dvar_bnds(3)%rval => ulon_bnds
      v3dvar_bnds(4)%rval => ulat_bnds
      v3dvar_bnds(5)%rval => vlon_bnds
      v3dvar_bnds(6)%rval => vlat_bnds
    else
      v2dvar_icbc(7)%rval => dlon
      v2dvar_icbc(8)%rval => dlat
      v3dvar_bnds(3)%rval => dlon_bnds
      v3dvar_bnds(4)%rval => dlat_bnds
    end if
    do ivar = 1, nvar2d
      call outstream_addvar(ncout,v2dvar_icbc(ivar))
    end do
    do ivar = 1, nvar3d
      call outstream_addvar(ncout,v3dvar_icbc(ivar))
    end do
    do ivar = 1, nvar_bnds
      call outstream_addvar(ncout,v3dvar_bnds(ivar))
    end do
    call outstream_addvaratt(ncout,v2dvar_icbc(1), &
      ncattribute_string('bounds','xlon_bnds'))
    call outstream_addvaratt(ncout,v2dvar_icbc(2), &
      ncattribute_string('bounds','xlat_bnds'))
    if ( idynamic == 3 ) then
      call outstream_addvaratt(ncout,v2dvar_icbc(7), &
        ncattribute_string('bounds','ulon_bnds'))
      call outstream_addvaratt(ncout,v2dvar_icbc(8), &
        ncattribute_string('bounds','ulat_bnds'))
      call outstream_addvaratt(ncout,v2dvar_icbc(9), &
        ncattribute_string('bounds','vlon_bnds'))
      call outstream_addvaratt(ncout,v2dvar_icbc(10), &
        ncattribute_string('bounds','vlat_bnds'))
    else
      call outstream_addvaratt(ncout,v2dvar_icbc(7), &
        ncattribute_string('bounds','dlon_bnds'))
      call outstream_addvaratt(ncout,v2dvar_icbc(8), &
        ncattribute_string('bounds','dlat_bnds'))
    end if
    call outstream_enable(ncout,pcoord)
    do ivar = 1, nvar2d
      if ( .not. v2dvar_icbc(ivar)%lrecords ) then
        call outstream_writevar(ncout,v2dvar_icbc(ivar))
      end if
    end do
    do ivar = 1, nvar_bnds
      call outstream_writevar(ncout,v3dvar_bnds(ivar))
    end do
  end subroutine newpgwfile

  subroutine newfile(idate1)
    implicit none
    type(rcm_time_and_date), intent(in) :: idate1

    type(ncoutstream_params) :: opar
    integer(ik4) :: ivar, i3i
    character(len=256) :: ofname

    call outstream_dispose(ncout)
    write (ofname,'(a,a,a,a,a,a,a)') trim(dirglob), pthsep, &
      trim(domname), '_ICBC', '.', trim(tochar10(idate1)), '.nc'

    opar%pname = 'icbc'
    opar%fname = ofname
    opar%zero_date = idate1
    opar%l_bound = .true.
    call outstream_setup(ncout,opar)

    call outstream_addatt(ncout, &
                 ncattribute_string('global_atm_source',dattyp))
    if ( dattyp == 'CMIP6' ) then
      call outstream_addatt(ncout, &
        ncattribute_string('cmip6_model', &
            trim(cmip6_model)//'_'//trim(cmip6_experiment)//'_'// &
            trim(cmip6_variant)//'_'//trim(cmip6_grid)))
    else if ( dattyp == 'PMIP4' ) then
      call outstream_addatt(ncout, &
        ncattribute_string('pmip4_model', &
            trim(pmip4_model)//'_'//trim(pmip4_experiment)//'_'// &
            trim(pmip4_variant)//'_'//trim(pmip4_grid)))
    end if
    v2dvar_icbc(1)%rval => xlon
    v2dvar_icbc(2)%rval => xlat
    v2dvar_icbc(3)%rval => mask
    v2dvar_icbc(4)%rval => topogm
    v2dvar_icbc(5)%rval => ps4
    v2dvar_icbc(6)%rval => ts4
    v3dvar_icbc(1)%rval => t4
    v3dvar_icbc(2)%rval => q4
    v3dvar_icbc(3)%rval => u4
    v3dvar_icbc(4)%rval => v4
    if ( qli_present ) then
      v3dvar_icbc(5)%rval => qc4
      v3dvar_icbc(6)%rval => qi4
      i3i = 7
    else
      i3i = 5
    end if
    if ( idynamic == 2 ) then
      v2dvar_icbc(9)%rval => wtop4
      v2dvar_icbc(10)%rval => msfx
      v2dvar_icbc(11)%rval => ps0
      v3dvar_icbc(i3i)%rval => pr0
      v3dvar_icbc(i3i+1)%rval => t0
      v3dvar_icbc(i3i+2)%rval => ww4
      v3dvar_icbc(i3i+3)%rval => pp4
    end if
    if ( idynamic == 3 ) then
      v3dvar_icbc(i3i)%rval => pai4
      v3dvar_icbc(i3i+1)%rval => ww4
      v2dvar_icbc(7)%rval => ulon
      v2dvar_icbc(8)%rval => ulat
      v2dvar_icbc(9)%rval => vlon
      v2dvar_icbc(10)%rval => vlat
    else
      v2dvar_icbc(7)%rval => dlon
      v2dvar_icbc(8)%rval => dlat
    end if
    ! Assign bound data pointers
    v3dvar_bnds(1)%rval => xlon_bnds
    v3dvar_bnds(2)%rval => xlat_bnds
    if ( idynamic == 3 ) then
      v3dvar_bnds(3)%rval => ulon_bnds
      v3dvar_bnds(4)%rval => ulat_bnds
      v3dvar_bnds(5)%rval => vlon_bnds
      v3dvar_bnds(6)%rval => vlat_bnds
    else
      v3dvar_bnds(3)%rval => dlon_bnds
      v3dvar_bnds(4)%rval => dlat_bnds
    end if
    do ivar = 1, nvar2d
      call outstream_addvar(ncout,v2dvar_icbc(ivar))
    end do
    do ivar = 1, nvar3d
      call outstream_addvar(ncout,v3dvar_icbc(ivar))
    end do
    do ivar = 1, nvar_bnds
      call outstream_addvar(ncout,v3dvar_bnds(ivar))
    end do
    ! CF 'bounds' attributes on centre-point coordinate variables
    call outstream_addvaratt(ncout,v2dvar_icbc(1), &
      ncattribute_string('bounds','xlon_bnds'))
    call outstream_addvaratt(ncout,v2dvar_icbc(2), &
      ncattribute_string('bounds','xlat_bnds'))
    if ( idynamic == 3 ) then
      call outstream_addvaratt(ncout,v2dvar_icbc(7), &
        ncattribute_string('bounds','ulon_bnds'))
      call outstream_addvaratt(ncout,v2dvar_icbc(8), &
        ncattribute_string('bounds','ulat_bnds'))
      call outstream_addvaratt(ncout,v2dvar_icbc(9), &
        ncattribute_string('bounds','vlon_bnds'))
      call outstream_addvaratt(ncout,v2dvar_icbc(10), &
        ncattribute_string('bounds','vlat_bnds'))
    else
      call outstream_addvaratt(ncout,v2dvar_icbc(7), &
        ncattribute_string('bounds','dlon_bnds'))
      call outstream_addvaratt(ncout,v2dvar_icbc(8), &
        ncattribute_string('bounds','dlat_bnds'))
    end if
    call outstream_enable(ncout,sigmah)
    do ivar = 1, nvar2d
      if ( .not. v2dvar_icbc(ivar)%lrecords ) then
        call outstream_writevar(ncout,v2dvar_icbc(ivar))
      end if
    end do
    do ivar = 1, nvar_bnds
      call outstream_writevar(ncout,v3dvar_bnds(ivar))
    end do
    if ( idynamic == 2 ) then
      do ivar = 1, nvar3d
        if ( .not. v3dvar_icbc(ivar)%lrecords ) then
          call outstream_writevar(ncout,v3dvar_icbc(ivar))
        end if
      end do
    end if
  end subroutine newfile

  subroutine writehf(idate)
    implicit none
    type(rcm_time_and_date), intent(in) :: idate
    integer(ik4) :: ivar

    call outstream_addrec(ncout,idate)
    do ivar = 5, nvar2d
      call outstream_writevar(ncout,v2dvar_icbc(ivar))
    end do
  end subroutine writehf

  subroutine writepgwf(idate)
    implicit none
    type(rcm_time_and_date), intent(in) :: idate
    integer(ik4) :: ivar
    call outstream_addrec(ncout,idate)
    do ivar = 1, nvar2d
      if ( v2dvar_icbc(ivar)%lrecords ) then
        call outstream_writevar(ncout,v2dvar_icbc(ivar))
      end if
    end do
    do ivar = 1, nvar3d
      call outstream_writevar(ncout,v3dvar_icbc(ivar))
    end do
  end subroutine writepgwf

  subroutine writef(idate)
    implicit none
    type(rcm_time_and_date), intent(in) :: idate
    integer(ik4) :: ivar, k
    real(rkx) :: dx
    real(rkx), dimension(kz) :: xk

    if ( idynamic == 1 ) then
      ps4 = (ps4+ptop)*d_10
    end if

    if ( idynamic == 2 ) then
      dx = ds * d_1000
      call meandiv(u4,v4,pd4,msfd,sigmah,dsigma,jx,iy,kz,dx,jx-1,iy-1)
      tv4 = t4 * (d_one + ep1 * q4)
      do k = 1, kz
        call crs2dot(tvd4(:,:,k),tv4(:,:,k),jx,iy,i_band,i_crm)
      end do
      ! Compute nonhydrostatic vertical velocity (w) on full sigma levels.
      call nhw(1,iy,1,jx,kz,sigmaf,dsigma,u4,v4,tv4, &
               ps4,pd4,ps0,msfx,ww4,wtop4,dx,i_band,i_crm)
      call nhinterp(1,iy,1,jx,kz,sigmah,sigmaf,u4,tvd4,pd4,psd0,1)
      call nhinterp(1,iy,1,jx,kz,sigmah,sigmaf,v4,tvd4,pd4,psd0,1)
      call nhinterp(1,iy,1,jx,kz,sigmah,sigmaf,t4,tv4,ps4,ps0,1)
      call nhinterp(1,iy,1,jx,kz,sigmah,sigmaf,q4,tv4,ps4,ps0,2)
      if ( qli_present ) then
        call nhinterp(1,iy,1,jx,kz,sigmah,sigmaf,qc4,tv4,ps4,ps0,1)
        call nhinterp(1,iy,1,jx,kz,sigmah,sigmaf,qi4,tv4,ps4,ps0,1)
      end if
      ! Recompute virtual temperature on non hydrostatic sigma.
      tv4 = t4 * (d_one + ep1 * q4)
      ! Compute the nonhydrostatic perturbation pressure field (pp).
      call nhpp(1,iy,1,jx,kz,sigmaf,t4,pr0,t0,tv4,ps4,ps0,pp4)
      ps4 = (ps4+ptop)*d_10
    end if

    if ( idynamic == 3 ) then
      ps4(:,:) = ps4(:,:)*d_1000
      xk(:) = 1.0_rkx - sigmah(:)
      call gaussian_filter(jx,iy,kz,u4,xk,4)
      call gaussian_filter(jx,iy,kz,v4,xk,4)
      call pai_compute(jx,iy,kz,ps4,z0,t4,q4,pai4)
      p4(:,:,:) = (pai4(:,:,:)**cpovr) * p00
      qs(:,:,:) = pfwsat(t4(:,:,:),p4(:,:,:))
      q4(:,:,:) = max(min(q4(:,:,:),0.9999_rkx*qs(:,:,:)),1.0E-8_rkx)
      call extrapolate_surface_pressure(jx,iy,kz,p4,z0,t4,q4,ps4)
      ps4(:,:) = ps4(:,:)*d_r100
      call hydrostatic_w(jx,iy,kz,u4,v4,t4,q4,p4,ww4)
    end if

    call outstream_addrec(ncout,idate)
    do ivar = 1, nvar2d
      if ( v2dvar_icbc(ivar)%lrecords ) then
        call outstream_writevar(ncout,v2dvar_icbc(ivar))
      end if
    end do
    do ivar = 1, nvar3d
      call outstream_writevar(ncout,v3dvar_icbc(ivar))
    end do
  end subroutine writef

  subroutine pai_compute(nx,ny,nz,ps,z,t,q,pai)
    implicit none
    integer(ik4), intent(in) :: nx, ny, nz
    real(rkx), dimension(nx,ny), intent(in) :: ps
    real(rkx), dimension(nx,ny,nz), intent(in) :: z, t, q
    real(rkx), dimension(nx,ny,nz), intent(out) :: pai
    integer(ik4) :: i, j, k, npass, nkt
    real(rkx), dimension(nx,ny) :: press, fb, fbc
    real(rkx) :: tv1, tv2, lrt, tv, zz, zb, p, zdelta, paikp1, xk
    real(rk8) :: pfsum, ppsum, mp, mf, xg, nn

    ! Hydrostatic initialization of pai
    do i = 1, ny
      do j = 1, nx
        zdelta = z(j,i,nz)*egrav
        tv1 = t(j,i,nz) * (d_one + ep1*q(j,i,nz))
        tv2 = t(j,i,nz-1) * (d_one + ep1*q(j,i,nz-1))
        lrt = (tv2-tv1)/(z(j,i,nz-1)-z(j,i,nz))
        if ( lrt < -govcp ) then
          lrt = -govcp
        else if ( lrt > -0.005_rkx ) then
          lrt = 0.65_rkx*lrt - 0.35_rkx*lrate
        end if
        tv = tv1 - 0.5_rkx*z(j,i,nz)*lrt
        zz = d_one/(rgas*tv)
        p = ps(j,i) * exp(-zdelta*zz)
        paikp1 = (p/p00)**rovcp
        pai(j,i,nz) = paikp1
        do k = nz-1, 1, -1
          tv1 = t(j,i,k) * (d_one + ep1*q(j,i,k))
          tv2 = t(j,i,k+1) * (d_one + ep1*q(j,i,k+1))
          ! Full level distance, as the Moloch w equation
          zb = d_two*egrav*(z(j,i,k)-z(j,i,k+1))/cpd + tv1 - tv2
          zdelta = sqrt(zb**2 + d_four * tv2 * tv1)
          paikp1 = -paikp1 / (d_two * tv2) * (zb - zdelta)
          pai(j,i,k) = paikp1
        end do
      end do
    end do
    if ( do_wavelet_denoise ) then
      xk = 1.0_rkx
      nkt = kz / ntt
      nn = real(nx*ny, rk8)
      do k = 1, kz
        ! In press, recompute model level pressure. Going up, merge with
        ! average pressure (flattening of pressure level)
        press(:,:) = p00 * (pai(:,:,k)**cpovr)
        if ( k < nkt ) then
          xk = 1.0_rkx - sigmah(k)/sigmah(nkt)
          mp = sum(press)/nn
          press(:,:) = sigmah(k) * press(:,:) + xk * mp
        end if
        ! Now the filtering. Compute integrals and means.
        ppsum = sum(press(:,:) * press(:,:))
        pfsum = sum(press(:,:) * pai(:,:,k))
        mp = sum(press)/nn
        mf = sum(pai(:,:,k))/nn
        ! Covariance(press,pai) / Variance(press)
        xg = (pfsum - nn * mp * mf) / (ppsum - nn * mp * mp)
        ! Decouple from pressure, smooth presure, remove noise,
        !   recouple with smoothed pressure
        fb(:,:) = pai(:,:,k) - xg * press(:,:)
        if ( k < nkt ) then
          npass = nkt - k
          call gaussian_filter(jx,iy,press,xk,npass)
          call wavelet_denoise(nx,ny,fb,fbc,((xk*0.5_rkx)/ds))
        else
          call wavelet_denoise(nx,ny,fb,fbc,(0.05_rkx/ds))
        end if
        pai(:,:,k) = fbc(:,:) + xg * press(:,:)
      end do
    end if
  end subroutine pai_compute

  !
  ! Hydrostatic vertical wind on the MOLOCH interfaces, from the
  ! horizontal wind with the mass flux operators of the model sound loop.
  ! The column mass change from the horizontal mass flux divergence is
  ! spread over the layers in proportion to their mass (density changing
  ! at the same rate at all heights, i.e. no virtual temperature change
  ! at fixed height, as for the hydrostatic omega). The vertical mass
  ! flux rho*(w - V.grad z) is integrated from the ground, where it is
  ! zero, and vanishes at the top. The value at the bottom interface of
  ! each layer is returned: interface k+1 in level k, the ground value
  ! (the kinematic V.grad h) in level nz. The top interface w is zero.
  !
  subroutine hydrostatic_w(nx,ny,nz,u,v,t,q,p,w)
    implicit none
    integer(ik4), intent(in) :: nx, ny, nz
    real(rkx), dimension(nx,ny,nz), intent(in) :: u, v, t, q, p
    real(rkx), dimension(nx,ny,nz), intent(out) :: w
    real(rkx), dimension(nx,ny,nz) :: rho, fu, fv
    real(rkx), dimension(nx,ny) :: hx, hy, rmyu, rmxv, mxt2
    real(rkx), dimension(nz) :: zitah, dzita, rj, hdiv
    real(rkx), dimension(nz+1) :: zitaf, gzf
    real(rkx) :: rdx, colm, cold, c, g, rhof, zuh, zvh, spart
    integer(ik4) :: i, j, k

    rdx = d_one / (ds * d_1000)
    call model_zitaf(zitaf,mo_ztop,mo_h)
    call model_zitah(zitah,mo_ztop,mo_h)
    do k = 1, nz
      dzita(k) = zitaf(k) - zitaf(k+1)
    end do
    gzf = gzita(zitaf,mo_ztop,mo_a0)
    ! Map factors as in the MOLOCH core
    if ( iproj == 'ROTLLR' ) then
      rmyu = d_one
      mxt2 = msfx
    else
      rmyu = d_one / msfu
      mxt2 = msfx * msfx
    end if
    rmxv = d_one / msfv
    ! Terrain slopes on the u and v points, as in the model
    do i = 1, ny
      hx(1,i) = d_two * rdx * msfu(1,i) * (topogm(1,i) - topou(1,i))
      do j = 2, nx
        hx(j,i) = rdx * msfu(j,i) * (topogm(j,i) - topogm(j-1,i))
      end do
    end do
    do j = 1, nx
      hy(j,1) = d_two * rdx * (topogm(j,1) - topov(j,1))
      do i = 2, ny
        hy(j,i) = rdx * (topogm(j,i) - topogm(j,i-1))
      end do
    end do
    if ( iproj /= 'ROTLLR' ) then
      hy = hy * msfv
    end if
    rho = p / (rgas * t * (d_one + ep1 * q))
    ! Horizontal mass fluxes on the faces (rho*J*u/m), face density the
    ! mean of the two cells, the outer faces taking the boundary cell
    do k = 1, nz
      do i = 1, ny - 1
        do j = 1, nx
          rhof = d_half * (rho(max(j-1,1),i,k) + rho(min(j,nx-1),i,k))
          fu(j,i,k) = u(j,i,k) * rhof * rmyu(j,i) / &
                  md_fmz_h(zitah(k),topou(j,i),mo_ztop,mo_h,mo_a0)
        end do
      end do
      do i = 1, ny
        do j = 1, nx - 1
          rhof = d_half * (rho(j,max(i-1,1),k) + rho(j,min(i,ny-1),k))
          fv(j,i,k) = v(j,i,k) * rhof * rmxv(j,i) / &
                  md_fmz_h(zitah(k),topov(j,i),mo_ztop,mo_h,mo_a0)
        end do
      end do
    end do
    do i = 1, ny - 1
      do j = 1, nx - 1
        colm = d_zero
        cold = d_zero
        do k = 1, nz
          rj(k) = d_one / md_fmz_h(zitah(k),topogm(j,i),mo_ztop,mo_h,mo_a0)
          hdiv(k) = mxt2(j,i) * rdx * &
                  ((fu(j+1,i,k) - fu(j,i,k)) + (fv(j,i+1,k) - fv(j,i,k)))
          colm = colm + rho(j,i,k) * rj(k) * dzita(k)
          cold = cold + hdiv(k) * dzita(k)
        end do
        ! Rate of change of the column mass, the same for all layers
        c = -cold / colm
        ! Ground interface: w = V.grad h, zero mass flux
        zuh = u(j,i,nz) * hx(j,i) + u(j+1,i,nz) * hx(j+1,i)
        zvh = v(j,i,nz) * hy(j,i) + v(j,i+1,nz) * hy(j,i+1)
        w(j,i,nz) = d_half * (zuh + zvh)
        g = d_zero
        do k = nz, 2, -1
          ! Mass flux rho*(w - V.grad z) at the top interface of layer k
          g = g - dzita(k) * (hdiv(k) + c * rho(j,i,k) * rj(k))
          rhof = d_half * (rho(j,i,k-1) + rho(j,i,k))
          zuh = (u(j,i,k)   + u(j,i,k-1))   * hx(j,i) + &
                (u(j+1,i,k) + u(j+1,i,k-1)) * hx(j+1,i)
          zvh = (v(j,i,k)   + v(j,i,k-1))   * hy(j,i) + &
                (v(j,i+1,k) + v(j,i+1,k-1)) * hy(j,i+1)
          spart = -0.25_rkx * (zuh + zvh) * gzf(k)
          w(j,i,k-1) = g / rhof - spart
        end do
      end do
    end do
    w(nx,:,:) = w(nx-1,:,:)
    w(:,ny,:) = w(:,ny-1,:)
  end subroutine hydrostatic_w

  subroutine extrapolate_surface_pressure(nx,ny,nz,p,z,t,q,ps)
    implicit none
    integer(ik4), intent(in) :: nx, ny, nz
    real(rkx), dimension(nx,ny,nz), intent(in) :: p, z, t, q
    real(rkx), dimension(nx,ny), intent(out) :: ps
    real(rkx) :: tv1, tv2, tv, lrt
    integer(ik4) :: i, j

    do i = 1, ny
      do j = 1, nx
        tv1 = t(j,i,kz) * (1.0_rkx + ep1*q(j,i,kz))
        tv2 = t(j,i,kzm1) * (1.0_rkx + ep1*q(j,i,kzm1))
        lrt = (tv2-tv1)/(z(j,i,kzm1)-z(j,i,kz))
        if ( lrt < -govcp ) then
          lrt = -govcp
        else if ( lrt > -0.005_rkx ) then
          lrt = 0.65_rkx*lrt - 0.35_rkx*lrate
        end if
        ! Mean temperature of the real layer between the lowest level and
        ! the surface (z is the height above the surface): as in the model
        ! (mod_moloch), without the limits used below the ground.
        tv = tv1 - lrt*0.5_rkx*z(j,i,kz)
        ps(j,i) = p(j,i,kz) * exp(govr*z(j,i,kz)/tv)
      end do
    end do
  end subroutine extrapolate_surface_pressure

  subroutine gaussian_filter2(nj,ni,slab,gf,npass)
    implicit none
    integer(ik4), intent(in) :: ni, nj, npass
    real(rkx), intent(in) :: gf
    real(rkx), intent(inout), dimension(nj,ni) :: slab
    real(rkx), dimension(nj,ni) :: temp1, temp2
    integer :: n, i, j
    temp1(:,:) = slab(:,:)
    ! Gaussian filter
    do n = 1, npass
      do i = 2, ni-1
        do j = 2, nj-1
          temp2(j,i) = 0.0625_rkx * ( 4.0_rkx * temp1(j,i) + &
                  2.0_rkx * (temp1(j,i+1)+temp1(j,i-1) + &
                             temp1(j+1,i)+temp1(j-1,i)) + &
            temp1(j+1,i+1)+temp1(j-1,i+1)+temp1(j-1,i-1)+temp1(j+1,i-1))
        end do
      end do
      do i = 2, ni-1
        temp2(1,i) = 0.1_rkx * ( 3.0_rkx * temp1(1,i) + &
          2.0_rkx * (temp1(1,i+1)+temp1(1,i-1)+temp1(2,i)) + &
          0.5_rkx * (temp1(2,i+1)+temp1(2,i-1)))
        temp2(nj,i) = 0.1_rkx * ( 3.0_rkx * temp1(nj,i) + &
          2.0_rkx * (temp1(nj,i+1)+temp1(nj,i-1)+temp1(nj-1,i)) + &
          0.5_rkx * (temp1(nj-1,i+1)+temp1(nj-1,i-1)))
      end do
      do j = 2, nj-1
        temp2(j,1) = 0.1_rkx * ( 3.0_rkx * temp1(j,1) + &
          2.0_rkx * (temp1(j+1,1)+temp1(j-1,1)+temp1(j,2)) + &
          0.5_rkx * (temp1(j+1,2)+temp1(j-1,2)))
        temp2(j,ni) = 0.1_rkx * ( 3.0_rkx * temp1(j,ni) + &
          2.0_rkx * (temp1(j+1,ni)+temp1(j-1,ni)+temp1(j,ni-1)) + &
          0.5_rkx * (temp1(j+1,ni-1)+temp1(j-1,ni-1)))
      end do
      temp2(1,1) =   0.25_rkx * (temp1(1,   1) +temp1(1,   2)    + &
                                 temp1(2,   1) +temp1(2,   2))
      temp2(1,ni) =  0.25_rkx * (temp1(1,   ni)+temp1(1,   ni-1) + &
                                 temp1(2,   ni)+temp1(2,   ni-1))
      temp2(nj,1) =  0.25_rkx * (temp1(nj,  1) +temp1(nj,  2)    + &
                                 temp1(nj-1,1) +temp1(nj-1,2))
      temp2(nj,ni) = 0.25_rkx * (temp1(nj,  ni)+temp1(nj,  ni-1) + &
                                 temp1(nj-1,ni)+temp1(nj-1,ni-1))
      temp1(:,:) = temp1(:,:) + gf * (temp2(:,:) - temp1(:,:))
      if ( n == npass ) exit
    end do
    slab(:,:) = temp1(:,:)
  end subroutine gaussian_filter2

  subroutine gaussian_filter3(nj,ni,nk,slab,gf,npass)
    implicit none
    integer(ik4), intent(in) :: ni, nj, nk, npass
    real(rkx), intent(in), dimension(nk) :: gf
    real(rkx), intent(inout), dimension(nj,ni,nk) :: slab
    real(rkx), dimension(nj,ni) :: temp1, temp2
    integer :: n, i, j, k
    do k = 1, nk
      temp1(:,:) = slab(:,:,k)
      ! Gaussian filter
      do n = 1, npass
        do i = 2, ni-1
          do j = 2, nj-1
            temp2(j,i) = 0.0625_rkx * ( 4.0_rkx * temp1(j,i) + &
                    2.0_rkx * (temp1(j,i+1)+temp1(j,i-1) + &
                               temp1(j+1,i)+temp1(j-1,i)) + &
              temp1(j+1,i+1)+temp1(j-1,i+1)+temp1(j-1,i-1)+temp1(j+1,i-1))
          end do
        end do
        do i = 2, ni-1
          temp2(1,i) = 0.1_rkx * ( 3.0_rkx * temp1(1,i) + &
            2.0_rkx * (temp1(1,i+1)+temp1(1,i-1)+temp1(2,i)) + &
            0.5_rkx * (temp1(2,i+1)+temp1(2,i-1)))
          temp2(nj,i) = 0.1_rkx * ( 3.0_rkx * temp1(nj,i) + &
            2.0_rkx * (temp1(nj,i+1)+temp1(nj,i-1)+temp1(nj-1,i)) + &
            0.5_rkx * (temp1(nj-1,i+1)+temp1(nj-1,i-1)))
        end do
        do j = 2, nj-1
          temp2(j,1) = 0.1_rkx * ( 3.0_rkx * temp1(j,1) + &
            2.0_rkx * (temp1(j+1,1)+temp1(j-1,1)+temp1(j,2)) + &
            0.5_rkx * (temp1(j+1,2)+temp1(j-1,2)))
          temp2(j,ni) = 0.1_rkx * ( 3.0_rkx * temp1(j,ni) + &
            2.0_rkx * (temp1(j+1,ni)+temp1(j-1,ni)+temp1(j,ni-1)) + &
            0.5_rkx * (temp1(j+1,ni-1)+temp1(j-1,ni-1)))
        end do
        temp2(1,1) =   0.25_rkx * (temp1(1,   1) +temp1(1,   2)    + &
                                   temp1(2,   1) +temp1(2,   2))
        temp2(1,ni) =  0.25_rkx * (temp1(1,   ni)+temp1(1,   ni-1) + &
                                   temp1(2,   ni)+temp1(2,   ni-1))
        temp2(nj,1) =  0.25_rkx * (temp1(nj,  1) +temp1(nj,  2)    + &
                                   temp1(nj-1,1) +temp1(nj-1,2))
        temp2(nj,ni) = 0.25_rkx * (temp1(nj,  ni)+temp1(nj,  ni-1) + &
                                   temp1(nj-1,ni)+temp1(nj-1,ni-1))
        temp1(:,:) = temp1(:,:) + gf(k) * (temp2(:,:) - temp1(:,:))
        if ( n == npass ) exit
      end do
      slab(:,:,k) = temp1(:,:)
    end do
  end subroutine gaussian_filter3

end module mod_write
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
