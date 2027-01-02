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

! Unit test of the coordinates in the RegCM files. For each projection the
! files of mod_ncstream (with and without the boundary, model grid and
! subgrid) are written in the current directory and read back: the CF
! formula of the grid mapping, with the attributes of the crs variable,
! must give the axes of the file at the geographical coordinates of the
! grid points computed by mod_projections. The axes of mod_nchelper must
! be the ones of the mod_ncstream file with the boundary.

program test_gridmapping
  use netcdf
  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk4, rk8, rkx
  use mod_constants, only : earthrad_r8
  use mod_date, only : gregorian, assignment(=)
  use mod_dynparam, only : calendar, clat, clon, cntri, cntrj, domname, ds, &
    ical, idynamic, iomode, iproj, iy, jx, kz, nsg, plat, plon, ptop, &
    truelath, truelatl, xcone
  use mod_memutil, only : memory_destroy, memory_init
  use mod_nchelper, only : closefile, createfile_withname, &
    define_basic_dimensions, define_horizontal_coord
  use mod_ncstream, only : nc_output_stream, ncoutstream_params, &
    ncvariable2d_mixed, outstream_addvar, outstream_async_finalize, &
    outstream_dispose, outstream_enable, outstream_setup, &
    outstream_writevar
  use mod_projections, only : anyprojparams, regcm_projection
  use share_test_utils, only : check, test_end
  implicit none
  character(len=*), parameter :: fname = 'test_gridmapping.nc'
  real(rk8), parameter :: d2r = acos(-1.0_rk8)/180.0_rk8
  real(rkx), pointer, contiguous, dimension(:) :: sigma => null()
  integer(ik4) :: ncid, icrs

  call memory_init
  calendar = 'gregorian'
  ical = gregorian
  domname = 'test'
  idynamic = 3
  iomode = ior(nf90_clobber,nf90_netcdf4)
  xcone = 1.0_rkx
  ptop = 5.0_rkx
  kz = 4
  allocate(sigma(kz))
  sigma = [0.2_rkx, 0.5_rkx, 0.8_rkx, 0.95_rkx]

  call run('LAMCON','LAMCON',45.0_rk8,10.0_rk8,0.0_rk8,0.0_rk8)
  call run('LAMCON SH','LAMCON',-35.0_rk8,-60.0_rk8,0.0_rk8,0.0_rk8)
  call run('POLSTR','POLSTR',75.0_rk8,20.0_rk8,0.0_rk8,0.0_rk8)
  call run('POLSTR SH','POLSTR',-75.0_rk8,120.0_rk8,0.0_rk8,0.0_rk8)
  call run('NORMER','NORMER',30.0_rk8,20.0_rk8,0.0_rk8,0.0_rk8)
  call run('NORMER SH','NORMER',-20.0_rk8,178.0_rk8,0.0_rk8,0.0_rk8)
  call run('ROTMER','ROTMER',45.0_rk8,10.0_rk8,45.0_rk8,10.0_rk8)
  call run('ROTMER pole/=centre','ROTMER',45.0_rk8,10.0_rk8, &
           40.0_rk8,5.0_rk8)
  call run('ROTMER pole on equator','ROTMER',5.0_rk8,10.0_rk8, &
           0.0_rk8,7.0_rk8)
  call run('ROTLLR EUR','ROTLLR',48.0_rk8,9.75_rk8,39.25_rk8,-162.0_rk8)
  call run('ROTLLR AFR','ROTLLR',0.0_rk8,20.0_rk8,90.0_rk8,180.0_rk8)
  call run('ROTLLR 90N 0E','ROTLLR',0.0_rk8,20.0_rk8,90.0_rk8,0.0_rk8)
  call run('ROTLLR SAM','ROTLLR',-21.11_rk8,-60.3_rk8, &
           -70.6_rk8,123.94_rk8)
  call run('ROTLLR AUS','ROTLLR',-24.26_rk8,147.63_rk8, &
           -60.31_rk8,321.38_rk8)
  call run('ROTLLR dateline','ROTLLR',60.0_rk8,178.0_rk8, &
           30.0_rk8,-2.0_rk8)

  call memory_destroy
  call test_end('test_gridmapping')

  contains

  subroutine run(what,code,la,lo,pla,plo)
    implicit none
    character(len=*), intent(in) :: what, code
    real(rk8), intent(in) :: la, lo, pla, plo
    iproj = code
    clat = real(la,rkx)
    clon = real(lo,rkx)
    plat = real(pla,rkx)
    plon = real(plo,rkx)
    truelatl = real(sign(30.0_rk8,la),rkx)
    truelath = real(sign(60.0_rk8,la),rkx)
    ds = 50.0_rkx
    jx = 24
    iy = 21
    nsg = 1
    cntrj = real(jx+1,rkx)*0.5_rkx
    cntri = real(iy+1,rkx)*0.5_rkx
    call onefile(what//', with the boundary',.true.,1)
    call onefile(what//', internal points',.false.,1)
    call onefile(what//', subgrid with the boundary',.true.,3)
    call onefile(what//', subgrid, internal points',.false.,2)
  end subroutine run

  subroutine onefile(what,lbound,nsub)
    implicit none
    character(len=*), intent(in) :: what
    logical, intent(in) :: lbound
    integer(ik4), intent(in) :: nsub
    type(nc_output_stream) :: ncout
    type(ncoutstream_params) :: opar
    type(ncvariable2d_mixed) :: var
    type(anyprojparams) :: pp
    type(regcm_projection) :: pj
    real(rkx), pointer, contiguous, dimension(:,:) :: val
    real(rk8), allocatable, dimension(:) :: x, y
    real(rk4), pointer, contiguous, dimension(:) :: xh, yh
    integer(ik4), dimension(3) :: idims
    integer(ik4), dimension(2) :: ihvar
    real(rkx) :: lat, lon
    real(rk8) :: cell, px, py, err, fac
    integer(ik4) :: nj, ni, ioff, i, j, ipnt, istat, ivar

    nsg = nsub
    nj = jx*nsub
    ni = iy*nsub
    ioff = 0
    if ( .not. lbound ) then
      nj = (jx-3)*nsub
      ni = (iy-3)*nsub
      ioff = nsub
    end if
    allocate(val(nj,ni))
    allocate(x(nj),y(ni))
    val = 1.0_rkx
    var%vname = 'topo'
    var%vunit = 'm'
    var%long_name = 'Surface height'
    var%standard_name = 'surface_altitude'
    var%lrecords = .false.
    var%rval => val
    opar%fname = fname
    opar%pname = 'test_gridmapping'
    opar%zero_date = 1979022200
    opar%l_bound = lbound
    opar%l_subgrid = ( nsub > 1 )
    call outstream_setup(ncout,opar)
    call outstream_addvar(ncout,var)
    call outstream_enable(ncout,sigma)
    call outstream_writevar(ncout,var)
    call outstream_dispose(ncout)
    call outstream_async_finalize( )

    istat = nf90_open(fname,nf90_nowrite,ncid)
    istat = nf90_inq_varid(ncid,'crs',icrs)
    if ( iproj == 'ROTLLR' ) then
      cell = real(ds,rk8)*1000.0_rk8/earthrad_r8/d2r
      istat = nf90_inq_varid(ncid,'rlon',ivar)
      istat = nf90_get_var(ncid,ivar,x)
      istat = nf90_inq_varid(ncid,'rlat',ivar)
      istat = nf90_get_var(ncid,ivar,y)
    else
      cell = real(ds,rk8)*1000.0_rk8
      istat = nf90_inq_varid(ncid,'jx',ivar)
      istat = nf90_get_var(ncid,ivar,x)
      istat = nf90_inq_varid(ncid,'iy',ivar)
      istat = nf90_get_var(ncid,ivar,y)
    end if
    cell = cell/real(nsub,rk8)

    pp%pcode = iproj
    pp%ds = real(ds,rk8)*1000.0_rk8/real(nsub,rk8)
    pp%clat = clat
    pp%clon = clon
    pp%plat = plat
    pp%plon = plon
    pp%trlat1 = truelatl
    pp%trlat2 = truelath
    pp%nlon = jx*nsub
    pp%nlat = iy*nsub
    pp%nsub = nsub
    pp%staggerx = .false.
    pp%staggery = .false.
    pp%rotparam = .false.
    call pj%initialize(pp)
    err = 0.0_rk8
    do i = 1, ni
      do j = 1, nj
        call pj%ijll(real(j+ioff,rkx),real(i+ioff,rkx),lat,lon)
        call cf_project(real(lat,rk8),real(lon,rk8),px,py)
        px = px - x(j)
        if ( iproj == 'ROTLLR' ) then
          px = modulo(px+180.0_rk8,360.0_rk8) - 180.0_rk8
        end if
        err = max(err,abs(px),abs(py-y(i)))
      end do
    end do
    call pj%destruct( )
    istat = nf90_close(ncid)
    call check(err/cell < 1.0e-2_rk8,what//': CF mapping gives the axes')
    call check(all(x(2:nj) > x(1:nj-1)) .and. all(y(2:ni) > y(1:ni-1)), &
      what//': monotonic axes')

    if ( lbound ) then
      fac = 1000.0_rk8
      if ( iproj == 'ROTLLR' ) fac = 1.0_rk8
      call createfile_withname(fname,ncid)
      ipnt = 1
      call define_basic_dimensions(ncid,nj,ni,kz,ipnt,idims)
      call define_horizontal_coord(ncid,nj,ni,xh,yh,idims,ihvar)
      call closefile(ncid)
      err = max(maxval(abs(real(xh(1:nj),rk8)*fac-x)), &
                maxval(abs(real(yh(1:ni),rk8)*fac-y)))
      call check(err/cell < 1.0e-2_rk8,what//': mod_nchelper axes')
    end if
    deallocate(val,x,y)
  end subroutine onefile

  ! Projection coordinates from the formulas and the attributes of the CF
  ! conventions, on a sphere

  subroutine cf_project(lat,lon,px,py)
    implicit none
    real(rk8), intent(in) :: lat, lon
    real(rk8), intent(out) :: px, py
    character(len=64) :: gname
    real(rk8) :: r, x0, y0, p0, l0, n, f, rho, t, h
    real(rk8), dimension(2) :: sp
    integer(ik4) :: istat
    gname = ' '
    istat = nf90_get_att(ncid,icrs,'grid_mapping_name',gname)
    r = att('semi_major_axis')
    x0 = 0.0_rk8
    y0 = 0.0_rk8
    if ( iproj /= 'ROTLLR' ) then
      x0 = att('false_easting')
      y0 = att('false_northing')
    end if
    px = huge(px)
    py = huge(py)
    select case (gname)
      case ('lambert_conformal_conic')
        istat = nf90_get_att(ncid,icrs,'standard_parallel',sp)
        sp = sp*d2r
        p0 = att('latitude_of_projection_origin')*d2r
        l0 = att('longitude_of_central_meridian')
        n = log(cos(sp(1))/cos(sp(2)))/log(q(sp(2))/q(sp(1)))
        f = cos(sp(1))*q(sp(1))**n/n
        rho = r*f/q(lat*d2r)**n
        t = n*wrap(lon-l0)*d2r
        px = x0 + rho*sin(t)
        py = y0 + r*f/q(p0)**n - rho*cos(t)
      case ('polar_stereographic')
        h = sign(1.0_rk8,att('latitude_of_projection_origin'))
        p0 = att('standard_parallel')*d2r
        l0 = att('straight_vertical_longitude_from_pole')
        rho = r*(1.0_rk8+h*sin(p0))*cos(lat*d2r)/(1.0_rk8+h*sin(lat*d2r))
        t = (lon-l0)*d2r
        px = x0 + rho*sin(t)
        py = y0 - h*rho*cos(t)
      case ('mercator')
        p0 = att('standard_parallel')*d2r
        l0 = att('longitude_of_projection_origin')
        px = x0 + r*cos(p0)*wrap(lon-l0)*d2r
        py = y0 + r*cos(p0)*log(q(lat*d2r))
      case ('oblique_mercator')
        ! Azimuth 90: the central line is the rotated equator through the
        ! origin, its pole is 90 degrees to the north of the origin
        p0 = att('latitude_of_projection_origin')*d2r
        l0 = att('longitude_of_projection_origin')
        t = wrap(lon-l0)*d2r
        px = x0 + r*atan2(cos(lat*d2r)*sin(t), &
          cos(p0)*cos(lat*d2r)*cos(t)+sin(p0)*sin(lat*d2r))
        h = cos(p0)*sin(lat*d2r) - sin(p0)*cos(lat*d2r)*cos(t)
        py = y0 + r*atanh(h)
      case ('rotated_latitude_longitude')
        p0 = att('grid_north_pole_latitude')*d2r
        l0 = att('grid_north_pole_longitude')
        t = (lon-l0)*d2r
        px = atan2(-cos(lat*d2r)*sin(t), &
          cos(p0)*sin(lat*d2r)-sin(p0)*cos(lat*d2r)*cos(t))/d2r
        h = sin(p0)*sin(lat*d2r) + cos(p0)*cos(lat*d2r)*cos(t)
        py = asin(max(-1.0_rk8,min(1.0_rk8,h)))/d2r
    end select
  end subroutine cf_project

  real(rk8) function att(aname)
    implicit none
    character(len=*), intent(in) :: aname
    integer(ik4) :: istat
    istat = nf90_get_att(ncid,icrs,aname,att)
    if ( istat /= nf90_noerr ) att = huge(att)
  end function att

  pure real(rk8) function q(phi)
    implicit none
    real(rk8), intent(in) :: phi
    q = tan(0.25_rk8*acos(-1.0_rk8)+0.5_rk8*phi)
  end function q

  pure real(rk8) function wrap(dlon)
    implicit none
    real(rk8), intent(in) :: dlon
    wrap = modulo(dlon+180.0_rk8,360.0_rk8) - 180.0_rk8
  end function wrap

end program test_gridmapping
