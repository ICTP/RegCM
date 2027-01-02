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

! Unit test of Share/mod_projections.F90. For each projection: the domain
! centre (clat,clon) is at the middle of the grid, ijll and llij are
! inverse, the map factor matches the distance between grid points, the
! wind rotation gives the components along the grid axes, and the back
! rotation restores the input.

program test_projections
  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_constants, only : earthrad_r8
  use mod_projections, only : anyprojparams, regcm_projection, &
    file_centre, rotated_centre
  use mod_memutil, only : getmem, memory_destroy, memory_init, relmem
  use share_test_utils, only : check, test_end
  implicit none
  real(rk8), parameter :: d2r = acos(-1.0_rk8)/180.0_rk8
  call memory_init
  call run('LAMCON NH','LAMCON',45.0_rk8,10.0_rk8, &
           0.0_rk8,0.0_rk8,30.0_rk8,60.0_rk8,61,51)
  call run('LAMCON SH','LAMCON',-35.0_rk8,-60.0_rk8, &
           0.0_rk8,0.0_rk8,-30.0_rk8,-60.0_rk8,61,51)
  call run('LAMCON tangent','LAMCON',45.0_rk8,10.0_rk8, &
           0.0_rk8,0.0_rk8,45.0_rk8,45.0_rk8,61,51)
  call run('POLSTR NH','POLSTR',75.0_rk8,20.0_rk8, &
           0.0_rk8,0.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('POLSTR SH','POLSTR',-75.0_rk8,120.0_rk8, &
           0.0_rk8,0.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('POLSTR SH2','POLSTR',-60.0_rk8,0.0_rk8, &
           0.0_rk8,0.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('NORMER equator','NORMER',0.0_rk8,20.0_rk8, &
           0.0_rk8,0.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('NORMER 30N','NORMER',30.0_rk8,20.0_rk8, &
           0.0_rk8,0.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('ROTMER pole=centre','ROTMER',45.0_rk8,10.0_rk8, &
           45.0_rk8,10.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('ROTMER pole/=centre','ROTMER',45.0_rk8,10.0_rk8, &
           40.0_rk8,5.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('ROTMER SH','ROTMER',-30.0_rk8,-60.0_rk8, &
           -30.0_rk8,-60.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('ROTLLR AUS','ROTLLR',-25.0_rk8,135.0_rk8, &
           60.31_rk8,141.38_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('ROTLLR EUR','ROTLLR',50.0_rk8,10.0_rk8, &
           39.25_rk8,-162.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('ROTLLR SA','ROTLLR',-20.0_rk8,-60.0_rk8, &
           70.0_rk8,120.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('ROTLLR dateline','ROTLLR',60.0_rk8,178.0_rk8, &
           30.0_rk8,-2.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call run('ROTMER tall','ROTMER',30.0_rk8,10.0_rk8, &
           30.0_rk8,10.0_rk8,0.0_rk8,0.0_rk8,61,201)
  call run('NORMER tall','NORMER',30.0_rk8,10.0_rk8, &
           0.0_rk8,0.0_rk8,0.0_rk8,0.0_rk8,61,201)
  call run('LAMCON even grid','LAMCON',45.0_rk8,10.0_rk8, &
           0.0_rk8,0.0_rk8,30.0_rk8,60.0_rk8,60,50)
  call run('ROTLLR even grid','ROTLLR',50.0_rk8,10.0_rk8, &
           39.25_rk8,-162.0_rk8,0.0_rk8,0.0_rk8,60,50)
  call run('ROTLLR pole at 0E','ROTLLR',80.0_rk8,140.0_rk8, &
           6.55_rk8,0.0_rk8,0.0_rk8,0.0_rk8,61,51)
  call subgrid('LAMCON',45.0_rk8,10.0_rk8, &
               0.0_rk8,0.0_rk8,30.0_rk8,60.0_rk8,60,50,2)
  call subgrid('POLSTR',75.0_rk8,20.0_rk8, &
               0.0_rk8,0.0_rk8,0.0_rk8,0.0_rk8,61,51,3)
  call subgrid('NORMER',30.0_rk8,20.0_rk8, &
               0.0_rk8,0.0_rk8,0.0_rk8,0.0_rk8,61,50,5)
  call subgrid('ROTMER',45.0_rk8,10.0_rk8, &
               40.0_rk8,5.0_rk8,0.0_rk8,0.0_rk8,60,51,4)
  call subgrid('ROTLLR',50.0_rk8,10.0_rk8, &
               39.25_rk8,-162.0_rk8,0.0_rk8,0.0_rk8,60,50,10)
  call subgrid('ROTLLR',83.45_rk8,170.0_rk8, &
               6.55_rk8,0.0_rk8,0.0_rk8,0.0_rk8,60,50,2)
  call subgrid('ROTLLR',-83.45_rk8,-170.0_rk8, &
               -6.55_rk8,0.0_rk8,0.0_rk8,0.0_rk8,61,50,2)
  call pole_meridian( )
  call memory_destroy
  call test_end('test_projections')

  contains

  subroutine run(label,code,clat,clon,plat,plon,t1,t2,nx,ny)
    implicit none
    character(len=*), intent(in) :: label, code
    real(rk8), intent(in) :: clat, clon, plat, plon, t1, t2
    integer(ik4), intent(in) :: nx, ny
    real(rk8), parameter :: ds = 25000.0_rk8
    type(anyprojparams) :: pp
    type(regcm_projection) :: pj
    real(rkx) :: ri, rj, la1, lo1, la2, lo2
    real(rkx), pointer, contiguous, dimension(:,:) :: xl => null()
    real(rkx), pointer, contiguous, dimension(:,:) :: xo => null()
    real(rkx), pointer, contiguous, dimension(:,:) :: xm => null()
    real(rkx), pointer, contiguous, dimension(:,:) :: u => null()
    real(rkx), pointer, contiguous, dimension(:,:) :: v => null()
    real(rkx), pointer, contiguous, dimension(:,:) :: u0 => null()
    real(rkx), pointer, contiguous, dimension(:,:) :: v0 => null()
    real(rk8), dimension(2) :: ex, ey
    real(rk8) :: errij, errm, errw, errb, mnum, un, vn
    integer(ik4) :: i, j, k

    pp%pcode = code
    pp%ds = ds
    pp%clat = clat
    pp%clon = clon
    pp%plat = plat
    pp%plon = plon
    pp%trlat1 = t1
    pp%trlat2 = t2
    pp%nlat = ny
    pp%nlon = nx
    pp%staggerx = .false.
    pp%staggery = .false.
    pp%rotparam = .true.
    call pj%initialize(pp)

    call pj%llij(real(clat,rkx),real(clon,rkx),ri,rj)
    call check(abs(ri-real(nx,rkx)*0.5_rkx) < 1.0e-9_rkx .and. &
               abs(rj-real(ny,rkx)*0.5_rkx) < 1.0e-9_rkx, &
               label//': centre at the middle of the cross grid')

    call getmem(xl,1,nx,1,ny,'xl')
    call getmem(xo,1,nx,1,ny,'xo')
    call getmem(xm,1,nx,1,ny,'xm')
    call getmem(u,1,nx,1,ny,'u')
    call getmem(v,1,nx,1,ny,'v')
    call getmem(u0,1,nx,1,ny,'u0')
    call getmem(v0,1,nx,1,ny,'v0')
    errij = 0.0_rk8
    do j = 1, ny
      do i = 1, nx
        call pj%ijll(real(i,rkx),real(j,rkx),xl(i,j),xo(i,j))
        call pj%llij(xl(i,j),xo(i,j),ri,rj)
        errij = max(errij,abs(ri-real(i,rkx)),abs(rj-real(j,rkx)))
      end do
    end do
    call check(errij < 1.0e-9_rk8,label//': ijll and llij are inverse')

    ! The map factor is the grid distance over the true distance between
    ! the two points half a grid step on either side.
    call pj%mapfac(xl,xo,xm)
    errm = 0.0_rk8
    do j = 2, ny-1
      do i = 2, nx-1
        call pj%ijll(real(i,rkx)-0.5_rkx,real(j,rkx),la1,lo1)
        call pj%ijll(real(i,rkx)+0.5_rkx,real(j,rkx),la2,lo2)
        mnum = ds/gcd(la1,lo1,la2,lo2)
        errm = max(errm,abs(xm(i,j)/mnum-1.0_rk8))
      end do
    end do
    ! The reference distance uses a 6371 km radius, the model 6371.229 km.
    call check(errm < 1.0e-4_rk8,label//': map factor')

    ! An eastward (k = 1) and a northward (k = 2) unit wind: the rotated
    ! components are the projections on the grid axes.
    errw = 0.0_rk8
    errb = 0.0_rk8
    do k = 1, 2
      u = merge(1.0_rkx,0.0_rkx,k == 1)
      v = merge(0.0_rkx,1.0_rkx,k == 1)
      u0 = u
      v0 = v
      call pj%wind2_rotate(u,v)
      do j = 2, ny-1
        do i = 2, nx-1
          ex = axis(pj,real(i,rkx),real(j,rkx),1)
          ey = axis(pj,real(i,rkx),real(j,rkx),2)
          un = u0(i,j)*ex(1) + v0(i,j)*ex(2)
          vn = u0(i,j)*ey(1) + v0(i,j)*ey(2)
          errw = max(errw,abs(u(i,j)-un),abs(v(i,j)-vn))
        end do
      end do
      call pj%wind2_antirotate(u,v)
      errb = max(errb,maxval(abs(u-u0)),maxval(abs(v-v0)))
    end do
    call check(errw < 1.0e-6_rk8,label//': wind rotation')
    call check(errb < 1.0e-12_rk8,label//': wind back rotation')

    call relmem(xl)
    call relmem(xo)
    call relmem(xm)
    call relmem(u)
    call relmem(v)
    call relmem(u0)
    call relmem(v0)
    call pj%destruct( )
  end subroutine run

  ! The mean of the ns x ns subgrid points of a cell is at its cross point.
  subroutine subgrid(code,clat,clon,plat,plon,t1,t2,nx,ny,ns)
    implicit none
    character(len=*), intent(in) :: code
    real(rk8), intent(in) :: clat, clon, plat, plon, t1, t2
    integer(ik4), intent(in) :: nx, ny, ns
    type(anyprojparams) :: pp, ps, pf
    type(regcm_projection) :: pj, pjs
    real(rkx) :: la, lo, ri, rj
    real(rk8) :: err, rlat, rlon, err0, rlat0, rlon0, dd
    integer(ik4) :: i, j
    pp%pcode = code
    pp%ds = 25000.0_rk8
    pp%clat = clat
    pp%clon = clon
    pp%plat = plat
    pp%plon = plon
    pp%trlat1 = t1
    pp%trlat2 = t2
    pp%nlat = ny
    pp%nlon = nx
    pp%staggerx = .false.
    pp%staggery = .false.
    pp%rotparam = .false.
    call pj%initialize(pp)
    ps = pp
    ps%ds = pp%ds/real(ns,rk8)
    ps%nlon = nx*ns
    ps%nlat = ny*ns
    ps%nsub = ns
    call pjs%initialize(ps)
    ! Files: the model grid with the boundary, its subgrid, and the model
    ! output, with the cross points from 2 to nx-2
    call pj%ijll(1.0_rkx,1.0_rkx,la,lo)
    call in_file(pp,la,lo,pj,0,code//': file with the boundary')
    call pjs%ijll(1.0_rkx,1.0_rkx,la,lo)
    call in_file(ps,la,lo,pjs,0,code//': subgrid file with the boundary')
    pf = pp
    pf%nlon = nx-3
    pf%nlat = ny-3
    call pj%ijll(2.0_rkx,2.0_rkx,la,lo)
    call in_file(pf,la,lo,pj,1,code//': model output file')
    pf = ps
    pf%nlon = (nx-3)*ns
    pf%nlat = (ny-3)*ns
    call pjs%ijll(real(ns+1,rkx),real(ns+1,rkx),la,lo)
    call in_file(pf,la,lo,pjs,ns,code//': subgrid model output file')
    err = 0.0_rk8
    do j = 1, ny
      do i = 1, nx
        call pj%ijll(real(i,rkx),real(j,rkx),la,lo)
        call pjs%llij(la,lo,ri,rj)
        err = max(err,abs(ri-(real((i-1)*ns,rk8)+0.5_rk8*(ns+1))), &
                      abs(rj-(real((j-1)*ns,rk8)+0.5_rk8*(ns+1))))
      end do
    end do
    call check(err < 1.0e-6_rk8,code//': subgrid centred on the cells')
    if ( code == 'ROTLLR' ) then
      ! The rotated coordinates as written in the files
      call rotated_centre(clat,clon,plat,plon,rlat0,rlon0)
      dd = pp%ds/earthrad_r8/d2r
      err0 = 0.0_rk8
      do j = 1, ny
        do i = 1, nx
          call pj%ijll(real(i,rkx),real(j,rkx),la,lo)
          call rotated_centre(real(la,rk8),real(lo,rk8),plat,plon,rlat,rlon)
          err0 = max(err0,abs(rlat-(rlat0+(j-0.5_rk8*ny)*dd)), &
            abs(modulo(rlon-(rlon0+(i-0.5_rk8*nx)*dd)+180.0_rk8, &
                       360.0_rk8)-180.0_rk8))
        end do
      end do
      call check(err0 < 1.0e-6_rk8,'ROTLLR: rotated_centre')
    end if
    call pj%destruct( )
    call pjs%destruct( )
  end subroutine subgrid

  ! The point k of a file is the point k+ioff of the grid of pj.
  subroutine in_file(pin,la,lo,pj,ioff,msg)
    implicit none
    type(anyprojparams), intent(in) :: pin
    real(rkx), intent(in) :: la, lo
    type(regcm_projection), intent(in) :: pj
    integer(ik4), intent(in) :: ioff
    character(len=*), intent(in) :: msg
    type(anyprojparams) :: pp
    type(regcm_projection) :: pf
    real(rkx) :: la1, lo1, ri, rj
    real(rk8) :: err
    integer(ik4) :: i, j
    pp = pin
    pp%nsub = 1
    call file_centre(pp,la,lo)
    call pf%initialize(pp)
    err = 0.0_rk8
    do j = 1, pp%nlat
      do i = 1, pp%nlon
        call pj%ijll(real(i+ioff,rkx),real(j+ioff,rkx),la1,lo1)
        call pf%llij(la1,lo1,ri,rj)
        err = max(err,abs(ri-real(i,rk8)),abs(rj-real(j,rk8)))
      end do
    end do
    call pf%destruct( )
    call check(err < 1.0e-5_rk8,msg)
  end subroutine in_file

  ! A ROTLLR pole at longitude 0 is the same pole as at 360 or -360.
  subroutine pole_meridian( )
    implicit none
    type(anyprojparams) :: pp
    type(regcm_projection) :: p0, p1, p2
    real(rkx) :: la0, lo0, la1, lo1, la2, lo2
    real(rk8) :: err
    integer(ik4) :: i, j
    pp%pcode = 'ROTLLR'
    pp%ds = 25000.0_rk8
    pp%clat = 80.0_rk8
    pp%clon = 140.0_rk8
    pp%plat = 6.55_rk8
    pp%trlat1 = 0.0_rk8
    pp%trlat2 = 0.0_rk8
    pp%nlat = 51
    pp%nlon = 61
    pp%staggerx = .false.
    pp%staggery = .false.
    pp%rotparam = .false.
    pp%plon = 0.0_rk8
    call p0%initialize(pp)
    pp%plon = 360.0_rk8
    call p1%initialize(pp)
    pp%plon = -360.0_rk8
    call p2%initialize(pp)
    err = 0.0_rk8
    do j = 1, pp%nlat, 5
      do i = 1, pp%nlon, 5
        call p0%ijll(real(i,rkx),real(j,rkx),la0,lo0)
        call p1%ijll(real(i,rkx),real(j,rkx),la1,lo1)
        call p2%ijll(real(i,rkx),real(j,rkx),la2,lo2)
        err = max(err,gcd(la0,lo0,la1,lo1),gcd(la0,lo0,la2,lo2))
      end do
    end do
    call check(err < 1.0e-3_rk8,'ROTLLR plon 0 = plon 360 = plon -360')
    call p0%destruct( )
    call p1%destruct( )
    call p2%destruct( )
  end subroutine pole_meridian

  ! Unit vector (east, north) along the grid i (n = 1) or j (n = 2) axis.
  function axis(pj,ri,rj,n) result(e)
    implicit none
    type(regcm_projection), intent(in) :: pj
    real(rkx), intent(in) :: ri, rj
    integer(ik4), intent(in) :: n
    real(rk8), dimension(2) :: e
    real(rkx), parameter :: h = 0.01_rkx
    real(rkx) :: la1, lo1, la2, lo2
    if ( n == 1 ) then
      call pj%ijll(ri-h,rj,la1,lo1)
      call pj%ijll(ri+h,rj,la2,lo2)
    else
      call pj%ijll(ri,rj-h,la1,lo1)
      call pj%ijll(ri,rj+h,la2,lo2)
    end if
    e(1) = dwrap(real(lo2-lo1,rk8))*cos(0.5_rk8*real(la1+la2,rk8)*d2r)
    e(2) = real(la2-la1,rk8)
    e = e/sqrt(sum(e*e))
  end function axis

  real(rk8) function dwrap(x)
    implicit none
    real(rk8), intent(in) :: x
    dwrap = modulo(x+180.0_rk8,360.0_rk8) - 180.0_rk8
  end function dwrap

  ! Great circle distance (m) on a sphere of 6371 km radius.
  real(rk8) function gcd(la1,lo1,la2,lo2)
    implicit none
    real(rkx), intent(in) :: la1, lo1, la2, lo2
    real(rk8) :: a
    a = sin(real(la2-la1,rk8)*d2r*0.5_rk8)**2 + &
        cos(real(la1,rk8)*d2r)*cos(real(la2,rk8)*d2r) * &
        sin(dwrap(real(lo2-lo1,rk8))*d2r*0.5_rk8)**2
    gcd = 2.0_rk8*6.371e6_rk8*asin(sqrt(a))
  end function gcd

end program test_projections
