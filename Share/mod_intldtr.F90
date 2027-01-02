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

module mod_intldtr

  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_constants, only : d_100, d_four, d_one, d_two, d_zero, deg00, &
    deg180, deg360, deg90, degrad_r8, earthrad_r8, raddeg_r8
  use mod_stdio, only : stderr, stdout
  use mod_message, only : die
  use mod_earth, only : gcdist_simple
  implicit none

  private

  public :: mxmnll, interp, puddlefilter, topostats
  public :: topoquantiles, hypsometric_subgrid

  real(rk8), public :: grdlnmn, grdltmn, grdlnma, grdltma
  real(rk8), public :: xmaxlat, xmaxlon, xminlat, xminlon
  integer(ik4), public :: nlatin, nlonin
  logical, public :: lonwrap, lcrosstime

  real(rk8), dimension(4,4) :: c
  real(rk8), dimension(16,16) :: wt
  integer(ik4), parameter :: maxbins = 22
  integer(ik4), parameter :: iocn = 15
  integer(ik4), dimension(maxbins) :: bincnt
  real(rk8), dimension(maxbins) :: bmindist
  logical, dimension(2,maxbins) :: lndwt

  data wt/1.0_rk8, 0.0_rk8, -3.0_rk8, 2.0_rk8, 4*0.0_rk8, -3.0_rk8,   &
          0.0_rk8, 9.0_rk8, -6.0_rk8, 2.0_rk8, 0.0_rk8, -6.0_rk8,     &
          4.0_rk8, 8*0.0_rk8, 3.0_rk8, 0.0_rk8, -9.0_rk8, 6.0_rk8,    &
         -2.0_rk8, 0.0_rk8, 6.0_rk8, -4.0_rk8, 10*0.0_rk8, 9.0_rk8,   &
         -6.0_rk8, 2*0.0_rk8, -6.0_rk8, 4.0_rk8, 2*0.0_rk8, 3.0_rk8,  &
         -2.0_rk8, 6*0.0_rk8, -9.0_rk8, 6.0_rk8, 2*0.0_rk8, 6.0_rk8,  &
         -4.0_rk8, 4*0.0_rk8, 1.0_rk8, 0.0_rk8, -3.0_rk8, 2.0_rk8,    &
         -2.0_rk8, 0.0_rk8, 6.0_rk8, -4.0_rk8, 1.0_rk8, 0.0_rk8,      &
         -3.0_rk8, 2.0_rk8, 8*0.0_rk8, -1.0_rk8, 0.0_rk8, 3.0_rk8,    &
         -2.0_rk8, 1.0_rk8, 0.0_rk8, -3.0_rk8, 2.0_rk8, 10*0.0_rk8,   &
         -3.0_rk8, 2.0_rk8, 2*0.0_rk8, 3.0_rk8, -2.0_rk8, 6*0.0_rk8,  &
          3.0_rk8, -2.0_rk8, 2*0.0_rk8, -6.0_rk8, 4.0_rk8, 2*0.0_rk8, &
          3.0_rk8, -2.0_rk8, 0.0_rk8, 1.0_rk8, -2.0_rk8, 1.0_rk8,     &
          5*0.0_rk8, -3.0_rk8, 6.0_rk8, -3.0_rk8, 0.0_rk8, 2.0_rk8,   &
         -4.0_rk8, 2.0_rk8, 9*0.0_rk8, 3.0_rk8, -6.0_rk8, 3.0_rk8,    &
          0.0_rk8, -2.0_rk8, 4.0_rk8, -2.0_rk8, 10*0.0_rk8, -3.0_rk8, &
          3.0_rk8, 2*0.0_rk8, 2.0_rk8, -2.0_rk8, 2*0.0_rk8, -1.0_rk8, &
          1.0_rk8, 6*0.0_rk8, 3.0_rk8, -3.0_rk8, 2*0.0_rk8, -2.0_rk8, &
          2.0_rk8, 5*0.0_rk8, 1.0_rk8, -2.0_rk8, 1.0_rk8, 0.0_rk8,    &
         -2.0_rk8, 4.0_rk8, -2.0_rk8, 0.0_rk8, 1.0_rk8, -2.0_rk8,     &
          1.0_rk8, 9*0.0_rk8, -1.0_rk8, 2.0_rk8, -1.0_rk8, 0.0_rk8,   &
          1.0_rk8, -2.0_rk8, 1.0_rk8, 10*0.0_rk8, 1.0_rk8, -1.0_rk8,  &
          2*0.0_rk8, -1.0_rk8, 1.0_rk8, 6*0.0_rk8, -1.0_rk8, 1.0_rk8, &
          2*0.0_rk8, 2.0_rk8, -2.0_rk8, 2*0.0_rk8, -1.0_rk8, 1.0_rk8/

  ! Water classes: 14 (inland water) and 15 (ocean) of the land use
  ! (ibnty = 1), 14 (water) of the soil texture (ibnty = 2)
  data lndwt /26*.false.,.true.,.true.,.true.,15*.false./

  contains

  integer(ik4) function inear(x,m)
    implicit none
    real(rk8), intent(in) :: x
    integer(ik4), intent(in) :: m
    if (.not. lonwrap) then
      inear = min(max(nint(x),1),m)
    else
      inear = nint(x)
      if (inear < 1) then
        inear = inear + m
      end if
      if (inear > m) then
        inear = inear - m
      end if
    end if
  end function inear

  integer(ik4) function jnear(y,n)
    implicit none
    real(rk8), intent(in) :: y
    integer(ik4), intent(in) :: n
    jnear = min(max(nint(y),1),n)
  end function jnear

  integer(ik4) function ifloor(x,m)
    implicit none
    real(rk8), intent(in) :: x
    integer(ik4), intent(in) :: m
    if (.not. lonwrap) then
      ifloor = min(max(floor(x),1),m)
    else
      ifloor = floor(x)
      if (ifloor < 1) then
        ifloor = ifloor + m
      end if
      if (ifloor > m) then
        ifloor = ifloor - m
      end if
    end if
  end function ifloor

  integer(ik4) function jfloor(y,n)
    implicit none
    real(rk8), intent(in) :: y
    integer(ik4), intent(in) :: n
    jfloor = min(max(floor(y),1),n)
  end function jfloor

  real(rkx) function nearpoint(x,y,m,n,grid)
    implicit none
    integer(ik4), intent(in) :: m, n
    real(rk8), intent(in) :: x, y
    real(rkx), intent(in), dimension(m,n) :: grid
    nearpoint = grid(inear(x,m),jnear(y,n))
  end function nearpoint

  real(rkx) function mostaround(x,y,m,n,grid,nbox,ibnty,h2opct)
    implicit none
    integer(ik4), intent(in) :: m, n, nbox, ibnty
    real(rk8), intent(in) :: x, y
    real(rkx), intent(in), dimension(m,n) :: grid
    real(rkx), intent(in) :: h2opct

    real(rk8), dimension(nbox*nbox) :: binval, bindist
    real(rk8) :: dist, rx, ry, wtp
    integer(ik4) :: ii0, jj0, ii, jj
    integer(ik4) :: totpoints, i, j, k, lastc, hbox

    hbox = nbox / 2
    totpoints = nbox*nbox
    ! The nbox x nbox source points centred on (x,y), as in pctaround
    ii0 = ifloor(x,m)-hbox
    jj0 = jfloor(y,n)-hbox
    do i = 1, nbox
      do j = 1, nbox
        rx = real(ii0 + i,rk8)
        ry = real(jj0 + j,rk8)
        ii = ifloor(rx,m)
        jj = jfloor(ry,n)
        binval((i-1)*nbox+j) = grid(ii,jj)
        bindist((i-1)*nbox+j) = sqrt((x-rx)**2+(y-ry)**2)
      end do
    end do
    bincnt = 0
    bmindist = d_two*real(nbox,rk8)
    do i = 1, totpoints
      k = int(binval(i))
      if ( k < 1 .or. k > maxbins ) cycle
      bincnt(k) = bincnt(k) + 1
      if (bindist(i) < bmindist(k)) bmindist(k) = bindist(i)
    end do
    ! Set point to land if less than h2opct percent of water
    wtp = (real(sum(bincnt,mask=lndwt(ibnty,:)),rk8)/real(totpoints,rk8))*d_100
    if (wtp > d_zero .and. wtp < h2opct) then
      if (ibnty == 1) then
        bincnt(14) = 0
        bincnt(15) = 0
      else
        bincnt(14) = 0
      end if
    end if
    mostaround = -d_one
    lastc = -1
    dist = maxval(bmindist) + d_one
    do i = 1, maxbins
      if (bincnt(i) > 0) then
        if (bincnt(i) > lastc) then
          mostaround = real(i,rkx)
          dist = bmindist(i)
          lastc = bincnt(i)
        else if (bincnt(i) == lastc) then
          if (bmindist(i) < dist) then
            mostaround = real(i,rkx)
            dist = bmindist(i)
            lastc = bincnt(i)
          end if
        end if
      end if
    end do
  end function mostaround

  real(rkx) function pctaround(x,y,m,n,grid,nbox,ival)
    implicit none
    integer(ik4), intent(in) :: m, n, ival, nbox
    real(rk8), intent(in) :: x, y
    real(rkx), intent(in), dimension(m,n) :: grid
    integer(ik4) :: ii0, jj0, ii, jj
    integer(ik4) :: i, j
    real(rk8) :: rx, ry, pc, npc

    pc = d_zero
    npc = real(nbox*nbox,rk8)
    ii0 = ifloor(x,m)
    jj0 = jfloor(y,n)
    do i = 1, nbox
      do j = 1, nbox
        rx = real(ii0 + i - nbox/2,rk8)
        ry = real(jj0 + j - nbox/2,rk8)
        ii = ifloor(rx,m)
        jj = jfloor(ry,n)
        if (int(grid(ii,jj)) == ival) then
          pc = pc + 1
        end if
      end do
    end do
    pctaround = real(pc/npc*100_rk8,rkx)
  end function pctaround

  real(rkx) function bilinear(x,y,m,n,grid)
    implicit none
    integer(ik4), intent(in) :: m, n
    real(rk8), intent(in) :: x, y
    real(rkx), intent(in), dimension(m,n) :: grid

    real(rk8) :: dx, dy, p12, p03
    real(rk8) :: ii0, jj0, ii1, jj1, ii2, jj2, ii3, jj3
    integer(ik4) :: i0, j0, i1, j1, i2, j2, i3, j3

    !-----bilinear interpolation among four grid values

    if (.not. lonwrap) then
      ii0 = real(min(max(floor(x),1),m),rk8)
      ii2 = real(min(max(ceiling(x),1),m),rk8)
      dx = (x-ii0)
    else
      ii0 = floor(x)
      ii2 = ceiling(x)
      dx = (x-ii0)
      if (ii0 < 1) then
        ii0 = real(m,rk8)
      end if
      if (ii2 > m) then
        ii2 = d_one
      end if
    end if
    ii1 = ii0
    ii3 = ii2
    jj0 = real(min(max(floor(y),1),n),rk8)
    dy = (y-jj0)
    jj3 = jj0
    jj1 = real(min(max(ceiling(y),1),n),rk8)
    jj2 = jj1

    i0 = int(ii0)
    j0 = int(jj0)
    i1 = int(ii1)
    j1 = int(jj1)
    i2 = int(ii2)
    j2 = int(jj2)
    i3 = int(ii3)
    j3 = int(jj3)
    p12 = dx*grid(i2,j2)+(d_one-dx)*grid(i1,j1)
    p03 = dx*grid(i3,j3)+(d_one-dx)*grid(i0,j0)
    bilinear = real(dy*p12+(d_one-dy)*p03,rkx)
  end function bilinear

  real(rkx) function dwgt(x,y,m,n,grid,nb)
    implicit none
    integer(ik4), intent(in) :: m, n, nb
    real(rk8), intent(in) :: x, y
    real(rkx), intent(in), dimension(m,n) :: grid

    real(rk8) :: dx, pp, f
    real(rk8) :: ii0, jj0
    integer(ik4) :: i, j, ii, jj, iii, jjj, nh

    !-----distance weight with radius of influence

    nh = nb / 2
    if (.not. lonwrap) then
      ii0 = real(min(max(floor(x),1),m),rk8)
      jj0 = real(min(max(floor(y),1),n),rk8)
      ii = int(ii0)
      jj = int(jj0)
      pp = 0.0_rk8
      f = 0.0_rk8
      do j = jj - nh, jj + nh
        do i = ii - nh, ii + nh
          iii = max(1,min(m,i))
          jjj = max(1,min(n,j))
          dx = max(1.0e-10_rk8,sqrt((x-real(i,rk8))**2+(y-real(j,rk8))**2))
          pp = pp + d_one/dx
          f = f + grid(iii,jjj)/dx
        end do
      end do
    else
      ! The distances are measured with the unwrapped index i, the grid
      ! is read at the wrapped one
      ii = floor(x)
      jj0 = real(min(max(floor(y),1),n),rk8)
      jj = int(jj0)
      pp = 0.0_rk8
      f = 0.0_rk8
      do j = jj - nh, jj + nh
        do i = ii - nh, ii + nh
          iii = modulo(i-1,m) + 1
          jjj = max(1,min(n,j))
          dx = max(1.0e-10_rk8,sqrt((x-real(i,rk8))**2+(y-real(j,rk8))**2))
          pp = pp + d_one/dx
          f = f + grid(iii,jjj)/dx
        end do
      end do
    end if
    dwgt = real(f / pp,rkx)
  end function dwgt

  real(rkx) function bicubic(x,y,m,n,grid)
    implicit none
    integer(ik4), intent(in) :: m, n
    real(rk8), intent(in) :: x, y
    real(rkx), intent(in), dimension(m,n) :: grid
    real(rk8), dimension(4) :: f, f1, f12, f2
    real(rk8) :: xl, xu, yl, yu
    integer(ik4) :: i, ii, j, mm, nn, im, imp1, imn1

    mm = int(x)
    nn = int(y)
    if ( .not. lonwrap) then
      mm = max(2, min(m-2,mm))
    end if
    nn = max(2, min(n-2,nn))

    xl = real(mm,rk8)
    xu = real(mm + 1,rk8)
    yl = real(nn,rk8)
    yu = real(nn + 1,rk8)
    do j = nn, nn + 1
      do i = mm, mm + 1
        ii = 1 + (i-mm) + 3*(j-nn)
        if ( ii==5 ) ii = 3
        if (lonwrap) then
          im = i
          imp1 = i+1
          imn1 = i-1
          if ( i < 1 ) im = im+m
          if ( i > m ) im = i-m
          if ( imp1 < 1 ) imp1 = imp1+m
          if ( imp1 > m ) imp1 = i+1-m
          if ( imn1 < 1 ) imn1 = imn1+m
          if ( imn1 > m ) imn1 = i-1-m
        else
          im = i
          imp1 = i+1
          imn1 = i-1
        end if
        f(ii) = grid(im,j)
        f1(ii) = (grid(imp1,j)-grid(imn1,j))/(d_two)
        f2(ii) = (grid(im,j+1)-grid(im,j-1))/(d_two)
        f12(ii) = (grid(imp1,j+1)-grid(imp1,j-1)-&
                   grid(imn1,j+1)+grid(imn1,j-1))/(d_four)
      end do
    end do
    call bcuint(f,f1,f2,f12,xl,xu,yl,yu,x,y,bicubic)
  end function bicubic

  subroutine bcuint(y,y1,y2,y12,x1l,x1u,x2l,x2u,x1,x2,a)
    implicit none
    real(rk8), intent(in) :: x1, x1l, x1u, x2, x2l, x2u
    real(rkx), intent(out) :: a
    real(rk8), intent(in), dimension(4) :: y, y1, y12, y2
    integer(ik4) :: i
    real(rk8) :: t, u

    call bcucof(y,y1,y2,y12,x1u-x1l,x2u-x2l)
    t = (x1-x1l)/(x1u-x1l)
    u = (x2-x2l)/(x2u-x2l)
    a = d_zero
    do i = 4, 1, -1
      a = real(t*a + ((c(i,4)*u+c(i,3))*u+c(i,2))*u + c(i,1),rkx)
    end do
  end subroutine bcuint

  subroutine bcucof(y,y1,y2,y12,d1,d2)
    implicit none
    real(rk8), intent(in) :: d1, d2
    real(rk8), intent(in), dimension(4) :: y, y1, y12, y2
    real(rk8), dimension(16) :: cl, x
    real(rk8) :: d1d2, xx
    integer(ik4) :: i, j, k, l
    d1d2 = d1*d2
    do i = 1, 4
      x(i) = y(i)
      x(i+4) = y1(i)*d1
      x(i+8) = y2(i)*d2
      x(i+12) = y12(i)*d1d2
    end do
    do i = 1, 16
      xx = d_zero
      do k = 1, 16
        xx = xx + wt(i,k)*x(k)
      end do
      cl(i) = xx
    end do
    l = 0
    do i = 1, 4
      do j = 1, 4
        l = l + 1
        c(i,j) = cl(l)
      end do
    end do
  end subroutine bcucof
  !
  ! Interpolates input regolar lat/lon grid on output model grid
  !
  subroutine interp(ds,jx,iy,xlat,xlon,omt, &
                    imt,itype,ival,ibnty,h2opct,rdem)
    implicit none
    real(rk8) :: lnmn   ! Local copy of grdlnmn, continuous across the dateline
    integer(ik4), intent(in) :: iy, jx, itype
    real(rkx), intent(in), dimension(jx,iy) :: xlat, xlon
    real(rkx), intent(out), dimension(jx,iy) :: omt
    real(rkx), intent(in), dimension(nlonin,nlatin) :: imt
    real(rkx), intent(in) :: ds
    integer(ik4), intent(in), optional :: ival
    integer(ik4), intent(in), optional :: ibnty
    real(rkx), intent(in), optional :: h2opct, rdem

    integer(ik4) :: nbox, ii, jj
    integer, parameter :: nbmax = 100
    real(rk8) :: xx, yy, incx, incy, rincx, rincy, dd, drcm

    lnmn = grdlnmn
    incy = (grdltma-grdltmn)/real(nlatin-1,rk8)
    if ( lcrosstime ) then
      if ( lnmn > grdlnma ) then
        incx = ((360.0_rk8+grdlnma)-lnmn)/real(nlonin-1,rk8)
      else
        incx = (grdlnma-lnmn)/real(nlonin-1,rk8)
      end if
    else if ( lnmn > grdlnma ) then
      incx = (grdlnma+(360.0_rk8-lnmn))/real(nlonin-1,rk8)
      lnmn = -(360.0_rk8-lnmn)
    else
      incx = (grdlnma-lnmn)/real(nlonin-1,rk8)
    end if
    rincx = d_one/incx
    rincy = d_one/incy
    drcm = ds*sqrt(2.0_rk8)
    if ( present(rdem) ) then
      drcm = rdem*drcm
    end if

    ! yy and xx are the exact index values of a point j,i of the
    ! mesoscale mesh when projected onto an earth-grid of lat
    ! and lon for which terrain observations are available.

    select case (itype)
      case(1)
        do ii = 1, iy
          do jj = 1, jx
            yy = (xlat(jj,ii)-grdltmn)*rincy + d_one
            if (lcrosstime) then
              xx = (mod((xlon(jj,ii)+deg360),deg360)-lnmn) * &
                    rincx + d_one
            else
              xx = (xlon(jj,ii)-lnmn)*rincx + d_one
            end if
            omt(jj,ii) = bilinear(xx,yy,nlonin,nlatin,imt)
          end do
        end do
      case(2)
        do ii = 1, iy
          do jj = 1, jx
            yy = (xlat(jj,ii)-grdltmn)*rincy + d_one
            if (lcrosstime) then
              xx = (mod((xlon(jj,ii)+deg360),deg360)-lnmn) * &
                    rincx + d_one
            else
              xx = (xlon(jj,ii)-lnmn)*rincx + d_one
            end if
            omt(jj,ii) = bicubic(xx,yy,nlonin,nlatin,imt)
          end do
        end do
      case(3)
        do ii = 1, iy
          do jj = 1, jx
            yy = (xlat(jj,ii)-grdltmn)*rincy + d_one
            if (lcrosstime) then
              xx = (mod((xlon(jj,ii)+deg360),deg360)-lnmn) * &
                    rincx + d_one
            else
              xx = (xlon(jj,ii)-lnmn)*rincx + d_one
            end if
            omt(jj,ii) = nearpoint(xx,yy,nlonin,nlatin,imt)
          end do
        end do
      case(4,5,6)
        do ii = 1, iy
          do jj = 1, jx
            yy = (xlat(jj,ii)-grdltmn)*rincy + d_one
            if (lcrosstime) then
              xx = (mod((xlon(jj,ii)+deg360),deg360)-lnmn) * &
                    rincx + d_one
            else
              xx = (xlon(jj,ii)-lnmn)*rincx + d_one
            end if
            if (ii == 1 .or. ii == iy ) then
              omt(jj,ii) = nearpoint(xx,yy,nlonin,nlatin,imt)
              cycle
            end if
            if ( .not. lonwrap ) then
              if ( jj == 1 .or.  jj == jx ) then
                omt(jj,ii) = nearpoint(xx,yy,nlonin,nlatin,imt)
                cycle
              end if
            end if
            ! Diagonal of the source cell (floor+1, not ceiling: it is
            ! the same cell when the point falls exactly on a node)
            dd = gcdist_simple(real(grdltmn+incy*floor(yy),rkx),     &
                               real(lnmn+incx*floor(xx),rkx),     &
                               real(grdltmn+incy*(floor(yy)+1),rkx), &
                               real(lnmn+incx*(floor(xx)+1),rkx))
            nbox = min(max(nint(drcm/dd),2),nbmax)
            nbox = (nbox / 2) * 2
            if (itype == 4) then
              omt(jj,ii) = mostaround(xx,yy,nlonin,nlatin,imt,nbox,ibnty,h2opct)
            else if (itype == 5) then
              omt(jj,ii) = pctaround(xx,yy,nlonin,nlatin,imt,nbox,ival)
            else
              omt(jj,ii) = dwgt(xx,yy,nlonin,nlatin,imt,nbox)
            end if
          end do
        end do
      case default
        write(stderr,*) 'Unknown interpolation type'
        call die('interp')
    end select
  end subroutine interp

  !
  ! Statistics of the elevation imt (the DEM read by read_ncglob without
  ! resampling) inside the box of side ds (km) centred on each grid point:
  ! the mean slope (degrees) and the standard deviation of the elevation
  ! (m). The slope of a DEM pixel is the magnitude of its centred gradient.
  ! Values below -1000 m are missing data. If the box is smaller than a
  ! DEM pixel, the nearest pixel is used.
  !
  subroutine topostats(ds,jx,iy,xlat,xlon,imt,slope,stddev)
    implicit none
    real(rk8) :: lnmn   ! Local copy of grdlnmn, continuous across the dateline
    integer(ik4), intent(in) :: iy, jx
    real(rkx), intent(in) :: ds
    real(rkx), intent(in), dimension(jx,iy) :: xlat, xlon
    real(rkx), intent(in), dimension(nlonin,nlatin) :: imt
    real(rkx), intent(out), dimension(jx,iy) :: slope, stddev
    real(rkx), parameter :: zmiss = -1000.0_rkx
    integer(ik4) :: ii, jj, k, l, kc, lc, nkx, nly, n, ns
    real(rk8) :: incx, incy, xx, yy, dym, dxm, dxl, gx, gy
    real(rk8) :: half, zm, zv, sm, plat

    lnmn = grdlnmn
    incy = (grdltma-grdltmn)/real(nlatin-1,rk8)
    if ( lcrosstime ) then
      if ( lnmn > grdlnma ) then
        incx = ((360.0_rk8+grdlnma)-lnmn)/real(nlonin-1,rk8)
      else
        incx = (grdlnma-lnmn)/real(nlonin-1,rk8)
      end if
    else if ( lnmn > grdlnma ) then
      incx = (grdlnma+(360.0_rk8-lnmn))/real(nlonin-1,rk8)
      lnmn = -(360.0_rk8-lnmn)
    else
      incx = (grdlnma-lnmn)/real(nlonin-1,rk8)
    end if
    ! Pixel size along a meridian (m) and half side of the box (m)
    dym = earthrad_r8*incy*degrad_r8
    half = 500.0_rk8*real(ds,rk8)

    do ii = 1, iy
      do jj = 1, jx
        yy = (xlat(jj,ii)-grdltmn)/incy + d_one
        if ( lcrosstime ) then
          xx = (mod((xlon(jj,ii)+deg360),deg360)-lnmn)/incx + d_one
        else
          xx = (xlon(jj,ii)-lnmn)/incx + d_one
        end if
        lc = nint(yy)
        kc = nint(xx)
        dxm = max(earthrad_r8*cos(xlat(jj,ii)*degrad_r8)*incx*degrad_r8, &
                  1.0_rk8)
        nly = int(half/dym)
        nkx = int(half/dxm)
        ! Mean elevation and mean slope
        n = 0
        ns = 0
        zm = 0.0_rk8
        sm = 0.0_rk8
        do l = max(lc-nly,1), min(lc+nly,nlatin)
          plat = grdltmn + real(l-1,rk8)*incy
          dxl = max(earthrad_r8*cos(plat*degrad_r8)*incx*degrad_r8,1.0_rk8)
          do k = max(kc-nkx,1), min(kc+nkx,nlonin)
            if ( imt(k,l) < zmiss ) cycle
            n = n + 1
            zm = zm + imt(k,l)
            if ( l > 1 .and. l < nlatin .and. k > 1 .and. k < nlonin ) then
              if ( imt(k-1,l) < zmiss .or. imt(k+1,l) < zmiss .or. &
                   imt(k,l-1) < zmiss .or. imt(k,l+1) < zmiss ) cycle
              gx = (imt(k+1,l)-imt(k-1,l))/(2.0_rk8*dxl)
              gy = (imt(k,l+1)-imt(k,l-1))/(2.0_rk8*dym)
              sm = sm + atan(sqrt(gx*gx+gy*gy))
              ns = ns + 1
            end if
          end do
        end do
        if ( ns > 0 ) then
          slope(jj,ii) = real(raddeg_r8*sm/real(ns,rk8),rkx)
        else
          slope(jj,ii) = 0.0_rkx
        end if
        ! Standard deviation of the elevation
        if ( n > 1 ) then
          zm = zm/real(n,rk8)
          zv = 0.0_rk8
          do l = max(lc-nly,1), min(lc+nly,nlatin)
            do k = max(kc-nkx,1), min(kc+nkx,nlonin)
              if ( imt(k,l) < zmiss ) cycle
              zv = zv + (imt(k,l)-zm)**2
            end do
          end do
          stddev(jj,ii) = real(sqrt(zv/real(n,rk8)),rkx)
        else
          stddev(jj,ii) = 0.0_rkx
        end if
      end do
    end do
  end subroutine topostats

  subroutine puddlefilter(jx,iy,omt)
    implicit none
    integer(ik4), intent(in) :: jx, iy
    real(rkx), intent(inout), dimension(jx,iy) :: omt
    logical, allocatable, dimension(:,:) :: visited
    integer(ik4), allocatable, dimension(:,:) :: cnodes
    integer(ik4), parameter :: iminc = 6
    integer(ik4) :: i, j, icount

    allocate(visited(jx,iy),cnodes(jx*iy,2))
    visited(:,:) = .false.
    do i = 1, iy
      do j = 1, jx
        if ( int(omt(j,i)) == iocn .and. .not. visited(j,i) ) then
          call find_cluster(jx,iy,omt,visited,j,i,cnodes,icount)
          if ( icount < iminc ) then
            call remove_cluster(jx,iy,omt,cnodes,icount)
          end if
        end if
      end do
    end do
    deallocate(visited,cnodes)
  end subroutine puddlefilter
  !
  ! The ocean points connected through their sides to (j0,i0), found with
  ! an explicit stack: nodes(1:ic) holds the points of the cluster, and
  ! the points not yet expanded are nodes(next:ic).
  !
  subroutine find_cluster(nj,ni,omt,visited,j0,i0,nodes,ic)
    implicit none
    integer(ik4), intent(in) :: i0, j0, ni, nj
    real(rkx), intent(in), dimension(nj,ni) :: omt
    logical, intent(inout), dimension(nj,ni) :: visited
    integer(ik4), intent(inout), dimension(nj*ni,2) :: nodes
    integer(ik4), intent(out) :: ic
    integer(ik4), dimension(4), parameter :: dj = [1,-1,0,0]
    integer(ik4), dimension(4), parameter :: di = [0,0,1,-1]
    integer(ik4) :: next, k, i, j, ii, jj

    ic = 1
    nodes(1,1) = j0
    nodes(1,2) = i0
    visited(j0,i0) = .true.
    next = 1
    do while ( next <= ic )
      j = nodes(next,1)
      i = nodes(next,2)
      next = next + 1
      do k = 1, 4
        jj = j + dj(k)
        ii = i + di(k)
        if ( ii < 1 .or. ii > ni .or. jj < 1 .or. jj > nj ) cycle
        if ( int(omt(jj,ii)) /= iocn .or. visited(jj,ii) ) cycle
        visited(jj,ii) = .true.
        ic = ic + 1
        nodes(ic,1) = jj
        nodes(ic,2) = ii
      end do
    end do
  end subroutine find_cluster

  subroutine remove_cluster(nj,ni,omt,nodes,ic)
    implicit none
    integer(ik4), intent(in) :: nj, ni
    real(rkx), intent(inout), dimension(nj,ni) :: omt
    integer(ik4), intent(in), dimension(nj*ni,2) :: nodes
    integer(ik4), intent(in) :: ic
    integer(ik4), dimension(maxbins) :: cnt
    integer(ik4) :: i, j, ii, jj, k, kk, imax(1)
    do k = 1, ic
      j = nodes(k,1)
      i = nodes(k,2)
      cnt(:) = 0
      do ii = i-1, i+1
        do jj = j-1, j+1
          if ( jj == j .and. ii == i .or. &
               jj < 1 .or. jj > nj .or. &
               ii < 1 .or. ii > ni ) cycle
          kk = int(omt(jj,ii))
          if ( kk == iocn ) cycle
          ! Not a class (missing data)
          if ( kk < 1 .or. kk > maxbins ) cycle
          cnt(kk) = cnt(kk) + 1
        end do
      end do
      ! No land class around: the point stays ocean
      if ( maxval(cnt) == 0 ) cycle
      imax = maxloc(cnt)
      omt(j,i) = real(imax(1),rkx)
    end do
  end subroutine remove_cluster

  subroutine mxmnll(jx,iy,xlon,xlat,iband)
    implicit none
    integer(ik4), intent(in) :: iy, jx, iband
    real(rkx), dimension(jx,iy), intent(in) :: xlat, xlon

    real(rk8) :: xtstlon1, xtstlon2
    real(rk8), parameter :: coord_eps = 0.001_rk8
    !
    ! PURPOSE : FINDS THE MAXIMUM AND MINIMUM LATITUDE AND LONGITUDE
    !
    xminlat = floor(minval(xlat))
    xmaxlat = ceiling(maxval(xlat))

    if ( iband==1 ) then
      xminlon  = -deg180
      xmaxlon  =  deg180
      xtstlon1 = xminlon
      xtstlon2 = xmaxlon
    else if ( abs(xminlat+deg90) < coord_eps .or. &
              abs(xmaxlat-deg90) < coord_eps ) then
      xminlon  = -deg180
      xmaxlon  =  deg180
      xtstlon1 = xminlon
      xtstlon2 = xmaxlon
    else
      xminlon  = floor(minval(xlon(1,:)))
      xmaxlon  = ceiling(maxval(xlon(jx,:)))
      xtstlon1 = floor(maxval(xlon(1,:)))
      xtstlon2 = ceiling(minval(xlon(jx,:)))
    end if

    if ( abs(xminlon-xmaxlon) < coord_eps ) then
      xminlon  = -deg180
      xmaxlon  =  deg180
      xtstlon1 = xminlon
      xtstlon2 = xmaxlon
    end if

    lonwrap = .false.
    lcrosstime = .false.
    if ( (xmaxlon-xminlon) > (deg360-coord_eps) ) then
      lonwrap = .true.
      write(stdout,*) 'Special case for longitude wrapping'
    end if
    if ( abs(xminlon - xtstlon1) > deg180 .or.   &
         abs(xmaxlon - xtstlon2) > deg180 .or.   &
         xminlon > deg00 .and. xmaxlon < deg00 ) then
      lcrosstime = .true.
      if ( xminlon < deg00 .and. xtstlon1 > deg00 ) xminlon = xtstlon1
      if ( xmaxlon > deg00 .and. xtstlon2 < deg00 ) xmaxlon = xtstlon2
      write(stdout,*) 'Special case for timeline crossing'
    end if

    write(stdout,*) 'Calculated large extrema:'
    write(stdout,*) '         MINLAT = ', xminlat
    write(stdout,*) '         MAXLAT = ', xmaxlat
    write(stdout,*) '         MINLON = ', xminlon
    write(stdout,*) '         MAXLON = ', xmaxlon

  end subroutine mxmnll

  ! Equal-area elevation quantiles of the DEM pixels in each coarse cell
  ! of a subgrid (nsg x nsg points per cell, cell size ds km). The nsg**2
  ! quantile means, in ascending order, are stored in hq at the subgrid
  ! points of the cell, row by row.
  subroutine topoquantiles(ds,nsg,jx,iy,xlat,xlon,imt,hq)
    implicit none
    real(rkx), intent(in) :: ds
    integer(ik4), intent(in) :: nsg, iy, jx
    real(rkx), intent(in), dimension(jx,iy) :: xlat, xlon
    real(rkx), intent(in), dimension(nlonin,nlatin) :: imt
    real(rkx), intent(out), dimension(jx,iy) :: hq
    real(rkx), parameter :: zmiss = -1000.0_rkx
    real(rk8), allocatable, dimension(:) :: z
    real(rk8) :: lnmn, incx, incy, xx, yy, dym, dxm, half, clat, clon
    real(rk8) :: lon, lon0
    integer(ik4) :: ic, jc, ii, jj, k, kk, l, kc, lc, nkx, nly, n, nq, q
    integer(ik4) :: n1, n2

    lnmn = grdlnmn
    incy = (grdltma-grdltmn)/real(nlatin-1,rk8)
    if ( lcrosstime ) then
      if ( lnmn > grdlnma ) then
        incx = ((360.0_rk8+grdlnma)-lnmn)/real(nlonin-1,rk8)
      else
        incx = (grdlnma-lnmn)/real(nlonin-1,rk8)
      end if
    else if ( lnmn > grdlnma ) then
      incx = (grdlnma+(360.0_rk8-lnmn))/real(nlonin-1,rk8)
      lnmn = -(360.0_rk8-lnmn)
    else
      incx = (grdlnma-lnmn)/real(nlonin-1,rk8)
    end if
    dym = earthrad_r8*incy*degrad_r8
    half = 500.0_rk8*real(ds,rk8)
    nq = nsg*nsg
    nly = int(half/dym)
    allocate(z((2*nly+1)*(2*nly+1)))

    hq(:,:) = 0.0_rkx
    do ic = 1, iy/nsg
      do jc = 1, jx/nsg
        ! Cell centre: mean of its subgrid points, with the longitudes
        ! within 180 degrees of the first point of the cell
        clat = 0.0_rk8
        clon = 0.0_rk8
        lon0 = xlon((jc-1)*nsg+1,(ic-1)*nsg+1)
        do ii = (ic-1)*nsg+1, ic*nsg
          do jj = (jc-1)*nsg+1, jc*nsg
            clat = clat + xlat(jj,ii)
            lon = xlon(jj,ii)
            if ( lon - lon0 >  180.0_rk8 ) lon = lon - 360.0_rk8
            if ( lon - lon0 < -180.0_rk8 ) lon = lon + 360.0_rk8
            clon = clon + lon
          end do
        end do
        clat = clat/real(nq,rk8)
        clon = clon/real(nq,rk8)
        if ( lcrosstime ) then
          clon = modulo(clon,360.0_rk8)
        else if ( clon > 180.0_rk8 ) then
          clon = clon - 360.0_rk8
        else if ( clon < -180.0_rk8 ) then
          clon = clon + 360.0_rk8
        end if
        yy = (clat-grdltmn)/incy + d_one
        xx = (clon-lnmn)/incx + d_one
        lc = nint(yy)
        kc = nint(xx)
        dxm = max(earthrad_r8*cos(clat*degrad_r8)*incx*degrad_r8,1.0_rk8)
        nkx = int(half/dxm)
        ! All the longitudes: the window continues across the 180 meridian
        if ( lonwrap ) nkx = min(nkx,(nlonin-1)/2)
        if ( (2*nly+1)*(2*nkx+1) > size(z) ) then
          deallocate(z)
          allocate(z((2*nly+1)*(2*nkx+1)))
        end if
        n = 0
        do l = max(lc-nly,1), min(lc+nly,nlatin)
          do k = kc-nkx, kc+nkx
            kk = k
            if ( lonwrap ) kk = modulo(k-1,nlonin) + 1
            if ( kk < 1 .or. kk > nlonin ) cycle
            if ( imt(kk,l) < zmiss ) cycle
            n = n + 1
            z(n) = imt(kk,l)
          end do
        end do
        if ( n == 0 ) cycle
        call heapsort(z,n)
        q = 0
        do ii = (ic-1)*nsg+1, ic*nsg
          do jj = (jc-1)*nsg+1, jc*nsg
            ! With fewer pixels than quantiles, quantiles share pixels
            n1 = min((q*n)/nq+1,n)
            n2 = max(((q+1)*n)/nq,n1)
            hq(jj,ii) = real(sum(z(n1:n2))/real(n2-n1+1,rk8),rkx)
            q = q + 1
          end do
        end do
      end do
    end do
    deallocate(z)
  end subroutine topoquantiles

  ! Hypsometric subgrid: in each coarse cell, the land subgrid points
  ! (mask > 1) take the highest of the elevation quantiles hq (from
  ! topoquantiles), assigned in the rank order of their own heights, so
  ! that the highest point gets the highest quantile. Water points keep
  ! their height, and the lowest quantiles go with them.
  subroutine hypsometric_subgrid(nsg,jx,iy,mask,hq,ht)
    implicit none
    integer(ik4), intent(in) :: nsg, iy, jx
    real(rkx), intent(in), dimension(jx,iy) :: mask, hq
    real(rkx), intent(inout), dimension(jx,iy) :: ht
    integer(ik4), dimension(nsg*nsg) :: jl, il
    real(rkx), dimension(nsg*nsg) :: q
    integer(ik4) :: ic, jc, ii, jj, nq, nl, k, m, kmin
    real(rkx) :: hmin

    nq = nsg*nsg
    do ic = 1, iy/nsg
      do jc = 1, jx/nsg
        nl = 0
        k = 0
        do ii = (ic-1)*nsg+1, ic*nsg
          do jj = (jc-1)*nsg+1, jc*nsg
            k = k + 1
            q(k) = hq(jj,ii)
            if ( mask(jj,ii) > 1.0_rkx ) then
              nl = nl + 1
              jl(nl) = jj
              il(nl) = ii
            end if
          end do
        end do
        if ( nl == 0 ) cycle
        ! Land points in ascending order of their height
        do k = 1, nl-1
          kmin = k
          hmin = ht(jl(k),il(k))
          do m = k+1, nl
            if ( ht(jl(m),il(m)) < hmin ) then
              kmin = m
              hmin = ht(jl(m),il(m))
            end if
          end do
          if ( kmin /= k ) then
            m = jl(k)
            jl(k) = jl(kmin)
            jl(kmin) = m
            m = il(k)
            il(k) = il(kmin)
            il(kmin) = m
          end if
        end do
        do k = 1, nl
          ht(jl(k),il(k)) = q(nq-nl+k)
        end do
      end do
    end do
  end subroutine hypsometric_subgrid

  subroutine heapsort(a,n)
    implicit none
    integer(ik4), intent(in) :: n
    real(rk8), dimension(:), intent(inout) :: a
    integer(ik4) :: i, iend
    real(rk8) :: t

    do i = n/2, 1, -1
      call siftdown(a,i,n)
    end do
    do iend = n, 2, -1
      t = a(1)
      a(1) = a(iend)
      a(iend) = t
      call siftdown(a,1,iend-1)
    end do
  end subroutine heapsort

  subroutine siftdown(a,istart,iend)
    implicit none
    real(rk8), dimension(:), intent(inout) :: a
    integer(ik4), intent(in) :: istart, iend
    integer(ik4) :: root, child
    real(rk8) :: t

    root = istart
    do while ( 2*root <= iend )
      child = 2*root
      if ( child < iend ) then
        if ( a(child) < a(child+1) ) child = child + 1
      end if
      if ( a(root) < a(child) ) then
        t = a(root)
        a(root) = a(child)
        a(child) = t
        root = child
      else
        return
      end if
    end do
  end subroutine siftdown

end module mod_intldtr
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
