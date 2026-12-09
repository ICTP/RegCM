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

module mod_mkwattab
  !
  ! Initial land state for a CLM cold start at the start date: volumetric
  ! water of the hydrologically active soil layers, temperature of the
  ! ground layers, snow water equivalent and water table depth. Soil
  ! water, temperature and snow are monthly climatologies (CESM2 CLM5
  ! land-hist 1985-2014, mksrf_soilclim.nc) interpolated linearly in time
  ! between the mid-month values around the start date. The temperature
  ! is moved to the domain elevation with the standard lapse rate, the
  ! snow scaled by exp(dz/hsnow) (at most fsnwmax), with dz the domain
  ! minus the source elevation, so that the snow of the mountains of a
  ! source cell is not spread on the valleys and plains in it.
  !
  use mod_realkinds, only : rkx
  use mod_intkinds, only : ik4
  use mod_constants, only : d_one, d_zero, lrate
  use mod_dynparam, only : ds, i_band, inpglob, iysg, jxsg, nsg, pthsep, &
    roidem
  use mod_grid, only : h_missing_value, xlat, xlon
  use mod_rdldtr, only : bestaround, gfclose, gfopen, gfread, globalfile

  implicit none

  private

  public :: mkwattab

  character(len=16), parameter :: h2oname = 'H2OSOI'
  character(len=16), parameter :: tsoname = 'TSOI'
  character(len=16), parameter :: snwname = 'SNW'
  character(len=16), parameter :: zsrname = 'ZSRC'
  character(len=16), parameter :: zwtname = 'ZWT'

  integer(ik4), parameter :: nmon = 12
  real(rkx), parameter :: hsnow = 500.0_rkx
  real(rkx), parameter :: fsnwmax = 3.0_rkx

  contains

  subroutine mkwattab(watfile,mon,day,mask,topo,h2osoi,tsoi,snw,zwt)
    implicit none
    character(len=*), intent(in) :: watfile
    integer(ik4), intent(in) :: mon, day
    real(rkx), dimension(:,:), intent(in) :: mask, topo
    real(rkx), dimension(:,:,:), intent(out) :: h2osoi, tsoi
    real(rkx), dimension(:,:), intent(out) :: snw, zwt
    real(rkx), dimension(:,:,:,:), allocatable :: v4
    real(rkx), dimension(:,:,:), allocatable :: v3
    real(rkx), dimension(:,:), allocatable :: zsrc
    integer(ik4) :: n, j, i, nlev, ngrd, m1, m2
    real(rkx) :: x, w2
    type(globalfile) :: gfile
    character(len=256) :: inpfile

    nlev = size(h2osoi,3)
    ngrd = size(tsoi,3)
    !
    ! Climatology values are at mid-month (day 16)
    !
    x = real(mon,rkx) + real(day-16,rkx)/30.0_rkx
    m1 = floor(x)
    w2 = x - real(m1,rkx)
    m2 = m1 + 1
    m1 = modulo(m1-1,nmon) + 1
    m2 = modulo(m2-1,nmon) + 1

    inpfile = trim(inpglob)//pthsep//'CLM45'// &
                             pthsep//'surface'//pthsep//watfile
    call gfopen(gfile,inpfile,xlat,xlon,ds/nsg,roidem,i_band)

    allocate(v4(jxsg,iysg,nlev,nmon))
    call gfread(gfile,h2oname,v4,h_missing_value)
    call bestaround(v4,h_missing_value)
    h2osoi = (d_one-w2)*v4(:,:,:,m1) + w2*v4(:,:,:,m2)
    deallocate(v4)

    allocate(v4(jxsg,iysg,ngrd,nmon))
    call gfread(gfile,tsoname,v4,h_missing_value)
    call bestaround(v4,h_missing_value)
    tsoi = (d_one-w2)*v4(:,:,:,m1) + w2*v4(:,:,:,m2)
    deallocate(v4)

    allocate(v3(jxsg,iysg,nmon))
    call gfread(gfile,snwname,v3,d_zero)
    call bestaround(v3,h_missing_value)
    snw = (d_one-w2)*v3(:,:,m1) + w2*v3(:,:,m2)
    deallocate(v3)

    allocate(zsrc(jxsg,iysg))
    call gfread(gfile,zsrname,zsrc,d_zero)
    call bestaround(zsrc,h_missing_value)
    call gfread(gfile,zwtname,zwt,h_missing_value)
    call bestaround(zwt,h_missing_value)
    call gfclose(gfile)

    do i = 1, iysg
      do j = 1, jxsg
        if ( mask(j,i) < 0.5_rkx ) then
          h2osoi(j,i,:) = h_missing_value
          tsoi(j,i,:) = h_missing_value
          snw(j,i) = h_missing_value
          zwt(j,i) = h_missing_value
        else
          do n = 1, nlev
            h2osoi(j,i,n) = min(max(d_zero,h2osoi(j,i,n)),d_one)
          end do
          do n = 1, ngrd
            tsoi(j,i,n) = tsoi(j,i,n) - lrate*(topo(j,i)-zsrc(j,i))
          end do
          snw(j,i) = max(d_zero,snw(j,i)) * &
            min(fsnwmax,exp((topo(j,i)-zsrc(j,i))/hsnow))
          zwt(j,i) = max(d_zero,zwt(j,i))
        end if
      end do
    end do
    deallocate(zsrc)
  end subroutine mkwattab

end module mod_mkwattab
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
