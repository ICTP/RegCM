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

module mod_mkrecharge
  use mod_realkinds, only : rkx
  use mod_intkinds, only : ik4
  use mod_dynparam, only : ds, i_band, inpglob, iysg, jxsg, nsg, pthsep, &
    roidem
  use mod_constants, only : d_zero
  use mod_grid, only : h_missing_value, xlat, xlon
  use mod_rdldtr, only : bestaround, gfclose, gfopen, gfread, globalfile

  implicit none

  private

  public :: mkrecharge

  ! Climatological groundwater recharge (net precipitation P-E, mm/s).
  ! CLM4.5 cold starts put the water table at equilibrium with it.

  character(len=16), parameter :: varname = 'RECHARGE'
  ! The climatological P-E is negative where the evaporation is fed by
  ! irrigation or lateral inflow: only values below this (mm/s, far below
  ! any evaporation rate) are missing data.
  real(rkx), parameter :: rechmin = -1.0_rkx

  contains

  subroutine mkrecharge(rechfile,mask,rech)
    implicit none
    character(len=*), intent(in) :: rechfile
    real(rkx), dimension(:,:), intent(in) :: mask
    real(rkx), dimension(:,:), intent(out) :: rech
    integer(ik4) :: j, i
    type(globalfile) :: gfile

    character(len=256) :: inpfile

    inpfile = trim(inpglob)//pthsep//'CLM45'// &
                             pthsep//'surface'//pthsep//rechfile
    call gfopen(gfile,inpfile,xlat,xlon,ds/nsg,roidem,i_band)
    call gfread(gfile,varname,rech,h_missing_value,rechmin)
    call gfclose(gfile)

    call bestaround(rech,h_missing_value)

    do i = 1, iysg
      do j = 1, jxsg
        if ( mask(j,i) < 0.5_rkx ) then
          rech(j,i) = h_missing_value
        else
          ! No recharge where the net precipitation is negative
          rech(j,i) = max(d_zero,rech(j,i))
        end if
      end do
    end do
  end subroutine mkrecharge

end module mod_mkrecharge
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
