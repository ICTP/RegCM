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

module mod_mkbaseflow
  use mod_realkinds, only : rkx
  use mod_intkinds, only : ik4
  use mod_dynparam, only : ds, i_band, inpglob, iysg, jxsg, nsg, pthsep, &
    roidem
  use mod_constants, only : d_zero
  use mod_grid, only : h_missing_value, xlat, xlon
  use mod_rdldtr, only : bestaround, gfclose, gfopen, gfread, globalfile

  implicit none

  private

  public :: mkbaseflow

  ! Active groundwater storage S = Qb/K (mm): the observed baseflow Qb
  ! over its recession constant K (GSCD, Beck et al. 2015). CLM4.5 can
  ! map it to the decay length of the baseflow with the water table.

  character(len=16), parameter :: varname = 'BF_STORAGE'

  contains

  subroutine mkbaseflow(bffile,mask,bfs)
    implicit none
    character(len=*), intent(in) :: bffile
    real(rkx), dimension(:,:), intent(in) :: mask
    real(rkx), dimension(:,:), intent(out) :: bfs
    integer(ik4) :: j, i
    type(globalfile) :: gfile

    character(len=256) :: inpfile

    inpfile = trim(inpglob)//pthsep//'CLM45'// &
                             pthsep//'surface'//pthsep//bffile
    call gfopen(gfile,inpfile,xlat,xlon,ds/nsg,roidem,i_band)
    call gfread(gfile,varname,bfs,h_missing_value)
    call gfclose(gfile)

    call bestaround(bfs,h_missing_value)

    do i = 1, iysg
      do j = 1, jxsg
        if ( mask(j,i) < 0.5_rkx ) then
          bfs(j,i) = h_missing_value
        else
          ! No data nearby: keep it missing, the model uses baseflow_decay
          if ( bfs(j,i) > h_missing_value ) then
            bfs(j,i) = max(d_zero,bfs(j,i))
          end if
        end if
      end do
    end do
  end subroutine mkbaseflow

end module mod_mkbaseflow
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
