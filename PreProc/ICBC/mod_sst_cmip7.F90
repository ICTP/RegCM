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

module mod_sst_cmip7

  use mod_realkinds, only : rkx
  use mod_cmip7_helper, only : cmip7_2d_var
  use mod_message, only : die
  use mod_dynparam, only : cmip7_model, dattyp, globidate1, globidate2, ical, &
    ssttyp
  use mod_sst_grid, only : open_sstfile, sstmm, writerec, xlat, xlon
  use mod_kdinterp, only : h_interpolate_cont, h_interpolator_destroy
  use mod_date, only : gregorian, noleap, y360, rcm_time_and_date, &
    rcm_time_interval, tochar, tohours, assignment(=), operator(+), &
    operator(-), operator(/=), operator(<), operator(<=), operator(==), &
    operator(>), operator(>=)
  use mod_stdio, only : stderr, stdout
  use mod_cmip7_ecea, only : read_sst_ecea
  use mod_cmip7_cccma, only : read_sst_cccma
  use mod_cmip7_cnrm, only : read_sst_cnrm
  use mod_cmip7_ukesm, only : read_sst_ukesm
  use netcdf

  implicit none

  private

  public :: cmip7_sst

  type(cmip7_2d_var) :: sst

  abstract interface
    subroutine read_cmip7_sst(id,var,lat,lon)
      import
      implicit none
      type(rcm_time_and_date), intent(in) :: id
      type(cmip7_2d_var), intent(inout) :: var
      real(rkx), dimension(:,:), pointer, contiguous, intent(in) :: lat, lon
    end subroutine read_cmip7_sst
  end interface

  contains

    subroutine cmip7_sst
      implicit none
      type(rcm_time_and_date) :: idate, idatef, idateo
      type(rcm_time_interval) :: tdif, step
      procedure(read_cmip7_sst), pointer :: read_func => null( )
      integer :: nsteps, n

      idateo = globidate1
      idatef = globidate2
      tdif = idatef-idateo

      dattyp = ssttyp

      select case (cmip7_model)
        case ( 'EC-Earth3-ESM-1-1' )
          if ( ical /= gregorian ) then
            write(stderr,*) 'EC-Earth3-ESM-1-1 requires gregorian calendar.'
            call die('sst','Calendar mismatch',1)
          end if
          read_func => read_sst_ecea
          sst%vname = 'tos'
          step = 86400
          nsteps = int(tohours(tdif))/24 + 1
        case ( 'UKESM1-3-LL' )
          if ( ical /= y360 ) then
            write(stderr,*) 'UKESM1-3-LL requires 360_day calendar.'
            call die('sst','Calendar mismatch',1)
          end if
          read_func => read_sst_ukesm
          sst%vname = 'tos'
          step = 86400
          nsteps = int(tohours(tdif))/24 + 1
        case ( 'CNRM-ESM2-1e' )
          if ( ical /= gregorian ) then
            write(stderr,*) 'CNRM-ESM2-1e requires gregorian calendar.'
            call die('sst','Calendar mismatch',1)
          end if
          read_func => read_sst_cnrm
          sst%vname = 'tos'
          step = 86400
          nsteps = int(tohours(tdif))/24 + 1
        case ( 'CanESM5-1' )
          if ( ical /= noleap ) then
            write(stderr,*) 'CanESM5-1 requires noleap calendar.'
            call die('sst','Calendar mismatch',1)
          end if
          read_func => read_sst_cccma
          sst%vname = 'tos'
          step = 86400
          nsteps = int(tohours(tdif))/24 + 1
        case default
          call die('sst','Unknown CMIP7 model: '//trim(cmip7_model),1)
      end select

      write (stdout,*) 'GLOBIDATE1 : ', tochar(globidate1)
      write (stdout,*) 'GLOBIDATE2 : ', tochar(globidate2)
      write (stdout,*) 'NSTEPS = ', nsteps

      call open_sstfile(idateo)

      allocate(sst%hint(1))

      idate = idateo
      do n = 1, nsteps
        call read_func(idate,sst,xlat,xlon)
        call h_interpolate_cont(sst%hint(1),sst%var,sstmm)
        call writerec(idate)
        write (stdout,*) 'WRITEN OUT SST DATA : ', tochar(idate)
        idate = idate + step
      end do

      call h_interpolator_destroy(sst%hint(1))
      deallocate(sst%hint)
    end subroutine cmip7_sst

end module mod_sst_cmip7

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
