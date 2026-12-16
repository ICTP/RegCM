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

module mod_cmip7_helper

  use mod_intkinds, only : ik4
  use mod_realkinds, only : rkx
  use mod_date, only : rcm_time_and_date, assignment(=), operator(+), &
    operator(-), operator(/=), operator(<), operator(<=), operator(==), &
    operator(>), operator(>=)
  use mod_message, only : die
  use mod_dynparam, only : cmip7_atmo_grid_label, cmip7_experiment, &
    cmip7_inp, cmip7_model, cmip7_ocn_grid_label, cmip7_region, &
    cmip7_variant, dattyp, pthsep
  use mod_kdinterp, only : h_interpolator
  use mod_stdio, only : stderr
  use netcdf

  implicit none

  private

  type cmip7_horizontal_coordinates
    real(rkx), pointer, contiguous, dimension(:) :: lon1d => null( )
    real(rkx), pointer, contiguous, dimension(:) :: lat1d => null( )
    real(rkx), pointer, contiguous, dimension(:,:) :: lon2d => null( )
    real(rkx), pointer, contiguous, dimension(:,:) :: lat2d => null( )
  end type cmip7_horizontal_coordinates

  type cmip7_vertical_coordinate
    real(rkx), pointer, contiguous, dimension(:) :: plev => null( )
    real(rkx), pointer, contiguous, dimension(:) :: sigmar => null( )
    real(rkx) :: pss, pst, p0
    real(rkx), pointer, contiguous, dimension(:) :: ak => null( )
    real(rkx), pointer, contiguous, dimension(:) :: bk => null( )
    real(rkx), pointer, contiguous, dimension(:,:) :: topo => null( )
  end type cmip7_vertical_coordinate

  type cmip7_file
    character(len=1024) :: filename
    integer(ik4) :: ncid = -1
    integer(ik4) :: ivar = -1
    integer(ik4) :: nrec = -1
    type(rcm_time_and_date) :: first_date
    type(h_interpolator), pointer, contiguous, dimension(:) :: hint => null( )
  end type cmip7_file

  type, extends(cmip7_file) :: cmip7_2d_var
    character(len=8) :: vname
    integer(ik4) :: ni, nj
    real(rkx), pointer, contiguous, dimension(:,:) :: var => null( )
    type(cmip7_horizontal_coordinates), pointer :: hcoord => null( )
  end type cmip7_2d_var

  type, extends(cmip7_file) :: cmip7_3d_var
    character(len=8) :: vname
    integer(ik4) :: ni, nj, nk
    real(rkx), pointer, contiguous, dimension(:,:,:) :: var => null( )
    type(cmip7_horizontal_coordinates), pointer :: hcoord => null( )
    type(cmip7_vertical_coordinate), pointer :: vcoord => null( )
  end type cmip7_3d_var

  public :: cmip7_2d_var, cmip7_3d_var
  public :: cmip7_fxpath, cmip7_path
  public :: cmip7_error, cmip7_check_record

  contains

    character(len=1024) function cmip7_fxpath(ver,var) result(fpath)
      implicit none
      character(len=*), intent(in) :: var, ver
      character(len=24) :: fx_variant, fx_experiment, fx_model, fx_label
      character(len=24) :: fx_freq, fx_grid_label
      if ( dattyp == 'CMIP7' ) then
        select case ( cmip7_model )
          case ( 'EC-Earth3-ESM-1-1' )
            fpath = trim(cmip7_inp)//pthsep//'cmip7'//pthsep//'CMIP'//pthsep
            fpath = trim(fpath)//'EC-Earth-Consortium'//pthsep// &
                    trim(cmip7_model)//pthsep//'esm-hist'//pthsep
            fx_variant = cmip7_variant
            fx_freq = 'fx'
            fx_label = 'ti-u-hxy-u'
            fx_experiment = 'esm-hist'
            fx_model = cmip7_model
            fx_grid_label = cmip7_atmo_grid_label
          case ( 'UKESM1-3-LL' )
            fpath = trim(cmip7_inp)//pthsep//'cmip7'//pthsep//'CMIP'//pthsep
            fpath = trim(fpath)//'UKNCSP'//pthsep// &
                    trim(cmip7_model)//pthsep//'esm-hist'//pthsep
            fx_variant = cmip7_variant
            fx_freq = 'fx'
            fx_label = 'ti-u-hxy-u'
            fx_experiment = 'esm-hist'
            fx_model = cmip7_model
            fx_grid_label = cmip7_atmo_grid_label
          case ( 'CNRM-ESM2-1e' )
            fpath = trim(cmip7_inp)//pthsep//'cmip7'//pthsep//'CMIP'//pthsep
            fpath = trim(fpath)//'CNRM-CERFACS'//pthsep// &
                    trim(cmip7_model)//pthsep//'esm-hist'//pthsep
            fx_variant = cmip7_variant
            fx_freq = 'fx'
            fx_label = 'ti-u-hxy-u'
            fx_experiment = 'esm-hist'
            fx_model = cmip7_model
            fx_grid_label = cmip7_atmo_grid_label
          case ( 'CanESM5-1' )
            fpath = trim(cmip7_inp)//pthsep//'cmip7'//pthsep//'CMIP'//pthsep
            fpath = trim(fpath)//'CCCma'//pthsep// &
                    trim(cmip7_model)//pthsep//'esm-hist'//pthsep
            fx_variant = cmip7_variant
            fx_freq = 'fx'
            fx_label = 'ti-u-hxy-u'
            fx_experiment = 'esm-hist'
            fx_model = cmip7_model
            fx_grid_label = cmip7_atmo_grid_label
          case default
            call die(__FILE__, &
              'Unsupported cmip7 model: '//trim(cmip7_model),-1)
        end select
        fpath = trim(fpath)//trim(fx_variant)//pthsep//trim(cmip7_region)// &
          pthsep//'fx'//pthsep//trim(var)//pthsep//trim(fx_label)//pthsep// &
          trim(fx_grid_label)//pthsep//trim(ver)//pthsep// &
          trim(var)//'_'//trim(fx_label)//'_'//trim(fx_freq)//'_'// &
          trim(cmip7_region)//'_'//trim(fx_grid_label)//'_'// &
          trim(fx_model)//'_'//trim(fx_experiment)//'_'// &
          trim(fx_variant)//'.nc'
      end if
    end function cmip7_fxpath

    character(len=1024) function cmip7_path(year,freq,ver,var) result(fpath)
      implicit none
      integer(ik4), intent(in) :: year
      character(len=*), intent(in) :: var, freq, ver
      character(len=12) :: experiment, grid
      character(len=16) :: vlabel

      if ( dattyp == 'CMIP7' ) then
        select case ( cmip7_model )
          case ( 'EC-Earth3-ESM-1-1' )
            fpath = trim(cmip7_inp)//pthsep//'cmip7'//pthsep
            if ( var == 'tos' ) then
              vlabel = 'tavg-u-hxy-sea'
              grid = cmip7_ocn_grid_label
            else if ( var == 'co2' ) then
              ! Global mean near surface CO2
              vlabel = 'tavg-h2m-hxy-u'
              grid = 'g190'
            else if ( var == 'ps' ) then
              vlabel = 'tpt-u-hxy-u'
              grid = cmip7_atmo_grid_label
            else
              vlabel = 'tpt-al-hxy-u'
              grid = cmip7_atmo_grid_label
            end if
            ! The esm-hist experiment covers 1850-2021
            if ( year < 2022 ) then
              fpath = trim(fpath)//pthsep//'CMIP'//pthsep
              fpath = trim(fpath)//'EC-Earth-Consortium'//pthsep// &
                      trim(cmip7_model)//pthsep
              experiment = 'esm-hist'
            else
              fpath = trim(fpath)//pthsep//'ScenarioMIP'//pthsep
              fpath = trim(fpath)//'EC-Earth-Consortium'//pthsep// &
                      trim(cmip7_model)//pthsep
              experiment = trim(cmip7_experiment)
            end if
          case ( 'UKESM1-3-LL' )
            fpath = trim(cmip7_inp)//pthsep//'cmip7'//pthsep
            ! The winds are on the C grid u and v points, with their own
            ! grid labels.
            if ( var == 'tos' ) then
              vlabel = 'tavg-u-hxy-sea'
              grid = cmip7_ocn_grid_label
            else if ( var == 'ps' ) then
              vlabel = 'tpt-u-hxy-u'
              grid = cmip7_atmo_grid_label
            else if ( var == 'ua' ) then
              vlabel = 'tpt-al-hxy-u'
              grid = 'g108'
            else if ( var == 'va' ) then
              vlabel = 'tpt-al-hxy-u'
              grid = 'g109'
            else
              vlabel = 'tpt-al-hxy-u'
              grid = cmip7_atmo_grid_label
            end if
            ! The esm-hist experiment covers 1850-2021
            if ( year < 2022 ) then
              fpath = trim(fpath)//'CMIP'//pthsep
              experiment = 'esm-hist'
            else
              fpath = trim(fpath)//'ScenarioMIP'//pthsep
              experiment = trim(cmip7_experiment)
            end if
            fpath = trim(fpath)//'UKNCSP'//pthsep//trim(cmip7_model)//pthsep
          case ( 'CNRM-ESM2-1e' )
            fpath = trim(cmip7_inp)//pthsep//'cmip7'//pthsep
            if ( var == 'tos' ) then
              vlabel = 'tavg-u-hxy-sea'
              grid = cmip7_ocn_grid_label
            else if ( var == 'co2' .or. var == 'ch4' .or. var == 'n2o' ) then
              ! Monthly greenhouse gases on the model levels
              vlabel = 'tavg-al-hxy-u'
              grid = cmip7_atmo_grid_label
            else if ( var == 'ps' ) then
              vlabel = 'tpt-u-hxy-u'
              grid = cmip7_atmo_grid_label
            else
              vlabel = 'tpt-al-hxy-u'
              grid = cmip7_atmo_grid_label
            end if
            ! The esm-hist experiment covers 1850-2021
            if ( year < 2022 ) then
              fpath = trim(fpath)//'CMIP'//pthsep
              experiment = 'esm-hist'
            else
              fpath = trim(fpath)//'ScenarioMIP'//pthsep
              experiment = trim(cmip7_experiment)
            end if
            fpath = trim(fpath)//'CNRM-CERFACS'//pthsep// &
                    trim(cmip7_model)//pthsep
          case ( 'CanESM5-1' )
            fpath = trim(cmip7_inp)//pthsep//'cmip7'//pthsep
            if ( var == 'tos' ) then
              vlabel = 'tavg-u-hxy-sea'
              grid = cmip7_ocn_grid_label
            else if ( var == 'co2' ) then
              ! CO2 on 19 pressure levels
              vlabel = 'tavg-p19-hxy-air'
              grid = cmip7_atmo_grid_label
            else if ( var == 'ps' ) then
              vlabel = 'tpt-u-hxy-u'
              grid = cmip7_atmo_grid_label
            else
              vlabel = 'tpt-al-hxy-u'
              grid = cmip7_atmo_grid_label
            end if
            ! The esm-hist experiment covers 1850-2021
            if ( year < 2022 ) then
              fpath = trim(fpath)//'CMIP'//pthsep
              experiment = 'esm-hist'
            else
              fpath = trim(fpath)//'ScenarioMIP'//pthsep
              experiment = trim(cmip7_experiment)
            end if
            fpath = trim(fpath)//'CCCma'//pthsep//trim(cmip7_model)//pthsep
          case default
            call die(__FILE__, &
              'Unsupported cmip7 model: '//trim(cmip7_model),-1)
        end select
        fpath = trim(fpath)//trim(experiment)//pthsep
        fpath = trim(fpath)//trim(cmip7_variant)//pthsep// &
          trim(cmip7_region)//pthsep//trim(freq)//pthsep// &
          trim(var)//pthsep//trim(vlabel)//pthsep// &
          trim(grid)//pthsep//trim(ver)//pthsep// &
          trim(var)//'_'//trim(vlabel)//'_'//trim(freq)//'_'// &
          trim(cmip7_region)//'_'//trim(grid)//'_'// &
          trim(cmip7_model)//'_'//trim(experiment)//'_'// &
          trim(cmip7_variant)//'_'
      end if
    end function cmip7_path

    subroutine cmip7_error(ival,filename,line,arg)
      implicit none
      integer(ik4), intent(in) :: ival, line
      character(len=8) :: cline
      character(*), intent(in) :: filename, arg
      if ( ival /= nf90_noerr ) then
        write (cline,'(i8)') line
        write (stderr,*) nf90_strerror(ival)
        call die(filename,trim(cline)//':'//arg,ival)
      end if
    end subroutine cmip7_error
    !
    ! A file opened for a date must hold the record of the date: stop if
    ! it is incomplete, instead of opening it again and again.
    !
    subroutine cmip7_check_record(irec,nrec,filename)
      implicit none
      integer(ik4), intent(in) :: irec, nrec
      character(len=*), intent(in) :: filename
      if ( irec < 1 .or. irec > nrec ) then
        write (stderr,*) 'Record ', irec, ' not in the ', nrec, &
          ' records of ', trim(filename)
        call die('cmip7','Date not in the file '//trim(filename),1)
      end if
    end subroutine cmip7_check_record

end module mod_cmip7_helper

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
