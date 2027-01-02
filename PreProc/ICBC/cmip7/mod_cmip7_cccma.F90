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

module mod_cmip7_cccma

  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_date, only : rcm_time_and_date, &
    rcm_time_interval, split_idate, timeval2date, tohours, assignment(=), &
    operator(+), operator(-), operator(/=), operator(<), operator(<=), &
    operator(==), operator(>), operator(>=)
  use mod_stdio, only : stderr
  use mod_memutil, only : getmem
  use mod_kdinterp, only : h_interpolator_create
  use mod_cmip7_helper, only : cmip7_2d_var, cmip7_3d_var, cmip7_error, &
    cmip7_check_record, cmip7_fxpath, cmip7_path
  use netcdf

  implicit none

  private

  ! CanESM5-1 esm-hist data: version and last year of the experiment.
  ! The 6 hourly 3d fields are in files of two years starting on even
  ! years, the surface pressure in files of ten years (1941-1950 ...),
  ! the daily sea surface temperature in files of twenty years
  ! (1941-1960 ...). The last ps and tos files hold only the last year.
  character(len=*), parameter :: cccma_version = 'v20190429'
  integer(ik4), parameter :: cccma_last_year = 2021

  public :: read_3d_cccma, read_2d_cccma, read_fx_cccma, read_sst_cccma
  public :: read_co2_cccma, co2_file_cccma

  contains

    subroutine read_hcoord_cccma(ncid,lon,lat)
      implicit none
      integer(ik4), intent(in) :: ncid
      real(rkx), pointer, contiguous, dimension(:), intent(inout) :: lon, lat
      integer(ik4) :: istatus, idimid, ivarid
      integer(ik4) :: nlon, nlat
      istatus = nf90_inq_dimid(ncid,'lon',idimid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lon dim')
      istatus = nf90_inquire_dimension(ncid,idimid,len=nlon)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire lon dim')
      istatus = nf90_inq_dimid(ncid,'lat',idimid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lat dim')
      istatus = nf90_inquire_dimension(ncid,idimid,len=nlat)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire lat dim')
      call getmem(lon,1,nlon,'cmip7_cccma:lon')
      call getmem(lat,1,nlat,'cmip7_cccma:lat')
      istatus = nf90_inq_varid(ncid,'lon',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lon var')
      istatus = nf90_get_var(ncid,ivarid,lon)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read lon var')
      istatus = nf90_inq_varid(ncid,'lat',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lat var')
      istatus = nf90_get_var(ncid,ivarid,lat)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read lat var')
    end subroutine read_hcoord_cccma

    subroutine read_hcoord_sst_cccma(ncid,lon,lat)
      implicit none
      integer(ik4), intent(in) :: ncid
      real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: lon, lat
      integer(ik4) :: istatus, idimid, ivarid
      integer(ik4) :: nlon, nlat
      istatus = nf90_inq_dimid(ncid,'i',idimid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find i dim')
      istatus = nf90_inquire_dimension(ncid,idimid,len=nlon)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire i dim')
      istatus = nf90_inq_dimid(ncid,'j',idimid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find j dim')
      istatus = nf90_inquire_dimension(ncid,idimid,len=nlat)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire j dim')
      call getmem(lon,1,nlon,1,nlat,'cmip7_cccma:lon')
      call getmem(lat,1,nlon,1,nlat,'cmip7_cccma:lat')
      istatus = nf90_inq_varid(ncid,'longitude',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find longitude var')
      istatus = nf90_get_var(ncid,ivarid,lon)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read longitude var')
      istatus = nf90_inq_varid(ncid,'latitude',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find latitude var')
      istatus = nf90_get_var(ncid,ivarid,lat)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read latitude var')
    end subroutine read_hcoord_sst_cccma

    subroutine read_vcoord_cccma(ncid,ap,b)
      implicit none
      integer(ik4), intent(in) :: ncid
      real(rkx), pointer, contiguous, dimension(:), intent(inout) :: ap, b
      integer(ik4) :: istatus, idimid, ivarid
      integer(ik4) :: nlev
      istatus = nf90_inq_dimid(ncid,'lev',idimid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lev dim')
      istatus = nf90_inquire_dimension(ncid,idimid,len=nlev)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire lev dim')
      call getmem(ap,1,nlev,'cmip7_cccma:ap')
      call getmem(b,1,nlev,'cmip7_cccma:b')
      istatus = nf90_inq_varid(ncid,'ap',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find ap var')
      istatus = nf90_get_var(ncid,ivarid,ap)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read ap var')
      istatus = nf90_inq_varid(ncid,'b',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find b var')
      istatus = nf90_get_var(ncid,ivarid,b)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read b var')
    end subroutine read_vcoord_cccma

    recursive subroutine read_3d_cccma(idate,v,lonlyc)
      implicit none
      logical :: lfresh
      type(rcm_time_and_date), intent(in) :: idate
      type(cmip7_3d_var), pointer, intent(inout) :: v
      logical, optional, intent(in) :: lonlyc
      integer(ik4) :: istatus, idimid, it, irec
      integer(ik4) :: year, month, day, hour, y1, y2
      character(len=32) :: timecal, timeunit
      integer(ik4), dimension(4) :: istart, icount
      real(rk8), dimension(2) :: times
      type(rcm_time_interval) :: tdif

      lfresh = ( v%ncid == -1 )
      if ( v%ncid == -1 ) then
        call split_idate(idate, year, month, day, hour)
        y1 = year - mod(year,2)
        y2 = y1 + 1
        write(v%filename,'(a,i0.4,a,i0.4,a)') &
            trim(cmip7_path(year,'6hr',cccma_version,v%vname)), &
            y1, '01010000-', y2, '12311800.nc'
#ifdef DEBUG
        write(stderr,*) 'Opening ',trim(v%filename)
#endif
        istatus = nf90_open(v%filename,nf90_nowrite,v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
      end if
      if ( .not. associated(v%hcoord) ) then
        allocate(v%hcoord)
        call read_hcoord_cccma(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
      end if
      if ( .not. associated(v%vcoord) ) then
        allocate(v%vcoord)
        call read_vcoord_cccma(v%ncid,v%vcoord%ak,v%vcoord%bk)
      end if
      if ( .not. associated(v%var) ) then
        v%ni = size(v%hcoord%lon1d)
        v%nj = size(v%hcoord%lat1d)
        v%nk = size(v%vcoord%ak)
        call getmem(v%var,1,v%ni,1,v%nj,1,v%nk,'cmip7:cccma:'//trim(v%vname))
#ifdef DEBUG
        write(stderr,*) 'Input shape for ',trim(v%vname),' = ', &
          v%ni,'x',v%nj,'x',v%nk
#endif
        if ( present(lonlyc) ) then
          if ( lonlyc ) return
        end if
      end if
      if ( v%ivar == -1 ) then
        istatus = nf90_inq_varid(v%ncid,v%vname,v%ivar)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error searchong '//trim(v%vname)//' var in file '// &
          trim(v%filename)//'.')
      end if
      if ( v%nrec == -1 ) then
        istatus = nf90_inq_dimid(v%ncid,'time',idimid)
        call cmip7_error(istatus,__FILE__,__LINE__,'Error find time dim')
        istatus = nf90_inquire_dimension(v%ncid,idimid,len=v%nrec)
        call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire time dim')
        istatus = nf90_inq_varid(v%ncid,'time',it)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error searching time var in file '//trim(v%filename)//'.')
        istatus = nf90_get_att(v%ncid,it,"calendar",timecal)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error reading time attribute calendar in file '//&
          trim(v%filename)//'.')
        istatus = nf90_get_att(v%ncid,it,"units",timeunit)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error reading time attribute units in file '//trim(v%filename)//'.')
        istart(1) = 1
        icount(1) = 2
        istatus = nf90_get_var(v%ncid,it,times,istart(1:1),icount(1:1))
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error reading time from file '//trim(v%filename)//'.')
        v%first_date = timeval2date(times(1),timeunit,timecal)
      end if

      tdif = idate - v%first_date
      irec = nint(tohours(tdif)/6.0) + 1

      if ( lfresh ) then
        call cmip7_check_record(irec,v%nrec,v%filename)
      end if
      if ( irec > v%nrec ) then
        istatus = nf90_close(v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error close file '//trim(v%filename)//'.')
        v%ncid = -1
        v%ivar = -1
        v%nrec = -1
#ifdef DEBUG
        write(stderr, *) 'Closed file, switching to the next in series...'
#endif
        ! The record of idate is read by this call
        call read_3d_cccma(idate,v)
        return
      end if
      istart(1) = 1
      istart(2) = 1
      istart(3) = 1
      istart(4) = irec
      icount(1) = size(v%var,1)
      icount(2) = size(v%var,2)
      icount(3) = size(v%var,3)
      icount(4) = 1
      istatus = nf90_get_var(v%ncid,v%ivar,v%var,istart,icount)
      call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error read variable '//v%vname//' from '//trim(v%filename)//'.')
    end subroutine read_3d_cccma

    recursive subroutine read_2d_cccma(idate,v,lonlyc)
      implicit none
      logical :: lfresh
      type(rcm_time_and_date), intent(in) :: idate
      type(cmip7_2d_var), pointer, intent(inout) :: v
      logical, optional, intent(in) :: lonlyc
      integer(ik4) :: istatus, idimid, it, irec
      integer(ik4) :: year, month, day, hour, y1, y2
      character(len=32) :: timecal, timeunit
      integer(ik4), dimension(3) :: istart, icount
      real(rk8), dimension(2) :: times
      type(rcm_time_interval) :: tdif

      lfresh = ( v%ncid == -1 )
      if ( v%ncid == -1 ) then
        call split_idate(idate, year, month, day, hour)
        y1 = ((year-1)/10)*10 + 1
        y2 = min(y1+9,cccma_last_year)
        write(v%filename,'(a,i0.4,a,i0.4,a)') &
            trim(cmip7_path(year,'6hr',cccma_version,v%vname)), &
            y1, '01010000-', y2, '12311800.nc'
#ifdef DEBUG
        write(stderr,*) 'Opening ',trim(v%filename)
#endif
        istatus = nf90_open(v%filename,nf90_nowrite,v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
      end if
      if ( .not. associated(v%hcoord) ) then
        allocate(v%hcoord)
        call read_hcoord_cccma(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
      end if
      if ( .not. associated(v%var) ) then
        v%ni = size(v%hcoord%lon1d)
        v%nj = size(v%hcoord%lat1d)
        call getmem(v%var,1,v%ni,1,v%nj,'cmip7:cccma:'//trim(v%vname))
#ifdef DEBUG
        write(stderr,*) 'Input shape for ',trim(v%vname),' = ',v%ni,'x',v%nj
#endif
        if ( present(lonlyc) ) then
          if ( lonlyc ) return
        end if
      end if
      if ( v%ivar == -1 ) then
        istatus = nf90_inq_varid(v%ncid,v%vname,v%ivar)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error searchong '//trim(v%vname)//' var in file '// &
          trim(v%filename)//'.')
      end if
      if ( v%nrec == -1 ) then
        istatus = nf90_inq_dimid(v%ncid,'time',idimid)
        call cmip7_error(istatus,__FILE__,__LINE__,'Error find time dim')
        istatus = nf90_inquire_dimension(v%ncid,idimid,len=v%nrec)
        call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire time dim')
        istatus = nf90_inq_varid(v%ncid,'time',it)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error searching time var in file '//trim(v%filename)//'.')
        istatus = nf90_get_att(v%ncid,it,"calendar",timecal)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error reading time attribute calendar in file '//&
          trim(v%filename)//'.')
        istatus = nf90_get_att(v%ncid,it,"units",timeunit)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error reading time attribute units in file '//trim(v%filename)//'.')
        istart(1) = 1
        icount(1) = 2
        istatus = nf90_get_var(v%ncid,it,times,istart(1:1),icount(1:1))
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error reading time from file '//trim(v%filename)//'.')
        v%first_date = timeval2date(times(1),timeunit,timecal)
      end if

      tdif = idate - v%first_date
      irec = nint(tohours(tdif)/6.0) + 1

      if ( lfresh ) then
        call cmip7_check_record(irec,v%nrec,v%filename)
      end if
      if ( irec > v%nrec ) then
        istatus = nf90_close(v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error close file '//trim(v%filename)//'.')
        v%ncid = -1
        v%ivar = -1
        v%nrec = -1
#ifdef DEBUG
        write(stderr, *) 'Closed file, switching to the next in series...'
#endif
        ! The record of idate is read by this call
        call read_2d_cccma(idate,v)
        return
      end if
      istart(1) = 1
      istart(2) = 1
      istart(3) = irec
      icount(1) = size(v%var,1)
      icount(2) = size(v%var,2)
      icount(3) = 1
      istatus = nf90_get_var(v%ncid,v%ivar,v%var,istart,icount)
      call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error read variable '//v%vname//' from '//trim(v%filename)//'.')
    end subroutine read_2d_cccma

    recursive subroutine read_fx_cccma(v)
      implicit none
      type(cmip7_2d_var), pointer, intent(inout) :: v
      integer(ik4) :: istatus

      v%filename = trim(cmip7_fxpath(cccma_version,v%vname))
#ifdef DEBUG
      write(stderr,*) 'Opening ',trim(v%filename)
#endif
      istatus = nf90_open(v%filename,nf90_nowrite,v%ncid)
      call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
      allocate(v%hcoord)
      call read_hcoord_cccma(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
      v%ni = size(v%hcoord%lon1d)
      v%nj = size(v%hcoord%lat1d)
      call getmem(v%var,1,v%ni,1,v%nj,'cmip7:cccma:'//trim(v%vname))
#ifdef DEBUG
      write(stderr,*) 'Input shape for ',trim(v%vname),' = ',v%ni,'x',v%nj
#endif
      istatus = nf90_inq_varid(v%ncid,v%vname,v%ivar)
      call cmip7_error(istatus,__FILE__,__LINE__, &
        'Error searchong '//trim(v%vname)//' var in file '// &
        trim(v%filename)//'.')
      istatus = nf90_get_var(v%ncid,v%ivar,v%var)
      call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error read variable '//v%vname//' from '//trim(v%filename)//'.')
      istatus = nf90_close(v%ncid)
      call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error close file '//trim(v%filename)//'.')
    end subroutine read_fx_cccma

    recursive subroutine read_sst_cccma(idate,v,lat,lon)
      implicit none
      logical :: lfresh
      type(rcm_time_and_date), intent(in) :: idate
      type(cmip7_2d_var), intent(inout) :: v
      real(rkx), pointer, contiguous, dimension(:,:), intent(in) :: lat, lon
      integer(ik4) :: istatus, idimid, it, irec
      integer(ik4) :: year, month, day, hour, y1, y2
      character(len=32) :: timecal, timeunit
      integer(ik4), dimension(3) :: istart, icount
      real(rk8), dimension(2) :: times
      type(rcm_time_interval) :: tdif

      lfresh = ( v%ncid == -1 )
      if ( v%ncid == -1 ) then
        call split_idate(idate, year, month, day, hour)
        y1 = ((year-1941)/20)*20 + 1941
        y2 = min(y1+19,cccma_last_year)
        write(v%filename,'(a,i4,a,i4,a)') &
            trim(cmip7_path(year,'day',cccma_version,v%vname)), &
            y1,'0101-',y2,'1231.nc'
#ifdef DEBUG
        write(stderr,*) 'Opening ',trim(v%filename)
#endif
        istatus = nf90_open(trim(v%filename),nf90_nowrite,v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
      end if
      if ( .not. associated(v%hcoord) ) then
        allocate(v%hcoord)
        call read_hcoord_sst_cccma(v%ncid,v%hcoord%lon2d,v%hcoord%lat2d)
        call h_interpolator_create(v%hint(1), &
                                   v%hcoord%lat2d,v%hcoord%lon2d,lat,lon)
        call getmem(v%var,1,size(v%hcoord%lon2d,1), &
                            1,size(v%hcoord%lat2d,2), &
                            'cmip7_cccma:'//trim(v%vname))
      end if
      if ( v%ivar == -1 ) then
        istatus = nf90_inq_varid(v%ncid,trim(v%vname),v%ivar)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error searchong '//trim(v%vname)// &
          ' var in file '//trim(v%filename)//'.')
      end if
      if ( v%nrec == -1 ) then
        istatus = nf90_inq_dimid(v%ncid,'time',idimid)
        call cmip7_error(istatus,__FILE__,__LINE__,'Error find time dim')
        istatus = nf90_inquire_dimension(v%ncid,idimid,len=v%nrec)
        call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire time dim')
        istatus = nf90_inq_varid(v%ncid,'time',it)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error searching time var in file '//trim(v%filename)//'.')
        istatus = nf90_get_att(v%ncid,it,"calendar",timecal)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error reading time attribute calendar in file '//&
          trim(v%filename)//'.')
        istatus = nf90_get_att(v%ncid,it,"units",timeunit)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error reading time attribute units in file '//trim(v%filename)//'.')
        istart(1) = 1
        icount(1) = 2
        istatus = nf90_get_var(v%ncid,it,times,istart(1:1),icount(1:1))
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error reading time from file '//trim(v%filename)//'.')
        v%first_date = timeval2date(times(1),timeunit,timecal)
      end if

      tdif = idate - v%first_date
      irec = int((tohours(tdif)+12)/24) + 1

      if ( lfresh ) then
        call cmip7_check_record(irec,v%nrec,v%filename)
      end if
      if ( irec > v%nrec ) then
        istatus = nf90_close(v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error close file '//trim(v%filename)//'.')
        v%ncid = -1
        v%ivar = -1
        v%nrec = -1
        ! The record of idate is read by this call
        call read_sst_cccma(idate,v,lat,lon)
        return
      end if
      istart(1) = 1
      istart(2) = 1
      istart(3) = irec
      icount(1) = size(v%var,1)
      icount(2) = size(v%var,2)
      icount(3) = 1
      istatus = nf90_get_var(v%ncid,v%ivar,v%var,istart,icount)
      call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error read variable '//trim(v%vname)// &
          ' from '//trim(v%filename)//'.')
      where ( v%var > 0.9E+20_rkx )
        v%var = -9999.0_rkx
      else where
        v%var = v%var + 273.15_rkx
      end where
    end subroutine read_sst_cccma

    !
    ! File of the monthly CO2 of the year: ten years from the year ending
    ! in 1, the first 1850-1860 and the last 2021.
    !
    character(len=1024) function co2_file_cccma(year) result(filename)
      implicit none
      integer(ik4), intent(in) :: year
      integer(ik4) :: y1, y2
      if ( year <= 1860 ) then
        y1 = 1850
        y2 = 1860
      else
        y1 = ((year-1)/10)*10 + 1
        y2 = min(y1+9,cccma_last_year)
      end if
      write(filename,'(a,i0.4,a,i0.4,a)') &
        trim(cmip7_path(year,'mon',cccma_version,'co2')), &
        y1, '01-', y2, '12.nc'
    end function co2_file_cccma
    !
    ! Monthly CO2 (ppm) on the 19 pressure levels of the GCM grid. The
    ! values in the files are ppm, against their units attribute (mol
    ! mol-1): mole fractions below 1 are converted. Missing values below
    ! the ground take the value of the level above.
    !
    subroutine read_co2_cccma(year,month,v)
      implicit none
      integer(ik4), intent(in) :: year, month
      type(cmip7_3d_var), intent(inout) :: v
      character(len=1024) :: filename
      integer(ik4) :: istatus, idimid, ivarid, irec, y1, i, j, k, k1, k2, kd
      integer(ik4), dimension(4) :: istart, icount

      filename = co2_file_cccma(year)
      if ( v%ncid /= -1 .and. filename /= v%filename ) then
        istatus = nf90_close(v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error close file '//trim(v%filename)//'.')
        v%ncid = -1
      end if
      if ( v%ncid == -1 ) then
        v%filename = filename
        istatus = nf90_open(trim(v%filename),nf90_nowrite,v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
        istatus = nf90_inq_varid(v%ncid,'co2',v%ivar)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error find co2 var in '//trim(v%filename)//'.')
        istatus = nf90_inq_dimid(v%ncid,'time',idimid)
        call cmip7_error(istatus,__FILE__,__LINE__,'Error find time dim')
        istatus = nf90_inquire_dimension(v%ncid,idimid,len=v%nrec)
        call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire time dim')
        if ( .not. associated(v%hcoord) ) then
          allocate(v%hcoord)
          call read_hcoord_cccma(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
          v%ni = size(v%hcoord%lon1d)
          v%nj = size(v%hcoord%lat1d)
          allocate(v%vcoord)
          istatus = nf90_inq_dimid(v%ncid,'plev',idimid)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error find plev dim')
          istatus = nf90_inquire_dimension(v%ncid,idimid,len=v%nk)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire plev')
          call getmem(v%vcoord%plev,1,v%nk,'cmip7_cccma:plev')
          istatus = nf90_inq_varid(v%ncid,'plev',ivarid)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error find plev var')
          istatus = nf90_get_var(v%ncid,ivarid,v%vcoord%plev)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error read plev var')
          call getmem(v%var,1,v%ni,1,v%nj,1,v%nk,'cmip7_cccma:co2')
        end if
      end if
      if ( year <= 1860 ) then
        y1 = 1850
      else
        y1 = ((year-1)/10)*10 + 1
      end if
      irec = (year-y1)*12 + month
      call cmip7_check_record(irec,v%nrec,v%filename)
      istart = [ 1, 1, 1, irec ]
      icount = [ v%ni, v%nj, v%nk, 1 ]
      istatus = nf90_get_var(v%ncid,v%ivar,v%var,istart,icount)
      call cmip7_error(istatus,__FILE__,__LINE__, &
        'Error read co2 from '//trim(v%filename)//'.')
      ! From the lowest to the highest pressure
      if ( v%vcoord%plev(1) > v%vcoord%plev(v%nk) ) then
        k1 = v%nk
        k2 = 1
        kd = -1
      else
        k1 = 1
        k2 = v%nk
        kd = 1
      end if
      do k = k1+kd, k2, kd
        do j = 1, v%nj
          do i = 1, v%ni
            if ( v%var(i,j,k) > 1.0e19_rkx ) then
              v%var(i,j,k) = v%var(i,j,k-kd)
            end if
          end do
        end do
      end do
      if ( maxval(v%var) < 1.0_rkx ) then
        v%var = v%var * 1.0e6_rkx
      end if
    end subroutine read_co2_cccma

end module mod_cmip7_cccma

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
