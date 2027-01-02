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

module mod_cmip7_ukesm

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
    cmip7_check_record, cmip7_column_to_plev, cmip7_fxpath, cmip7_path
  use mod_stdatm, only : stdatm_prs_at_hgt
  use netcdf

  implicit none

  private

  ! UKESM1-3-LL esm-hist data version (fixed fields have their own).
  ! The 6 hourly files start at 06 UTC of the first day and end at
  ! 00 UTC of the first day of the next file: the 3d fields in files of
  ! one year, the surface pressure in files of 50 years (1900, 1950,
  ! 2000), the last one to 2022-01-01. The daily sea surface temperature
  ! is in the files 1950-1999 and 2000-2021 (360 days calendar).
  ! The levels are hybrid height ordered from the bottom, z = a + b*orog,
  ! with a stored as the lev coordinate. The winds are on the Arakawa C
  ! grid: ua half a cell west and va half a cell south of the mass points
  ! (one more latitude, pole to pole); both are averaged to the mass
  ! points when read.
  ! The monthly CO2 and CH4 are in files of one year from 1949, on the
  ! model levels: without pressure in the files, the pressure of the
  ! height of the levels is the one of the standard atmospheres of the
  ! latitude and the month.
  character(len=*), parameter :: ukesm_version = 'v20261022'
  character(len=*), parameter :: ukesm_fx_version = 'v20261002'
  character(len=*), parameter :: ukesm_co2_version = 'v20261010'
  integer(ik4), parameter :: ukesm_ghg_first_year = 1949

  ! Logarithm of the pressure of the levels for the month lpmonth
  integer(ik4) :: lpmonth = -1
  real(rkx), allocatable, dimension(:,:,:) :: lplev

  public :: read_3d_ukesm, read_2d_ukesm, read_fx_ukesm, read_sst_ukesm
  public :: ghg_file_ukesm, read_ghg_ukesm

  contains

    subroutine read_hcoord_ukesm(ncid,lon,lat)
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
      call getmem(lon,1,nlon,'cmip7_ukesm:lon')
      call getmem(lat,1,nlat,'cmip7_ukesm:lat')
      istatus = nf90_inq_varid(ncid,'lon',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lon var')
      istatus = nf90_get_var(ncid,ivarid,lon)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read lon var')
      istatus = nf90_inq_varid(ncid,'lat',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lat var')
      istatus = nf90_get_var(ncid,ivarid,lat)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read lat var')
    end subroutine read_hcoord_ukesm

    subroutine read_hcoord_sst_ukesm(ncid,lon,lat)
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
      call getmem(lon,1,nlon,1,nlat,'cmip7_ukesm:lon')
      call getmem(lat,1,nlon,1,nlat,'cmip7_ukesm:lat')
      istatus = nf90_inq_varid(ncid,'longitude',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find longitude var')
      istatus = nf90_get_var(ncid,ivarid,lon)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read longitude var')
      istatus = nf90_inq_varid(ncid,'latitude',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find latitude var')
      istatus = nf90_get_var(ncid,ivarid,lat)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read latitude var')
    end subroutine read_hcoord_sst_ukesm

    subroutine read_vcoord_ukesm(ncid,ap,b)
      implicit none
      integer(ik4), intent(in) :: ncid
      real(rkx), pointer, contiguous, dimension(:), intent(inout) :: ap, b
      integer(ik4) :: istatus, idimid, ivarid
      integer(ik4) :: nlev
      istatus = nf90_inq_dimid(ncid,'lev',idimid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lev dim')
      istatus = nf90_inquire_dimension(ncid,idimid,len=nlev)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire lev dim')
      call getmem(ap,1,nlev,'cmip7_ukesm:ap')
      call getmem(b,1,nlev,'cmip7_ukesm:b')
      istatus = nf90_inq_varid(ncid,'lev',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lev var')
      istatus = nf90_get_var(ncid,ivarid,ap)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read lev var')
      istatus = nf90_inq_varid(ncid,'b',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find b var')
      istatus = nf90_get_var(ncid,ivarid,b)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read b var')
    end subroutine read_vcoord_ukesm

    recursive subroutine read_3d_ukesm(idate,v,lonlyc)
      implicit none
      logical :: lfresh
      type(rcm_time_and_date), intent(in) :: idate
      type(cmip7_3d_var), pointer, intent(inout) :: v
      logical, optional, intent(in) :: lonlyc
      integer(ik4) :: istatus, idimid, it, irec
      integer(ik4) :: year, month, day, hour, y1, i, j, ip
      character(len=32) :: timecal, timeunit
      integer(ik4), dimension(4) :: istart, icount
      real(rk8), dimension(2) :: times
      type(rcm_time_interval) :: tdif
      real(rkx), allocatable, dimension(:,:,:) :: buf

      lfresh = ( v%ncid == -1 )
      if ( v%ncid == -1 ) then
        call split_idate(idate, year, month, day, hour)
        y1 = year
        if ( month == 1 .and. day == 1 .and. hour == 0 ) y1 = y1 - 1
        write(v%filename,'(a,i0.4,a,i0.4,a)') &
            trim(cmip7_path(y1,'6hr',ukesm_version,v%vname)), &
            y1, '01010600-', y1+1, '01010000.nc'
#ifdef DEBUG
        write(stderr,*) 'Opening ',trim(v%filename)
#endif
        istatus = nf90_open(v%filename,nf90_nowrite,v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
      end if
      if ( .not. associated(v%hcoord) ) then
        allocate(v%hcoord)
        call read_hcoord_ukesm(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
      end if
      if ( .not. associated(v%vcoord) ) then
        allocate(v%vcoord)
        call read_vcoord_ukesm(v%ncid,v%vcoord%ak,v%vcoord%bk)
      end if
      if ( .not. associated(v%var) ) then
        v%ni = size(v%hcoord%lon1d)
        v%nj = size(v%hcoord%lat1d)
        v%nk = size(v%vcoord%ak)
        call getmem(v%var,1,v%ni,1,v%nj,1,v%nk,'cmip7:ukesm:'//trim(v%vname))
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
        call read_3d_ukesm(idate,v)
        return
      end if
      istart(1) = 1
      istart(2) = 1
      istart(3) = 1
      istart(4) = irec
      icount(1) = v%ni
      icount(2) = v%nj
      icount(3) = v%nk
      icount(4) = 1
      select case ( v%vname )
        case ( 'ua' )
          allocate(buf(v%ni,v%nj,v%nk))
          istatus = nf90_get_var(v%ncid,v%ivar,buf,istart,icount)
          call cmip7_error(istatus,__FILE__,__LINE__, &
            'Error read variable '//v%vname//' from '//trim(v%filename)//'.')
          do i = 1, v%ni
            ip = mod(i,v%ni) + 1
            v%var(i,:,:) = 0.5_rkx * (buf(i,:,:) + buf(ip,:,:))
          end do
          deallocate(buf)
        case ( 'va' )
          allocate(buf(v%ni,v%nj+1,v%nk))
          icount(2) = v%nj + 1
          istatus = nf90_get_var(v%ncid,v%ivar,buf,istart,icount)
          call cmip7_error(istatus,__FILE__,__LINE__, &
            'Error read variable '//v%vname//' from '//trim(v%filename)//'.')
          do j = 1, v%nj
            v%var(:,j,:) = 0.5_rkx * (buf(:,j,:) + buf(:,j+1,:))
          end do
          deallocate(buf)
        case default
          istatus = nf90_get_var(v%ncid,v%ivar,v%var,istart,icount)
          call cmip7_error(istatus,__FILE__,__LINE__, &
            'Error read variable '//v%vname//' from '//trim(v%filename)//'.')
      end select
    end subroutine read_3d_ukesm

    recursive subroutine read_2d_ukesm(idate,v,lonlyc)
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
        y1 = 1900 + ((year-1900)/50)*50
        if ( y1 == year .and. month == 1 .and. day == 1 .and. hour == 0 ) then
          y1 = y1 - 50
        end if
        y2 = min(y1+50,2022)
        write(v%filename,'(a,i0.4,a,i0.4,a)') &
            trim(cmip7_path(y1,'6hr',ukesm_version,v%vname)), &
            y1, '01010600-', y2, '01010000.nc'
#ifdef DEBUG
        write(stderr,*) 'Opening ',trim(v%filename)
#endif
        istatus = nf90_open(v%filename,nf90_nowrite,v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
      end if
      if ( .not. associated(v%hcoord) ) then
        allocate(v%hcoord)
        call read_hcoord_ukesm(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
      end if
      if ( .not. associated(v%var) ) then
        v%ni = size(v%hcoord%lon1d)
        v%nj = size(v%hcoord%lat1d)
        call getmem(v%var,1,v%ni,1,v%nj,'cmip7:ukesm:'//trim(v%vname))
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
        call read_2d_ukesm(idate,v)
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
    end subroutine read_2d_ukesm

    recursive subroutine read_fx_ukesm(v)
      implicit none
      type(cmip7_2d_var), pointer, intent(inout) :: v
      integer(ik4) :: istatus

      v%filename = trim(cmip7_fxpath(ukesm_fx_version,v%vname))
#ifdef DEBUG
      write(stderr,*) 'Opening ',trim(v%filename)
#endif
      istatus = nf90_open(v%filename,nf90_nowrite,v%ncid)
      call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
      allocate(v%hcoord)
      call read_hcoord_ukesm(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
      v%ni = size(v%hcoord%lon1d)
      v%nj = size(v%hcoord%lat1d)
      call getmem(v%var,1,v%ni,1,v%nj,'cmip7:ukesm:'//trim(v%vname))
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
    end subroutine read_fx_ukesm

    recursive subroutine read_sst_ukesm(idate,v,lat,lon)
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
        if ( year < 2000 ) then
          y1 = 1950
          y2 = 1999
        else
          y1 = 2000
          y2 = 2021
        end if
        write(v%filename,'(a,i4,a,i4,a)') &
            trim(cmip7_path(year,'day',ukesm_version,v%vname)), &
            y1,'0101-',y2,'1230.nc'
#ifdef DEBUG
        write(stderr,*) 'Opening ',trim(v%filename)
#endif
        istatus = nf90_open(trim(v%filename),nf90_nowrite,v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
      end if
      if ( .not. associated(v%hcoord) ) then
        allocate(v%hcoord)
        call read_hcoord_sst_ukesm(v%ncid,v%hcoord%lon2d,v%hcoord%lat2d)
        call h_interpolator_create(v%hint(1), &
                                   v%hcoord%lat2d,v%hcoord%lon2d,lat,lon)
        call getmem(v%var,1,size(v%hcoord%lon2d,1), &
                            1,size(v%hcoord%lat2d,2), &
                            'cmip7_ukesm:'//trim(v%vname))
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
        call read_sst_ukesm(idate,v,lat,lon)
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
    end subroutine read_sst_ukesm

    !
    ! File of the monthly gas (co2, ch4) of the year, blank before the
    ! first year of the data.
    !
    character(len=1024) function ghg_file_ukesm(gas,year) result(filename)
      implicit none
      character(len=*), intent(in) :: gas
      integer(ik4), intent(in) :: year
      filename = ' '
      if ( year < ukesm_ghg_first_year ) return
      if ( gas == 'co2' ) then
        write(filename,'(a,i0.4,a,i0.4,a)') &
          trim(cmip7_path(year,'mon',ukesm_co2_version,gas)), &
          year, '01-', year, '12.nc'
      else
        write(filename,'(a,i0.4,a,i0.4,a)') &
          trim(cmip7_path(year,'mon',ukesm_version,gas)), &
          year, '01-', year, '12.nc'
      end if
    end function ghg_file_ukesm
    !
    ! Monthly gas (co2, ch4 in v%vname) of the GCM grid on the pressure
    ! levels plev (Pa), from the mole fraction on the hybrid height
    ! levels z = a + b * orog: the pressure of the height in the standard
    ! atmospheres of the latitude in the middle of the month, the values
    ! linear in the logarithm of pressure, constant above the top and
    ! below the lowest level of each column. The result is in ppm for CO2
    ! and in ppb for CH4.
    !
    subroutine read_ghg_ukesm(year,month,v,plev)
      implicit none
      integer(ik4), intent(in) :: year, month
      type(cmip7_3d_var), intent(inout) :: v
      real(rkx), dimension(:), intent(in) :: plev
      character(len=1024) :: filename
      integer(ik4) :: istatus, idimid, ivarid, i, j, k, nl
      integer(ik4), dimension(4) :: istart, icount
      real(rkx), allocatable, dimension(:,:,:) :: raw
      real(rkx), allocatable, dimension(:) :: lp, cv
      real(rk8) :: jday, zkm
      real(rkx) :: scl

      filename = ghg_file_ukesm(v%vname,year)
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
        istatus = nf90_inq_varid(v%ncid,v%vname,v%ivar)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error find '//trim(v%vname)//' in '//trim(v%filename)//'.')
        istatus = nf90_inq_dimid(v%ncid,'time',idimid)
        call cmip7_error(istatus,__FILE__,__LINE__,'Error find time dim')
        istatus = nf90_inquire_dimension(v%ncid,idimid,len=v%nrec)
        call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire time dim')
        if ( .not. associated(v%hcoord) ) then
          allocate(v%hcoord)
          call read_hcoord_ukesm(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
          v%ni = size(v%hcoord%lon1d)
          v%nj = size(v%hcoord%lat1d)
          allocate(v%vcoord)
          call read_vcoord_ukesm(v%ncid,v%vcoord%ak,v%vcoord%bk)
          call getmem(v%vcoord%topo,1,v%ni,1,v%nj, &
                      'cmip7_ukesm:orog_'//trim(v%vname))
          istatus = nf90_inq_varid(v%ncid,'orog',ivarid)
          call cmip7_error(istatus,__FILE__,__LINE__, &
            'Error find orog in '//trim(v%filename)//'.')
          istatus = nf90_get_var(v%ncid,ivarid,v%vcoord%topo)
          call cmip7_error(istatus,__FILE__,__LINE__, &
            'Error read orog from '//trim(v%filename)//'.')
          v%nk = size(plev)
          call getmem(v%var,1,v%ni,1,v%nj,1,v%nk, &
                      'cmip7_ukesm:'//trim(v%vname))
        end if
      end if
      call cmip7_check_record(month,v%nrec,v%filename)
      nl = size(v%vcoord%ak)
      ! Pressure of the levels, the same for all the gases of the month
      if ( month /= lpmonth ) then
        if ( .not. allocated(lplev) ) then
          allocate(lplev(v%ni,v%nj,nl))
        end if
        jday = 30.0_rk8*real(month-1,rk8) + 15.0_rk8
        do k = 1, nl
          do j = 1, v%nj
            do i = 1, v%ni
              zkm = (v%vcoord%ak(k)+v%vcoord%bk(k)*v%vcoord%topo(i,j)) * &
                    0.001_rk8
              lplev(i,j,k) = real(log(100.0_rk8*stdatm_prs_at_hgt(jday, &
                360.0_rk8,real(v%hcoord%lat1d(j),rk8),zkm)),rkx)
            end do
          end do
        end do
        lpmonth = month
      end if
      allocate(raw(v%ni,v%nj,nl), lp(nl), cv(nl))
      istart = [ 1, 1, 1, month ]
      icount = [ v%ni, v%nj, nl, 1 ]
      istatus = nf90_get_var(v%ncid,v%ivar,raw,istart,icount)
      call cmip7_error(istatus,__FILE__,__LINE__, &
        'Error read '//trim(v%vname)//' from '//trim(v%filename)//'.')
      if ( v%vname == 'co2' ) then
        scl = 1.0e6_rkx
      else
        scl = 1.0e9_rkx
      end if
      do j = 1, v%nj
        do i = 1, v%ni
          ! Column from the lowest to the highest pressure
          do k = 1, nl
            lp(k) = lplev(i,j,nl-k+1)
            cv(k) = raw(i,j,nl-k+1) * scl
          end do
          call cmip7_column_to_plev(lp,cv,plev,v%var(i,j,:))
        end do
      end do
      deallocate(raw, lp, cv)
    end subroutine read_ghg_ukesm

end module mod_cmip7_ukesm

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
