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

module mod_cmip7_cnrm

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

  ! CNRM-ESM2-1e esm-hist data version. The 6 hourly files start at
  ! 06 UTC of the first day and end at 00 UTC of the first day of the
  ! next file: the 3d fields in files of four months (Jan, May, Sep),
  ! the surface pressure in files of 25 years (1950, 1975, 2000), the
  ! last one to 2022-01-01. The daily sea surface temperature is in
  ! files of 25 years from 1900, the last one 1975-2021. The monthly
  ! greenhouse gases start in 1950: CO2 in files of 50 years, CH4 and
  ! N2O of 25 years, the last ones 2000-2021.
  character(len=*), parameter :: cnrm_version = 'v20261112'
  integer(ik4), parameter :: cnrm_ghg_first_year = 1950
  integer(ik4), parameter :: cnrm_last_year = 2021

  ! Pressure levels (Pa) of the greenhouse gases written for the model
  real(rkx), parameter, dimension(40) :: cnrm_ghg_plev = [ &
    100000.0_rkx, 97500.0_rkx, 95000.0_rkx, 92500.0_rkx, 90000.0_rkx, &
     87500.0_rkx, 85000.0_rkx, 82500.0_rkx, 80000.0_rkx, 77500.0_rkx, &
     75000.0_rkx, 70000.0_rkx, 65000.0_rkx, 60000.0_rkx, 55000.0_rkx, &
     50000.0_rkx, 45000.0_rkx, 40000.0_rkx, 35000.0_rkx, 30000.0_rkx, &
     25000.0_rkx, 22500.0_rkx, 20000.0_rkx, 17500.0_rkx, 15000.0_rkx, &
     12500.0_rkx, 10000.0_rkx,  7000.0_rkx,  5000.0_rkx,  3000.0_rkx, &
      2000.0_rkx,  1000.0_rkx,   700.0_rkx,   500.0_rkx,   300.0_rkx, &
       200.0_rkx,   100.0_rkx,    50.0_rkx,    20.0_rkx,    10.0_rkx ]

  public :: read_3d_cnrm, read_2d_cnrm, read_fx_cnrm, read_sst_cnrm
  public :: cnrm_ghg_plev, ghg_file_cnrm, read_ghg_cnrm

  contains

    subroutine read_hcoord_cnrm(ncid,lon,lat)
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
      call getmem(lon,1,nlon,'cmip7_cnrm:lon')
      call getmem(lat,1,nlat,'cmip7_cnrm:lat')
      istatus = nf90_inq_varid(ncid,'lon',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lon var')
      istatus = nf90_get_var(ncid,ivarid,lon)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read lon var')
      istatus = nf90_inq_varid(ncid,'lat',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lat var')
      istatus = nf90_get_var(ncid,ivarid,lat)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read lat var')
    end subroutine read_hcoord_cnrm

    subroutine read_hcoord_sst_cnrm(ncid,lon,lat)
      implicit none
      integer(ik4), intent(in) :: ncid
      real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: lon, lat
      integer(ik4) :: istatus, idimid, ivarid
      integer(ik4) :: nlon, nlat
      istatus = nf90_inq_dimid(ncid,'x',idimid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find x dim')
      istatus = nf90_inquire_dimension(ncid,idimid,len=nlon)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire x dim')
      istatus = nf90_inq_dimid(ncid,'y',idimid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find y dim')
      istatus = nf90_inquire_dimension(ncid,idimid,len=nlat)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire y dim')
      call getmem(lon,1,nlon,1,nlat,'cmip7_cnrm:lon')
      call getmem(lat,1,nlon,1,nlat,'cmip7_cnrm:lat')
      istatus = nf90_inq_varid(ncid,'lon',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lon var')
      istatus = nf90_get_var(ncid,ivarid,lon)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read lon var')
      istatus = nf90_inq_varid(ncid,'lat',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lat var')
      istatus = nf90_get_var(ncid,ivarid,lat)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read lat var')
    end subroutine read_hcoord_sst_cnrm

    subroutine read_vcoord_cnrm(ncid,ap,b)
      implicit none
      integer(ik4), intent(in) :: ncid
      real(rkx), pointer, contiguous, dimension(:), intent(inout) :: ap, b
      integer(ik4) :: istatus, idimid, ivarid
      integer(ik4) :: nlev
      istatus = nf90_inq_dimid(ncid,'lev',idimid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find lev dim')
      istatus = nf90_inquire_dimension(ncid,idimid,len=nlev)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error inquire lev dim')
      call getmem(ap,1,nlev,'cmip7_cnrm:ap')
      call getmem(b,1,nlev,'cmip7_cnrm:b')
      istatus = nf90_inq_varid(ncid,'ap',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find ap var')
      istatus = nf90_get_var(ncid,ivarid,ap)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read ap var')
      istatus = nf90_inq_varid(ncid,'b',ivarid)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error find b var')
      istatus = nf90_get_var(ncid,ivarid,b)
      call cmip7_error(istatus,__FILE__,__LINE__,'Error read b var')
    end subroutine read_vcoord_cnrm

    recursive subroutine read_3d_cnrm(idate,v,lonlyc)
      implicit none
      logical :: lfresh
      type(rcm_time_and_date), intent(in) :: idate
      type(cmip7_3d_var), pointer, intent(inout) :: v
      logical, optional, intent(in) :: lonlyc
      integer(ik4) :: istatus, idimid, it, irec
      integer(ik4) :: year, month, day, hour, y1, m1, y2, m2
      character(len=32) :: timecal, timeunit
      integer(ik4), dimension(4) :: istart, icount
      real(rk8), dimension(2) :: times
      type(rcm_time_interval) :: tdif

      lfresh = ( v%ncid == -1 )
      if ( v%ncid == -1 ) then
        call split_idate(idate, year, month, day, hour)
        y1 = year
        m1 = ((month-1)/4)*4 + 1
        if ( m1 == month .and. day == 1 .and. hour == 0 ) then
          m1 = m1 - 4
          if ( m1 < 1 ) then
            m1 = m1 + 12
            y1 = y1 - 1
          end if
        end if
        m2 = m1 + 4
        y2 = y1
        if ( m2 > 12 ) then
          m2 = m2 - 12
          y2 = y1 + 1
        end if
        write(v%filename,'(a,i0.4,i0.2,a,i0.4,i0.2,a)') &
            trim(cmip7_path(y1,'6hr',cnrm_version,v%vname)), &
            y1, m1, '010600-', y2, m2, '010000.nc'
#ifdef DEBUG
        write(stderr,*) 'Opening ',trim(v%filename)
#endif
        istatus = nf90_open(v%filename,nf90_nowrite,v%ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
      end if
      if ( .not. associated(v%hcoord) ) then
        allocate(v%hcoord)
        call read_hcoord_cnrm(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
      end if
      if ( .not. associated(v%vcoord) ) then
        allocate(v%vcoord)
        call read_vcoord_cnrm(v%ncid,v%vcoord%ak,v%vcoord%bk)
      end if
      if ( .not. associated(v%var) ) then
        v%ni = size(v%hcoord%lon1d)
        v%nj = size(v%hcoord%lat1d)
        v%nk = size(v%vcoord%ak)
        call getmem(v%var,1,v%ni,1,v%nj,1,v%nk,'cmip7:cnrm:'//trim(v%vname))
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
        irec = 1
#ifdef DEBUG
        write(stderr, *) 'Closed file, switching to the next in series...'
#endif
        call read_3d_cnrm(idate,v)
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
    end subroutine read_3d_cnrm

    recursive subroutine read_2d_cnrm(idate,v,lonlyc)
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
        y1 = 1950 + ((year-1950)/25)*25
        if ( y1 == year .and. month == 1 .and. day == 1 .and. hour == 0 ) then
          y1 = y1 - 25
        end if
        y2 = min(y1+25,2022)
        write(v%filename,'(a,i0.4,a,i0.4,a)') &
            trim(cmip7_path(y1,'6hr',cnrm_version,v%vname)), &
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
        call read_hcoord_cnrm(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
      end if
      if ( .not. associated(v%var) ) then
        v%ni = size(v%hcoord%lon1d)
        v%nj = size(v%hcoord%lat1d)
        call getmem(v%var,1,v%ni,1,v%nj,'cmip7:cnrm:'//trim(v%vname))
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
        irec = 1
#ifdef DEBUG
        write(stderr, *) 'Closed file, switching to the next in series...'
#endif
        call read_2d_cnrm(idate,v)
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
    end subroutine read_2d_cnrm

    recursive subroutine read_fx_cnrm(v)
      implicit none
      type(cmip7_2d_var), pointer, intent(inout) :: v
      integer(ik4) :: istatus

      v%filename = trim(cmip7_fxpath(cnrm_version,v%vname))
#ifdef DEBUG
      write(stderr,*) 'Opening ',trim(v%filename)
#endif
      istatus = nf90_open(v%filename,nf90_nowrite,v%ncid)
      call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error opening file '//trim(v%filename)//'.')
      allocate(v%hcoord)
      call read_hcoord_cnrm(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
      v%ni = size(v%hcoord%lon1d)
      v%nj = size(v%hcoord%lat1d)
      call getmem(v%var,1,v%ni,1,v%nj,'cmip7:cnrm:'//trim(v%vname))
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
    end subroutine read_fx_cnrm

    recursive subroutine read_sst_cnrm(idate,v,lat,lon)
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
        y1 = min(1900 + ((year-1900)/25)*25,1975)
        if ( y1 == 1975 ) then
          y2 = 2021
        else
          y2 = y1 + 24
        end if
        write(v%filename,'(a,i4,a,i4,a)') &
            trim(cmip7_path(year,'day',cnrm_version,v%vname)), &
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
        call read_hcoord_sst_cnrm(v%ncid,v%hcoord%lon2d,v%hcoord%lat2d)
        call h_interpolator_create(v%hint(1), &
                                   v%hcoord%lat2d,v%hcoord%lon2d,lat,lon)
        call getmem(v%var,1,size(v%hcoord%lon2d,1), &
                            1,size(v%hcoord%lat2d,2), &
                            'cmip7_cnrm:'//trim(v%vname))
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
        irec = 1
        call read_sst_cnrm(idate,v,lat,lon)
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
    end subroutine read_sst_cnrm

    !
    ! First year of the file with the monthly gas of the year
    !
    integer(ik4) function ghg_first_year_cnrm(gas,year) result(y1)
      implicit none
      character(len=*), intent(in) :: gas
      integer(ik4), intent(in) :: year
      integer(ik4) :: nyear
      if ( gas == 'co2' ) then
        nyear = 50
      else
        nyear = 25
      end if
      y1 = cnrm_ghg_first_year + &
        ((year-cnrm_ghg_first_year)/nyear)*nyear
    end function ghg_first_year_cnrm
    !
    ! File of the monthly gas (co2, ch4, n2o) of the year, blank before
    ! the first year of the data.
    !
    character(len=1024) function ghg_file_cnrm(gas,year) result(filename)
      implicit none
      character(len=*), intent(in) :: gas
      integer(ik4), intent(in) :: year
      integer(ik4) :: y1, y2
      filename = ' '
      if ( year < cnrm_ghg_first_year ) return
      y1 = ghg_first_year_cnrm(gas,year)
      if ( gas == 'co2' ) then
        y2 = min(y1+49,cnrm_last_year)
      else
        y2 = min(y1+24,cnrm_last_year)
      end if
      write(filename,'(a,i0.4,a,i0.4,a)') &
        trim(cmip7_path(year,'mon',cnrm_version,gas)), &
        y1, '01-', y2, '12.nc'
    end function ghg_file_cnrm
    !
    ! Monthly gas (co2, ch4, n2o in v%vname) of the GCM grid on the
    ! pressure levels plev (Pa), from the mole fraction on the hybrid
    ! levels p = ap + b * ps: linear in the logarithm of pressure,
    ! constant above the top and below the lowest level of each column.
    ! The result is in ppm for CO2 and in ppb for CH4 and N2O.
    !
    subroutine read_ghg_cnrm(year,month,v,plev)
      implicit none
      integer(ik4), intent(in) :: year, month
      type(cmip7_3d_var), intent(inout) :: v
      real(rkx), dimension(:), intent(in) :: plev
      character(len=1024) :: filename
      integer(ik4) :: istatus, idimid, ivps, irec, i, j, k, kk, l, nl
      integer(ik4), dimension(4) :: istart, icount
      real(rkx), allocatable, dimension(:,:,:) :: raw
      real(rkx), allocatable, dimension(:,:) :: ps
      real(rkx), allocatable, dimension(:) :: lp, cv
      real(rkx) :: scl, lpt, w

      filename = ghg_file_cnrm(v%vname,year)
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
          call read_hcoord_cnrm(v%ncid,v%hcoord%lon1d,v%hcoord%lat1d)
          v%ni = size(v%hcoord%lon1d)
          v%nj = size(v%hcoord%lat1d)
          allocate(v%vcoord)
          call read_vcoord_cnrm(v%ncid,v%vcoord%ak,v%vcoord%bk)
          v%nk = size(plev)
          call getmem(v%var,1,v%ni,1,v%nj,1,v%nk, &
                      'cmip7_cnrm:'//trim(v%vname))
        end if
      end if
      irec = (year-ghg_first_year_cnrm(v%vname,year))*12 + month
      call cmip7_check_record(irec,v%nrec,v%filename)
      nl = size(v%vcoord%ak)
      allocate(raw(v%ni,v%nj,nl), ps(v%ni,v%nj), lp(nl), cv(nl))
      istart = [ 1, 1, 1, irec ]
      icount = [ v%ni, v%nj, nl, 1 ]
      istatus = nf90_get_var(v%ncid,v%ivar,raw,istart,icount)
      call cmip7_error(istatus,__FILE__,__LINE__, &
        'Error read '//trim(v%vname)//' from '//trim(v%filename)//'.')
      istatus = nf90_inq_varid(v%ncid,'ps',ivps)
      call cmip7_error(istatus,__FILE__,__LINE__, &
        'Error find ps in '//trim(v%filename)//'.')
      istatus = nf90_get_var(v%ncid,ivps,ps,[1,1,irec],[v%ni,v%nj,1])
      call cmip7_error(istatus,__FILE__,__LINE__, &
        'Error read ps from '//trim(v%filename)//'.')
      if ( v%vname == 'co2' ) then
        scl = 1.0e6_rkx
      else
        scl = 1.0e9_rkx
      end if
      do j = 1, v%nj
        do i = 1, v%ni
          ! Column from the lowest to the highest pressure
          do k = 1, nl
            if ( v%vcoord%bk(1) > v%vcoord%bk(nl) ) then
              kk = nl - k + 1
            else
              kk = k
            end if
            lp(k) = log(v%vcoord%ak(kk) + v%vcoord%bk(kk)*ps(i,j))
            cv(k) = raw(i,j,kk) * scl
          end do
          do l = 1, v%nk
            lpt = log(plev(l))
            if ( lpt <= lp(1) ) then
              v%var(i,j,l) = cv(1)
            else if ( lpt >= lp(nl) ) then
              v%var(i,j,l) = cv(nl)
            else
              k = 1
              do while ( lp(k+1) < lpt )
                k = k + 1
              end do
              w = (lpt-lp(k))/(lp(k+1)-lp(k))
              v%var(i,j,l) = cv(k) + w*(cv(k+1)-cv(k))
            end if
          end do
        end do
      end do
      deallocate(raw, ps, lp, cv)
    end subroutine read_ghg_cnrm

end module mod_cmip7_cnrm

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
