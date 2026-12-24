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

module mod_ncstream

  use mod_intkinds, only : ik4, ik8
  use mod_realkinds, only : rk4, rk8, rkx
  use mod_stdio, only : stderr, stdout
  use mod_constants, only : d_1000, d_one, d_two, deg180, deg360, deg90, &
    degrad, earthrad, erkm, halfpi, mathpi, raddeg
  use mod_dynparam, only : calendar, clat, clon, cntri, cntrj, domname, ds, &
    ical, idynamic, iomode, iproj, iy, jx, kz, mo_a0, mo_h, mo_lcap, mo_ztop, &
    myid, ncfilter, ncfilter_nparams, ncfilter_params, ndpmax, npgwlev, nsg, &
    ntex, num_soil_layers, plat, plon, ptop, truelath, truelatl, xcone
#ifdef CLM45
  use mod_dynparam, only : scalez
#endif
  use mod_message, only : die
  use mod_date, only : hourdiff, rcm_time_and_date, setcal, assignment(=), &
    operator(+), operator(-), operator(/=), operator(<), operator(<=), &
    operator(==), operator(>), operator(>=)
  use mod_ncstream_types, only : basic_variables, h100m_level_dim, &
    h10m_level_dim, h150m_level_dim, h2m_level_dim, h50m_level_dim, &
    internal_obuffer, iy_dim, jx_dim, kz_dim, months_dim, mpi_comm_null, &
    mpi_info_null, nc_output_stream, ncattribute_integer, &
    ncattribute_logical, ncattribute_real4, ncattribute_real4_array, &
    ncattribute_real8, ncattribute_real8_array, ncattribute_standard, &
    ncattribute_string, ncmaxdims, ncoutstream, ncoutstream_params, &
    ncvariable0d_char, ncvariable0d_double, ncvariable0d_integer, &
    ncvariable0d_mixed, ncvariable0d_real, ncvariable1d_double, &
    ncvariable1d_integer, ncvariable1d_mixed, ncvariable1d_real, &
    ncvariable2d_double, ncvariable2d_integer, ncvariable2d_mixed, &
    ncvariable2d_real, ncvariable3d_double, ncvariable3d_integer, &
    ncvariable3d_mixed, ncvariable3d_real, ncvariable4d_double, &
    ncvariable4d_integer, ncvariable4d_mixed, ncvariable4d_real, &
    ncvariable_0d, ncvariable_1d, ncvariable_2d, ncvariable_3d, &
    ncvariable_4d, ncvariable_standard, nv_dim, soil_layer_dim, &
    spectral_b_dim, spectral_dim, texture_dim, time_bound_dim, time_dim, &
    water_depth_dim
  use mod_zita, only : md_ak, md_bk, zitasigma
  use mpi_f08, only : mpi_comm_null
#ifdef PNETCDF
  use mpi_f08, only : mpi_comm_self, mpi_info_null, mpi_offset_kind
  use pnetcdf
#else
  use netcdf
  use mod_async_netcdf, only : async_netcdf_put_var, async_netcdf_sync, &
                               async_netcdf_close, async_netcdf_wait_all, &
                               async_netcdf_shutdown, &
                               async_netcdf_put_var_device, &
                               async_netcdf_put_var_rkx_as_r4_device, &
                               async_netcdf_put_var_rkx_as_r4_device_3d, &
                               async_netcdf_lock, async_netcdf_unlock, &
                               async_netcdf_is_enabled, &
                               async_netcdf_defer_wake_begin, &
                               async_netcdf_defer_wake_end
#endif

  implicit none

  private

  integer(ik4) :: ncstat
  logical, parameter :: nocopy = .false.
  type(rcm_time_and_date), save :: reference_date
  integer(ik4), dimension(ncmaxdims) :: id_dim
  integer(ik4), dimension(ncmaxdims) :: len_dim

  integer(ik4), parameter :: cordexvtype = nf90_float

  interface outstream_addrec
    module procedure outstream_addrec_date
    module procedure outstream_addrec_value
  end interface

  public :: ncoutstream_params
  public :: nc_output_stream
  public :: ncvariable0d_char
  public :: ncvariable_standard
  public :: ncvariable0d_real
  public :: ncvariable0d_double
  public :: ncvariable0d_mixed
  public :: ncvariable0d_integer
  public :: ncvariable1d_real
  public :: ncvariable1d_double
  public :: ncvariable1d_mixed
  public :: ncvariable1d_integer
  public :: ncvariable2d_real
  public :: ncvariable2d_double
  public :: ncvariable2d_mixed
  public :: ncvariable2d_integer
  public :: ncvariable3d_real
  public :: ncvariable3d_double
  public :: ncvariable3d_mixed
  public :: ncvariable3d_integer
  public :: ncvariable4d_real
  public :: ncvariable4d_double
  public :: ncvariable4d_mixed
  public :: ncvariable4d_integer

  public :: ncattribute_string
  public :: ncattribute_logical
  public :: ncattribute_integer
  public :: ncattribute_real4
  public :: ncattribute_real8
  public :: ncattribute_real4_array
  public :: ncattribute_real8_array

  public :: outstream_setup
  public :: outstream_enable, outstream_dispose
  public :: outstream_addvar, outstream_addatt
  public :: outstream_addvaratt
  public :: outstream_writevar
  public :: outstream_writevar_rank0
  public :: outstream_addrec
  public :: outstream_sync
  public :: outstream_async_flush
  public :: outstream_async_finalize
  public :: outstream_netcdf_lock
  public :: outstream_netcdf_unlock
  public :: outstream_async_defer_wake_begin
  public :: outstream_async_defer_wake_end

  contains

    subroutine outstream_setup(ncout,params)
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      type(ncoutstream_params), intent(in) :: params
      type(ncoutstream), pointer :: stream
      type(rcm_time_and_date) :: tt
      integer(ik4) :: imode, ofmod

      if ( associated(ncout%ncp%xs) ) &
        call outstream_dispose(ncout,keep_buffer=.true.)
      ! Allocate all space
      allocate(ncout%ncp%xs)
      if ( .not. associated(ncout%obp%xb) ) allocate(ncout%obp%xb)
      call reset_obuffer_metadata(ncout%obp%xb)
      allocate(ncout%svp%xv)
      imode = iomode
      stream => ncout%ncp%xs
      stream%filename = params%fname
#ifndef PNETCDF
      call async_netcdf_lock()
#endif
      if ( params%l_keep ) then
        stream%l_keep = params%l_keep
#ifdef NETCDF4_HDF5
        if ( params%mpicom%mpi_val /= mpi_comm_null%mpi_val ) then
          imode = ior(params%mpi_iotype,nf90_write)
          ncstat = nf90_open(stream%filename,imode, &
             stream%id,comm=params%mpicom%mpi_val,info=params%mpinfo%mpi_val)
          stream%l_parallel = .true.
        else
          ncstat = nf90_open(stream%filename,nf90_write,stream%id)
        end if
#else
        if ( params%mpicom%mpi_val /= mpi_comm_null%mpi_val ) then
#ifdef PNETCDF
          imode = nf90_write
          ncstat = nf90mpi_open(params%mpicom%mpi_val,stream%filename,imode, &
                                params%mpinfo%mpi_val,stream%id)
          stream%l_parallel = .true.
#else
#ifdef PNETCDF_IN_NETCDF
          imode = ior(params%mpi_iotype,nf90_write)
          ncstat = nf90_open_par(stream%filename,imode, &
                          params%mpicom%mpi_val,params%mpinfo%mpi_val,stream%id)
          stream%l_parallel = .true.
#else
          ncstat = nf90_open(stream%filename,nf90_write,stream%id)
#endif
#endif
        else
#ifdef PNETCDF
          ncstat = nf90mpi_open(mpi_comm_self%mpi_val,stream%filename, &
                                nf90_write,mpi_info_null%mpi_val,stream%id)
#else
          ncstat = nf90_open(stream%filename,nf90_write,stream%id)
#endif
        end if
#endif
      else
#ifdef NETCDF4_HDF5
        if ( params%mpicom%mpi_val /= mpi_comm_null%mpi_val ) then
          imode = ior(params%mpi_iotype,iomode)
          if ( params%l_sync ) imode = ior(imode,nf90_share)
          ncstat = nf90_create(stream%filename,imode, &
                    comm=params%mpicom%mpi_val, &
                    info=params%mpinfo%mpi_val,ncid=stream%id)
          stream%l_parallel = .true.
        else
          ncstat = nf90_create(stream%filename,iomode,stream%id)
        end if
#else
        if ( params%mpicom%mpi_val /= mpi_comm_null%mpi_val ) then
#ifdef PNETCDF
          imode = ior(nf90_clobber, nf90_64bit_data)
          if ( params%l_sync ) imode = ior(imode,nf90_share)
          ncstat = nf90mpi_create(params%mpicom%mpi_val, &
                                  stream%filename,imode, &
                                  params%mpinfo%mpi_val,stream%id)
          stream%l_parallel = .true.
#else
#ifdef PNETCDF_IN_NETCDF
          imode = ior(params%mpi_iotype,iomode)
          if ( params%l_sync ) imode = ior(imode,nf90_share)
          ncstat = nf90_create_par(stream%filename,imode, &
                    params%mpicom%mpi_val,params%mpinfo%mpi_val,stream%id)
          stream%l_parallel = .true.
#else
          if ( params%l_sync ) imode = ior(iomode,nf90_share)
          ncstat = nf90_create(stream%filename,imode,stream%id)
#endif
#endif
        else
#ifdef PNETCDF
          imode = ior(nf90_clobber, nf90_64bit_data)
          if ( params%l_sync ) imode = ior(imode,nf90_share)
          ncstat = nf90mpi_create(mpi_comm_self%mpi_val,stream%filename, &
                                  imode,mpi_info_null%mpi_val,stream%id)
#else
          if ( params%l_sync ) imode = ior(iomode,nf90_share)
          ncstat = nf90_create(stream%filename,imode,stream%id)
#endif
        end if
#endif
      end if
#ifndef PNETCDF
      call async_netcdf_unlock()
#endif
      if ( ncstat /= nf90_noerr ) then
        call printerror
        write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
        call die('nc_stream', &
                 'Cannot create or open file '//trim(stream%filename),1)
      end if
#ifndef PNETCDF
      call async_netcdf_lock()
#endif
#ifdef PNETCDF
      ncstat = nf90mpi_set_fill(stream%id,nf90_nofill,ofmod)
#else
      ncstat = nf90_set_fill(stream%id,nf90_nofill,ofmod)
#endif
#ifndef PNETCDF
      call async_netcdf_unlock()
#endif
      if ( ncstat /= nf90_noerr ) then
        call printerror
        write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
        call die('nc_stream', &
                 'Cannot set fill mode for '//trim(stream%filename),1)
      end if
      if ( stream%l_parallel ) then
        stream%jparbound(1) = params%global_jstart
        stream%jparbound(2) = params%global_jend
        stream%iparbound(1) = params%global_istart
        stream%iparbound(2) = params%global_iend
        stream%global_ni = params%global_iend-params%global_istart+1
        stream%global_nj = params%global_jend-params%global_jstart+1
        stream%parsize = stream%global_ni*stream%global_nj
#ifdef DEBUG
        if ( myid == 0 ) then
          write(stdout,*) 'Parallel I/O enabled.'
        end if
#endif
      end if
      stream%progname     = params%pname
      tt = params%zero_date
      reference_date      = 1950010100
      call setcal(reference_date,ical)
      call setcal(tt,reference_date)
      stream%zero_time     = hourdiff(tt,reference_date)
      stream%l_bound       = params%l_bound
      stream%l_band        = params%l_band
      stream%l_crm         = params%l_crm
      stream%l_sync        = params%l_sync
      stream%l_subgrid     = params%l_subgrid
      stream%l_full_sigma  = params%l_full_sigma
      stream%l_plev        = params%l_plev
      stream%l_hasspectral = params%l_specint
      stream%id_dims(:)   = -1
      stream%len_dims(:)  = 0
      call add_common_global_params(ncout)
    end subroutine outstream_setup

    subroutine outstream_dispose(ncout,keep_buffer)
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      logical, intent(in), optional :: keep_buffer
      type(ncoutstream), pointer :: stream
      logical :: retain_buffer

      retain_buffer = .false.
      if ( present(keep_buffer) ) retain_buffer = keep_buffer
      if ( .not. associated(ncout%ncp%xs) ) return
      stream => ncout%ncp%xs
      if ( stream%id >= 0 ) then
#ifdef PNETCDF
        ncstat = nf90mpi_close(stream%id)
#else
        ncstat = async_netcdf_close(stream%id)
#endif
        if ( ncstat /= nf90_noerr ) then
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call printerror
          call die('nc_stream','Cannot close file '//trim(stream%filename),1)
        end if
      end if
      if ( .not. retain_buffer ) then
        call deallocate_obuffer(ncout%obp%xb)
        deallocate(ncout%obp%xb)
        nullify(ncout%obp%xb)
      end if
#ifdef DEBUG
      write(stdout,*) 'Closed output stream ',trim(stream%filename)
#endif
      deallocate(ncout%ncp%xs)
      deallocate(ncout%svp%xv)
      nullify(ncout%ncp%xs,ncout%svp%xv)
    end subroutine outstream_dispose

    subroutine reset_obuffer_metadata(xbf)
      implicit none
      type(internal_obuffer), intent(inout) :: xbf

      ! Keep storage across file rollovers.
      xbf%lhas1dint = .false.
      xbf%lhas2dint = .false.
      xbf%lhas3dint = .false.
      xbf%lhas4dint = .false.
      xbf%lhas1dreal = .false.
      xbf%lhas2dreal = .false.
      xbf%lhas3dreal = .false.
      xbf%lhas4dreal = .false.
      xbf%lhas1ddouble = .false.
      xbf%lhas2ddouble = .false.
      xbf%lhas3ddouble = .false.
      xbf%lhas4ddouble = .false.
      xbf%max1d_int = 0
      xbf%max2d_int = 0
      xbf%max3d_int = 0
      xbf%max4d_int = 0
      xbf%max1d_real = 0
      xbf%max2d_real = 0
      xbf%max3d_real = 0
      xbf%max4d_real = 0
      xbf%max1d_double = 0
      xbf%max2d_double = 0
      xbf%max3d_double = 0
      xbf%max4d_double = 0
    end subroutine reset_obuffer_metadata

    subroutine deallocate_obuffer(xbf)
#ifdef OPENACC
      use, intrinsic :: iso_c_binding
      use cudafor
#endif
      implicit none
      type(internal_obuffer), intent(inout), pointer :: xbf
#ifdef OPENACC
      integer(c_int) :: istat
#endif
      if ( .not. associated(xbf) ) return
#ifdef OPENACC
      if ( c_associated(xbf%cptr) ) then
        istat = cudaFreeHost(xbf%cptr)
        if ( istat /= cudaSuccess ) then
          write(*,*) 'cudaFreeHost failed with status: ',istat
          stop
        end if
      end if
      xbf%cptr = c_null_ptr
      xbf%capacity_bytes = 0_c_size_t
      nullify(xbf%intbuff,xbf%realbuff,xbf%doublebuff)
#else
      if ( allocated(xbf%intbuff) )  deallocate(xbf%intbuff)
      if ( allocated(xbf%realbuff) ) deallocate(xbf%realbuff)
      if ( allocated(xbf%doublebuff) ) deallocate(xbf%doublebuff)
#endif
    end subroutine deallocate_obuffer

    subroutine outstream_enable(ncout,sigma)
#ifdef OPENACC
      use, intrinsic :: iso_c_binding
      use cudafor
#endif
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      real(rkx), dimension(:), pointer, &
        contiguous, intent(in), optional :: sigma
      real(rkx), allocatable, dimension(:) :: zita

      type(ncoutstream), pointer :: stream
      type(internal_obuffer), pointer :: buffer
      type(basic_variables), pointer :: stvar
      integer(ik8) :: maxnum_int, maxnum_real, maxnum_double
      integer(ik4) :: i
#ifdef CLM45
      integer(ik4) :: nl
#endif
      character(len=16), dimension(8) :: tempstr
      real(rkx) :: xds, x0
      real(rk8) :: rlat0, rlon0
      type(ncattribute_string) :: attc
      type(ncattribute_real8) :: attr
      type(ncattribute_real8_array) :: attra
#ifdef OPENACC
      integer(c_int) :: istat
      integer(c_size_t) :: size_bytes
#endif

      if ( .not. associated(ncout%ncp%xs) ) return
      stream => ncout%ncp%xs
      buffer => ncout%obp%xb
      stvar  => ncout%svp%xv
      if ( stream%l_enabled ) return

      if ( stream%l_hasrec ) then
        stvar%time_var%vname = 'time'
        stvar%time_var%vunit = 'hours since 1950-01-01 00:00:00 UTC'
        stvar%time_var%long_name = 'time'
        stvar%time_var%standard_name = 'time'
        stvar%time_var%lrecords = .true.
        call outstream_addvar(ncout,stvar%time_var)
        attc%aname = 'calendar'
        attc%theval = calendar
        call add_attribute(stream,attc,stvar%time_var%id,stvar%time_var%vname)
        if ( stream%l_hastbound ) then
          attc%aname = 'bounds'
          attc%theval = 'time_bnds'
          call add_attribute(stream,attc,stvar%time_var%id,stvar%time_var%vname)
          stvar%tbound_var%vname = 'time_bnds'
          stvar%tbound_var%vunit = ''
          stvar%tbound_var%axis = 'b'
          stvar%tbound_var%long_name = ''
          stvar%tbound_var%standard_name = ''
          stvar%tbound_var%lrecords = .true.
          call outstream_addvar(ncout,stvar%tbound_var)
        end if
      end if
      if ( stream%l_hasgrid ) then
        x0 = -ds*1000.0_rkx/2.0_rkx ! Cross grid
        stvar%map_var%vname = 'crs'
        stvar%map_var%vunit = ''
        stvar%map_var%long_name = ''
        stvar%map_var%standard_name = ''
        call outstream_addvar(ncout,stvar%map_var)
        select case (iproj)
          case('LAMCON')
            attc%aname = 'proj4_params'
            write(tempstr(1),'(f7.2)') truelatl
            write(tempstr(2),'(f7.2)') truelath
            write(tempstr(3),'(f7.2)') clat
            write(tempstr(4),'(f7.2)') clon
            write(tempstr(5),'(f10.0)') x0
            write(tempstr(6),'(f10.0)') x0
            write(tempstr(7),'(f9.0)') earthrad
            write(tempstr(8),'(f9.0)') earthrad
            attc%theval = '+proj=lcc +lat_1='//trim(adjustl(tempstr(1)))// &
              ' +lat_2='//trim(adjustl(tempstr(2)))// &
              ' +lat_0='//trim(adjustl(tempstr(3)))// &
              ' +lon_0='//trim(adjustl(tempstr(4)))// &
              ' +x_0='//trim(adjustl(tempstr(5)))// &
              ' +y_0='//trim(adjustl(tempstr(6)))// &
              ' +ellps=sphere +a='//trim(adjustl(tempstr(7)))// &
              ' +b='//trim(adjustl(tempstr(8)))//' +units=m +no_defs'
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
            attc%aname = 'grid_mapping_name'
            attc%theval = 'lambert_conformal_conic'
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
            attra%aname = 'standard_parallel'
            attra%theval(1) = truelatl
            attra%theval(2) = truelath
            attra%numval = 2
            call add_attribute(stream,attra,stvar%map_var%id, &
              stvar%map_var%vname)
            attr%aname = 'longitude_of_central_meridian'
            attr%theval = clon
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'latitude_of_projection_origin'
            attr%theval = clat
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'false_easting'
            attr%theval = x0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'false_northing'
            attr%theval = x0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attc%aname = 'crs_wkt'
            attc%theval = 'PROJCS["unnamed",'//NEW_LINE('A')//                 &
                '    GEOGCS["Normal Sphere (r='//                              &
                trim(adjustl(tempstr(7)))//')",'//NEW_LINE('A')//              &
                '        DATUM["unknown",'//NEW_LINE('A')//                    &
                '            SPHEROID["sphere",'//                             &
                trim(adjustl(tempstr(7)))//',0]],'//NEW_LINE('A')//            &
                '        PRIMEM["Greenwich",0],'//NEW_LINE('A')//              &
                '        UNIT["degree",0.0174532925199433]],'//NEW_LINE('A')// &
                '    PROJECTION["Lambert_Conformal_Conic_2SP"],'//             &
                NEW_LINE('A')//                                                &
                '    PARAMETER["standard_parallel_1",'//                       &
                trim(adjustl(tempstr(1)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["standard_parallel_2",'//                       &
                trim(adjustl(tempstr(2)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["latitude_of_origin",'//                        &
                trim(adjustl(tempstr(3)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["central_meridian",'//                          &
                trim(adjustl(tempstr(4)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["false_easting",'//                             &
                trim(adjustl(tempstr(5)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["false_northing",'//                            &
                trim(adjustl(tempstr(6)))//'],'//NEW_LINE('A')//               &
                '    UNIT["Meter",1]]'//NEW_LINE('A')
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
          case('POLSTR')
            attc%aname = 'proj4_params'
            write(tempstr(1),'(f7.2)') clat
            write(tempstr(2),'(f7.2)') clon
            write(tempstr(3),'(f10.0)') x0
            write(tempstr(4),'(f10.0)') x0
            write(tempstr(5),'(f9.0)') earthrad
            write(tempstr(6),'(f9.0)') earthrad
            attc%theval = '+proj=stere +lat_0='//trim(adjustl(tempstr(1)))// &
              ' +lon_0='//trim(adjustl(tempstr(2)))// &
              ' +x_0='//trim(adjustl(tempstr(3)))// &
              ' +y_0='//trim(adjustl(tempstr(4)))// &
              ' +ellps=sphere +a='//trim(adjustl(tempstr(5)))// &
              ' +b='//trim(adjustl(tempstr(6)))//' +units=m +no_defs'
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
            attc%aname = 'grid_mapping_name'
            attc%theval = 'stereographic'
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'latitude_of_projection_origin'
            attr%theval = clat
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'longitude_of_projection_origin'
            attr%theval = clon
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'scale_factor_at_projection_origin'
            attr%theval = 1.0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'false_easting'
            attr%theval = x0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'false_northing'
            attr%theval = x0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attc%aname = 'crs_wkt'
            attc%theval = 'PROJCS["unnamed",'//NEW_LINE('A')//                 &
                '    GEOGCS["Normal Sphere (r='//                              &
                trim(adjustl(tempstr(5)))//')",'//NEW_LINE('A')//              &
                '        DATUM["unknown",'//NEW_LINE('A')//                    &
                '            SPHEROID["sphere",'//                             &
                trim(adjustl(tempstr(5)))//',0]],'//NEW_LINE('A')//            &
                '        PRIMEM["Greenwich",0],'//NEW_LINE('A')//              &
                '        UNIT["degree",0.0174532925199433]],'//NEW_LINE('A')// &
                '    PROJECTION["Stereographic"],'//                           &
                NEW_LINE('A')//                                                &
                '    PARAMETER["latitude_of_origin",'//                        &
                trim(adjustl(tempstr(1)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["central_meridian",'//                          &
                trim(adjustl(tempstr(2)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["scale_factor",1.],'//NEW_LINE('A')//           &
                '    PARAMETER["false_easting",'//                             &
                trim(adjustl(tempstr(3)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["false_northing",'//                            &
                trim(adjustl(tempstr(4)))//'],'//NEW_LINE('A')//               &
                '    UNIT["Meter",1]]'//NEW_LINE('A')
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
          case('ROTLLR')
            attc%aname = 'proj4_params'
            write(tempstr(1),'(f7.2)') clat
            write(tempstr(2),'(f7.2)') clon
            write(tempstr(3),'(f10.0)') x0
            write(tempstr(4),'(f10.0)') x0
            write(tempstr(5),'(f9.0)') earthrad
            write(tempstr(6),'(f7.2)') plat
            write(tempstr(7),'(f7.2)') plon
            attc%theval = '+proj=ob_tran +o_proj=longlat'// &
              ' +o_lat_p='//trim(adjustl(tempstr(6)))// &
              ' +o_lon_p='//trim(adjustl(tempstr(7)))// &
              ' +R='//trim(adjustl(tempstr(5)))// &
              ' +lon_0=180.0 +to_meter=0.01745329'
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
            attc%aname = 'grid_mapping_name'
            attc%theval = 'rotated_latitude_longitude'
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'latitude_of_projection_origin'
            attr%theval = clat
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'longitude_of_projection_origin'
            attr%theval = clon
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'grid_north_pole_latitude'
            attr%theval = plat
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'grid_north_pole_longitude'
            attr%theval = plon
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'false_easting'
            attr%theval = x0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'false_northing'
            attr%theval = x0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attc%aname = 'crs_wkt'
            attc%theval = 'PROJCS["unnamed",'//NEW_LINE('A')//                 &
                '    GEOGCS["Normal Sphere (r='//                              &
                trim(adjustl(tempstr(5)))//')",'//NEW_LINE('A')//              &
                '        DATUM["unknown",'//NEW_LINE('A')//                    &
                '            SPHEROID["sphere",'//                             &
                trim(adjustl(tempstr(5)))//',0]],'//NEW_LINE('A')//            &
                '        PRIMEM["Greenwich",0],'//NEW_LINE('A')//              &
                '        UNIT["degree",0.0174532925199433]],'//NEW_LINE('A')// &
                '    PROJECTION["Rotated_Latitude_Longitude"],'//              &
                NEW_LINE('A')//                                                &
                '    PARAMETER["grid_north_pole_latitude",'//                  &
                trim(adjustl(tempstr(6)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["grid_north_pole_longitude",'//                 &
                trim(adjustl(tempstr(7)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["latitude_of_origin",'//                        &
                trim(adjustl(tempstr(1)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["central_meridian",'//                          &
                trim(adjustl(tempstr(2)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["false_easting",'//                             &
                trim(adjustl(tempstr(3)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["false_northing",'//                            &
                trim(adjustl(tempstr(4)))//'],'//NEW_LINE('A')//               &
                '    UNIT["Meter",1]]'//NEW_LINE('A')
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
          case('NORMER')
            attc%aname = 'proj4_params'
            write(tempstr(1),'(f7.2)') clat
            write(tempstr(2),'(f7.2)') clon
            write(tempstr(3),'(f10.0)') x0
            write(tempstr(4),'(f10.0)') x0
            write(tempstr(5),'(f9.0)') earthrad
            write(tempstr(6),'(f9.0)') earthrad
            attc%theval = '+proj=merc +lat_ts='//trim(adjustl(tempstr(1)))// &
              ' +lon_0='//trim(adjustl(tempstr(2)))// &
              ' +x_0='//trim(adjustl(tempstr(3)))// &
              ' +y_0='//trim(adjustl(tempstr(4)))// &
              ' +ellps=sphere +a='//trim(adjustl(tempstr(5)))// &
              ' +b='//trim(adjustl(tempstr(6)))//' +units=m +no_defs'
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
            attc%aname = 'grid_mapping_name'
            attc%theval = 'mercator'
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'standard_parallel'
            attr%theval = clat
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'longitude_of_projection_origin'
            attr%theval = clon
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'false_easting'
            attr%theval = x0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'false_northing'
            attr%theval = x0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attc%aname = 'crs_wkt'
            attc%theval = 'PROJCS["unnamed",'//NEW_LINE('A')//                 &
                '    GEOGCS["Normal Sphere (r='//                              &
                trim(adjustl(tempstr(5)))//')",'//NEW_LINE('A')//              &
                '        DATUM["unknown",'//NEW_LINE('A')//                    &
                '            SPHEROID["sphere",'//                             &
                trim(adjustl(tempstr(5)))//',0]],'//NEW_LINE('A')//            &
                '        PRIMEM["Greenwich",0],'//NEW_LINE('A')//              &
                '        UNIT["degree",0.0174532925199433]],'//NEW_LINE('A')// &
                '    PROJECTION["Mercator_2SP"],'//                            &
                NEW_LINE('A')//                                                &
                '    PARAMETER["standard_parallel_1",'//                       &
                trim(adjustl(tempstr(1)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["central_meridian",'//                          &
                trim(adjustl(tempstr(2)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["false_easting",'//                             &
                trim(adjustl(tempstr(3)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["false_northing",'//                            &
                trim(adjustl(tempstr(4)))//'],'//NEW_LINE('A')//               &
                '    UNIT["Meter",1]]'//NEW_LINE('A')
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
          case('ROTMER')
            attc%aname = 'proj4_params'
            write(tempstr(1),'(f7.2)') plat
            write(tempstr(2),'(f7.2)') plon
            write(tempstr(3),'(f10.0)') x0
            write(tempstr(4),'(f10.0)') x0
            write(tempstr(5),'(f9.0)') earthrad
            write(tempstr(6),'(f9.0)') earthrad
            attc%theval = '+proj=omerc +lat_0='//trim(adjustl(tempstr(1)))// &
              ' +alpha=89.999999 +lonc='//trim(adjustl(tempstr(2)))// &
              ' +x_0='//trim(adjustl(tempstr(3)))// &
              ' +y_0='//trim(adjustl(tempstr(4)))// &
              ' +ellps=sphere +a='//trim(adjustl(tempstr(5)))// &
              ' +b='//trim(adjustl(tempstr(6)))//' +units=m +no_defs'
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
            attc%aname = 'grid_mapping_name'
            attc%theval = 'oblique_mercator'
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'latitude_of_projection_origin'
            attr%theval = plat
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'longitude_of_projection_origin'
            attr%theval = plon
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'scale_factor_at_projection_origin'
            attr%theval = 1.0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'azimuth_of_central_line'
            attr%theval = 89.999999
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'false_easting'
            attr%theval = x0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attr%aname = 'false_northing'
            attr%theval = x0
            call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
            attc%aname = 'crs_wkt'
            attc%theval = 'PROJCS["unnamed",'//NEW_LINE('A')//                 &
                '    GEOGCS["Normal Sphere (r='//                              &
                trim(adjustl(tempstr(5)))//')",'//NEW_LINE('A')//              &
                '        DATUM["unknown",'//NEW_LINE('A')//                    &
                '            SPHEROID["sphere",'//                             &
                trim(adjustl(tempstr(5)))//',0]],'//NEW_LINE('A')//            &
                '        PRIMEM["Greenwich",0],'//NEW_LINE('A')//              &
                '        UNIT["degree",0.0174532925199433]],'//NEW_LINE('A')// &
                '    PROJECTION["Hotine_Oblique_Mercator_Azimuth_Center"],'//  &
                NEW_LINE('A')//                                                &
                '    PARAMETER["latitude_of_center",'//                        &
                trim(adjustl(tempstr(1)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["longitude_of_center",'//                       &
                trim(adjustl(tempstr(2)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["azimuth",89.999999],'//NEW_LINE('A')//         &
                '    PARAMETER["rectified_grid_angle",89.999999],'//           &
                NEW_LINE('A')//                                                &
                '    PARAMETER["scale_factor",1.],'//NEW_LINE('A')//           &
                '    PARAMETER["false_easting",'//                             &
                trim(adjustl(tempstr(3)))//'],'//NEW_LINE('A')//               &
                '    PARAMETER["false_northing",'//                            &
                trim(adjustl(tempstr(4)))//'],'//NEW_LINE('A')//               &
                '    UNIT["Meter",1]]'//NEW_LINE('A')
            call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
        end select
        attr%aname = 'semi_major_axis'
        attr%theval = earthrad
        call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
        attr%aname = 'semi_minor_axis'
        attr%theval = earthrad
        call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
        attr%aname = 'inverse_flattening'
        attr%theval = 0.0
        call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
        attr%aname = 'false_easting'
        attr%theval = x0
        call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
        attr%aname = 'false_northing'
        attr%theval = x0
        call add_attribute(stream,attr,stvar%map_var%id,stvar%map_var%vname)
        attc%aname = 'CoordinateTransformType'
        attc%theval = 'Projection'
        call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
        attc%aname = 'CoordinateAxisTypes'
        attc%theval = 'GeoX GeoY'
        call add_attribute(stream,attc,stvar%map_var%id,stvar%map_var%vname)
      end if
      if ( stream%l_has2mlev ) then
        stvar%lev2m_var%vname = 'm2'
        stvar%lev2m_var%vunit = 'm'
        stvar%lev2m_var%axis = '2'
        stvar%lev2m_var%long_name = 'Height level'
        stvar%lev2m_var%standard_name = 'height'
        stvar%lev2m_var%lrecords = .false.
        call outstream_addvar(ncout,stvar%lev2m_var)
      end if
      if ( stream%l_has10mlev ) then
        stvar%lev10m_var%vname = 'm10'
        stvar%lev10m_var%vunit = 'm'
        stvar%lev10m_var%axis = 'w'
        stvar%lev10m_var%long_name = 'Height level'
        stvar%lev10m_var%standard_name = 'height'
        stvar%lev10m_var%lrecords = .false.
        call outstream_addvar(ncout,stvar%lev10m_var)
      end if
      if ( stream%l_has50mlev ) then
        stvar%lev50m_var%vname = 'm50'
        stvar%lev50m_var%vunit = 'm'
        stvar%lev50m_var%axis = 'q'
        stvar%lev50m_var%long_name = 'Height level'
        stvar%lev50m_var%standard_name = 'height'
        stvar%lev50m_var%lrecords = .false.
        call outstream_addvar(ncout,stvar%lev50m_var)
      end if
      if ( stream%l_has100mlev ) then
        stvar%lev100m_var%vname = 'm100'
        stvar%lev100m_var%vunit = 'm'
        stvar%lev100m_var%axis = 'W'
        stvar%lev100m_var%long_name = 'Height level'
        stvar%lev100m_var%standard_name = 'height'
        stvar%lev100m_var%lrecords = .false.
        call outstream_addvar(ncout,stvar%lev100m_var)
      end if
      if ( stream%l_has150mlev ) then
        stvar%lev150m_var%vname = 'm150'
        stvar%lev150m_var%vunit = 'm'
        stvar%lev150m_var%axis = 'Q'
        stvar%lev150m_var%long_name = 'Height level'
        stvar%lev150m_var%standard_name = 'height'
        stvar%lev150m_var%lrecords = .false.
        call outstream_addvar(ncout,stvar%lev150m_var)
      end if
      if ( stream%l_hassoillev ) then
        stvar%levsoil_var%vname = 'soil_layer'
        stvar%levsoil_var%vunit = 'm'
        stvar%levsoil_var%axis = 's'
        stvar%levsoil_var%long_name = 'Soil layer depth'
        stvar%levsoil_var%standard_name = 'depth'
        stvar%levsoil_var%lrecords = .false.
        call outstream_addvar(ncout,stvar%levsoil_var)
        attc%aname = 'bounds'
        attc%theval = 'soil_bounds'
        call add_attribute(stream,attc,stvar%levsoil_var%id, &
                           stvar%levsoil_var%vname)
        attc%aname = 'positive'
        attc%theval = 'down'
        call add_attribute(stream,attc,stvar%levsoil_var%id, &
                           stvar%levsoil_var%vname)
        stvar%levsoilbound_var%vname = 'soil_bounds'
        stvar%levsoilbound_var%axis = 'bs'
        stvar%levsoilbound_var%standard_name = ''
        stvar%levsoilbound_var%long_name = ''
        stvar%levsoilbound_var%vunit = ''
        stvar%levsoilbound_var%lrecords = .false.
        call outstream_addvar(ncout,stvar%levsoilbound_var)
      end if
      if ( stream%l_hasspectral ) then
        stvar%spectral_var%vname = 'wavelen'
        stvar%spectral_var%vunit = 'm'
        stvar%spectral_var%axis = 'SB'
        stvar%spectral_var%long_name = 'Spectral intervals'
        stvar%spectral_var%standard_name = 'radiation_wavelength'
        stvar%spectral_var%lrecords = .false.
        call outstream_addvar(ncout,stvar%spectral_var)
      end if
      if ( .not. stream%l_keep ) then
#ifndef PNETCDF
        call async_netcdf_lock()
#endif
#ifdef PNETCDF
        ncstat = nf90mpi_enddef(stream%id)
#else
        ncstat = nf90_enddef(stream%id)
#endif
#ifndef PNETCDF
        call async_netcdf_unlock()
#endif
        if ( ncstat /= nf90_noerr ) then
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call printerror
          call die('nc_stream','Cannot enable file '//trim(stream%filename),1)
        end if
      end if
      !
      ! Allocate buffer space shared by all vars
      !
      maxnum_int  = int(buffer%max1d_int(1),ik8)
      maxnum_real = int(buffer%max1d_real(1),ik8)
      maxnum_double = int(buffer%max1d_double(1),ik8)

      if ( buffer%lhas2dint ) then
        maxnum_int = max(product(int(buffer%max2d_int,ik8)),maxnum_int)
      end if
      if ( buffer%lhas2dreal ) then
        maxnum_real = max(product(int(buffer%max2d_real,ik8)),maxnum_real)
      end if
      if ( buffer%lhas2ddouble ) then
        maxnum_double = max(product(int(buffer%max2d_double,ik8)),maxnum_double)
      end if
      if ( buffer%lhas3dint ) then
        maxnum_int = max(product(int(buffer%max3d_int,ik8)),maxnum_int)
      end if
      if ( buffer%lhas3dreal ) then
        maxnum_real = max(product(int(buffer%max3d_real,ik8)),maxnum_real)
      end if
      if ( buffer%lhas3ddouble ) then
        maxnum_double = max(product(int(buffer%max3d_double,ik8)),maxnum_double)
      end if
      if ( buffer%lhas4dint ) then
        maxnum_int = max(product(int(buffer%max4d_int,ik8)),maxnum_int)
      end if
      if ( buffer%lhas4dreal ) then
        maxnum_real = max(product(int(buffer%max4d_real,ik8)),maxnum_real)
      end if
      if ( buffer%lhas4ddouble ) then
        maxnum_double = max(product(int(buffer%max4d_double,ik8)),maxnum_double)
      end if
#ifdef OPENACC
      size_bytes = 0_c_size_t
      size_bytes = max(size_bytes,int(maxnum_int,c_size_t)*4_c_size_t)
      size_bytes = max(size_bytes,int(maxnum_real,c_size_t)*4_c_size_t)
      size_bytes = max(size_bytes,int(maxnum_double,c_size_t)*8_c_size_t)
      if ( size_bytes > buffer%capacity_bytes ) then
        call deallocate_obuffer(buffer)
        istat = cudaMallocHost(buffer%cptr, size_bytes)
        if ( istat /= cudaSuccess ) then
          write(*,*) 'cudaMallocHost failed with status: ',istat
          stop
        end if
        buffer%capacity_bytes = size_bytes
      end if
      nullify(buffer%intbuff,buffer%realbuff,buffer%doublebuff)
      if ( size_bytes > 0 ) then
        if ( maxnum_int > 0 ) &
          call c_f_pointer(buffer%cptr, buffer%intbuff, [maxnum_int])
        if ( maxnum_real > 0 ) &
          call c_f_pointer(buffer%cptr, buffer%realbuff, [maxnum_real])
        if ( maxnum_double > 0 ) &
          call c_f_pointer(buffer%cptr, buffer%doublebuff, [maxnum_double])
      end if
#else
      if ( allocated(buffer%intbuff) ) then
        if ( size(buffer%intbuff,kind=ik8) < maxnum_int ) &
          deallocate(buffer%intbuff)
      end if
      if ( allocated(buffer%realbuff) ) then
        if ( size(buffer%realbuff,kind=ik8) < maxnum_real ) &
          deallocate(buffer%realbuff)
      end if
      if ( allocated(buffer%doublebuff) ) then
        if ( size(buffer%doublebuff,kind=ik8) < maxnum_double ) &
          deallocate(buffer%doublebuff)
      end if
      if ( maxnum_int > 0 .and. .not. allocated(buffer%intbuff) ) &
        allocate(buffer%intbuff(maxnum_int))
      if ( maxnum_real > 0 .and. .not. allocated(buffer%realbuff) ) &
        allocate(buffer%realbuff(maxnum_real))
      if ( maxnum_double > 0 .and. .not. allocated(buffer%doublebuff) ) &
        allocate(buffer%doublebuff(maxnum_double))
#endif
      stream%l_enabled = .true.
#ifdef DEBUG
      if ( myid == 0 ) then
        write(stdout,*) 'Enabled netCDF output stream ',trim(stream%filename)
#ifdef OPENACC
        if ( associated(buffer%intbuff) ) &
#else
        if ( allocated(buffer%intbuff) ) &
#endif
          write(stdout,*) 'Total buffer integer size :', &
            size(buffer%intbuff,kind=ik8)*4_ik8
#ifdef OPENACC
        if ( associated(buffer%realbuff) ) &
#else
        if ( allocated(buffer%realbuff) ) &
#endif
          write(stdout,*) 'Total buffer float size   :', &
            size(buffer%realbuff,kind=ik8)*4_ik8
#ifdef OPENACC
        if ( associated(buffer%doublebuff) ) &
#else
        if ( allocated(buffer%doublebuff) ) &
#endif
          write(stdout,*) 'Total buffer double size  :', &
            size(buffer%doublebuff,kind=ik8)*8_ik8
      end if
#endif
      ! The grid mapping variable holds no data: any character will do.
      if ( stream%l_hasgrid .and. .not. stream%l_keep ) then
#ifdef PNETCDF
        ncstat = nf90mpi_put_var_all(stream%id,stvar%map_var%id,'a')
#else
        call async_netcdf_lock()
        ncstat = nf90_put_var(stream%id,stvar%map_var%id,'a')
        call async_netcdf_unlock()
#endif
        if ( ncstat /= nf90_noerr ) then
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call printerror
          call die('nc_stream','Cannot write crs in '// &
            trim(stream%filename),1)
        end if
      end if
      ! Put "basic" information in the file
      if ( stream%l_subgrid ) then
        xds = ds/real(nsg,rkx)
      else
        xds = ds
      end if
      if ( iproj /= 'ROTLLR' ) then
        buffer%doublebuff(1) = &
          -real(((real(stream%len_dims(jx_dim),rkx)-d_one)/d_two) * &
                    xds * d_1000,rk8)
        do i = 2, stream%len_dims(jx_dim)
          buffer%doublebuff(i) = &
            real(real(buffer%doublebuff(i-1),rkx)+xds*d_1000,rk8)
        end do
        call outstream_writevar(ncout,stvar%jx_var,nocopy)
        buffer%doublebuff(1) = &
          -real(((real(stream%len_dims(iy_dim),rkx)-d_one)/d_two) * &
                    xds * d_1000,rk8)
        do i = 2, stream%len_dims(iy_dim)
          buffer%doublebuff(i) = &
            real(real(buffer%doublebuff(i-1),rkx)+xds*d_1000,rk8)
        end do
        call outstream_writevar(ncout,stvar%iy_var,nocopy)
      else
        xds = xds/erkm*raddeg
        call compute_zero_rotated(rlat0,rlon0)
        buffer%doublebuff(1) = rlon0 - &
          real(((real(stream%len_dims(jx_dim),rkx)-d_one)/d_two)*xds,rk8)
        do i = 2, stream%len_dims(jx_dim)
          buffer%doublebuff(i) = &
            real(real(buffer%doublebuff(i-1),rkx)+xds,rk8)
        end do
        where ( buffer%doublebuff(1:stream%len_dims(jx_dim)) > 180.0 )
          buffer%doublebuff(1:stream%len_dims(jx_dim)) = &
            360.0_rk8 - buffer%doublebuff(1:stream%len_dims(jx_dim))
        end where
        where ( buffer%doublebuff(1:stream%len_dims(jx_dim)) < -180.0 )
          buffer%doublebuff(1:stream%len_dims(jx_dim)) = &
            360.0_rk8 + buffer%doublebuff(1:stream%len_dims(jx_dim))
        end where
        call outstream_writevar(ncout,stvar%jx_var,nocopy)
        buffer%doublebuff(1) = rlat0 - &
          real(((real(stream%len_dims(iy_dim),rkx)-d_one)/d_two)*xds,rk8)
        do i = 2, stream%len_dims(iy_dim)
          buffer%doublebuff(i) = &
            real(real(buffer%doublebuff(i-1),rkx)+xds,rk8)
        end do
        call outstream_writevar(ncout,stvar%iy_var,nocopy)
      end if
      if ( present(sigma) ) then
        buffer%doublebuff(1:size(sigma)) = real(sigma,rk8)
        call outstream_writevar(ncout,stvar%sigma_var,nocopy)
        if ( .not. stream%l_plev ) then
          if ( idynamic < 3 ) then
            stvar%ptop_var%rval(1) = real(ptop*10.0_rkx,rk8)
            call outstream_writevar(ncout,stvar%ptop_var)
          else
            allocate(zita(size(sigma)))
            zita = zitasigma(sigma,mo_ztop)
            buffer%doublebuff(1:size(sigma)) = md_ak(zita,mo_ztop,mo_h)
            call outstream_writevar(ncout,stvar%ak_var,nocopy)
            buffer%doublebuff(1:size(sigma)) = md_bk(zita,mo_ztop,mo_a0)
            call outstream_writevar(ncout,stvar%bk_var,nocopy)
            deallocate(zita)
           end if
        end if
      end if
      if ( stream%l_has2mlev ) then
        buffer%doublebuff(1) = 2.0_rk8
        call outstream_writevar(ncout,stvar%lev2m_var,nocopy)
      end if
      if ( stream%l_has10mlev ) then
        buffer%doublebuff(1) = 10.0_rk8
        call outstream_writevar(ncout,stvar%lev10m_var,nocopy)
      end if
      if ( stream%l_has50mlev ) then
        buffer%doublebuff(1) = 50.0_rk8
        call outstream_writevar(ncout,stvar%lev50m_var,nocopy)
      end if
      if ( stream%l_has100mlev ) then
        buffer%doublebuff(1) = 100.0_rk8
        call outstream_writevar(ncout,stvar%lev100m_var,nocopy)
      end if
      if ( stream%l_has150mlev ) then
        buffer%doublebuff(1) = 150.0_rk8
        call outstream_writevar(ncout,stvar%lev150m_var,nocopy)
      end if
      if ( stream%l_hassoillev ) then
#ifdef CLM45
        do nl = 1, num_soil_layers
          buffer%doublebuff(nl) = real(scalez*(exp(0.5_rkx * &
            (real(nl,rkx)-0.5_rkx))-1._rkx),rk8)
        end do
#else
        ! Here is not precise, as the depth of levels is function of the
        ! landuse class.
        buffer%doublebuff(1) = 0.05_rk8
        buffer%doublebuff(2) = 0.95_rk8
        buffer%doublebuff(3) = 3.00_rk8
#endif
        call outstream_writevar(ncout,stvar%levsoil_var,nocopy)
#ifdef CLM45
        buffer%doublebuff(1) = 0.0_rk8
        do nl = 2, num_soil_layers
          buffer%doublebuff(2*nl-1) = 0.5_rk8 * &
            (real(scalez*(exp(0.5_rkx * &
                         (real(nl-1,rkx)-0.5_rkx))-1.0_rkx),rk8) + &
             real(scalez*(exp(0.5_rkx * &
                         (real(nl,rkx)-0.5_rkx))-1.0_rkx),rk8))
        end do
        do nl = 1, num_soil_layers
          buffer%doublebuff(2*nl) = buffer%doublebuff(2*nl+1)
        end do
        buffer%doublebuff(2*num_soil_layers) = 0.5_rk8 * &
          (real(scalez*(exp(0.5_rkx * &
                 (real(num_soil_layers,rkx)-0.5_rkx))-1.0_rkx),rk8) + &
           real(scalez*(exp(0.5_rkx * &
                 (real(num_soil_layers+1,rkx)-0.5_rkx))-1.0_rkx),rk8))
#else
        buffer%doublebuff(1) = 0.0_rk8
        buffer%doublebuff(3) = 0.1_rk8
        buffer%doublebuff(5) = 2.0_rk8
        buffer%doublebuff(2) = 0.1_rk8
        buffer%doublebuff(4) = 2.0_rk8
        buffer%doublebuff(6) = 4.0_rk8
#endif
        call outstream_writevar(ncout,stvar%levsoilbound_var,nocopy)
      end if
      if ( stream%l_hasspectral ) then
        buffer%doublebuff(1) = 0.00000025_rk8
        buffer%doublebuff(2) = 0.00000069_rk8
        buffer%doublebuff(3) = 0.00000119_rk8
        buffer%doublebuff(4) = 0.00000238_rk8
        buffer%doublebuff(5) = 0.00000069_rk8
        buffer%doublebuff(6) = 0.00000119_rk8
        buffer%doublebuff(7) = 0.00000238_rk8
        buffer%doublebuff(8) = 0.00000400_rk8
        call outstream_writevar(ncout,stvar%spectral_var,nocopy)
      end if

      contains

      subroutine compute_zero_rotated(rlat0,rlon0)
        implicit none
        real(rk8), intent(out) :: rlat0, rlon0
        real(rk8) :: pphi, plam
        real(rk8) :: cphi, clam
        pphi = degrad*plat
        plam = degrad*plon
        if ( plam < 0.0_rk8 ) then
          plam = plam + mathpi
        else if ( plam > 0.0_rk8 ) then
          plam = plam - mathpi
        else
          plam = 0.0_rk8
        end if
        if ( pphi > 0.0_rk8 ) then
          pphi = halfpi-pphi
        else if ( pphi < 0.0_rk8 ) then
          pphi = -(halfpi+pphi)
        else
          pphi = 0.0_rk8
        end if
        if ( clat >  deg90 ) then
          cphi = degrad*(deg90 - clat)
        else if ( clat < -deg90 ) then
          cphi = degrad*(clat + deg90)
        else
          cphi = degrad*clat
        end if
        if ( clon >  deg180 ) then
          clam = degrad*(clon - deg360)
        else if ( clon < -deg180 ) then
          clam = degrad*(clon + deg360)
        else
          clam = degrad*clon
        end if
        rlat0 = asin(-cos(cphi)*sin(pphi)*cos(clam-plam) + &
                    sin(cphi)*cos(pphi))
        if ( abs(abs(rlat0)-halfpi) > 1.0e-7_rk8 .and. &
             abs(pphi) > 1.0e-7_rk8 ) then
          rlon0 = (sin(cphi)-cos(pphi)*sin(rlat0)) / &
                  (sin(pphi)*cos(rlat0))
          if ( rlon0 < -1.0_rk8 .and. &
               rlon0 > -1.00001_rk8 ) rlon0 = -1.0_rk8
          if ( rlon0 >  1.0_rk8 .and. &
               rlon0 <  1.00001_rk8 ) rlon0 =  1.0_rk8
          rlon0 = acos(rlon0)
          if ( clam < plam ) then
            rlon0 = -rlon0
          end if
        else
          rlon0 = clam
        end if
        rlat0 = raddeg*rlat0
        rlon0 = raddeg*rlon0
      end subroutine compute_zero_rotated

    end subroutine outstream_enable

    subroutine outstream_sync(ncout)
      implicit none
      type(nc_output_stream), intent(in) :: ncout
      type(ncoutstream), pointer :: stream
      if ( .not. associated(ncout%ncp%xs) ) return
      stream => ncout%ncp%xs
      if ( .not. stream%l_enabled ) return
      if ( stream%l_sync ) then
#ifdef PNETCDF
        ncstat = nf90mpi_sync(stream%id)
#else
        ncstat = async_netcdf_sync(stream%id)
#endif
        if ( ncstat /= nf90_noerr ) then
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call printerror
          call die('nc_stream', &
                   'Cannot sync file '//trim(stream%filename), 1)
        end if
      end if
    end subroutine outstream_sync

    subroutine outstream_async_flush()
      implicit none
#ifndef PNETCDF
      ncstat = async_netcdf_wait_all()
      if ( ncstat /= nf90_noerr ) then
        write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
        call printerror
        call die('nc_stream','Async output worker failed while flushing',1)
      end if
#endif
    end subroutine outstream_async_flush

    subroutine outstream_async_finalize()
      implicit none
#ifndef PNETCDF
      ncstat = async_netcdf_shutdown()
      if ( ncstat /= nf90_noerr ) then
        write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
        call printerror
        call die('nc_stream','Async output worker failed during shutdown',1)
      end if
#endif
    end subroutine outstream_async_finalize

    subroutine outstream_async_defer_wake_begin()
      implicit none
#ifndef PNETCDF
      call async_netcdf_defer_wake_begin()
#endif
    end subroutine outstream_async_defer_wake_begin

    subroutine outstream_async_defer_wake_end()
      implicit none
#ifndef PNETCDF
      call async_netcdf_defer_wake_end()
#endif
    end subroutine outstream_async_defer_wake_end

    subroutine outstream_netcdf_lock()
      implicit none
#ifndef PNETCDF
      call async_netcdf_lock()
#endif
    end subroutine outstream_netcdf_lock

    subroutine outstream_netcdf_unlock()
      implicit none
#ifndef PNETCDF
      call async_netcdf_unlock()
#endif
    end subroutine outstream_netcdf_unlock

    subroutine outstream_addrec_date(ncout,dtime)
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      type(rcm_time_and_date), intent(in) :: dtime
      real(rk8) :: val
      val = hourdiff(dtime,reference_date)
      call outstream_addrec_value(ncout,val)
    end subroutine outstream_addrec_date

    subroutine outstream_addrec_value(ncout,val)
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      real(rk8), intent(in) :: val
      type(ncoutstream), pointer :: stream
      type(basic_variables), pointer :: stvar
      type(internal_obuffer), pointer :: buffer
      if ( .not. associated(ncout%ncp%xs) ) return
      stream => ncout%ncp%xs
      stvar  => ncout%svp%xv
      buffer => ncout%obp%xb
      if ( .not. stream%l_enabled ) return
      stream%irec = stream%irec+1
      stvar%time_var%rval = real(val,rk8)
      call outstream_writevar(ncout,stvar%time_var)
      if ( stream%l_hastbound ) then
        buffer%doublebuff(1) = real(stream%zero_time,rk8)
        buffer%doublebuff(2) = real(val,rk8)
        call outstream_writevar(ncout,stvar%tbound_var,nocopy)
        stream%zero_time = real(val,rk8)
      end if
    end subroutine outstream_addrec_value

    subroutine add_dimension(stream,dname)
      implicit none
      type(ncoutstream), pointer, intent(inout) :: stream
      character(len=*), intent(in) :: dname
      character(len=16) :: the_name, in_name
#ifdef PNETCDF
      integer(ik4) :: pdim = -1
      integer(kind=mpi_offset_kind) :: num
#else
      integer(ik4) :: pdim = -1, num
#endif
      if ( stream%l_enabled ) return
      if ( stream%id < 0 ) return
      in_name = dname
      select case (in_name)
        case ('JX','jx')
          if ( stream%l_bound .or. stream%l_band ) then
            ! this is the number of dot points WITH bondary
            num = jx
          else
            ! this is the number of cross points WITHOUT bondary
            num = jx - 3
          end if
          ! In subgrid, multiply for the number of points
          if ( stream%l_subgrid ) num = num*nsg
          the_name = 'jx'
          pdim = jx_dim
        case ('IY','iy')
          if ( stream%l_bound .or. stream%l_crm ) then
            ! this is the number of dot points WITH bondary
            num = iy
          else
            ! this is the number of cross points WITHOUT bondary
            num = iy - 3
          end if
          ! In subgrid, multiply for the number of points
          if ( stream%l_subgrid ) num = num*nsg
          the_name = 'iy'
          pdim = iy_dim
        case ('KZ','kz')
          if ( stream%l_plev ) then
            num = npgwlev
          else
            if ( stream%l_full_sigma ) then
              ! this is the number of FULL sigma levels
              num = kz + 1
            else
              ! this is the number of HALF sigma levels
              num = kz
            end if
          end if
          the_name = 'kz'
          pdim = kz_dim
        case ('TIME','time','Time','T')
          num = nf90_unlimited
          the_name = 'time'
          pdim = time_dim
        case ('TBOUND','time_bounds','Time_bounds','TimeBounds','TB','bnds')
          num = 2
          the_name = 'bnds'
          pdim = time_bound_dim
        case ('NTEX','ntex','ITEX','itex','texture','textures')
          num = ntex
          the_name = 'ntex'
          pdim = texture_dim
        case ('2M','2m','lev2m','2mlev','lev_2m')
          num = 1
          the_name = 'm2'
          pdim = h2m_level_dim
          stream%l_has2mlev = .true.
        case ('10M','10m','lev10m','10mlev','lev_10m')
          num = 1
          the_name = 'm10'
          pdim = h10m_level_dim
          stream%l_has10mlev = .true.
        case ('50M','50m','lev50m','50mlev','lev_50m')
          num = 1
          the_name = 'm50'
          pdim = h50m_level_dim
          stream%l_has50mlev = .true.
        case ('100M','100m','lev100m','100mlev','lev_100m')
          num = 1
          the_name = 'm100'
          pdim = h100m_level_dim
          stream%l_has100mlev = .true.
        case ('150M','150m','lev150m','150mlev','lev_150m')
          num = 1
          the_name = 'm150'
          pdim = h150m_level_dim
          stream%l_has150mlev = .true.
        case ('NSOIL','nsoil','n_soil_layer','nlay','layers')
          num = num_soil_layers
          the_name = 'soil_layer'
          pdim = soil_layer_dim
          stream%l_hassoillev = .true.
        case ('DPTH','dpth','NDEPTH','ndepth','depth','DEPTH')
          num = ndpmax
          the_name = 'depth'
          pdim = water_depth_dim
        case ('MONTHS','months','month','mon','mpy')
          num = 12
          the_name = 'month'
          pdim = months_dim
        case ('SPECTRAL','spectral','spec')
          num = 4
          the_name = 'spec_intv'
          pdim = spectral_dim
          stream%l_hasspectral = .true.
        case ('SPECTRAL_BOUND','spectral_bound','specbound')
          num = 2
          the_name = 'spec_bound'
          pdim = spectral_b_dim
          stream%l_hasspectral = .true.
        case ('NV','nv','ncorner','nvertex')
          num = 4
          the_name = 'nv'
          pdim = nv_dim
        case default
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call die('nc_stream', 'Cannot add dimension to file '// &
            trim(stream%filename)//': Undefined in add_dimension', 1)
      end select
      if ( stream%l_keep ) then
#ifndef PNETCDF
        call async_netcdf_lock()
#endif
#ifdef PNETCDF
        ncstat = nf90mpi_inq_dimid(stream%id,the_name,stream%id_dims(pdim))
#else
        ncstat = nf90_inq_dimid(stream%id,the_name,stream%id_dims(pdim))
#endif
#ifndef PNETCDF
        call async_netcdf_unlock()
#endif
      else
#ifndef PNETCDF
        call async_netcdf_lock()
#endif
#ifdef PNETCDF
        ncstat = nf90mpi_def_dim(stream%id,the_name,num,stream%id_dims(pdim))
#else
        ncstat = nf90_def_dim(stream%id,the_name,num,stream%id_dims(pdim))
#endif
#ifndef PNETCDF
        call async_netcdf_unlock()
#endif
      end if
      if ( ncstat /= nf90_noerr ) then
        write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
        call printerror
        call die('nc_stream', &
          'Cannot add or find dimension '//trim(the_name)//' to file '// &
          trim(stream%filename), 1)
      end if
      stream%len_dims(pdim) = num
    end subroutine add_dimension

    subroutine outstream_addatt(ncout,att)
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      class(ncattribute_standard), intent(in) :: att
      if ( .not. associated(ncout%ncp%xs) ) return
      call add_attribute(ncout%ncp%xs,att)
    end subroutine outstream_addatt

    subroutine outstream_addvaratt(ncout,var,att)
      implicit none
      type(nc_output_stream), intent(in) :: ncout
      class(ncvariable_standard), intent(in) :: var
      class(ncattribute_standard), intent(in) :: att
      if ( .not. associated(ncout%ncp%xs) ) return
      call add_attribute(ncout%ncp%xs,att,var%id,var%vname)
    end subroutine outstream_addvaratt

    subroutine add_attribute(stream,att,iloc,vname)
      implicit none
      type(ncoutstream), pointer, intent(in) :: stream
      class(ncattribute_standard), intent(in) :: att
      integer(ik4), intent(in), optional :: iloc
      character(len=4) :: cdum
      character(len=*), intent(in), optional :: vname
      character(len=32) :: the_name
      integer(ik4) :: iv
      if ( stream%l_enabled ) return
      if ( stream%id < 0 ) return
#ifndef PNETCDF
      call async_netcdf_lock()
#endif
      if ( present(iloc) ) then
        iv = iloc
      else
        iv = nf90_global
      end if
      if ( present(vname) ) then
        the_name = vname
      else
        the_name = 'global'
      end if
      select type(att)
        class is (ncattribute_string)
          if ( stream%l_keep ) then
#ifdef PNETCDF
            ncstat = nf90mpi_inquire_attribute(stream%id,iv,att%aname)
#else
            ncstat = nf90_inquire_attribute(stream%id,iv,att%aname)
#endif
          else
#ifdef PNETCDF
            ncstat = nf90mpi_put_att(stream%id,iv,att%aname,att%theval)
#else
            ncstat = nf90_put_att(stream%id,iv,att%aname,att%theval)
#endif
          end if
        class is (ncattribute_logical)
          if ( stream%l_keep ) then
#ifdef PNETCDF
            ncstat = nf90mpi_inquire_attribute(stream%id,iv,att%aname)
#else
            ncstat = nf90_inquire_attribute(stream%id,iv,att%aname)
#endif
          else
            call cdumlogical(cdum,att%theval)
#ifdef PNETCDF
            ncstat = nf90mpi_put_att(stream%id,iv,att%aname,cdum)
#else
            ncstat = nf90_put_att(stream%id,iv,att%aname,cdum)
#endif
          end if
        class is (ncattribute_integer)
          if ( stream%l_keep ) then
#ifdef PNETCDF
            ncstat = nf90mpi_inquire_attribute(stream%id,iv,att%aname)
#else
            ncstat = nf90_inquire_attribute(stream%id,iv,att%aname)
#endif
          else
#ifdef PNETCDF
            ncstat = nf90mpi_put_att(stream%id,iv,att%aname,att%theval)
#else
            ncstat = nf90_put_att(stream%id,iv,att%aname,att%theval)
#endif
          end if
        class is (ncattribute_real4)
          if ( stream%l_keep ) then
#ifdef PNETCDF
            ncstat = nf90mpi_inquire_attribute(stream%id,iv,att%aname)
#else
            ncstat = nf90_inquire_attribute(stream%id,iv,att%aname)
#endif
          else
#ifdef PNETCDF
            ncstat = nf90mpi_put_att(stream%id,iv,att%aname,att%theval)
#else
            ncstat = nf90_put_att(stream%id,iv,att%aname,att%theval)
#endif
          end if
        class is (ncattribute_real8)
          if ( stream%l_keep ) then
#ifdef PNETCDF
            ncstat = nf90mpi_inquire_attribute(stream%id,iv,att%aname)
#else
            ncstat = nf90_inquire_attribute(stream%id,iv,att%aname)
#endif
          else
#ifdef PNETCDF
            ncstat = nf90mpi_put_att(stream%id,iv,att%aname,att%theval)
#else
            ncstat = nf90_put_att(stream%id,iv,att%aname,att%theval)
#endif
          end if
        class is (ncattribute_real4_array)
          if ( stream%l_keep ) then
#ifdef PNETCDF
            ncstat = nf90mpi_inquire_attribute(stream%id,iv,att%aname)
#else
            ncstat = nf90_inquire_attribute(stream%id,iv,att%aname)
#endif
          else
#ifdef PNETCDF
            ncstat = nf90mpi_put_att(stream%id,iv, &
                      att%aname,att%theval(1:att%numval))
#else
            ncstat = nf90_put_att(stream%id,iv, &
                      att%aname,att%theval(1:att%numval))
#endif
          end if
        class is (ncattribute_real8_array)
          if ( stream%l_keep ) then
#ifdef PNETCDF
            ncstat = nf90mpi_inquire_attribute(stream%id,iv,att%aname)
#else
            ncstat = nf90_inquire_attribute(stream%id,iv,att%aname)
#endif
          else
#ifdef PNETCDF
            ncstat = nf90mpi_put_att(stream%id,iv, &
                       att%aname,att%theval(1:att%numval))
#else
            ncstat = nf90_put_att(stream%id,iv, &
                       att%aname,att%theval(1:att%numval))
#endif
          end if
        class default
#ifndef PNETCDF
          call async_netcdf_unlock()
#endif
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call die('nc_stream', 'Cannot add attribute of unknow type',1)
      end select
#ifndef PNETCDF
      call async_netcdf_unlock()
#endif
      if ( ncstat /= nf90_noerr ) then
        call printerror
        if ( present(iloc) ) then
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call die('nc_stream', &
            'Cannot add attribute '//trim(att%aname)//' to variable '// &
            trim(the_name)//' in file '//trim(stream%filename), 1)
        else
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call die('nc_stream', &
            'Cannot add global attribute '//trim(att%aname)// &
            ' in file '//trim(stream%filename), 1)
        end if
      end if
    end subroutine add_attribute

    subroutine add_varatts(stream,var)
      implicit none
      type(ncoutstream), pointer, intent(inout) :: stream
      class(ncvariable_standard), intent(in) :: var
      character(len=*), parameter :: coords_cross = 'xlat xlon'
      character(len=*), parameter :: coords_depth = 'soil_layer xlat xlon'
      character(len=*), parameter :: coords_dot   = 'dlat dlon'
      character(len=*), parameter :: coords_udot  = 'ulat ulon'
      character(len=*), parameter :: coords_vdot  = 'vlat vlon'
      if ( len_trim(var%long_name) > 0 ) &
        call add_attribute(stream, &
          ncattribute_string('long_name',var%long_name),var%id,var%vname)
      if ( len_trim(var%standard_name) > 0 ) &
        call add_attribute(stream, &
         ncattribute_string('standard_name',var%standard_name),var%id,var%vname)
      if ( len_trim(var%vunit) > 0 ) &
        call add_attribute(stream, &
          ncattribute_string('units',var%vunit),var%id,var%vname)
      if ( len_trim(var%notes) > 0 ) &
        call add_attribute(stream, &
          ncattribute_string('notes',var%notes),var%id,var%vname)
      if ( var%lgridded ) then
        if ( var%vname(2:4) /= 'lat' .and. var%vname(2:4) /= 'lon' ) then
          if ( stream%l_bound ) then
            if ( idynamic < 3 ) then
              if (var%vname == 'u' .or. var%vname == 'v') then
                call add_attribute(stream, &
                        ncattribute_string('coordinates', &
                        coords_dot),var%id,var%vname)
              else
                call add_attribute(stream, &
                        ncattribute_string('coordinates', &
                        coords_cross),var%id,var%vname)
              end if
            else
              if ( var%vname == 'u' ) then
                call add_attribute(stream, &
                        ncattribute_string('coordinates', &
                        coords_udot),var%id,var%vname)
              else if ( var%vname == 'v') then
                call add_attribute(stream, &
                        ncattribute_string('coordinates', &
                        coords_vdot),var%id,var%vname)
              else
                call add_attribute(stream, &
                        ncattribute_string('coordinates', &
                        coords_cross),var%id,var%vname)
              end if
            end if
          else
            if ( var%vname == 'mrsol' .or. var%vname == 'tsl' ) then
              call add_attribute(stream, &
                ncattribute_string('coordinates',coords_depth),var%id,var%vname)
            else
              call add_attribute(stream, &
                ncattribute_string('coordinates',coords_cross),var%id,var%vname)
            end if
          end if
          call add_attribute(stream, &
            ncattribute_string('grid_mapping','crs'),var%id,var%vname)
          stream%l_hasgrid = .true.
        end if
      end if
      if ( var%laddmethod .and. var%vname(1:4) /= 'time' ) then
        call add_attribute(stream, &
          ncattribute_string('cell_methods',var%cell_method),var%id,var%vname)
        ! A statistic over time needs the time bounds
        if ( index(var%cell_method,'time: mean') > 0 .or. &
             index(var%cell_method,'time: max') > 0 .or.  &
             index(var%cell_method,'time: min') > 0 .or.  &
             index(var%cell_method,'time: sum') > 0 ) then
          stream%l_hastbound = .true.
        end if
      end if
      if ( var%lfillvalue ) then
        if ( var%nctype == nf90_real ) then
          call add_attribute(stream, &
            ncattribute_real4('_FillValue',var%rmissval),var%id,var%vname)
        else if ( var%nctype == nf90_double ) then
          call add_attribute(stream, &
            ncattribute_real8('_FillValue',var%rmissval),var%id,var%vname)
        else
          call add_attribute(stream, &
            ncattribute_integer('_FillValue',var%imissval),var%id,var%vname)
        end if
      end if
    end subroutine add_varatts

    subroutine add_variable(ncout,var,ndims)
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      class(ncvariable_standard), intent(inout) :: var
      integer(ik4), intent(in) :: ndims
      type(ncoutstream), pointer :: stream
      if ( .not. associated(ncout%ncp%xs) ) return
      stream => ncout%ncp%xs
      if ( stream%l_enabled ) return
#ifndef PNETCDF
      call async_netcdf_lock()
#endif
      if ( ndims == 0 ) then
        if ( stream%l_keep ) then
#ifdef PNETCDF
          ncstat = nf90mpi_inq_varid(stream%id,var%vname,var%id)
#else
          ncstat = nf90_inq_varid(stream%id,var%vname,var%id)
#endif
        else
#ifdef PNETCDF
          ncstat = nf90mpi_def_var(stream%id,var%vname,var%nctype,var%id)
#else
          ncstat = nf90_def_var(stream%id,var%vname,var%nctype,var%id)
#endif
        end if
        if ( ncstat /= nf90_noerr ) then
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call printerror
          call die('nc_stream', &
            'Cannot add variable '//trim(var%vname)//' to file '// &
            trim(stream%filename), 1)
        end if
      else
        if ( stream%l_keep ) then
#ifdef PNETCDF
          ncstat = nf90mpi_inq_varid(stream%id,var%vname,var%id)
#else
          ncstat = nf90_inq_varid(stream%id,var%vname,var%id)
#endif
        else
#ifdef PNETCDF
          ncstat = nf90mpi_def_var(stream%id,var%vname,var%nctype, &
                                id_dim(1:ndims),var%id)
#else
          ncstat = nf90_def_var(stream%id,trim(var%vname),var%nctype, &
                                id_dim(1:ndims),var%id)
#endif
        end if
        if ( ncstat /= nf90_noerr ) then
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          write(stderr,*) 'ID: ', var%id
          call printerror
          call die('nc_stream', &
            'Cannot define variable '//trim(var%vname)// &
            ' in file '//trim(stream%filename), 1)
        end if
#if defined(NETCDF4_HDF5)
#ifdef NCFILTERS_AVAIL
#if defined (NETCDF4_COMPRESS)
        if ( ndims > 3 ) then
          if ( stream%l_keep ) then
            ncstat = nf90_inq_varid(stream%id,var%vname,var%id)
          else
            if ( .not. stream%l_parallel ) then
              ncstat = nf90_def_var_filter(stream%id,var%id, &
                  ncfilter,ncfilter_nparams,ncfilter_params)
              if ( ncstat /= nf90_noerr ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                call printerror
                call die('nc_stream', &
                  'Cannot set compression on variable '//trim(var%vname)// &
                  ' in file '//trim(stream%filename), 1)
              end if
            end if
          end if
        end if
#endif
#endif
        ! This forces collective I/O on time dependent variables.
        if ( stream%l_parallel .and. var%lrecords ) then
          ncstat = nf90_var_par_access(stream%id,var%id,nf90_collective)
          if ( ncstat /= nf90_noerr ) then
            write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
            call printerror
            call die('nc_stream', &
              'Cannot set correct mode (collective) for variable I/O'// &
              'on var'//trim(var%vname)//' in file '// &
              trim(stream%filename), 1)
          end if
        end if
#endif
      end if
#ifndef PNETCDF
      call async_netcdf_unlock()
#endif
      call add_varatts(stream,var)
    end subroutine add_variable

    subroutine outstream_addvar(ncout,var)
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      class(ncvariable_standard) , intent(inout) :: var
      type(ncoutstream), pointer :: stream
      type(internal_obuffer), pointer :: buffer
      integer(ik4) :: nd
      if ( .not. associated(ncout%ncp%xs) ) return
      stream => ncout%ncp%xs
      buffer => ncout%obp%xb
      if ( stream%l_enabled ) return
      if ( stream%id < 0 ) return
      select type(var)
        class is (ncvariable0d_char)
          var%nctype = nf90_char
        class is (ncvariable0d_mixed)
          var%nctype = cordexvtype
        class is (ncvariable1d_mixed)
          var%nctype = cordexvtype
        class is (ncvariable2d_mixed)
          var%nctype = cordexvtype
        class is (ncvariable3d_mixed)
          var%nctype = cordexvtype
        class is (ncvariable4d_mixed)
          var%nctype = cordexvtype
        class is (ncvariable0d_real)
          var%nctype = cordexvtype
        class is (ncvariable1d_real)
          var%nctype = cordexvtype
        class is (ncvariable2d_real)
          var%nctype = cordexvtype
        class is (ncvariable3d_real)
          var%nctype = cordexvtype
        class is (ncvariable4d_real)
          var%nctype = cordexvtype
        class is (ncvariable0d_double)
          var%nctype = nf90_double
        class is (ncvariable1d_double)
          var%nctype = nf90_double
        class is (ncvariable2d_double)
          var%nctype = nf90_double
        class is (ncvariable3d_double)
          var%nctype = nf90_double
        class is (ncvariable4d_double)
          var%nctype = nf90_double
        class is (ncvariable0d_integer)
          var%nctype = nf90_int
        class is (ncvariable1d_integer)
          var%nctype = nf90_int
        class is (ncvariable2d_integer)
          var%nctype = nf90_int
        class is (ncvariable3d_integer)
          var%nctype = nf90_int
        class is (ncvariable4d_integer)
          var%nctype = nf90_int
        class default
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call die('nc_stream', 'Cannot add variable of unknown type',1)
      end select
      select type(var)
        class is (ncvariable_0d)
          var%lgridded = .false.
          if ( var%lrecords ) then
            nd = 1
            stream%l_hasrec = .true.
            call dimlist(stream,'t')
          else
            nd = 0
            var%laddmethod = .false.
          end if
          call add_variable(ncout,var,nd)
        class is (ncvariable_1d)
          var%lgridded = .false.
          if ( var%lrecords ) then
            nd = 2
            stream%l_hasrec = .true.
            call dimlist(stream,var%axis//'t')
          else
            nd = 1
            var%laddmethod = .false.
            call dimlist(stream,var%axis)
          end if
          call add_variable(ncout,var,nd)
          var%nval(1) = len_dim(1)
          var%totsize = product(var%nval)
        class is (ncvariable_2d)
          if ( scan(var%axis,'x') > 0 .and. &
               scan(var%axis,'y') > 0 ) then
            var%lgridded = .true.
          end if
          if ( var%lrecords ) then
            nd = 3
            stream%l_hasrec = .true.
            call dimlist(stream,var%axis//'t')
          else
            nd = 2
            var%laddmethod = .false.
            call dimlist(stream,var%axis)
          end if
          call add_variable(ncout,var,nd)
          var%nval(1) = len_dim(1)
          var%nval(2) = len_dim(2)
          var%totsize = product(var%nval)
        class is (ncvariable_3d)
          if ( scan(var%axis,'x') > 0 .and. &
               scan(var%axis,'y') > 0 .and. &
               scan(var%axis,'v') == 0 .and. &
               scan(var%axis,'n') == 0 ) then
            var%lgridded = .true.
          end if
          if ( var%lrecords ) then
            nd = 4
            stream%l_hasrec = .true.
            call dimlist(stream,var%axis//'t')
          else
            nd = 3
            var%laddmethod = .false.
            call dimlist(stream,var%axis)
          end if
          call add_variable(ncout,var,nd)
          var%nval(1) = len_dim(1)
          var%nval(2) = len_dim(2)
          var%nval(3) = len_dim(3)
          var%totsize = product(var%nval)
        class is (ncvariable_4d)
          if ( scan(var%axis,'x') > 0 .and. &
               scan(var%axis,'y') > 0 ) then
            var%lgridded = .true.
          end if
          if ( var%lrecords ) then
            nd = 5
            stream%l_hasrec = .true.
            call dimlist(stream,var%axis//'t')
          else
            nd = 4
            var%laddmethod = .false.
            call dimlist(stream,var%axis)
          end if
          call add_variable(ncout,var,nd)
          var%nval(1) = len_dim(1)
          var%nval(2) = len_dim(2)
          var%nval(3) = len_dim(3)
          var%nval(4) = len_dim(4)
          var%totsize = product(var%nval)
        class default
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call die('nc_stream', 'Cannot add variable of unknown type',1)
      end select
      select type(var)
        class is (ncvariable1d_double)
          buffer%lhas1ddouble = .true.
          buffer%max1d_double(1) = max(buffer%max1d_double(1),len_dim(1))
        class is (ncvariable2d_double)
          buffer%lhas2ddouble = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max2d_double(1) = &
               max(buffer%max2d_double(1),stream%global_nj)
            buffer%max2d_double(2) = &
               max(buffer%max2d_double(2),stream%global_ni)
          else
            buffer%max2d_double(1) = max(buffer%max2d_double(1),len_dim(1))
            buffer%max2d_double(2) = max(buffer%max2d_double(2),len_dim(2))
          end if
        class is (ncvariable3d_double)
          buffer%lhas3ddouble = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max3d_double(1) = &
               max(buffer%max3d_double(1),stream%global_nj)
            buffer%max3d_double(2) = &
               max(buffer%max3d_double(2),stream%global_ni)
          else
            buffer%max3d_double(1) = max(buffer%max3d_double(1),len_dim(1))
            buffer%max3d_double(2) = max(buffer%max3d_double(2),len_dim(2))
          end if
          buffer%max3d_double(3) = max(buffer%max3d_double(3),len_dim(3))
        class is (ncvariable4d_double)
          buffer%lhas4ddouble = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max4d_double(1) = &
               max(buffer%max4d_double(1),stream%global_nj)
            buffer%max4d_double(2) = &
               max(buffer%max4d_double(2),stream%global_ni)
          else
            buffer%max4d_double(1) = max(buffer%max4d_double(1),len_dim(1))
            buffer%max4d_double(2) = max(buffer%max4d_double(2),len_dim(2))
          end if
          buffer%max4d_double(3) = max(buffer%max4d_double(3),len_dim(3))
          buffer%max4d_double(4) = max(buffer%max4d_double(4),len_dim(4))
        class is (ncvariable1d_real)
          buffer%lhas1dreal = .true.
          buffer%max1d_real(1) = max(buffer%max1d_real(1),len_dim(1))
        class is (ncvariable1d_mixed)
          buffer%lhas1dreal = .true.
          buffer%max1d_real(1) = max(buffer%max1d_real(1),len_dim(1))
        class is (ncvariable2d_real)
          buffer%lhas2dreal = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max2d_real(1) = max(buffer%max2d_real(1),stream%global_nj)
            buffer%max2d_real(2) = max(buffer%max2d_real(2),stream%global_ni)
          else
            buffer%max2d_real(1) = max(buffer%max2d_real(1),len_dim(1))
            buffer%max2d_real(2) = max(buffer%max2d_real(2),len_dim(2))
          end if
        class is (ncvariable2d_mixed)
          buffer%lhas2dreal = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max2d_real(1) = max(buffer%max2d_real(1),stream%global_nj)
            buffer%max2d_real(2) = max(buffer%max2d_real(2),stream%global_ni)
          else
            buffer%max2d_real(1) = max(buffer%max2d_real(1),len_dim(1))
            buffer%max2d_real(2) = max(buffer%max2d_real(2),len_dim(2))
          end if
        class is (ncvariable3d_real)
          buffer%lhas3dreal = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max3d_real(1) = max(buffer%max3d_real(1),stream%global_nj)
            buffer%max3d_real(2) = max(buffer%max3d_real(2),stream%global_ni)
          else
            buffer%max3d_real(1) = max(buffer%max3d_real(1),len_dim(1))
            buffer%max3d_real(2) = max(buffer%max3d_real(2),len_dim(2))
          end if
          buffer%max3d_real(3) = max(buffer%max3d_real(3),len_dim(3))
        class is (ncvariable3d_mixed)
          buffer%lhas3dreal = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max3d_real(1) = max(buffer%max3d_real(1),stream%global_nj)
            buffer%max3d_real(2) = max(buffer%max3d_real(2),stream%global_ni)
          else
            buffer%max3d_real(1) = max(buffer%max3d_real(1),len_dim(1))
            buffer%max3d_real(2) = max(buffer%max3d_real(2),len_dim(2))
          end if
          buffer%max3d_real(3) = max(buffer%max3d_real(3),len_dim(3))
        class is (ncvariable4d_real)
          buffer%lhas4dreal = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max4d_real(1) = max(buffer%max4d_real(1),stream%global_nj)
            buffer%max4d_real(2) = max(buffer%max4d_real(2),stream%global_ni)
          else
            buffer%max4d_real(1) = max(buffer%max4d_real(1),len_dim(1))
            buffer%max4d_real(2) = max(buffer%max4d_real(2),len_dim(2))
          end if
          buffer%max4d_real(3) = max(buffer%max4d_real(3),len_dim(3))
          buffer%max4d_real(4) = max(buffer%max4d_real(4),len_dim(4))
        class is (ncvariable4d_mixed)
          buffer%lhas4dreal = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max4d_real(1) = max(buffer%max4d_real(1),stream%global_nj)
            buffer%max4d_real(2) = max(buffer%max4d_real(2),stream%global_ni)
          else
            buffer%max4d_real(1) = max(buffer%max4d_real(1),len_dim(1))
            buffer%max4d_real(2) = max(buffer%max4d_real(2),len_dim(2))
          end if
          buffer%max4d_real(3) = max(buffer%max4d_real(3),len_dim(3))
          buffer%max4d_real(4) = max(buffer%max4d_real(4),len_dim(4))
        class is (ncvariable1d_integer)
          buffer%lhas1dint = .true.
          buffer%max1d_int(1) =  max(buffer%max1d_int(1),len_dim(1))
        class is (ncvariable2d_integer)
          buffer%lhas2dint = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max2d_int(1) = max(buffer%max2d_int(1),stream%global_nj)
            buffer%max2d_int(2) = max(buffer%max2d_int(2),stream%global_ni)
          else
            buffer%max2d_int(1) = max(buffer%max2d_int(1),len_dim(1))
            buffer%max2d_int(2) = max(buffer%max2d_int(2),len_dim(2))
          end if
        class is (ncvariable3d_integer)
          buffer%lhas3dint = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max3d_int(1) = max(buffer%max3d_int(1),stream%global_nj)
            buffer%max3d_int(2) = max(buffer%max3d_int(2),stream%global_ni)
          else
            buffer%max3d_int(1) = max(buffer%max3d_int(1),len_dim(1))
            buffer%max3d_int(2) = max(buffer%max3d_int(2),len_dim(2))
          end if
          buffer%max3d_int(3) = max(buffer%max3d_int(3),len_dim(3))
        class is (ncvariable4d_integer)
          buffer%lhas4dint = .true.
          if ( stream%l_parallel .and. var%lgridded ) then
            buffer%max4d_int(1) = max(buffer%max4d_int(1),stream%global_nj)
            buffer%max4d_int(2) = max(buffer%max4d_int(2),stream%global_ni)
          else
            buffer%max4d_int(1) = max(buffer%max4d_int(1),len_dim(1))
            buffer%max4d_int(2) = max(buffer%max4d_int(2),len_dim(2))
          end if
          buffer%max4d_int(3) = max(buffer%max4d_int(3),len_dim(3))
          buffer%max4d_int(4) = max(buffer%max4d_int(4),len_dim(4))
        class default
      end select
    end subroutine outstream_addvar

    subroutine dimlist(stream,code)
      implicit none
      type(ncoutstream), intent(inout), pointer :: stream
      character(len=*), intent(in) :: code
      character(len=ncmaxdims) :: safecode
      integer(ik4) :: ic

      do ic = 1, ncmaxdims
        safecode(ic:ic) = ' '
      end do
      safecode = code
      ic = 1
      do while ( safecode(ic:ic) /= ' ' )
        select case (safecode(ic:ic))
          case ('x')
            if ( stream%id_dims(jx_dim) < 0 ) then
              call add_dimension(stream,'jx')
            end if
            id_dim(ic) = stream%id_dims(jx_dim)
            len_dim(ic) = stream%len_dims(jx_dim)
          case ('y')
            if ( stream%id_dims(iy_dim) < 0 ) then
              call add_dimension(stream,'iy')
            end if
            id_dim(ic) = stream%id_dims(iy_dim)
            len_dim(ic) = stream%len_dims(iy_dim)
          case ('z')
            if ( stream%id_dims(kz_dim) < 0 ) then
              call add_dimension(stream,'kz')
            end if
            id_dim(ic) = stream%id_dims(kz_dim)
            len_dim(ic) = stream%len_dims(kz_dim)
          case ('t')
            if ( stream%id_dims(time_dim) < 0 ) then
              call add_dimension(stream,'time')
            end if
            id_dim(ic) = stream%id_dims(time_dim)
            len_dim(ic) = stream%len_dims(time_dim)
          case ('b')
            if ( stream%id_dims(time_bound_dim) < 0 ) then
              call add_dimension(stream,'time_bounds')
            end if
            id_dim(ic) = stream%id_dims(time_bound_dim)
            len_dim(ic) = stream%len_dims(time_bound_dim)
          case ('T')
            if ( stream%id_dims(texture_dim) < 0 ) then
              call add_dimension(stream,'ntex')
            end if
            id_dim(ic) = stream%id_dims(texture_dim)
            len_dim(ic) = stream%len_dims(texture_dim)
          case ('2')
            if ( stream%id_dims(h2m_level_dim) < 0 ) then
              call add_dimension(stream,'2m')
            end if
            id_dim(ic) = stream%id_dims(h2m_level_dim)
            len_dim(ic) = stream%len_dims(h2m_level_dim)
          case ('w')
            if ( stream%id_dims(h10m_level_dim) < 0 ) then
              call add_dimension(stream,'10m')
            end if
            id_dim(ic) = stream%id_dims(h10m_level_dim)
            len_dim(ic) = stream%len_dims(h10m_level_dim)
          case ('q')
            if ( stream%id_dims(h50m_level_dim) < 0 ) then
              call add_dimension(stream,'50m')
            end if
            id_dim(ic) = stream%id_dims(h50m_level_dim)
            len_dim(ic) = stream%len_dims(h50m_level_dim)
          case ('W')
            if ( stream%id_dims(h100m_level_dim) < 0 ) then
              call add_dimension(stream,'100m')
            end if
            id_dim(ic) = stream%id_dims(h100m_level_dim)
            len_dim(ic) = stream%len_dims(h100m_level_dim)
          case ('Q')
            if ( stream%id_dims(h150m_level_dim) < 0 ) then
              call add_dimension(stream,'150m')
            end if
            id_dim(ic) = stream%id_dims(h150m_level_dim)
            len_dim(ic) = stream%len_dims(h150m_level_dim)
          case ('s')
            if ( stream%id_dims(soil_layer_dim) < 0 ) then
              call add_dimension(stream,'nsoil')
            end if
            id_dim(ic) = stream%id_dims(soil_layer_dim)
            len_dim(ic) = stream%len_dims(soil_layer_dim)
          case ('d')
            if ( stream%id_dims(water_depth_dim) < 0 ) then
              call add_dimension(stream,'depth')
            end if
            id_dim(ic) = stream%id_dims(water_depth_dim)
            len_dim(ic) = stream%len_dims(water_depth_dim)
          case ('M')
            if ( stream%id_dims(months_dim) < 0 ) then
              call add_dimension(stream,'months')
            end if
            id_dim(ic) = stream%id_dims(months_dim)
            len_dim(ic) = stream%len_dims(months_dim)
          case ('S')
            if ( stream%id_dims(spectral_dim) < 0 ) then
              call add_dimension(stream,'spectral')
            end if
            id_dim(ic) = stream%id_dims(spectral_dim)
            len_dim(ic) = stream%len_dims(spectral_dim)
          case ('B')
            if ( stream%id_dims(spectral_b_dim) < 0 ) then
              call add_dimension(stream,'spectral_bound')
            end if
            id_dim(ic) = stream%id_dims(spectral_b_dim)
            len_dim(ic) = stream%len_dims(spectral_b_dim)
          case ('n')
            if ( stream%id_dims(nv_dim) < 0 ) then
              call add_dimension(stream,'nv')
            end if
            id_dim(ic) = stream%id_dims(nv_dim)
            len_dim(ic) = stream%len_dims(nv_dim)
          case default
            write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
            write(stderr,*) 'Not in list. Known dimension codes: ', &
              'xyztbT2wqWQsdMSBn'
            call die('nc_stream', &
              'Cannot select dimension '//safecode(ic:ic)//' on file '// &
              trim(stream%filename), 1)
        end select
        ic = ic + 1
      end do
    end subroutine dimlist

    subroutine outstream_writevar(ncout,var,lcopy,is)
#ifdef OPENACC
      use cudafor
#endif
      !@acc use nvtx
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      class(ncvariable_standard), intent(inout) :: var
      logical, intent(in), optional :: lcopy
      integer(ik4), intent(in), optional :: is
      type(ncoutstream), pointer :: stream
      type(internal_obuffer), pointer :: buffer
#ifdef OPENACC
      real(rk4), pointer, contiguous, dimension(:) :: real_1d => null( )
      real(rk8), pointer, contiguous, dimension(:) :: double_1d => null( )
      real(rkx), pointer, contiguous, dimension(:) :: mixed_1d => null( )
      integer :: istat
      logical :: ldevice_async
#endif
      integer(ik4) :: nd, totsize
      logical :: docopy
      if ( .not. associated(ncout%ncp%xs) ) return
      nd = 0
      docopy = .true.
      if ( present(lcopy) ) docopy = lcopy
      stream => ncout%ncp%xs
      if ( .not. stream%l_enabled ) return
      if ( stream%id < 0 ) return
      !@acc call nvtxStartRange("outstream_writevar")
      buffer => ncout%obp%xb
#ifdef OPENACC
#ifdef PNETCDF
      ldevice_async = .false.
#else
      ldevice_async = async_netcdf_is_enabled()
#endif
#endif
      select type(var)
        class is (ncvariable0d_double)
          if ( var%lrecords ) then
            stream%istart(1) = stream%irec
            stream%icount(1) = 1
            nd = 1
#ifdef PNETCDF
            ncstat = nf90mpi_put_var_all(stream%id,var%id,var%rval, &
              stream%istart(1:nd),stream%icount(1:nd))
#else
            ncstat = async_netcdf_put_var(stream%id,var%id,var%rval, &
              stream%istart(1:nd),stream%icount(1:nd))
#endif
          else
#ifdef PNETCDF
            ncstat = nf90mpi_put_var_all(stream%id,var%id,var%rval(1))
#else
            ncstat = async_netcdf_put_var(stream%id,var%id,var%rval(1))
#endif
          end if
        class is (ncvariable1d_double)
          !@acc call nvtxStartRange("1d_double")
          if ( docopy ) then
            if ( .not. associated(var%rval) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
#ifdef OPENACC
            double_1d(1:var%nval(1)) => var%rval(1:var%nval(1))
            if ( .not. ldevice_async ) then
              istat = cudaMemcpy(buffer%doublebuff, double_1d, var%nval(1), &
                cudaMemcpyDeviceToHost)
              if ( istat /= cudaSuccess ) then
                write(*,*) 'cudaMemcpy failed with status: ',istat
                stop
              end if
            end if
#else
            buffer%doublebuff(1:var%nval(1)) = var%rval(1:var%nval(1))
#endif
          end if
          stream%istart(1) = 1
          stream%icount(1) = var%nval(1)
          nd = 1
          if ( var%lrecords ) then
            stream%istart(2) = stream%irec
            stream%icount(2) = 1
            nd = 2
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%doublebuff,stream%istart(1:nd),stream%icount(1:nd))
#else
#ifdef OPENACC
          if ( ldevice_async .and. docopy ) then
            ncstat = async_netcdf_put_var_device(stream%id,var%id, &
              double_1d,stream%istart(1:nd),stream%icount(1:nd))
          else
#endif
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%doublebuff,stream%istart(1:nd),stream%icount(1:nd))
#ifdef OPENACC
          end if
#endif
#endif
          !@acc call nvtxEndRange
        class is (ncvariable2d_double)
          !@acc call nvtxStartRange("2d_double")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          if ( docopy ) then
            if ( .not. associated(var%rval) .and. &
                 .not. associated(var%rval_slice) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                write(stderr,*) 'file     : ', stream%icount(1)
                write(stderr,*) 'internal : ', var%j2-var%j1+1
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = stream%icount(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = stream%icount(2)
            end if
            if ( var%is_slice ) then
              if ( .not. present(is) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Requesting slice without giving index...'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
#ifdef OPENACC
              double_1d(1:totsize) => var%rval_slice(:,:,is)
              if ( .not. ldevice_async ) then
                istat = cudaMemcpy(buffer%doublebuff, double_1d, totsize, &
                  cudaMemcpyDeviceToHost)
                if ( istat /= cudaSuccess ) then
                  write(*,*) 'cudaMemcpy failed with status: ',istat
                  stop
                end if
              end if
#else
              buffer%doublebuff(1:totsize) =  &
                reshape(var%rval_slice(var%j1:var%j2,var%i1:var%i2,is), &
                [totsize])
#endif
            else
#ifdef OPENACC
              double_1d(1:totsize) => var%rval(:,:)
              if ( .not. ldevice_async ) then
                istat = cudaMemcpy(buffer%doublebuff, double_1d, totsize, &
                  cudaMemcpyDeviceToHost)
                if ( istat /= cudaSuccess ) then
                  write(*,*) 'cudaMemcpy failed with status: ',istat
                  stop
                end if
              end if
#else
              buffer%doublebuff(1:totsize) =  &
                reshape(var%rval(var%j1:var%j2,var%i1:var%i2),[totsize])
#endif
            end if
          end if
          nd = 2
          if ( var%lrecords ) then
            stream%istart(3) = stream%irec
            stream%icount(3) = 1
            nd = 3
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%doublebuff,stream%istart(1:nd),stream%icount(1:nd))
#else
#ifdef OPENACC
          if ( ldevice_async .and. docopy ) then
            ncstat = async_netcdf_put_var_device(stream%id,var%id, &
              double_1d,stream%istart(1:nd),stream%icount(1:nd))
          else
#endif
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%doublebuff,stream%istart(1:nd),stream%icount(1:nd))
#ifdef OPENACC
          end if
#endif
#endif
          !@acc call nvtxEndRange
        class is (ncvariable3d_double)
          !@acc call nvtxStartRange("3d_double")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize*var%nval(3)
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          stream%istart(3) = 1
          stream%icount(3) = var%nval(3)
          if ( docopy ) then
            if ( .not. associated(var%rval) .and. &
                 .not. associated(var%rval_level) .and. &
                 .not. associated(var%rval_slice) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%k1 > 0 .and. var%k2 > 0 ) then
              if ( (var%k2-var%k1+1) /= stream%icount(3) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim3 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%k1 = 1
              var%k2 = var%nval(3)
            end if
            if ( var%is_slice ) then
              if ( .not. present(is) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Requesting slice without giving index...'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
#ifdef OPENACC
              double_1d(1:totsize) => var%rval_slice(:,:,:,is)
              if ( .not. ldevice_async ) then
                istat = cudaMemcpy(buffer%doublebuff, double_1d, totsize, &
                  cudaMemcpyDeviceToHost)
                if ( istat /= cudaSuccess ) then
                  write(*,*) 'cudaMemcpy failed with status: ',istat
                  stop
                end if
              end if
#else
              buffer%doublebuff(1:totsize) = &
                reshape(var%rval_slice(var%j1:var%j2,var%i1:var%i2, &
                  var%k1:var%k2,is), [totsize])
#endif
            else
#ifdef OPENACC
              double_1d(1:totsize) => var%rval(:,:,:)
              if ( .not. ldevice_async ) then
                istat = cudaMemcpy(buffer%doublebuff, double_1d, totsize, &
                  cudaMemcpyDeviceToHost)
                if ( istat /= cudaSuccess ) then
                  write(*,*) 'cudaMemcpy failed with status: ',istat
                  stop
                end if
              end if
#else
              buffer%doublebuff(1:totsize) = &
                reshape(var%rval(var%j1:var%j2,var%i1:var%i2, &
                  var%k1:var%k2),[totsize])
#endif
            end if
          end if
          nd = 3
          if ( var%lrecords ) then
            stream%istart(4) = stream%irec
            stream%icount(4) = 1
            nd = 4
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%doublebuff,stream%istart(1:nd),stream%icount(1:nd))
#else
#ifdef OPENACC
          if ( ldevice_async .and. docopy ) then
            ncstat = async_netcdf_put_var_device(stream%id,var%id, &
              double_1d,stream%istart(1:nd),stream%icount(1:nd))
          else
#endif
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%doublebuff,stream%istart(1:nd),stream%icount(1:nd))
#ifdef OPENACC
          end if
#endif
#endif
          !@acc call nvtxEndRange
        class is (ncvariable4d_double)
          !@acc call nvtxStartRange("4d_double")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize*var%nval(3)*var%nval(4)
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          stream%istart(3) = 1
          stream%icount(3) = var%nval(3)
          stream%istart(4) = 1
          stream%icount(4) = var%nval(4)
          if ( docopy ) then
            if ( .not. associated(var%rval) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%k1 > 0 .and. var%k2 > 0 ) then
              if ( (var%k2-var%k1+1) /= stream%icount(3) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim3 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%k1 = 1
              var%k2 = var%nval(3)
            end if
            if ( var%n1 > 0 .and. var%n2 > 0 ) then
              if ( (var%n2-var%n1+1) /= stream%icount(4) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim4 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%n1 = 1
              var%n2 = var%nval(4)
            end if
            if ( .not. associated(var%rval) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
#ifdef OPENACC
            double_1d(1:totsize) => var%rval(:,:,:,:)
            if ( .not. ldevice_async ) then
              istat = cudaMemcpy(buffer%doublebuff, double_1d, totsize, &
                cudaMemcpyDeviceToHost)
              if ( istat /= cudaSuccess ) then
                write(*,*) 'cudaMemcpy failed with status: ',istat
                stop
              end if
            end if
#else
            buffer%doublebuff(1:totsize) = &
              reshape(var%rval(var%j1:var%j2,var%i1:var%i2, &
                var%k1:var%k2,var%n1:var%n2),[totsize])
#endif
          end if
          nd = 4
          if ( var%lrecords ) then
            stream%istart(5) = stream%irec
            stream%icount(5) = 1
            nd = 5
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%doublebuff,stream%istart(1:nd),stream%icount(1:nd))
#else
#ifdef OPENACC
          if ( ldevice_async .and. docopy ) then
            ncstat = async_netcdf_put_var_device(stream%id,var%id, &
              double_1d,stream%istart(1:nd),stream%icount(1:nd))
          else
#endif
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%doublebuff,stream%istart(1:nd),stream%icount(1:nd))
#ifdef OPENACC
          end if
#endif
#endif
          !@acc call nvtxEndRange
        class is (ncvariable0d_real)
          if ( var%lrecords ) then
            stream%istart(1) = stream%irec
            stream%icount(1) = 1
#ifdef PNETCDF
            ncstat = nf90mpi_put_var_all(stream%id,var%id,var%rval, &
              stream%istart(1:1),stream%icount(1:1))
#else
            ncstat = async_netcdf_put_var(stream%id,var%id,var%rval, &
              stream%istart(1:1),stream%icount(1:1))
#endif
          else
#ifdef PNETCDF
            ncstat = nf90mpi_put_var_all(stream%id,var%id,var%rval(1))
#else
            ncstat = async_netcdf_put_var(stream%id,var%id,var%rval(1))
#endif
          end if
        class is (ncvariable0d_mixed)
          if ( var%lrecords ) then
            stream%istart(1) = stream%irec
            stream%icount(1) = 1
#ifdef PNETCDF
            ncstat = nf90mpi_put_var_all(stream%id,var%id,var%rval, &
              stream%istart(1:1),stream%icount(1:1))
#else
            ncstat = async_netcdf_put_var(stream%id,var%id,var%rval, &
              stream%istart(1:1),stream%icount(1:1))
#endif
          else
#ifdef PNETCDF
            ncstat = nf90mpi_put_var_all(stream%id,var%id,var%rval(1))
#else
            ncstat = async_netcdf_put_var(stream%id,var%id,var%rval(1))
#endif
          end if
        class is (ncvariable1d_real)
          !@acc call nvtxStartRange("1d_real")
          if ( docopy ) then
            if ( .not. associated(var%rval) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            buffer%realbuff(1:var%nval(1)) = var%rval(1:var%nval(1))
          end if
          stream%istart(1) = 1
          stream%icount(1) = var%nval(1)
          nd = 1
          if ( var%lrecords ) then
            stream%istart(2) = stream%irec
            stream%icount(2) = 1
            nd = 2
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#endif
          !@acc call nvtxEndRange
        class is (ncvariable1d_mixed)
          !@acc call nvtxStartRange("1d_mixed")
          if ( docopy ) then
            if ( .not. associated(var%rval) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
#ifdef OPENACC
#ifndef BITSHAVE
            mixed_1d(1:var%nval(1)) => var%rval(1:var%nval(1))
            if ( .not. ldevice_async ) then
#endif
            real_1d(1:var%nval(1)) => buffer%realbuff(1:var%nval(1))
            !$acc kernels deviceptr(real_1d(1:var%nval(1)))
            real_1d(1:var%nval(1)) = real(mixed_1d(1:var%nval(1)),rk4)
            !$acc end kernels
#ifndef BITSHAVE
            end if
#endif
#else
            buffer%realbuff(1:var%nval(1)) = real(var%rval(1:var%nval(1)),rk4)
#endif
          end if
          stream%istart(1) = 1
          stream%icount(1) = var%nval(1)
          nd = 1
          if ( var%lrecords ) then
            stream%istart(2) = stream%irec
            stream%icount(2) = 1
            nd = 2
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
#ifdef OPENACC
#ifndef BITSHAVE
          if ( ldevice_async .and. docopy ) then
            ncstat = async_netcdf_put_var_rkx_as_r4_device(stream%id,var%id, &
              mixed_1d,stream%istart(1:nd),stream%icount(1:nd))
          else
#endif
#endif
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#ifdef OPENACC
#ifndef BITSHAVE
          end if
#endif
#endif
#endif
          !@acc call nvtxEndRange
        class is (ncvariable2d_real)
          !@acc call nvtxStartRange("2d_real")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          if ( docopy ) then
            if ( .not. associated(var%rval) .and. &
                 .not. associated(var%rval_slice) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                write(stderr,*) 'file     : ', stream%icount(1)
                write(stderr,*) 'internal : ', var%j2-var%j1+1
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%is_slice ) then
              if ( .not. present(is) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Requesting slice without giving index...'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
              buffer%realbuff(1:totsize) =                                   &
                reshape(var%rval_slice(var%j1:var%j2,var%i1:var%i2,is), &
                [totsize])
            else
              buffer%realbuff(1:totsize) =                          &
                reshape(var%rval(var%j1:var%j2,var%i1:var%i2), &
                [totsize])
            end if
#ifdef BITSHAVE
            buffer%realbuff(1:totsize) = &
              bitshave_15(buffer%realbuff(1:totsize))
#endif
          end if
          nd = 2
          if ( var%lrecords ) then
            stream%istart(3) = stream%irec
            stream%icount(3) = 1
            nd = 3
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#endif
          !@acc call nvtxEndRange
        class is (ncvariable2d_mixed)
          !@acc call nvtxStartRange("2d_mixed")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          if ( docopy ) then
            if ( .not. associated(var%rval) .and. &
                 .not. associated(var%rval_slice) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                write(stderr,*) 'file     : ', stream%icount(1)
                write(stderr,*) 'internal : ', var%j2-var%j1+1
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%is_slice ) then
              if ( .not. present(is) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Requesting slice without giving index...'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
#ifdef OPENACC
#ifndef BITSHAVE
              mixed_1d(1:totsize) => var%rval_slice(:,:,is)
              if ( .not. ldevice_async ) then
#endif
              real_1d(1:totsize) => buffer%realbuff(1:totsize)
              !$acc kernels deviceptr(real_1d(1:totsize))
              real_1d(1:totsize) = real(mixed_1d(1:totsize),rk4)
              !$acc end kernels
#ifndef BITSHAVE
              end if
#endif
#else
              buffer%realbuff(1:totsize) =                                   &
                real(reshape(var%rval_slice(var%j1:var%j2,var%i1:var%i2,is), &
                [totsize]),rk4)
#endif
            else
#ifdef OPENACC
#ifndef BITSHAVE
              mixed_1d(1:totsize) => var%rval(:,:)
              if ( .not. ldevice_async ) then
#endif
              real_1d(1:totsize) => buffer%realbuff(1:totsize)
              !$acc kernels deviceptr(real_1d(1:totsize))
              real_1d(1:totsize) = real(mixed_1d(1:totsize),rk4)
              !$acc end kernels
#ifndef BITSHAVE
              end if
#endif
#else
              buffer%realbuff(1:totsize) =                          &
                real(reshape(var%rval(var%j1:var%j2,var%i1:var%i2), &
                [totsize]),rk4)
#endif
            end if
#ifdef BITSHAVE
            buffer%realbuff(1:totsize) = &
              bitshave_15(buffer%realbuff(1:totsize))
#endif
          end if
          nd = 2
          if ( var%lrecords ) then
            stream%istart(3) = stream%irec
            stream%icount(3) = 1
            nd = 3
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
#ifdef OPENACC
#ifndef BITSHAVE
          if ( ldevice_async .and. docopy ) then
            ncstat = async_netcdf_put_var_rkx_as_r4_device(stream%id,var%id, &
              mixed_1d,stream%istart(1:nd),stream%icount(1:nd))
          else
#endif
#endif
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#ifdef OPENACC
#ifndef BITSHAVE
          end if
#endif
#endif
#endif
          !@acc call nvtxEndRange
        class is (ncvariable3d_real)
          !@acc call nvtxStartRange("3d_real")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize*var%nval(3)
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          stream%istart(3) = 1
          stream%icount(3) = var%nval(3)
          if ( docopy ) then
            if ( .not. associated(var%rval) .and. &
                 .not. associated(var%rval_level) .and. &
                 .not. associated(var%rval_slice) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%k1 > 0 .and. var%k2 > 0 ) then
              if ( (var%k2-var%k1+1) /= stream%icount(3) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim3 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%k1 = 1
              var%k2 = var%nval(3)
            end if
            if ( var%is_slice ) then
              if ( .not. present(is) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Requesting slice without giving index...'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
              buffer%realbuff(1:totsize) = &
                reshape(var%rval_slice(var%j1:var%j2,var%i1:var%i2, &
                  var%k1:var%k2,is), [totsize])
            else
              buffer%realbuff(1:totsize) = &
                reshape(var%rval(var%j1:var%j2,var%i1:var%i2, &
                  var%k1:var%k2),[totsize])
            end if
#ifdef BITSHAVE
            buffer%realbuff(1:totsize) = &
              bitshave_15(buffer%realbuff(1:totsize))
#endif
          end if
          nd = 3
          if ( var%lrecords ) then
            stream%istart(4) = stream%irec
            stream%icount(4) = 1
            nd = 4
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#endif
          !@acc call nvtxEndRange
        class is (ncvariable3d_mixed)
          !@acc call nvtxStartRange("3d_mixed")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize*var%nval(3)
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          stream%istart(3) = 1
          stream%icount(3) = var%nval(3)
          if ( docopy ) then
            if ( .not. associated(var%rval) .and. &
                 .not. associated(var%rval_level) .and. &
                 .not. associated(var%rval_slice) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%k1 > 0 .and. var%k2 > 0 ) then
              if ( (var%k2-var%k1+1) /= stream%icount(3) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim3 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%k1 = 1
              var%k2 = var%nval(3)
            end if
            if ( var%is_slice ) then
              if ( .not. present(is) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Requesting slice without giving index...'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
#ifdef OPENACC
#ifndef BITSHAVE
              mixed_1d(1:totsize) => var%rval_slice(:,:,:,is)
              if ( .not. ldevice_async ) then
#endif
              real_1d(1:totsize) =>  buffer%realbuff(1:totsize)
              !$acc kernels deviceptr(real_1d(1:totsize))
              real_1d(1:totsize) = real(mixed_1d(1:totsize),rk4)
              !$acc end kernels
#ifndef BITSHAVE
              end if
#endif
#else
              buffer%realbuff(1:totsize) = &
                real(reshape(var%rval_slice(var%j1:var%j2,var%i1:var%i2, &
                  var%k1:var%k2,is), [totsize]),rk4)
#endif
            else
#ifdef OPENACC
#ifndef BITSHAVE
              mixed_1d(1:totsize) => var%rval(:,:,:)
              if ( .not. ldevice_async ) then
#endif
              real_1d(1:totsize) => buffer%realbuff(1:totsize)
              !$acc kernels deviceptr(real_1d(1:totsize))
              real_1d(1:totsize) = real(mixed_1d(1:totsize),rk4)
              !$acc end kernels
#ifndef BITSHAVE
              end if
#endif
#else
              buffer%realbuff(1:totsize) = &
                real(reshape(var%rval(var%j1:var%j2,var%i1:var%i2, &
                  var%k1:var%k2),[totsize]),rk4)
#endif
            end if
#ifdef BITSHAVE
            buffer%realbuff(1:totsize) = &
              bitshave_15(buffer%realbuff(1:totsize))
#endif
          end if
          nd = 3
          if ( var%lrecords ) then
            stream%istart(4) = stream%irec
            stream%icount(4) = 1
            nd = 4
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
#ifdef OPENACC
#ifndef BITSHAVE
          if ( ldevice_async .and. docopy ) then
            ncstat = async_netcdf_put_var_rkx_as_r4_device(stream%id,var%id, &
              mixed_1d,stream%istart(1:nd),stream%icount(1:nd))
          else
#endif
#endif
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#ifdef OPENACC
#ifndef BITSHAVE
          end if
#endif
#endif
#endif
          !@acc call nvtxEndRange
        class is (ncvariable4d_real)
          !@acc call nvtxStartRange("4d_real")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize*var%nval(3)*var%nval(4)
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          stream%istart(3) = 1
          stream%icount(3) = var%nval(3)
          stream%istart(4) = 1
          stream%icount(4) = var%nval(4)
          if ( docopy ) then
            if ( .not. associated(var%rval) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%k1 > 0 .and. var%k2 > 0 ) then
              if ( (var%k2-var%k1+1) /= stream%icount(3) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim3 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%k1 = 1
              var%k2 = var%nval(3)
            end if
            if ( var%n1 > 0 .and. var%n2 > 0 ) then
              if ( (var%n2-var%n1+1) /= stream%icount(4) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim4 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%n1 = 1
              var%n2 = var%nval(4)
            end if
            if ( .not. associated(var%rval) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            buffer%realbuff(1:totsize) = &
              reshape(var%rval(var%j1:var%j2,var%i1:var%i2, &
                var%k1:var%k2,var%n1:var%n2),[totsize])
#ifdef BITSHAVE
            buffer%realbuff(1:totsize) = &
              bitshave_15(buffer%realbuff(1:totsize))
#endif
          end if
          nd = 4
          if ( var%lrecords ) then
            stream%istart(5) = stream%irec
            stream%icount(5) = 1
            nd = 5
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#endif
          !@acc call nvtxEndRange
        class is (ncvariable4d_mixed)
          !@acc call nvtxStartRange("4d_mixed")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize*var%nval(3)*var%nval(4)
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          stream%istart(3) = 1
          stream%icount(3) = var%nval(3)
          stream%istart(4) = 1
          stream%icount(4) = var%nval(4)
          if ( docopy ) then
            if ( .not. associated(var%rval) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%k1 > 0 .and. var%k2 > 0 ) then
              if ( (var%k2-var%k1+1) /= stream%icount(3) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim3 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%k1 = 1
              var%k2 = var%nval(3)
            end if
            if ( var%n1 > 0 .and. var%n2 > 0 ) then
              if ( (var%n2-var%n1+1) /= stream%icount(4) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim4 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%n1 = 1
              var%n2 = var%nval(4)
            end if
            if ( .not. associated(var%rval) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
#ifdef OPENACC
#ifndef BITSHAVE
            mixed_1d(1:totsize) => var%rval(:,:,:,:)
            if ( .not. ldevice_async ) then
#endif
            real_1d(1:totsize) => buffer%realbuff(1:totsize)
            !$acc kernels deviceptr(real_1d(1:totsize))
            real_1d(1:totsize) = real(mixed_1d(1:totsize),rk4)
            !$acc end kernels
#ifndef BITSHAVE
            end if
#endif
#else
            buffer%realbuff(1:totsize) = &
              real(reshape(var%rval(var%j1:var%j2,var%i1:var%i2, &
                var%k1:var%k2,var%n1:var%n2),[totsize]),rk4)
#endif
#ifdef BITSHAVE
            buffer%realbuff(1:totsize) = &
              bitshave_15(buffer%realbuff(1:totsize))
#endif
          end if
          nd = 4
          if ( var%lrecords ) then
            stream%istart(5) = stream%irec
            stream%icount(5) = 1
            nd = 5
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
#ifdef OPENACC
#ifndef BITSHAVE
          if ( ldevice_async .and. docopy ) then
            ncstat = async_netcdf_put_var_rkx_as_r4_device(stream%id,var%id, &
              mixed_1d,stream%istart(1:nd),stream%icount(1:nd))
          else
#endif
#endif
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%realbuff,stream%istart(1:nd),stream%icount(1:nd))
#ifdef OPENACC
#ifndef BITSHAVE
          end if
#endif
#endif
#endif
          !@acc call nvtxEndRange
        class is (ncvariable0d_integer)
          if ( var%lrecords ) then
            stream%istart(1) = stream%irec
            stream%icount(1) = 1
#ifdef PNETCDF
            ncstat = nf90mpi_put_var_all(stream%id,var%id,var%ival, &
              stream%istart(1:1),stream%icount(1:1))
#else
            ncstat = async_netcdf_put_var(stream%id,var%id,var%ival, &
              stream%istart(1:1),stream%icount(1:1))
#endif
          else
#ifdef PNETCDF
            ncstat = nf90mpi_put_var_all(stream%id,var%id,var%ival(1))
#else
            ncstat = async_netcdf_put_var(stream%id,var%id,var%ival(1))
#endif
          end if
        class is (ncvariable1d_integer)
          !@acc call nvtxStartRange("1d_int")
          if ( docopy ) then
            if ( .not. associated(var%ival) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            buffer%intbuff(1:var%nval(1)) = var%ival(1:var%nval(1))
          end if
          stream%istart(1) = 1
          stream%icount(1) = var%nval(1)
          nd = 1
          if ( var%lrecords ) then
            stream%istart(2) = stream%irec
            stream%icount(2) = 1
            nd = 2
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%intbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%intbuff,stream%istart(1:nd),stream%icount(1:nd))
#endif
          !@acc call nvtxEndRange
        class is (ncvariable2d_integer)
          !@acc call nvtxStartRange("2d_int")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          if ( docopy ) then
            if ( .not. associated(var%ival) .and. &
                 .not. associated(var%ival_slice) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%is_slice ) then
              if ( .not. present(is) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Requesting slice without giving index...'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
              buffer%intbuff(1:totsize) =                               &
                reshape(var%ival_slice(var%j1:var%j2,var%i1:var%i2,is), &
                [totsize])
            else
              buffer%intbuff(1:totsize) =                               &
                reshape(var%ival(var%j1:var%j2,var%i1:var%i2),[totsize])
            end if
          end if
          nd = 2
          if ( var%lrecords ) then
            stream%istart(3) = stream%irec
            stream%icount(3) = 1
            nd = 3
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%intbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%intbuff,stream%istart(1:nd),stream%icount(1:nd))
#endif
          !@acc call nvtxEndRange
        class is (ncvariable3d_integer)
          !@acc call nvtxStartRange("3d_int")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize*var%nval(3)
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          stream%istart(3) = 1
          stream%icount(3) = var%nval(3)
          if ( docopy ) then
            if ( .not. associated(var%ival) .and. &
                 .not. associated(var%ival_slice) .and. &
                 .not. associated(var%ival_level) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%k1 > 0 .and. var%k2 > 0 ) then
              if ( (var%k2-var%k1+1) /= stream%icount(3) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim3 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%k1 = 1
              var%k2 = var%nval(3)
            end if
            if ( var%is_slice ) then
              if ( .not. present(is) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Requesting slice without giving index...'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
              buffer%intbuff(1:totsize) =                           &
                reshape(var%ival_slice(var%j1:var%j2,var%i1:var%i2, &
                  var%k1:var%k2,is), [totsize])
            else
              buffer%intbuff(1:totsize) =                     &
                reshape(var%ival(var%j1:var%j2,var%i1:var%i2, &
                  var%k1:var%k2),[totsize])
            end if
          end if
          nd = 3
          if ( var%lrecords ) then
            stream%istart(4) = stream%irec
            stream%icount(4) = 1
            nd = 4
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%intbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%intbuff,stream%istart(1:nd),stream%icount(1:nd))
#endif
          !@acc call nvtxEndRange
        class is (ncvariable4d_integer)
          !@acc call nvtxStartRange("4d_int")
          if ( stream%l_parallel .and. var%lgridded ) then
            stream%istart(1) = stream%jparbound(1)
            stream%istart(2) = stream%iparbound(1)
            stream%icount(1) = stream%global_nj
            stream%icount(2) = stream%global_ni
            totsize = stream%parsize*var%nval(3)*var%nval(4)
          else
            stream%istart(1) = 1
            stream%icount(1) = var%nval(1)
            stream%istart(2) = 1
            stream%icount(2) = var%nval(2)
            totsize = var%totsize
          end if
          stream%istart(3) = 1
          stream%icount(3) = var%nval(3)
          stream%istart(4) = 1
          stream%icount(4) = var%nval(4)
          if ( docopy ) then
            if ( .not. associated(var%ival) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            if ( var%j1 > 0 .and. var%j2 > 0 ) then
              if ( (var%j2-var%j1+1) /= stream%icount(1) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim1 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%j1 = 1
              var%j2 = var%nval(1)
            end if
            if ( var%i1 > 0 .and. var%i2 > 0 ) then
              if ( (var%i2-var%i1+1) /= stream%icount(2) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim2 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%i1 = 1
              var%i2 = var%nval(2)
            end if
            if ( var%k1 > 0 .and. var%k2 > 0 ) then
              if ( (var%k2-var%k1+1) /= stream%icount(3) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim3 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%k1 = 1
              var%k2 = var%nval(3)
            end if
            if ( var%n1 > 0 .and. var%n2 > 0 ) then
              if ( (var%n2-var%n1+1) /= stream%icount(4) ) then
                write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
                write(stderr,*) 'Internal indexes dim4 different from file'
                call die('nc_stream','Cannot write variable '// &
                  trim(var%vname)//' in file '//trim(stream%filename), 1)
              end if
            else
              var%n1 = 1
              var%n2 = var%nval(4)
            end if
            if ( .not. associated(var%ival) ) then
              write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
              write(stderr,*) 'Unassociated pointer to variable'
              call die('nc_stream','Cannot write variable '//trim(var%vname)// &
                ' in file '//trim(stream%filename), 1)
            end if
            buffer%intbuff(1:totsize) = &
              reshape(var%ival(var%j1:var%j2,var%i1:var%i2, &
                var%k1:var%k2,var%n1:var%n2),[totsize])
          end if
          nd = 4
          if ( var%lrecords ) then
            stream%istart(5) = stream%irec
            stream%icount(5) = 1
            nd = 5
          end if
#ifdef PNETCDF
          ncstat = nf90mpi_put_var_all(stream%id,var%id, &
            buffer%intbuff,stream%istart(1:nd),stream%icount(1:nd))
#else
          ncstat = async_netcdf_put_var(stream%id,var%id, &
            buffer%intbuff,stream%istart(1:nd),stream%icount(1:nd))
#endif
          !@acc call nvtxEndRange
        class default
          write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
          call die('nc_stream', 'Cannot write variable of unknown type',1)
      end select
      if ( ncstat /= nf90_noerr ) then
        write(stderr,*) 'In File ',__FILE__,' at line: ',__LINE__
        call printerror
        write(stderr,*) 'In file ',trim(stream%filename)
        write(stderr,*) 'Cannot write variable '//trim(var%vname)
        write(stderr,*) 'Bounds :',stream%istart(1:nd),stream%icount(1:nd)
        call die('nc_stream','Cannot write variable '//trim(var%vname)// &
          ' in file '//trim(stream%filename), 1)
      end if
      !@acc call nvtxEndRange
    end subroutine outstream_writevar

    ! Write a 3D static variable from rank 0 only.
    !
    ! Used for CF cell-bound coordinate variables (e.g. xlat_bnds, xlon_bnds)
    ! whose full-domain data lives in model main only on rank 0.
    ! In serial or non-parallel mode this is identical to a regular
    ! outstream_writevar call.  In parallel mode it switches to independent
    ! I/O (PnetCDF: nf90mpi_begin/end_indep_data;
    ! NetCDF4-parallel: nf90_var_par_access nf90_independent) so that only rank
    ! 0 issues the actual put, writing the complete (nv,jx,iy) array from
    ! istart=(1,1,1).  All other ranks enter and leave independent mode without
    ! issuing a put.  Collective mode is restored afterwards.
    ! The variable's lgridded flag must be .false. (set by the caller before
    ! outstream_addvar) so that buffer sizing uses the full global dimensions.
    subroutine outstream_writevar_rank0(ncout, var, myrank)
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      type(ncvariable3d_mixed), intent(inout) :: var
      integer(ik4), intent(in) :: myrank
      type(ncoutstream), pointer :: stream
      type(internal_obuffer), pointer :: buffer
      integer(ik4) :: nd, totsize, ncstat
#ifdef PNETCDF
      integer(ik4) :: j, i, k, ib
#ifdef OPENACC
      real(rk4), pointer, contiguous :: real_1d(:)
      real(rkx), pointer, contiguous :: mixed_3d(:,:,:)
      integer(ik4) :: nj, ni, j1, i1, k1
#endif
#endif

      if ( .not. associated(ncout%ncp%xs) ) return
      stream => ncout%ncp%xs
      if ( .not. stream%l_enabled ) return
      if ( stream%id < 0 ) return
      buffer => ncout%obp%xb

#ifdef PNETCDF
      if ( stream%l_parallel ) then
        ncstat = nf90mpi_begin_indep_data(stream%id)
        if ( ncstat /= nf90_noerr ) &
          call die('nc_stream','Cannot enter independent I/O mode for '// &
            trim(var%vname)//' in '//trim(stream%filename), 1)
      end if
#else
      if ( stream%l_parallel ) then
        call async_netcdf_lock()
        ncstat = nf90_var_par_access(stream%id, var%id, nf90_independent)
        call async_netcdf_unlock()
        if ( ncstat /= nf90_noerr ) &
          call die('nc_stream','Cannot set independent access for '// &
            trim(var%vname)//' in '//trim(stream%filename), 1)
      end if
#endif

      if ( myrank == 0 ) then
        if ( .not. associated(var%rval) ) &
          call die('nc_stream','Missing rank-0 data for '//trim(var%vname),1)
        if ( var%j1 <= 0 ) var%j1 = 1
        if ( var%j2 <= 0 ) var%j2 = var%nval(1)
        if ( var%i1 <= 0 ) var%i1 = 1
        if ( var%i2 <= 0 ) var%i2 = var%nval(2)
        if ( var%k1 <= 0 ) var%k1 = 1
        if ( var%k2 <= 0 ) var%k2 = var%nval(3)
        stream%istart(1) = 1
        stream%icount(1) = var%nval(1)
        stream%istart(2) = 1
        stream%icount(2) = var%nval(2)
        stream%istart(3) = 1
        stream%icount(3) = var%nval(3)
        nd = 3
        totsize = var%totsize
        if ( any(var%nval /= [var%j2-var%j1+1, &
                               var%i2-var%i1+1, &
                               var%k2-var%k1+1]) .or. &
             totsize /= product(var%nval) ) &
          call die('nc_stream','Invalid rank-0 shape for '//trim(var%vname),1)
        if ( any([var%j1,var%i1,var%k1] < lbound(var%rval)) .or. &
             any([var%j2,var%i2,var%k2] > ubound(var%rval)) ) &
          call die('nc_stream','Rank-0 data bounds invalid for '// &
            trim(var%vname),1)
#ifdef PNETCDF
        if ( totsize > size(buffer%realbuff) ) &
          call die('nc_stream','Rank-0 output buffer too small for '// &
            trim(var%vname),1)
#ifdef OPENACC
        real_1d => buffer%realbuff(1:totsize)
        mixed_3d => var%rval
        nj = var%nval(1)
        ni = var%nval(2)
        j1 = var%j1
        i1 = var%i1
        k1 = var%k1
        !$acc parallel loop deviceptr(real_1d)
        do ib = 1, totsize
          j = j1 + mod(ib-1,nj)
          i = i1 + mod((ib-1)/nj,ni)
          k = k1 + (ib-1)/(nj*ni)
          real_1d(ib) = real(mixed_3d(j,i,k),rk4)
        end do
#else
        ib = 0
        do k = var%k1, var%k2
          do i = var%i1, var%i2
            do j = var%j1, var%j2
              ib = ib + 1
              buffer%realbuff(ib) = real(var%rval(j,i,k),rk4)
            end do
          end do
        end do
#endif
        ncstat = nf90mpi_put_var(stream%id, var%id, &
          buffer%realbuff, stream%istart(1:nd), stream%icount(1:nd))
#else
        ncstat = async_netcdf_put_var_rkx_as_r4_device_3d(stream%id,var%id, &
          var%rval,[var%j1,var%i1,var%k1]-lbound(var%rval)+1,var%nval, &
          stream%istart(1:nd),stream%icount(1:nd), &
          synchronous=stream%l_parallel)
#endif
        if ( ncstat /= nf90_noerr ) &
          call die('nc_stream','Cannot write rank-0 variable '// &
            trim(var%vname)//' in '//trim(stream%filename), 1)
      end if

      ! ---- Restore collective I/O mode on all ranks ----
#ifdef PNETCDF
      if ( stream%l_parallel ) then
        ncstat = nf90mpi_end_indep_data(stream%id)
        if ( ncstat /= nf90_noerr ) &
          call die('nc_stream','Cannot restore collective I/O mode after '// &
            trim(var%vname)//' in '//trim(stream%filename), 1)
      end if
#else
      if ( stream%l_parallel ) then
        call async_netcdf_lock()
        ncstat = nf90_var_par_access(stream%id, var%id, nf90_collective)
        call async_netcdf_unlock()
        if ( ncstat /= nf90_noerr ) &
          call die('nc_stream','Cannot restore collective access for '// &
            trim(var%vname)//' in '//trim(stream%filename), 1)
      end if
#endif

    end subroutine outstream_writevar_rank0

    subroutine cdumlogical(cdum,yesno)
      implicit none
      character(len=4), intent(out) :: cdum
      logical, intent(in) :: yesno
      if (yesno) then
        write(cdum,'(a)') 'Yes'
      else
        write(cdum,'(a)') 'No'
      end if
    end subroutine cdumlogical

    subroutine add_common_global_params(ncout)
      implicit none
      type(nc_output_stream), intent(inout) :: ncout
      type(ncoutstream), pointer :: stream
      type(basic_variables), pointer :: stvar
      character(256) :: history
      integer(ik4), dimension(8) :: tvals
      type(ncattribute_string) :: attc
      type(ncattribute_real8) :: attr
      type(ncattribute_integer) :: atti
      type(ncattribute_real8_array) :: attra

      stream => ncout%ncp%xs
      stvar  => ncout%svp%xv
      attc%aname = 'title'
      attc%theval = 'ICTP Regional Climatic model V5'
      call add_attribute(stream,attc)
      attc%aname = 'institution'
      attc%theval = 'ICTP'
      call add_attribute(stream,attc)
      attc%aname = 'source'
      attc%theval = 'RegCM Model output file'
      call add_attribute(stream,attc)
      attc%aname = 'executable_date'
#ifdef NAGFOR
      attc%theval = '1900-01-01'
#else
      attc%theval = __DATE__
#endif
      call add_attribute(stream,attc)
      attc%aname = 'Conventions'
      attc%theval = 'CF-1.10'
      call add_attribute(stream,attc)
      attc%aname = 'references'
      attc%theval = 'https://github.com/ICTP/RegCM'
      call add_attribute(stream,attc)
      attc%aname = 'model_revision'
      attc%theval = GIT_VER
      call add_attribute(stream,attc)
      call date_and_time(values=tvals)
      write(history,'(i0.4,a,i0.2,a,i0.2,a,i0.2,a,i0.2,a,i0.2,a)') &
        tvals(1), '-', tvals(2), '-', tvals(3), ' ',          &
        tvals(5), ':', tvals(6), ':', tvals(7),                &
        ' : Created by RegCM '//trim(stream%progname)//' program'
      attc%aname = 'history'
      attc%theval = history
      call add_attribute(stream,attc)
      attc%aname = 'experiment'
      attc%theval = domname
      call add_attribute(stream,attc)
      attc%aname = 'projection'
      attc%theval = iproj
      call add_attribute(stream,attc)
      if ( stream%l_subgrid ) then
        attr%aname = 'grid_size_in_meters'
        attr%theval = (ds*d_1000)/real(nsg,rkx)
        call add_attribute(stream,attr)
        attc%aname = 'model_subgrid'
        attc%theval = 'Yes'
        call add_attribute(stream,attc)
      else
        attr%aname = 'grid_size_in_meters'
        attr%theval = ds*d_1000
        call add_attribute(stream,attr)
      end if
      attr%aname = 'latitude_of_projection_origin'
      attr%theval = clat
      call add_attribute(stream,attr)
      attr%aname = 'longitude_of_projection_origin'
      attr%theval = clon
      call add_attribute(stream,attr)
      attra%aname = 'index_of_projection_origin'
      attra%theval(1) = cntrj
      attra%theval(2) = cntri
      attra%numval = 2
      call add_attribute(stream,attra)
      if ( iproj == 'ROTMER' .or. iproj == 'ROTLLR' ) then
        attr%aname = 'grid_north_pole_latitude'
        attr%theval = plat
        call add_attribute(stream,attr)
        attr%aname = 'grid_north_pole_longitude'
        attr%theval = plon
        call add_attribute(stream,attr)
      else if ( iproj == 'LAMCON' ) then
        attra%aname = 'standard_parallel'
        attra%theval(1) = truelatl
        attra%theval(2) = truelath
        attra%numval = 2
        call add_attribute(stream,attra)
      end if
      attr%aname = 'grid_factor'
      attr%theval = xcone
      call add_attribute(stream,attr)
      if ( iproj /= 'ROTLLR' ) then
        stvar%jx_var%vname = 'jx'
        stvar%jx_var%vunit = 'm'
        stvar%jx_var%long_name = 'x-coordinate in Cartesian system'
        stvar%jx_var%standard_name = 'projection_x_coordinate'
        stvar%jx_var%axis = 'x'
        stvar%iy_var%vname = 'iy'
        stvar%iy_var%vunit = 'm'
        stvar%iy_var%long_name = 'y-coordinate in Cartesian system'
        stvar%iy_var%standard_name = 'projection_y_coordinate'
        stvar%iy_var%axis = 'y'
      else
        stvar%jx_var%vname = 'rlon'
        stvar%jx_var%vunit = 'degrees'
        stvar%jx_var%long_name = 'longitude in rotated pole grid'
        stvar%jx_var%standard_name = 'grid_longitude'
        stvar%jx_var%axis = 'x'
        stvar%iy_var%vname = 'rlat'
        stvar%iy_var%vunit = 'degrees'
        stvar%iy_var%long_name = 'latitude in rotated pole grid'
        stvar%iy_var%standard_name = 'grid_latitude'
        stvar%iy_var%axis = 'y'
      end if
      if ( stream%l_plev ) then
        stvar%sigma_var%vname = 'plev'
        stvar%sigma_var%vunit = 'Pa'
        stvar%sigma_var%long_name = "Pressure"
        stvar%sigma_var%standard_name = 'atmosphere_pressure_coordinate'
        stvar%sigma_var%axis = 'z'
      else
        stvar%sigma_var%vname = 'kz'
        stvar%sigma_var%vunit = '1'
        if ( stream%l_full_sigma ) then
          stvar%sigma_var%long_name = "sigma at layer interfaces"
        else
          stvar%sigma_var%long_name = "sigma at layer midpoints"
        end if
        if ( idynamic < 3 ) then
          stvar%sigma_var%standard_name = 'atmosphere_sigma_coordinate'
        else
          stvar%sigma_var%standard_name = 'atmosphere_hybrid_height_coordinate'
        end if
        stvar%sigma_var%axis = 'z'
        if ( idynamic < 3 ) then
          stvar%ptop_var%vname = 'ptop'
          stvar%ptop_var%vunit = 'hPa'
          stvar%ptop_var%long_name = "Pressure at model top"
          stvar%ptop_var%standard_name = 'air_pressure'
          call outstream_addvar(ncout,stvar%ptop_var)
        else
          stvar%ak_var%vname = 'a'
          stvar%ak_var%vunit = 'm'
          stvar%ak_var%axis = 'z'
          stvar%ak_var%standard_name = "atmosphere_hybrid_height_coordinate"
          stvar%ak_var%long_name = "vertical coordinate formula term a(k)"
          call outstream_addvar(ncout,stvar%ak_var)
          stvar%bk_var%vname = 'b'
          stvar%bk_var%vunit = '1'
          stvar%bk_var%axis = 'z'
          stvar%bk_var%standard_name = "atmosphere_hybrid_height_coordinate"
          stvar%bk_var%long_name = "vertical coordinate formula term b(k)"
          call outstream_addvar(ncout,stvar%bk_var)
        end if
      end if
      call outstream_addvar(ncout,stvar%jx_var)
      call outstream_addvar(ncout,stvar%iy_var)
      call outstream_addvar(ncout,stvar%sigma_var)
      attc%aname = 'axis'
      attc%theval = 'X'
      call add_attribute(stream,attc,stvar%jx_var%id,stvar%jx_var%vname)
      attc%theval = 'Y'
      call add_attribute(stream,attc,stvar%iy_var%id,stvar%iy_var%vname)
      attc%theval = 'Z'
      call add_attribute(stream,attc,stvar%sigma_var%id,stvar%sigma_var%vname)
      attc%aname = 'CoordinateAxisType'
      attc%theval = 'GeoX'
      call add_attribute(stream,attc,stvar%jx_var%id,stvar%jx_var%vname)
      attc%aname = 'CoordinateAxisType'
      attc%theval = 'GeoY'
      call add_attribute(stream,attc,stvar%iy_var%id,stvar%iy_var%vname)
      attc%aname = 'positive'
      attc%theval = 'down'
      call add_attribute(stream,attc,stvar%sigma_var%id,stvar%sigma_var%vname)
      if ( .not. stream%l_plev ) then
        if ( idynamic == 3 ) then
          attc%aname = 'formula'
          attc%theval = 'z(k,j,i) = a(k) + topo(j,i) * b(k)'
        else if ( idynamic == 2 ) then
          attc%aname = 'formula'
          attc%theval = 'p(n,k,j,i) = ptop + kz(k)*(p0(j,i)-ptop)+ppa(n,k,j,i)'
        else
          attc%aname = 'formula'
          attc%theval = 'p(n,k,j,i) = ptop + kz(k)*(ps(n,j,i)-ptop)'
        end if
        call add_attribute(stream,attc,stvar%sigma_var%id,stvar%sigma_var%vname)
      end if
      attc%aname = 'CoordinateAxisType'
      attc%theval = 'GeoZ'
      call add_attribute(stream,attc,stvar%sigma_var%id,stvar%sigma_var%vname)
      if ( idynamic == 3 ) then
        attr%aname = 'zita_factor_a0'
        attr%theval = mo_a0
        call add_attribute(stream,attr)
        attr%aname = 'zita_height_top'
        attr%theval = mo_ztop
        call add_attribute(stream,attr)
        attr%aname = 'zita_atmosphere_h'
        attr%theval = mo_h
        call add_attribute(stream,attr)
        atti%aname = 'zita_capped'
        atti%theval = merge(1,0,mo_lcap)
        call add_attribute(stream,atti)
      end if
      atti%aname = 'dynamical_core'
      atti%theval = idynamic
      call add_attribute(stream,atti)
    end subroutine add_common_global_params

    subroutine printerror
      implicit none
#ifdef PNETCDF
      write(stderr, *) nf90mpi_strerror(ncstat)
#else
      write(stderr,*) nf90_strerror(ncstat)
#endif
    end subroutine printerror

    pure elemental real(rk4) function bitshave_15(x) result(y)
      implicit none
      real(rk4), intent(in) :: x
      integer(ik4), parameter :: mask = -256
      y = transfer(iand(transfer(x,0_ik4),mask),1.0_rk4)
    end function bitshave_15

end module mod_ncstream

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
