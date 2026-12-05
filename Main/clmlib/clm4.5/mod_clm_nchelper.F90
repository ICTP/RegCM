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

module mod_clm_nchelper

  use netcdf
  use mod_realkinds, only : rk4, rk8
  use mod_intkinds, only : ik4
  use mod_stdio, only : stderr
  use mod_memutil, only : getmem, relmem
  use mod_message, only : die, fatal
  use mod_mppparam, only : iocpu
  use mod_dynparam, only : iomode, iout1, iout2, jout1, jout2, myid, &
    ncfilter, ncfilter_nparams, ncfilter_params, niout, njout, nsg
  use mod_runparams, only : lsync
  use mod_runparams, only : do_parallel_netcdf_in
  use mod_clm_decomp, only : gcomm_pft, numg, processor_type, procinfo, &
    subgrid_type
  use mod_clm_varcon, only : ispval, rspval, spval
#ifdef ASYNC_NETCDF
  use mod_async_netcdf, only : async_netcdf_put_var, &
                                async_netcdf_put_var_device, &
                                async_netcdf_sync, async_netcdf_wait_all
#endif
  use mpi_f08

  implicit none

  private

  save

  integer(ik4), parameter :: clm_maxdims = 64
  integer(ik4), parameter :: clm_maxvars = 1024

  type clm_filetype
    integer(ik4) :: ncid = -1
    character(len=256) :: fname
    integer(ik4) :: idimlast = 0
    integer(ik4) :: ivarlast = 0
    integer(ik4), dimension(clm_maxdims) :: dimids
    integer(ik4), dimension(clm_maxdims) :: dimhash
    character(len=32), dimension(clm_maxdims) :: dimname
    integer(ik4), dimension(clm_maxvars) :: varids
    integer(ik4), dimension(clm_maxvars) :: varhash
    character(len=32), dimension(clm_maxvars) :: varname
    integer(ik4), dimension(:,:), pointer, contiguous :: i4buf => null()
    real(rk4), dimension(:,:), pointer, contiguous :: r4buf => null()
    real(rk8), dimension(:,:), pointer, contiguous :: r8buf => null()
  end type clm_filetype

  integer(ik4), public, parameter :: clmvar_text    = 1
  integer(ik4), public, parameter :: clmvar_logical = 2
  integer(ik4), public, parameter :: clmvar_integer = 3
  integer(ik4), public, parameter :: clmvar_real    = 4
  integer(ik4), public, parameter :: clmvar_double  = 5

  integer(ik4), public, parameter :: clmvar_unlim   = -1
  integer(ik4), public, parameter :: clm_readwrite  = 255

  interface assignment(=)
    module procedure copy_filetype
  end interface assignment(=)

  public :: clm_filetype

  public :: clm_createfile
  public :: clm_openfile
  public :: clm_closefile
  public :: clm_enddef
  public :: clm_checkncerr
  public :: clm_syncfile

  public :: clm_inqdim
  public :: clm_check_dim
  public :: clm_check_dims
  public :: clm_check_var
  public :: clm_check_dimlen

  public :: clm_adddim
  public :: clm_addatt
  public :: clm_addvar

  public :: clm_readvar
  public :: clm_writevar
#ifdef ASYNC_NETCDF
  public :: clm_set_async_writes
#endif

  ! Arrays use device staging in GPU builds and host staging in CPU builds.
  ! CPU-produced array values can override this with host_source=.true.
#ifdef OPENACC
  logical, parameter :: clm_default_host_source = .false.
#else
  logical, parameter :: clm_default_host_source = .true.
#endif

  integer(ik4) :: incstat = nf90_noerr
#ifdef ASYNC_NETCDF
  logical :: clm_queue_writes = .false.
#endif

  integer(ik4), dimension(clm_maxdims) :: usedims
  integer(ik4), dimension(4) :: istart
  integer(ik4), dimension(4) :: icount

  interface clm_addatt
    module procedure clm_addatt_text
    module procedure clm_addatt_integer
    module procedure clm_addatt_single
    module procedure clm_addatt_double
  end interface clm_addatt

  interface clm_readvar
    module procedure clm_readvar_text_0d
    module procedure clm_readvar_text_1d
    module procedure clm_readvar_logical_0d
    module procedure clm_readvar_logical_1d
    module procedure clm_readvar_logical_2d
    module procedure clm_readvar_logical_3d
    module procedure clm_readvar_logical_4d
    module procedure clm_readvar_integer_0d
    module procedure clm_readvar_integer_1d
    module procedure clm_readvar_integer_2d
    module procedure clm_readvar_integer_3d
    module procedure clm_readvar_integer_4d
    module procedure clm_readvar_real4_0d
    module procedure clm_readvar_real4_1d
    module procedure clm_readvar_real4_2d
    module procedure clm_readvar_real4_3d
    module procedure clm_readvar_real4_4d
    module procedure clm_readvar_real8_0d
    module procedure clm_readvar_real8_1d
    module procedure clm_readvar_real8_2d
    module procedure clm_readvar_real8_3d
    module procedure clm_readvar_real8_4d
    module procedure clm_readrec_text_0d
    module procedure clm_readrec_logical_0d
    module procedure clm_readrec_logical_1d
    module procedure clm_readrec_logical_2d
    module procedure clm_readrec_logical_3d
    module procedure clm_readrec_integer_0d
    module procedure clm_readrec_integer_1d
    module procedure clm_readrec_integer_2d
    module procedure clm_readrec_integer_3d
    module procedure clm_readrec_real4_0d
    module procedure clm_readrec_real4_1d
    module procedure clm_readrec_real4_2d
    module procedure clm_readrec_real4_3d
    module procedure clm_readrec_real8_0d
    module procedure clm_readrec_real8_1d
    module procedure clm_readrec_real8_2d
    module procedure clm_readrec_real8_3d
    module procedure clm_readvar_logical_1d_par_sg
    module procedure clm_readvar_logical_2d_par_sg
    module procedure clm_readvar_logical_3d_par_sg
    module procedure clm_readvar_logical_4d_par_sg
    module procedure clm_readvar_integer_1d_par_sg
    module procedure clm_readvar_integer_2d_par_sg
    module procedure clm_readvar_integer_3d_par_sg
    module procedure clm_readvar_integer_4d_par_sg
    module procedure clm_readvar_real4_1d_par_sg
    module procedure clm_readvar_real4_2d_par_sg
    module procedure clm_readvar_real4_3d_par_sg
    module procedure clm_readvar_real4_4d_par_sg
    module procedure clm_readvar_real8_1d_par_sg
    module procedure clm_readvar_real8_2d_par_sg
    module procedure clm_readvar_real8_3d_par_sg
    module procedure clm_readvar_real8_4d_par_sg
    module procedure clm_readrec_logical_1d_par_sg
    module procedure clm_readrec_logical_2d_par_sg
    module procedure clm_readrec_logical_3d_par_sg
    module procedure clm_readrec_integer_1d_par_sg
    module procedure clm_readrec_integer_2d_par_sg
    module procedure clm_readrec_integer_3d_par_sg
    module procedure clm_readrec_real4_1d_par_sg
    module procedure clm_readrec_real4_2d_par_sg
    module procedure clm_readrec_real4_3d_par_sg
    module procedure clm_readrec_real8_1d_par_sg
    module procedure clm_readrec_real8_2d_par_sg
    module procedure clm_readrec_real8_3d_par_sg
  end interface clm_readvar

  interface clm_writevar
    module procedure clm_writevar_text_0d
    module procedure clm_writevar_text_1d
    module procedure clm_writevar_logical_0d
    module procedure clm_writevar_logical_1d
    module procedure clm_writevar_logical_2d
    module procedure clm_writevar_logical_3d
    module procedure clm_writevar_logical_4d
    module procedure clm_writevar_integer_0d
    module procedure clm_writevar_integer_1d
    module procedure clm_writevar_integer_2d
    module procedure clm_writevar_integer_3d
    module procedure clm_writevar_integer_4d
    module procedure clm_writevar_real4_0d
    module procedure clm_writevar_real4_1d
    module procedure clm_writevar_real4_2d
    module procedure clm_writevar_real4_3d
    module procedure clm_writevar_real4_4d
    module procedure clm_writevar_real8_0d
    module procedure clm_writevar_real8_1d
    module procedure clm_writevar_real8_2d
    module procedure clm_writevar_real8_3d
    module procedure clm_writevar_real8_4d
    module procedure clm_writerec_logical_0d
    module procedure clm_writerec_logical_1d
    module procedure clm_writerec_logical_2d
    module procedure clm_writerec_logical_3d
    module procedure clm_writerec_integer_0d
    module procedure clm_writerec_integer_1d
    module procedure clm_writerec_integer_2d
    module procedure clm_writerec_integer_3d
    module procedure clm_writerec_real4_0d
    module procedure clm_writerec_real4_1d
    module procedure clm_writerec_real4_2d
    module procedure clm_writerec_real4_3d
    module procedure clm_writerec_real8_0d
    module procedure clm_writerec_real8_1d
    module procedure clm_writerec_real8_2d
    module procedure clm_writerec_real8_3d
    module procedure clm_writevar_logical_1d_par_sg
    module procedure clm_writevar_logical_2d_par_sg
    module procedure clm_writevar_logical_3d_par_sg
    module procedure clm_writevar_logical_4d_par_sg
    module procedure clm_writevar_integer_1d_par_sg
    module procedure clm_writevar_integer_2d_par_sg
    module procedure clm_writevar_integer_3d_par_sg
    module procedure clm_writevar_integer_4d_par_sg
    module procedure clm_writevar_real4_1d_par_sg
    module procedure clm_writevar_real4_2d_par_sg
    module procedure clm_writevar_real4_3d_par_sg
    module procedure clm_writevar_real4_4d_par_sg
    module procedure clm_writevar_real8_1d_par_sg
    module procedure clm_writevar_real8_2d_par_sg
    module procedure clm_writevar_real8_3d_par_sg
    module procedure clm_writevar_real8_4d_par_sg
    module procedure clm_writerec_logical_1d_par_sg
    module procedure clm_writerec_logical_2d_par_sg
    module procedure clm_writerec_logical_3d_par_sg
    module procedure clm_writerec_integer_1d_par_sg
    module procedure clm_writerec_integer_2d_par_sg
    module procedure clm_writerec_integer_3d_par_sg
    module procedure clm_writerec_real4_1d_par_sg
    module procedure clm_writerec_real4_2d_par_sg
    module procedure clm_writerec_real4_3d_par_sg
    module procedure clm_writerec_real8_1d_par_sg
    module procedure clm_writerec_real8_2d_par_sg
    module procedure clm_writerec_real8_3d_par_sg
    module procedure clm_writevar_logical_2d_par_gg
    module procedure clm_writevar_logical_3d_par_gg
    module procedure clm_writevar_logical_4d_par_gg
    module procedure clm_writevar_integer_2d_par_gg
    module procedure clm_writevar_integer_3d_par_gg
    module procedure clm_writevar_integer_4d_par_gg
    module procedure clm_writevar_real4_2d_par_gg
    module procedure clm_writevar_real4_3d_par_gg
    module procedure clm_writevar_real4_4d_par_gg
    module procedure clm_writevar_real8_2d_par_gg
    module procedure clm_writevar_real8_3d_par_gg
    module procedure clm_writevar_real8_4d_par_gg
    module procedure clm_writerec_logical_2d_par_gg
    module procedure clm_writerec_logical_3d_par_gg
    module procedure clm_writerec_integer_2d_par_gg
    module procedure clm_writerec_integer_3d_par_gg
    module procedure clm_writerec_real4_2d_par_gg
    module procedure clm_writerec_real4_3d_par_gg
    module procedure clm_writerec_real8_2d_par_gg
    module procedure clm_writerec_real8_3d_par_gg
  end interface clm_writevar

  interface clm_put_var
    module procedure clm_put_i4_0d
    module procedure clm_put_i4_1d
    module procedure clm_put_i4_2d
    module procedure clm_put_i4_3d
    module procedure clm_put_i4_4d
    module procedure clm_put_r4_0d
    module procedure clm_put_r4_1d
    module procedure clm_put_r4_2d
    module procedure clm_put_r4_3d
    module procedure clm_put_r4_4d
    module procedure clm_put_r8_0d
    module procedure clm_put_r8_1d
    module procedure clm_put_r8_2d
    module procedure clm_put_r8_3d
    module procedure clm_put_r8_4d
  end interface clm_put_var

  contains

#ifdef ASYNC_NETCDF
  subroutine clm_set_async_writes(enabled)
    logical, intent(in) :: enabled
    clm_queue_writes = enabled
  end subroutine clm_set_async_writes

  ! Host-only inputs and device buffers use distinct staging paths.
  integer(ik4) function clm_enqueue_i4(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    integer(ik4), contiguous, intent(in) :: values(:)
    integer(ik4), intent(in), optional :: start(:), count(:)
    logical, intent(in) :: host_source

    if ( host_source ) then
      clm_enqueue_i4 = async_netcdf_put_var(ncid,varid,values,start,count)
    else
      clm_enqueue_i4 = async_netcdf_put_var_device(ncid,varid,values,start,count)
    end if
  end function clm_enqueue_i4

  integer(ik4) function clm_enqueue_r4(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    real(rk4), contiguous, intent(in) :: values(:)
    integer(ik4), intent(in), optional :: start(:), count(:)
    logical, intent(in) :: host_source

    if ( host_source ) then
      clm_enqueue_r4 = async_netcdf_put_var(ncid,varid,values,start,count)
    else
      clm_enqueue_r4 = async_netcdf_put_var_device(ncid,varid,values,start,count)
    end if
  end function clm_enqueue_r4

  integer(ik4) function clm_enqueue_r8(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    real(rk8), contiguous, intent(in) :: values(:)
    integer(ik4), intent(in), optional :: start(:), count(:)
    logical, intent(in) :: host_source

    if ( host_source ) then
      clm_enqueue_r8 = async_netcdf_put_var(ncid,varid,values,start,count)
    else
      clm_enqueue_r8 = async_netcdf_put_var_device(ncid,varid,values,start,count)
    end if
  end function clm_enqueue_r8
#endif

  ! NetCDF reads host memory on the synchronous path. Only device-source
  ! arrays need updates here; queued writes stage their source before returning.
  ! Scalars always use the host API.
  integer(ik4) function clm_put_i4_0d(ncid,varid,values,start,count)
    integer(ik4), intent(in) :: ncid, varid
    integer(ik4), intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      clm_put_i4_0d = async_netcdf_put_var(ncid,varid,values,start,count)
      return
    end if
#endif
    if ( present(start) .or. present(count) ) then
      clm_put_i4_0d = nf90_put_var(ncid,varid,[values],start,count)
    else
      clm_put_i4_0d = nf90_put_var(ncid,varid,values)
    end if
  end function clm_put_i4_0d

  integer(ik4) function clm_put_i4_1d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    integer(ik4), dimension(:), contiguous, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      clm_put_i4_1d = clm_enqueue_i4(ncid,varid,values,start,count,use_host)
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_i4_1d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_i4_1d

  integer(ik4) function clm_put_i4_2d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    integer(ik4), dimension(:,:), contiguous, target, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host
#ifdef ASYNC_NETCDF
    integer(ik4), pointer, contiguous :: flat(:)
#endif

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      flat(1:size(values)) => values
      if ( present(start) ) then
        if ( present(count) ) then
          clm_put_i4_2d = clm_enqueue_i4(ncid,varid,flat,start,count,use_host)
        else
          clm_put_i4_2d = clm_enqueue_i4(ncid,varid,flat, &
            start,shape(values),use_host)
        end if
      else
        clm_put_i4_2d = clm_enqueue_i4(ncid,varid,flat, &
          [1,1],shape(values),use_host)
      end if
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_i4_2d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_i4_2d

  integer(ik4) function clm_put_i4_3d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    integer(ik4), dimension(:,:,:), contiguous, target, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host
#ifdef ASYNC_NETCDF
    integer(ik4), pointer, contiguous :: flat(:)
#endif

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      flat(1:size(values)) => values
      if ( present(start) ) then
        if ( present(count) ) then
          clm_put_i4_3d = clm_enqueue_i4(ncid,varid,flat,start,count,use_host)
        else
          clm_put_i4_3d = clm_enqueue_i4(ncid,varid,flat, &
            start,shape(values),use_host)
        end if
      else
        clm_put_i4_3d = clm_enqueue_i4(ncid,varid,flat, &
          [1,1,1],shape(values),use_host)
      end if
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_i4_3d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_i4_3d

  integer(ik4) function clm_put_i4_4d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    integer(ik4), dimension(:,:,:,:), contiguous, target, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host
#ifdef ASYNC_NETCDF
    integer(ik4), pointer, contiguous :: flat(:)
#endif

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      flat(1:size(values)) => values
      if ( present(start) ) then
        if ( present(count) ) then
          clm_put_i4_4d = clm_enqueue_i4(ncid,varid,flat,start,count,use_host)
        else
          clm_put_i4_4d = clm_enqueue_i4(ncid,varid,flat, &
            start,shape(values),use_host)
        end if
      else
        clm_put_i4_4d = clm_enqueue_i4(ncid,varid,flat, &
          [1,1,1,1],shape(values),use_host)
      end if
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_i4_4d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_i4_4d

  integer(ik4) function clm_put_r4_0d(ncid,varid,values,start,count)
    integer(ik4), intent(in) :: ncid, varid
    real(rk4), intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      clm_put_r4_0d = async_netcdf_put_var(ncid,varid,values,start,count)
      return
    end if
#endif
    if ( present(start) .or. present(count) ) then
      clm_put_r4_0d = nf90_put_var(ncid,varid,[values],start,count)
    else
      clm_put_r4_0d = nf90_put_var(ncid,varid,values)
    end if
  end function clm_put_r4_0d

  integer(ik4) function clm_put_r4_1d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    real(rk4), dimension(:), contiguous, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      clm_put_r4_1d = clm_enqueue_r4(ncid,varid,values,start,count,use_host)
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_r4_1d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_r4_1d

  integer(ik4) function clm_put_r4_2d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    real(rk4), dimension(:,:), contiguous, target, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host
#ifdef ASYNC_NETCDF
    real(rk4), pointer, contiguous :: flat(:)
#endif

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      flat(1:size(values)) => values
      if ( present(start) ) then
        if ( present(count) ) then
          clm_put_r4_2d = clm_enqueue_r4(ncid,varid,flat,start,count,use_host)
        else
          clm_put_r4_2d = clm_enqueue_r4(ncid,varid,flat, &
            start,shape(values),use_host)
        end if
      else
        clm_put_r4_2d = clm_enqueue_r4(ncid,varid,flat, &
          [1,1],shape(values),use_host)
      end if
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_r4_2d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_r4_2d

  integer(ik4) function clm_put_r4_3d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    real(rk4), dimension(:,:,:), contiguous, target, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host
#ifdef ASYNC_NETCDF
    real(rk4), pointer, contiguous :: flat(:)
#endif

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      flat(1:size(values)) => values
      if ( present(start) ) then
        if ( present(count) ) then
          clm_put_r4_3d = clm_enqueue_r4(ncid,varid,flat,start,count,use_host)
        else
          clm_put_r4_3d = clm_enqueue_r4(ncid,varid,flat, &
            start,shape(values),use_host)
        end if
      else
        clm_put_r4_3d = clm_enqueue_r4(ncid,varid,flat, &
          [1,1,1],shape(values),use_host)
      end if
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_r4_3d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_r4_3d

  integer(ik4) function clm_put_r4_4d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    real(rk4), dimension(:,:,:,:), contiguous, target, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host
#ifdef ASYNC_NETCDF
    real(rk4), pointer, contiguous :: flat(:)
#endif

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      flat(1:size(values)) => values
      if ( present(start) ) then
        if ( present(count) ) then
          clm_put_r4_4d = clm_enqueue_r4(ncid,varid,flat,start,count,use_host)
        else
          clm_put_r4_4d = clm_enqueue_r4(ncid,varid,flat, &
            start,shape(values),use_host)
        end if
      else
        clm_put_r4_4d = clm_enqueue_r4(ncid,varid,flat, &
          [1,1,1,1],shape(values),use_host)
      end if
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_r4_4d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_r4_4d

  integer(ik4) function clm_put_r8_0d(ncid,varid,values,start,count)
    integer(ik4), intent(in) :: ncid, varid
    real(rk8), intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      clm_put_r8_0d = async_netcdf_put_var(ncid,varid,values,start,count)
      return
    end if
#endif
    if ( present(start) .or. present(count) ) then
      clm_put_r8_0d = nf90_put_var(ncid,varid,[values],start,count)
    else
      clm_put_r8_0d = nf90_put_var(ncid,varid,values)
    end if
  end function clm_put_r8_0d

  integer(ik4) function clm_put_r8_1d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    real(rk8), dimension(:), contiguous, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      clm_put_r8_1d = clm_enqueue_r8(ncid,varid,values,start,count,use_host)
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_r8_1d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_r8_1d

  integer(ik4) function clm_put_r8_2d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    real(rk8), dimension(:,:), contiguous, target, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host
#ifdef ASYNC_NETCDF
    real(rk8), pointer, contiguous :: flat(:)
#endif

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      flat(1:size(values)) => values
      if ( present(start) ) then
        if ( present(count) ) then
          clm_put_r8_2d = clm_enqueue_r8(ncid,varid,flat,start,count,use_host)
        else
          clm_put_r8_2d = clm_enqueue_r8(ncid,varid,flat, &
            start,shape(values),use_host)
        end if
      else
        clm_put_r8_2d = clm_enqueue_r8(ncid,varid,flat, &
          [1,1],shape(values),use_host)
      end if
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_r8_2d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_r8_2d

  integer(ik4) function clm_put_r8_3d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    real(rk8), dimension(:,:,:), contiguous, target, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host
#ifdef ASYNC_NETCDF
    real(rk8), pointer, contiguous :: flat(:)
#endif

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      flat(1:size(values)) => values
      if ( present(start) ) then
        if ( present(count) ) then
          clm_put_r8_3d = clm_enqueue_r8(ncid,varid,flat,start,count,use_host)
        else
          clm_put_r8_3d = clm_enqueue_r8(ncid,varid,flat, &
            start,shape(values),use_host)
        end if
      else
        clm_put_r8_3d = clm_enqueue_r8(ncid,varid,flat, &
          [1,1,1],shape(values),use_host)
      end if
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_r8_3d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_r8_3d

  integer(ik4) function clm_put_r8_4d(ncid,varid,values,start,count,host_source)
    integer(ik4), intent(in) :: ncid, varid
    real(rk8), dimension(:,:,:,:), contiguous, target, intent(in) :: values
    integer(ik4), dimension(:), intent(in), optional :: start, count
    logical, intent(in), optional :: host_source
    logical :: use_host
#ifdef ASYNC_NETCDF
    real(rk8), pointer, contiguous :: flat(:)
#endif

    use_host = clm_default_host_source
    if ( present(host_source) ) use_host = host_source
#ifdef ASYNC_NETCDF
    if ( clm_queue_writes ) then
      flat(1:size(values)) => values
      if ( present(start) ) then
        if ( present(count) ) then
          clm_put_r8_4d = clm_enqueue_r8(ncid,varid,flat,start,count,use_host)
        else
          clm_put_r8_4d = clm_enqueue_r8(ncid,varid,flat, &
            start,shape(values),use_host)
        end if
      else
        clm_put_r8_4d = clm_enqueue_r8(ncid,varid,flat, &
          [1,1,1,1],shape(values),use_host)
      end if
      return
    end if
#endif
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update host(values)
    end if
#endif
    clm_put_r8_4d = nf90_put_var(ncid,varid,values,start,count)
#ifdef OPENACC
    if ( .not. use_host ) then
      !$acc update device(values)
    end if
#endif
  end function clm_put_r8_4d

!
  subroutine clm_createfile(fname,ncid)
    implicit none
    character(len=*), intent(in) :: fname
    type(clm_filetype), intent(out) :: ncid
    integer(ik4) :: clm_iomode, iofmod

#ifdef PNETCDF
    clm_iomode = ior(nf90_clobber, nf90_64bit_data)
#else
    clm_iomode = iomode
#endif

    if ( myid /= iocpu ) return
#ifdef ASYNC_NETCDF
    ! The preceding history writes may still be running on the worker.
    incstat = async_netcdf_wait_all()
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error waiting for queued NetCDF writes before create')
#endif
    incstat = nf90_create(fname, clm_iomode, ncid%ncid)
    call clm_checkncerr(__FILE__,__LINE__, &
                    'Error creating NetCDF output '//trim(fname))
    ncid%fname = fname
    call getmem(ncid%i4buf,jout1,jout2,iout1,iout2,'clm_createfile')
    call getmem(ncid%r4buf,jout1,jout2,iout1,iout2,'clm_createfile')
    call getmem(ncid%r8buf,jout1,jout2,iout1,iout2,'clm_createfile')

    incstat = nf90_set_fill(ncid%ncid, nf90_nofill, iofmod)
    call clm_checkncerr(__FILE__,__LINE__, &
                    'Error setting fill mode on NetCDF output '//trim(fname))

    incstat = nf90_put_att(ncid%ncid,nf90_global,'regcm_subgrid',nsg)
    call clm_checkncerr(__FILE__,__LINE__, &
                    'Error writing to output '//trim(fname))

    ncid%dimhash = huge(1)
    ncid%varhash = huge(1)
    ncid%idimlast = 0
    ncid%ivarlast = 0
  end subroutine clm_createfile

  subroutine clm_openfile(fname,ncid,mode)
    implicit none
    character(len=*), intent(in) :: fname
    type(clm_filetype), intent(out) :: ncid
    integer(ik4), intent(in), optional :: mode
    integer(ik4) :: nDimensions, nVariable
    integer(ik4) :: id, iv
    character(len=64) :: varname, dimname
    if ( present(mode) ) then
      if ( mode == clm_readwrite ) then
        if ( myid /= iocpu ) return
        if ( ncid%ncid /= -1 ) then
          call clm_closefile(ncid)
        end if
        incstat = nf90_open(fname, nf90_write, ncid%ncid)
        call clm_checkncerr(__FILE__,__LINE__, &
                    'Error open NetCDF '//trim(fname)//' in read/write')
        call getmem(ncid%i4buf,jout1,jout2,iout1,iout2,'clm_openfile')
        call getmem(ncid%r4buf,jout1,jout2,iout1,iout2,'clm_openfile')
        call getmem(ncid%r8buf,jout1,jout2,iout1,iout2,'clm_openfile')
        ! Fill variable list...
        incstat = nf90_inquire(ncid%ncid, nDimensions, nVariable)
        call clm_checkncerr(__FILE__,__LINE__, &
                        'Error inquire NetCDF '//trim(fname))
        ncid%idimlast = 0
        do id = 1, nDimensions
          incstat = nf90_inquire_dimension(ncid%ncid, id, dimname)
          call clm_checkncerr(__FILE__,__LINE__, &
                          'Error inquire NetCDF '//trim(fname))
          ncid%idimlast = ncid%idimlast + 1
          call add_dimhash(ncid,dimname)
        end do
        ncid%ivarlast = 0
        do iv = 1, nVariable
          incstat = nf90_inquire_variable(ncid%ncid, iv, varname)
          call clm_checkncerr(__FILE__,__LINE__, &
                        'Error inquire NetCDF '//trim(fname))
          ncid%ivarlast = ncid%ivarlast + 1
          ncid%varids(ncid%ivarlast) = iv
          call add_varhash(ncid,varname)
        end do
      else
        if ( .not. do_parallel_netcdf_in .and. myid /= iocpu ) return
        if ( ncid%ncid /= -1 ) then
          incstat = nf90_close(ncid%ncid)
          call clm_checkncerr(__FILE__,__LINE__, &
                      'Error close NetCDF '//trim(fname)//' in read')
        end if
        incstat = nf90_open(fname, nf90_nowrite, ncid%ncid)
        call clm_checkncerr(__FILE__,__LINE__, &
                    'Error open NetCDF '//trim(fname)//' in readwrite')
      end if
    else
      if ( .not. do_parallel_netcdf_in .and. myid /= iocpu ) return
      if ( ncid%ncid /= -1 ) then
        incstat = nf90_close(ncid%ncid)
        call clm_checkncerr(__FILE__,__LINE__, &
                    'Error close NetCDF '//trim(fname)//' in read')
      end if
      incstat = nf90_open(fname, nf90_nowrite, ncid%ncid)
      call clm_checkncerr(__FILE__,__LINE__, &
                  'Error open NetCDF '//trim(fname)//' in readwrite')
    end if
    ncid%fname = fname
  end subroutine clm_openfile

  subroutine clm_enddef(ncid)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    if ( myid /= iocpu ) return
    incstat =  nf90_enddef(ncid%ncid)
    call clm_checkncerr(__FILE__,__LINE__,'Error enddef NetCDF output')
  end subroutine clm_enddef

  subroutine clm_inqdim(ncid,dname,dlen)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: dname
    integer(ik4), intent(out) :: dlen
    integer(ik4) :: idimid, mpierr
    dlen = -1
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_dimid(ncid%ncid, dname, idimid)
      if ( incstat == nf90_noerr ) then
        incstat = nf90_inquire_dimension(ncid%ncid, idimid, len=dlen)
        call clm_checkncerr(__FILE__,__LINE__, &
          'Error read dimension '//dname//' in file '//trim(ncid%fname))
      end if
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(dlen,1,mpi_integer4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_inqdim

  subroutine clm_addatt_text(ncid,aname,aval,ivar,cvar)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: aname
    character(len=*), intent(in) :: aval
    integer(ik4), intent(in), optional :: ivar
    character(len=*), intent(in), optional :: cvar
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    if ( present(ivar) ) then
      incstat = nf90_put_att(ncid%ncid,ivar,aname,aval)
    else if ( present(cvar) ) then
      ivarid = searchvar(ncid,cvar)
      if ( ivarid > 0 ) then
        incstat = nf90_put_att(ncid%ncid,ivarid,aname,aval)
      else
        incstat = nf90_enotvar
      end if
    else
      incstat = nf90_put_att(ncid%ncid,nf90_global,aname,aval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
       'Error adding attribute '//aname//' in file '//trim(ncid%fname))
  end subroutine clm_addatt_text

  subroutine clm_addatt_integer(ncid,aname,aval,ivar,cvar)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: aname
    integer(ik4), intent(in) :: aval
    integer(ik4), intent(in), optional :: ivar
    character(len=*), intent(in), optional :: cvar
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    if ( present(ivar) ) then
      incstat = nf90_put_att(ncid%ncid,ivar,aname,aval)
    else if ( present(cvar) ) then
      ivarid = searchvar(ncid,cvar)
      if ( ivarid > 0 ) then
        incstat = nf90_put_att(ncid%ncid,ivarid,aname,aval)
      else
        incstat = nf90_enotvar
      end if
    else
      incstat = nf90_put_att(ncid%ncid,nf90_global,aname,aval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
       'Error adding attribute '//aname//' in file '//trim(ncid%fname))
  end subroutine clm_addatt_integer

  subroutine clm_addatt_single(ncid,aname,aval,ivar,cvar)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: aname
    real(rk4), intent(in) :: aval
    integer(ik4), intent(in), optional :: ivar
    character(len=*), intent(in), optional :: cvar
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    if ( present(ivar) ) then
      incstat = nf90_put_att(ncid%ncid,ivar,aname,aval)
    else if ( present(cvar) ) then
      ivarid = searchvar(ncid,cvar)
      if ( ivarid > 0 ) then
        incstat = nf90_put_att(ncid%ncid,ivarid,aname,aval)
      else
        incstat = nf90_enotvar
      end if
    else
      incstat = nf90_put_att(ncid%ncid,nf90_global,aname,aval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
       'Error adding attribute '//aname//' in file '//trim(ncid%fname))
  end subroutine clm_addatt_single

  subroutine clm_addatt_double(ncid,aname,aval,ivar,cvar)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: aname
    integer(rk8), intent(in) :: aval
    integer(ik4), intent(in), optional :: ivar
    character(len=*), intent(in), optional :: cvar
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    if ( present(ivar) ) then
      incstat = nf90_put_att(ncid%ncid,ivar,aname,aval)
    else if ( present(cvar) ) then
      ivarid = searchvar(ncid,cvar)
      if ( ivarid > 0 ) then
        incstat = nf90_put_att(ncid%ncid,ivarid,aname,aval)
      else
        incstat = nf90_enotvar
      end if
    else
      incstat = nf90_put_att(ncid%ncid,nf90_global,aname,aval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
       'Error adding attribute '//aname//' in file '//trim(ncid%fname))
  end subroutine clm_addatt_double

  logical function clm_check_dimlen(ncid,dname,ival)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: dname
    integer(ik4), intent(in) :: ival
    integer(ik4) :: idimid, dlen, mpierr
    clm_check_dimlen = .true.
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_dimid(ncid%ncid, dname, idimid)
      if ( incstat /= nf90_noerr ) clm_check_dimlen = .false.
      incstat = nf90_inquire_dimension(ncid%ncid, idimid, len=dlen)
      if ( incstat /= nf90_noerr ) clm_check_dimlen = .false.
      if ( dlen /= ival ) clm_check_dimlen = .false.
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(clm_check_dimlen,1,mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end function clm_check_dimlen

  subroutine clm_check_dims(ncid,ni,nj)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    integer(ik4), intent(out) :: ni, nj
    call clm_inqdim(ncid,'lon',ni)
    if ( ni < 0 ) then
      call clm_inqdim(ncid,'lsmlon',ni)
      if ( ni < 0 ) then
        call clm_inqdim(ncid,'ni',ni)
        if ( ni < 0 ) then
          call clm_inqdim(ncid,'gridcell',ni)
          if ( ni < 0 ) then
            call fatal(__FILE__,__LINE__,'Unknow X dimension in file')
          end if
          nj = 1
          return
        else
          call clm_inqdim(ncid,'nj',nj)
        end if
      else
        call clm_inqdim(ncid,'lsmlat',nj)
      end if
    else
      call clm_inqdim(ncid,'lat',nj)
    end if
  end subroutine clm_check_dims

  subroutine clm_adddim(ncid,dnam,nd)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: dnam
    integer(ik4), intent(in) :: nd
    integer(ik4) :: nval
    if ( myid /= iocpu ) return
    nval = nd
    if ( nd == clmvar_unlim ) nval = nf90_unlimited
    if ( searchdim(ncid,dnam) > 0 ) return ! Already here
    ncid%idimlast = ncid%idimlast + 1
    call add_dimhash(ncid,dnam)
    incstat = nf90_def_dim(ncid%ncid, dnam, nval, ncid%dimids(ncid%idimlast))
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error adding dimension '//dnam//' to file '//trim(ncid%fname))
  end subroutine clm_adddim

  subroutine clm_addvar(ctype,ncid,varname,cdims,long_name,units, &
                        cell_method,comment,flag_meanings,missing_value,  &
                        fill_value,flag_values,valid_range,switchdim)
    implicit none
    integer(ik4), intent(in) :: ctype
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: varname
    character(len=*), intent(in), optional, dimension(:) :: cdims
    character(len=*), intent(in), optional :: long_name
    character(len=*), intent(in), optional :: units
    character(len=*), intent(in), optional :: cell_method
    character(len=*), intent(in), optional :: comment
    character(len=*), intent(in), dimension(:), optional :: flag_meanings
    integer(ik4), intent(in), optional :: missing_value
    integer(ik4), intent(in), optional :: fill_value
    integer(ik4), intent(in), dimension(:), optional :: flag_values
    integer(ik4), intent(in), dimension(2), optional :: valid_range
    logical, optional, intent(in) :: switchdim
    integer(ik4) :: nd, i, varid
    character(len=256) :: str
    logical :: doswitch
    doswitch = .false.
    if ( present(switchdim) ) then
      if ( switchdim ) doswitch = .true.
    end if
    if ( myid /= iocpu ) return
    nd = 0
    if ( present(cdims) ) then
      nd = size(cdims)
      do i = 1, nd
        if ( doswitch ) then
          usedims(i) = searchdim(ncid,cdims(nd-i+1))
        else
          usedims(i) = searchdim(ncid,cdims(i))
        end if
      end do
      select case ( ctype )
        case ( clmvar_text )
          incstat = nf90_def_var(ncid%ncid,varname,nf90_char, &
            usedims(1:nd),varid)
        case ( clmvar_logical )
          incstat = nf90_def_var(ncid%ncid,varname,nf90_int4, &
            usedims(1:nd),varid)
        case ( clmvar_integer )
          incstat = nf90_def_var(ncid%ncid,varname,nf90_int4, &
            usedims(1:nd),varid)
        case ( clmvar_real )
          incstat = nf90_def_var(ncid%ncid,varname,nf90_real4, &
            usedims(1:nd),varid)
        case ( clmvar_double )
          incstat = nf90_def_var(ncid%ncid,varname,nf90_real8, &
            usedims(1:nd),varid)
      end select
    else
      select case ( ctype )
        case ( clmvar_text )
          incstat = nf90_def_var(ncid%ncid,varname,nf90_char,varid)
        case ( clmvar_logical )
          incstat = nf90_def_var(ncid%ncid,varname,nf90_int4,varid)
        case ( clmvar_integer )
          incstat = nf90_def_var(ncid%ncid,varname,nf90_int4,varid)
        case ( clmvar_real )
          incstat = nf90_def_var(ncid%ncid,varname,nf90_real4,varid)
        case ( clmvar_double )
          incstat = nf90_def_var(ncid%ncid,varname,nf90_real8,varid)
      end select
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error adding variable '//varname//' to file '//trim(ncid%fname))

    if ( present(long_name) ) then
      incstat = nf90_put_att(ncid%ncid, varid, 'long_name',long_name)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error long_name to '//varname//' to file '//trim(ncid%fname))
    end if
    if ( present(units) ) then
      incstat = nf90_put_att(ncid%ncid, varid, 'units', units)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error units to '//varname//' to file '//trim(ncid%fname))
    end if
    if ( present(fill_value) ) then
      select case ( ctype )
        case ( clmvar_text )
          incstat = nf90_put_att(ncid%ncid, varid, '_FillValue', ' ')
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error fill_value to '//varname//' to file '//trim(ncid%fname))
        case ( clmvar_integer )
          incstat = nf90_put_att(ncid%ncid, varid, '_FillValue', ispval)
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error fill_value to '//varname//' to file '//trim(ncid%fname))
        case ( clmvar_real )
          incstat = nf90_put_att(ncid%ncid, varid, '_FillValue', rspval)
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error fill_value to '//varname//' to file '//trim(ncid%fname))
        case ( clmvar_double )
          incstat = nf90_put_att(ncid%ncid, varid, '_FillValue', spval)
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error fill_value to '//varname//' to file '//trim(ncid%fname))
      end select
    end if
    if ( present(missing_value) ) then
      select case ( ctype )
        case ( clmvar_text )
          incstat = nf90_put_att(ncid%ncid, varid, 'missing_value', ' ')
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error missing_value to '//varname//' to file '//trim(ncid%fname))
        case ( clmvar_integer )
          incstat = nf90_put_att(ncid%ncid, varid, 'missing_value', ispval)
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error missing_value to '//varname//' to file '//trim(ncid%fname))
        case ( clmvar_real )
          incstat = nf90_put_att(ncid%ncid, varid, 'missing_value', rspval)
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error missing_value to '//varname//' to file '//trim(ncid%fname))
        case ( clmvar_double )
          incstat = nf90_put_att(ncid%ncid, varid, 'missing_value', spval)
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error missing_value to '//varname//' to file '//trim(ncid%fname))
      end select
    end if
    if ( present(comment) ) then
      incstat = nf90_put_att(ncid%ncid, varid, 'comment', comment)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error comment to '//varname//' to file '//trim(ncid%fname))
    end if
    if ( present(cell_method) ) then
      str = 'time: ' // trim(cell_method)
      incstat = nf90_put_att(ncid%ncid, varid, 'cell_method', trim(str))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error cell_method to '//varname//' to file '//trim(ncid%fname))
    end if
    if ( present(valid_range) ) then
      incstat = nf90_put_att(ncid%ncid, varid, 'valid_range', valid_range)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error valid_range to '//varname//' to file '//trim(ncid%fname))
    end if
    if ( present(flag_values) ) then
      incstat = nf90_put_att(ncid%ncid, varid, 'flag_values', flag_values)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error flag_values to '//varname//' to file '//trim(ncid%fname))
    end if
    if ( present(flag_meanings) ) then
      str = ' '
      do i = 1, size(flag_meanings)
        str = str//flag_meanings(i)
      end do
      incstat = nf90_put_att(ncid%ncid, varid, 'flag_meanings', trim(str))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error flag_meanings to '//varname//' to file '//trim(ncid%fname))
    end if
#if defined(NETCDF4_HDF5)
#if defined (NETCDF4_COMPRESS)
    if ( nd > 0 ) then
      incstat = nf90_def_var_filter(ncid%ncid,varid, &
                                    ncfilter,ncfilter_nparams,ncfilter_params)
      call clm_checkncerr(__FILE__,__LINE__, &
          'Error compress variable '//varname//' in file '//trim(ncid%fname))
    end if
#endif
#endif
    ncid%ivarlast = ncid%ivarlast + 1
    ncid%varids(ncid%ivarlast) = varid
    call add_varhash(ncid,varname)
  end subroutine clm_addvar

  logical function clm_check_dim(ncid,dname)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: dname
    integer(ik4) :: idimid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_dimid(ncid%ncid,dname,idimid)
      clm_check_dim = ( incstat == nf90_noerr )
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(clm_check_dim,1,mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end function clm_check_dim

  logical function clm_check_var(ncid,vname)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      clm_check_var = ( incstat == nf90_noerr )
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(clm_check_var,1,mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end function clm_check_var

  subroutine clm_closefile(ncid)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    if ( ncid%ncid < 0 ) return
    incstat = nf90_close(ncid%ncid)
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error closing file '//trim(ncid%fname))
    ncid%ncid = -1
    ncid%fname = ' '
    ncid%idimlast = -1
    ncid%ivarlast = -1
    if ( associated(ncid%i4buf) ) then
      call relmem(ncid%i4buf)
      call relmem(ncid%r4buf)
      call relmem(ncid%r8buf)
    end if
  end subroutine clm_closefile

  subroutine clm_checkncerr(filename,line,arg)
    implicit none
    integer(ik4), intent(in) :: line
    character(len=8) :: cline
    character(*), intent(in) :: filename, arg
    if ( incstat /= nf90_noerr ) then
      write (cline,'(i8)') line
      write (stderr,*) arg, ': ', nf90_strerror(incstat)
      write (stderr,*) 'File ',filename, ' line ',trim(cline)
      call die(filename,trim(cline)//':'//arg,incstat)
    end if
  end subroutine clm_checkncerr

  integer(ik4) function hash(text) result(hashed)
    implicit none
    character(len=*), intent(in) :: text
    !integer(ik4), parameter :: magic_numb = z'5d7a9f43'
    integer(ik4), parameter :: magic_numb = 1568317251
    integer(ik4) :: i, j
    hashed = 0
    do i = 1, len_trim(text)
      j = mod(i-1, 4) * 8
      hashed = ieor( hashed, ishft( ichar( text(i:i) ), j ) )
    end do
    hashed = abs( ieor( hashed, magic_numb ) )
    return
  end function hash

  subroutine add_dimhash(ncid,dname)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: dname
    ncid%dimhash(ncid%idimlast) = hash(dname)
    ncid%dimname(ncid%idimlast) = dname
  end subroutine add_dimhash

  integer(ik4) function searchdim(ncid,dname)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: dname
    integer(ik4) :: i, hashed
    hashed = hash(dname)
    searchdim = -1
    do i = 1, ncid%idimlast
      if ( ncid%dimhash(i) == hashed .and. &
           ncid%dimname(i) == &
             dname(1:min(len(dname),len(ncid%dimname(i)))) ) then
        searchdim = i
        return
      end if
    end do
  end function searchdim

  subroutine add_varhash(ncid,vname)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    ncid%varhash(ncid%ivarlast) = hash(vname)
    ncid%varname(ncid%ivarlast) = vname
  end subroutine add_varhash

  integer(ik4) function searchvar(ncid,vname)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4) :: i, hashed
    hashed = hash(vname)
    searchvar = -1
    do i = 1, ncid%ivarlast
      if ( ncid%varhash(i) == hashed .and. &
           ncid%varname(i) == &
             vname(1:min(len(vname),len(ncid%varname(i)))) ) then
        searchvar = i
        return
      end if
    end do
  end function searchvar

  subroutine clm_readvar_text_0d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    character(len=*), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,len(xval),mpi_character,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_text_0d

  subroutine clm_readvar_text_1d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    character(len=*), dimension(:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval)*len(xval), &
                     mpi_character,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_text_1d

  subroutine clm_readvar_logical_0d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4) :: rval
    logical, intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = (rval > 0)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,1,mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_logical_0d

  subroutine clm_readvar_logical_1d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:), intent(out) :: xval
    integer(ik4), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      allocate(rval(size(xval)))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = (rval > 0)
      deallocate(rval)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_logical_1d

  subroutine clm_readvar_logical_2d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:), intent(out) :: xval
    integer(ik4), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      allocate(rval(size(xval,1),size(xval,2)))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = (rval > 0)
      deallocate(rval)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_logical_2d

  subroutine clm_readvar_logical_3d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:), intent(out) :: xval
    integer(ik4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      allocate(rval(size(xval,1),size(xval,2),size(xval,3)))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = (rval > 0)
      deallocate(rval)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_logical_3d

  subroutine clm_readvar_logical_4d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:,:), intent(out) :: xval
    integer(ik4), dimension(:,:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      allocate(rval(size(xval,1),size(xval,2),size(xval,3),size(xval,4)))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = (rval > 0)
      deallocate(rval)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_logical_4d

  subroutine clm_readvar_integer_0d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,1,mpi_integer4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_integer_0d

  subroutine clm_readvar_integer_1d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_integer4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_integer_1d

  subroutine clm_readvar_integer_2d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_integer4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_integer_2d

  subroutine clm_readvar_integer_3d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_integer4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
       call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_integer_3d

  subroutine clm_readvar_integer_4d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:,:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_integer4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_integer_4d

  subroutine clm_readvar_real4_0d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,1,mpi_real4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_real4_0d

  subroutine clm_readvar_real4_1d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_real4_1d

  subroutine clm_readvar_real4_2d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_real4_2d

  subroutine clm_readvar_real4_3d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_real4_3d

  subroutine clm_readvar_real4_4d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:,:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_real4_4d

  subroutine clm_readvar_real8_0d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,1,mpi_real8,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_real8_0d

  subroutine clm_readvar_real8_1d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real8,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_real8_1d

  subroutine clm_readvar_real8_2d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real8,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_real8_2d

  subroutine clm_readvar_real8_3d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real8,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_real8_3d

  subroutine clm_readvar_real8_4d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:,:), intent(out) :: xval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,xval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real8,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readvar_real8_4d

  subroutine clm_readrec_text_0d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    character(len=*), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = len(xval)
      incstat = nf90_get_var(ncid%ncid,ivarid,xval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,len(xval),mpi_character,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_text_0d

  subroutine clm_readrec_logical_0d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(1) :: rval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(1) = nt
      icount(1) = 1
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:1),icount(1:1))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = (rval(1) > 0)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,1,mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_logical_0d

  subroutine clm_readrec_logical_1d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, nv1, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      allocate(rval(nv1))
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = (rval > 0)
      deallocate(rval)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_logical_1d

  subroutine clm_readrec_logical_2d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, nv1, nv2, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      nv2 = size(xval,2)
      allocate(rval(nv1,nv2))
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv2
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = (rval > 0)
      deallocate(rval)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_logical_2d

  subroutine clm_readrec_logical_3d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, nv1, nv2, nv3, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      nv2 = size(xval,2)
      nv3 = size(xval,3)
      allocate(rval(nv1,nv2,nv3))
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv3
      icount(2) = nv2
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = (rval > 0)
      deallocate(rval)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_logical,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_logical_3d

  subroutine clm_readrec_integer_0d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(1) :: rval
    integer(ik4) :: ivarid, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(1) = nt
      icount(1) = 1
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:1),icount(1:1))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = rval(1)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,1,mpi_integer4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_integer_0d

  subroutine clm_readrec_integer_1d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,xval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_integer4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_integer_1d

  subroutine clm_readrec_integer_2d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      nv2 = size(xval,2)
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv2
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,xval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_integer4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_integer_2d

  subroutine clm_readrec_integer_3d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2, nv3, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      nv2 = size(xval,2)
      nv3 = size(xval,3)
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv3
      icount(2) = nv2
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,xval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_integer4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_integer_3d

  subroutine clm_readrec_real4_0d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, mpierr
    real(rk4), dimension(1) :: rval
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(1) = nt
      icount(1) = 1
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:1),icount(1:1))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = rval(1)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,1,mpi_real4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_real4_0d

  subroutine clm_readrec_real4_1d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,xval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_real4_1d

  subroutine clm_readrec_real4_2d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      nv2 = size(xval,2)
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv2
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,xval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_real4_2d

  subroutine clm_readrec_real4_3d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2, nv3, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      nv2 = size(xval,2)
      nv3 = size(xval,3)
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv3
      icount(2) = nv2
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,xval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real4,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_real4_3d

  subroutine clm_readrec_real8_0d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, mpierr
    real(rk8), dimension(1) :: rval
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(1) = nt
      icount(1) = 1
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:1),icount(1:1))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      xval = rval(1)
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,1,mpi_real8,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_real8_0d

  subroutine clm_readrec_real8_1d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,xval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real8,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_real8_1d

  subroutine clm_readrec_real8_2d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      nv2 = size(xval,2)
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv2
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,xval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real8,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_real8_2d

  subroutine clm_readrec_real8_3d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:), intent(out) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2, nv3, mpierr
    if ( ncid%ncid > 0 ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      nv1 = size(xval,1)
      nv2 = size(xval,2)
      nv3 = size(xval,3)
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv3
      icount(2) = nv2
      icount(1) = nv1
      incstat = nf90_get_var(ncid%ncid,ivarid,xval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    end if
    if ( .not. do_parallel_netcdf_in ) then
      call mpi_bcast(xval,size(xval),mpi_real8,iocpu,procinfo%icomm,mpierr)
      if ( mpierr /= 0 ) then
        call fatal(__FILE__,__LINE__,'mpi_bcast error.')
      end if
    end if
  end subroutine clm_readrec_real8_3d

  subroutine clm_readvar_logical_1d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), dimension(:), allocatable :: rval
    integer(ik4), dimension(:), allocatable :: lval
    integer(ik4) :: ivarid, mpierr
    allocate(lval(sg%ic(myid+1)))
    if ( myid == iocpu ) then
      allocate(rval(sg%ns))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    else
      allocate(rval(1))
    end if
    call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,   &
                      lval,sg%ic(myid+1),mpi_integer4, &
                      iocpu,sg%icomm,mpierr)
    xval = (lval > 0)
    deallocate(lval,rval)
  end subroutine clm_readvar_logical_1d_par_sg

  subroutine clm_readvar_logical_2d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), dimension(:,:), allocatable :: rval
    integer(ik4), dimension(:), allocatable :: lval
    integer(ik4) :: ivarid, nv2, k, mpierr, kk
    nv2 = size(xval,2)
    allocate(lval(sg%ic(myid+1)))
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval(:,k),sg%ic,sg%id,mpi_integer4, &
                          lval,sg%ic(myid+1),mpi_integer4,    &
                          iocpu,sg%icomm,mpierr)
        xval(:,kk) = (lval > 0)
      end do
    else
      allocate(rval(1,1))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,   &
                          lval,sg%ic(myid+1),mpi_integer4, &
                          iocpu,sg%icomm,mpierr)
        xval(:,kk) = (lval > 0)
      end do
    end if
    deallocate(lval,rval)
  end subroutine clm_readvar_logical_2d_par_sg

  subroutine clm_readvar_logical_3d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), dimension(:,:,:), allocatable :: rval
    integer(ik4), dimension(:), allocatable :: lval
    integer(ik4) :: ivarid, mpierr, k, l, nv2, nv3, kk, ll
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    allocate(lval(sg%ic(myid+1)))
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval(:,k,l),sg%ic,sg%id,mpi_integer4, &
                            lval,sg%ic(myid+1),mpi_integer4,      &
                            iocpu,sg%icomm,mpierr)
          xval(:,kk,ll) = (lval > 0)
        end do
      end do
    else
      allocate(rval(1,1,1))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,   &
                            lval,sg%ic(myid+1),mpi_integer4, &
                            iocpu,sg%icomm,mpierr)
          xval(:,kk,ll) = (lval > 0)
        end do
      end do
    end if
    deallocate(lval,rval)
  end subroutine clm_readvar_logical_3d_par_sg

  subroutine clm_readvar_logical_4d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), dimension(:,:,:,:), allocatable :: rval
    integer(ik4), dimension(:), allocatable :: lval
    integer(ik4) :: ivarid, mpierr, k, l, n, nv2, nv3, nv4
    integer(ik4) :: kk, ll, nn
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    nv4 = size(xval,4)
    allocate(lval(sg%ic(myid+1)))
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3,nv4))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      allocate(rval(sg%ns,size(xval,2),size(xval,3),size(xval,4)))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do n = 1, nv4
        nn = lbound(xval,4)+(n-1)
        do l = 1, nv3
          ll = lbound(xval,3)+(l-1)
          do k = 1, nv2
            kk = lbound(xval,2)+(k-1)
            call mpi_scatterv(rval(:,k,l,n),sg%ic,sg%id,mpi_integer4, &
                              lval,sg%ic(myid+1),mpi_integer4,        &
                              iocpu,sg%icomm,mpierr)
            xval(:,kk,ll,nn) = (lval > 0)
          end do
        end do
      end do
    else
      allocate(rval(1,1,1,1))
      do n = 1, nv4
        nn = lbound(xval,4)+(n-1)
        do l = 1, nv3
          ll = lbound(xval,3)+(l-1)
          do k = 1, nv2
            kk = lbound(xval,2)+(k-1)
            call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,   &
                              lval,sg%ic(myid+1),mpi_integer4, &
                              iocpu,sg%icomm,mpierr)
            xval(:,kk,ll,nn) = (lval > 0)
          end do
        end do
      end do
    end if
    deallocate(lval,rval)
  end subroutine clm_readvar_logical_4d_par_sg

  subroutine clm_readvar_integer_1d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    type(subgrid_type), intent(in) :: sg
    integer(ik4), dimension(:), intent(out) :: xval
    integer(ik4), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( myid == iocpu ) then
      allocate(rval(sg%ns))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    else
      allocate(rval(1))
    end if
    call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,   &
                      xval,sg%ic(myid+1),mpi_integer4, &
                      iocpu,sg%icomm,mpierr)
    deallocate(rval)
  end subroutine clm_readvar_integer_1d_par_sg

  subroutine clm_readvar_integer_2d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, k, nv2, kk
    nv2 = size(xval,2)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval(:,k),sg%ic,sg%id,mpi_integer4,    &
                          xval(:,kk),sg%ic(myid+1),mpi_integer4, &
                          iocpu,sg%icomm,mpierr)
      end do
    else
      allocate(rval(1,1))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,         &
                          xval(:,kk),sg%ic(myid+1),mpi_integer4, &
                          iocpu,sg%icomm,mpierr)
      end do
    end if
    deallocate(rval)
  end subroutine clm_readvar_integer_2d_par_sg

  subroutine clm_readvar_integer_3d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid,  mpierr, k, l, nv2, nv3, kk, ll
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval(:,k,l),sg%ic,sg%id,mpi_integer4,     &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_integer4, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    else
      allocate(rval(1,1,1))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,            &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_integer4, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_readvar_integer_3d_par_sg

  subroutine clm_readvar_integer_4d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), dimension(:,:,:,:), allocatable :: rval
    integer(ik4) :: ivarid,  mpierr, k, l, n, nv2, nv3, nv4
    integer(ik4) :: kk, ll, nn
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    nv4 = size(xval,4)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3,nv4))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do n = 1, nv4
        nn = lbound(xval,4)+(n-1)
        do l = 1, nv3
          ll = lbound(xval,3)+(l-1)
          do k = 1, nv2
            kk = lbound(xval,2)+(k-1)
            call mpi_scatterv(rval(:,k,l,n),sg%ic,sg%id,mpi_integer4,      &
                              xval(:,kk,ll,nn),sg%ic(myid+1),mpi_integer4, &
                              iocpu,sg%icomm,mpierr)
          end do
        end do
      end do
    else
      allocate(rval(1,1,1,1))
      do n = 1, nv4
        nn = lbound(xval,4)+(n-1)
        do l = 1, nv3
          ll = lbound(xval,3)+(l-1)
          do k = 1, nv2
            kk = lbound(xval,2)+(k-1)
            call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,               &
                              xval(:,kk,ll,nn),sg%ic(myid+1),mpi_integer4, &
                              iocpu,sg%icomm,mpierr)
          end do
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_readvar_integer_4d_par_sg

  subroutine clm_readvar_real4_1d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    real(rk4), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( myid == iocpu ) then
      allocate(rval(sg%ns))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    else
      allocate(rval(1))
    end if
    call mpi_scatterv(rval,sg%ic,sg%id,mpi_real4,   &
                      xval,sg%ic(myid+1),mpi_real4, &
                      iocpu,sg%icomm,mpierr)
    deallocate(rval)
  end subroutine clm_readvar_real4_1d_par_sg

  subroutine clm_readvar_real4_2d_par_sg(ncid,vname,xval,sg,switchdim)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    logical, intent(in), optional :: switchdim
    real(rk4), dimension(:,:), allocatable :: rval
    real(rk4), dimension(:,:), allocatable :: sval
    integer(ik4) :: ivarid,  mpierr, k, nv2, kk
    logical :: doswitch
    doswitch = .false.
    nv2 = size(xval,2)
    if ( present(switchdim) ) then
      if ( switchdim ) then
        doswitch = .true.
      end if
    end if
    if ( doswitch ) then
      if ( myid == iocpu ) then
        allocate(rval(sg%ns,nv2))
        allocate(sval(nv2,sg%ns))
      end if
    else
      if ( myid == iocpu ) then
        allocate(rval(sg%ns,nv2))
      end if
    end if
    if ( myid == iocpu ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      if ( doswitch ) then
        incstat = nf90_get_var(ncid%ncid,ivarid,sval)
        rval(:,:) = transpose(sval)
        deallocate(sval)
      else
        incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      end if
      call clm_checkncerr(__FILE__,__LINE__, &
         'Error read '//vname//' from file '//trim(ncid%fname))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval(:,k),sg%ic,sg%id,mpi_real4,    &
                          xval(:,kk),sg%ic(myid+1),mpi_real4, &
                          iocpu,sg%icomm,mpierr)
      end do
    else
      allocate(rval(1,1))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval,sg%ic,sg%id,mpi_real4,         &
                          xval(:,kk),sg%ic(myid+1),mpi_real4, &
                          iocpu,sg%icomm,mpierr)
      end do
    end if
    deallocate(rval)
  end subroutine clm_readvar_real4_2d_par_sg

  subroutine clm_readvar_real4_3d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    real(rk4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid,  mpierr, k, l, nv2, nv3, kk, ll
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval(:,k,l),sg%ic,sg%id,mpi_real4,     &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_real4, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    else
      allocate(rval(1,1,1))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval,sg%ic,sg%id,mpi_real4,            &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_real4, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_readvar_real4_3d_par_sg

  subroutine clm_readvar_real4_4d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    real(rk4), dimension(:,:,:,:), allocatable :: rval
    integer(ik4) :: ivarid,  mpierr, k, l, n, nv2, nv3, nv4
    integer(ik4) :: kk, ll, nn
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    nv4 = size(xval,4)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3,nv4))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do n = 1, nv4
        nn = lbound(xval,4)+(n-1)
        do l = 1, nv3
          ll = lbound(xval,3)+(l-1)
          do k = 1, nv2
            kk = lbound(xval,2)+(k-1)
            call mpi_scatterv(rval(:,k,l,n),sg%ic,sg%id,mpi_real4,      &
                              xval(:,kk,ll,nn),sg%ic(myid+1),mpi_real4, &
                              iocpu,sg%icomm,mpierr)
          end do
        end do
      end do
    else
      allocate(rval(1,1,1,1))
      do n = 1, nv4
        nn = lbound(xval,4)+(n-1)
        do l = 1, nv3
          ll = lbound(xval,3)+(l-1)
          do k = 1, nv2
            kk = lbound(xval,2)+(k-1)
            call mpi_scatterv(rval,sg%ic,sg%id,mpi_real4,               &
                              xval(:,kk,ll,nn),sg%ic(myid+1),mpi_real4, &
                              iocpu,sg%icomm,mpierr)
          end do
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_readvar_real4_4d_par_sg

  subroutine clm_readvar_real8_1d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    real(rk8), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( myid == iocpu ) then
      allocate(rval(sg%ns))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    else
      allocate(rval(1))
    end if
    call mpi_scatterv(rval,sg%ic,sg%id,mpi_real8,   &
                      xval,sg%ic(myid+1),mpi_real8, &
                      iocpu,sg%icomm,mpierr)
    deallocate(rval)
  end subroutine clm_readvar_real8_1d_par_sg

  subroutine clm_readvar_real8_2d_par_sg(ncid,vname,xval,sg,switchdim)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    logical, intent(in), optional :: switchdim
    real(rk8), dimension(:,:), allocatable :: rval
    real(rk8), dimension(:,:), allocatable :: sval
    integer(ik4) :: ivarid,  mpierr, k, nv2, kk
    logical :: doswitch
    doswitch = .false.
    nv2 = size(xval,2)
    if ( present(switchdim) ) then
      if ( switchdim ) then
        doswitch = .true.
      end if
    end if
    if ( doswitch ) then
      if ( myid == iocpu ) then
        allocate(rval(sg%ns,nv2))
        allocate(sval(nv2,sg%ns))
      end if
    else
      if ( myid == iocpu ) then
        allocate(rval(sg%ns,nv2))
      end if
    end if
    if ( myid == iocpu ) then
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      if ( doswitch ) then
        incstat = nf90_get_var(ncid%ncid,ivarid,sval)
        rval(:,:) = transpose(sval)
        deallocate(sval)
      else
        incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      end if
      call clm_checkncerr(__FILE__,__LINE__, &
         'Error read '//vname//' from file '//trim(ncid%fname))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval(:,k),sg%ic,sg%id,mpi_real8,    &
                          xval(:,kk),sg%ic(myid+1),mpi_real8, &
                          iocpu,sg%icomm,mpierr)
      end do
    else
      allocate(rval(1,1))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval,sg%ic,sg%id,mpi_real8,         &
                          xval(:,kk),sg%ic(myid+1),mpi_real8, &
                          iocpu,sg%icomm,mpierr)
      end do
    end if
    deallocate(rval)
  end subroutine clm_readvar_real8_2d_par_sg

  subroutine clm_readvar_real8_3d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    real(rk8), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid,  mpierr, k, l, nv2, nv3, kk, ll
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval(:,k,l),sg%ic,sg%id,mpi_real8,     &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_real8, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    else
      allocate(rval(1,1,1))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval,sg%ic,sg%id,mpi_real8,            &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_real8, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_readvar_real8_3d_par_sg

  subroutine clm_readvar_real8_4d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    real(rk8), dimension(:,:,:,:), allocatable :: rval
    integer(ik4) :: ivarid,  mpierr, k, l, n, nv2, nv3, nv4
    integer(ik4) :: kk, ll, nn
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    nv4 = size(xval,4)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3,nv4))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      incstat = nf90_get_var(ncid%ncid,ivarid,rval)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do n = 1, nv4
        nn = lbound(xval,4)+(n-1)
        do l = 1, nv3
          ll = lbound(xval,3)+(l-1)
          do k = 1, nv2
            kk = lbound(xval,2)+(k-1)
            call mpi_scatterv(rval(:,k,l,n),sg%ic,sg%id,mpi_real8,      &
                              xval(:,kk,ll,nn),sg%ic(myid+1),mpi_real8, &
                              iocpu,sg%icomm,mpierr)
          end do
        end do
      end do
    else
      allocate(rval(1,1,1,1))
      do n = 1, nv4
        nn = lbound(xval,4)+(n-1)
        do l = 1, nv3
          ll = lbound(xval,3)+(l-1)
          do k = 1, nv2
            kk = lbound(xval,2)+(k-1)
            call mpi_scatterv(rval,sg%ic,sg%id,mpi_real8,               &
                              xval(:,kk,ll,nn),sg%ic(myid+1),mpi_real8, &
                              iocpu,sg%icomm,mpierr)
          end do
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_readvar_real8_4d_par_sg

  subroutine clm_readrec_logical_1d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:), allocatable :: rval
    integer(ik4), dimension(:), allocatable :: lval
    integer(ik4) :: ivarid, mpierr
    allocate(lval(sg%ic(myid+1)))
    if ( myid == iocpu ) then
      allocate(rval(sg%ns))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    else
      allocate(rval(1))
    end if
    call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,   &
                      lval,sg%ic(myid+1),mpi_integer4, &
                      iocpu,sg%icomm,mpierr)
    xval = (lval > 0)
    deallocate(rval,lval)
  end subroutine clm_readrec_logical_1d_par_sg

  subroutine clm_readrec_logical_2d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:,:), allocatable :: rval
    integer(ik4), dimension(:), allocatable :: lval
    integer(ik4) :: ivarid, mpierr, k, nv2
    nv2 = size(xval,2)
    allocate(lval(sg%ic(myid+1)))
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv2
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do k = 1, nv2
        call mpi_scatterv(rval(:,k),sg%ic,sg%id,mpi_integer4, &
                          lval,sg%ic(myid+1),mpi_integer4,    &
                          iocpu,sg%icomm,mpierr)
        xval(:,lbound(xval,2)+(k-1)) = (lval > 0)
      end do
    else
      allocate(rval(1,1))
      do k = 1, nv2
        call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,   &
                          lval,sg%ic(myid+1),mpi_integer4, &
                          iocpu,sg%icomm,mpierr)
        xval(:,lbound(xval,2)+(k-1)) = (lval > 0)
      end do
    end if
    deallocate(rval,lval)
  end subroutine clm_readrec_logical_2d_par_sg

  subroutine clm_readrec_logical_3d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:,:,:), allocatable :: rval
    integer(ik4), dimension(:), allocatable :: lval
    integer(ik4) :: ivarid, mpierr, k, l, nv2, nv3
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    allocate(lval(sg%ic(myid+1)))
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv3
      icount(2) = nv2
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
          'Error read '//vname//' from file '//trim(ncid%fname))
      do l = 1, nv3
        do k = 1, nv2
          call mpi_scatterv(rval(:,k,l),sg%ic,sg%id,mpi_integer4, &
                            lval,sg%ic(myid+1),mpi_integer4,      &
                            iocpu,sg%icomm,mpierr)
          xval(:,lbound(xval,2)+(k-1),lbound(xval,3)+(l-1)) = (lval > 0)
        end do
      end do
    else
      allocate(rval(1,1,1))
      do l = 1, nv3
        do k = 1, nv2
          call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,   &
                            lval,sg%ic(myid+1),mpi_integer4, &
                            iocpu,sg%icomm,mpierr)
          xval(:,lbound(xval,2)+(k-1),lbound(xval,3)+(l-1)) = (lval > 0)
        end do
      end do
    end if
    deallocate(lval,rval)
  end subroutine clm_readrec_logical_3d_par_sg

  subroutine clm_readrec_integer_1d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( myid == iocpu ) then
      allocate(rval(sg%ns))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    else
      allocate(rval(1))
    end if
    call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,   &
                      xval,sg%ic(myid+1),mpi_integer4, &
                      iocpu,sg%icomm,mpierr)
    deallocate(rval)
  end subroutine clm_readrec_integer_1d_par_sg

  subroutine clm_readrec_integer_2d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, k, nv2, kk
    nv2 = size(xval,2)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv2
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval(:,k),sg%ic,sg%id,mpi_integer4,    &
                          xval(:,kk),sg%ic(myid+1),mpi_integer4, &
                          iocpu,sg%icomm,mpierr)
      end do
    else
      allocate(rval(1,1))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,         &
                          xval(:,kk),sg%ic(myid+1),mpi_integer4, &
                          iocpu,sg%icomm,mpierr)
      end do
    end if
    deallocate(rval)
  end subroutine clm_readrec_integer_2d_par_sg

  subroutine clm_readrec_integer_3d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, k, l, nv2, nv3, kk, ll
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv3
      icount(2) = nv2
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval(:,k,l),sg%ic,sg%id,mpi_integer4,     &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_integer4, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    else
      allocate(rval(1,1,1))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval,sg%ic,sg%id,mpi_integer4,            &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_integer4, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_readrec_integer_3d_par_sg

  subroutine clm_readrec_real4_1d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk4), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( myid == iocpu ) then
      allocate(rval(sg%ns))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    else
      allocate(rval(1))
    end if
    call mpi_scatterv(rval,sg%ic,sg%id,mpi_real4,   &
                      xval,sg%ic(myid+1),mpi_real4, &
                      iocpu,sg%icomm,mpierr)
    deallocate(rval)
  end subroutine clm_readrec_real4_1d_par_sg

  subroutine clm_readrec_real4_2d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk4), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, k, nv2, kk
    nv2 = size(xval,2)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv2
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval(:,k),sg%ic,sg%id,mpi_real4,    &
                          xval(:,kk),sg%ic(myid+1),mpi_real4, &
                          iocpu,sg%icomm,mpierr)
      end do
    else
      allocate(rval(1,1))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval,sg%ic,sg%id,mpi_real4,         &
                          xval(:,kk),sg%ic(myid+1),mpi_real4, &
                          iocpu,sg%icomm,mpierr)
      end do
    end if
    deallocate(rval)
  end subroutine clm_readrec_real4_2d_par_sg

  subroutine clm_readrec_real4_3d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, k, l, nv2, nv3, kk, ll
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv3
      icount(2) = nv2
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval(:,k,l),sg%ic,sg%id,mpi_real4,     &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_real4, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    else
      allocate(rval(1,1,1))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval,sg%ic,sg%id,mpi_real4,            &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_real4, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_readrec_real4_3d_par_sg

  subroutine clm_readrec_real8_1d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk8), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( myid == iocpu ) then
      allocate(rval(sg%ns))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
    else
      allocate(rval(1))
    end if
    call mpi_scatterv(rval,sg%ic,sg%id,mpi_real8,   &
                      xval,sg%ic(myid+1),mpi_real8, &
                      iocpu,sg%icomm,mpierr)
    deallocate(rval)
  end subroutine clm_readrec_real8_1d_par_sg

  subroutine clm_readrec_real8_2d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk8), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, k, nv2, kk
    nv2 = size(xval,2)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv2
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval(:,k),sg%ic,sg%id,mpi_real8,    &
                          xval(:,kk),sg%ic(myid+1),mpi_real8, &
                          iocpu,sg%icomm,mpierr)
      end do
    else
      allocate(rval(1,1))
      do k = 1, nv2
        kk = lbound(xval,2)+(k-1)
        call mpi_scatterv(rval,sg%ic,sg%id,mpi_real8,         &
                          xval(:,kk),sg%ic(myid+1),mpi_real8, &
                          iocpu,sg%icomm,mpierr)
      end do
    end if
    deallocate(rval)
  end subroutine clm_readrec_real8_2d_par_sg

  subroutine clm_readrec_real8_3d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:), intent(out) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk8), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, k, l, nv2, nv3, kk, ll
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    if ( myid == iocpu ) then
      allocate(rval(sg%ns,nv2,nv3))
      incstat = nf90_inq_varid(ncid%ncid,vname,ivarid)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error search '//vname//' in file '//trim(ncid%fname))
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv3
      icount(2) = nv2
      icount(1) = sg%ns
      incstat = nf90_get_var(ncid%ncid,ivarid,rval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error read '//vname//' from file '//trim(ncid%fname))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval(:,k,l),sg%ic,sg%id,mpi_real8,     &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_real8, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    else
      allocate(rval(1,1,1))
      do l = 1, nv3
        ll = lbound(xval,3)+(l-1)
        do k = 1, nv2
          kk = lbound(xval,2)+(k-1)
          call mpi_scatterv(rval,sg%ic,sg%id,mpi_real8,            &
                            xval(:,kk,ll),sg%ic(myid+1),mpi_real8, &
                            iocpu,sg%icomm,mpierr)
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_readrec_real8_3d_par_sg

  subroutine clm_writevar_text_0d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    character(len=*), intent(in) :: xval
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = nf90_put_var(ncid%ncid,ivarid,xval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_text_0d

  subroutine clm_writevar_text_1d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    character(len=*), dimension(:), intent(in) :: xval
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = nf90_put_var(ncid%ncid,ivarid,xval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_text_1d

  subroutine clm_writevar_logical_0d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, intent(in) :: xval
    integer(ik4) :: rval
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      rval = 0
      if ( xval ) rval = 1
      incstat = clm_put_var(ncid%ncid,ivarid,rval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_logical_0d

  subroutine clm_writevar_logical_1d(ncid,vname,xval)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:), intent(in) :: xval
    integer(ik4) :: ivarid
    integer(ik4), dimension(:), allocatable :: rval
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      allocate(rval(size(xval)))
      do concurrent (i = 1:size(xval))
        if ( xval(i) ) then
          rval(i) = 1
        else
          rval(i) = 0
        end if
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval)
      deallocate(rval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_logical_1d

  subroutine clm_writevar_logical_2d(ncid,vname,xval)
    implicit none
    integer(ik4) :: j
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:), intent(in) :: xval
    integer(ik4), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      allocate(rval(size(xval,1),size(xval,2)))
      do concurrent (i = 1:size(xval,1), j = 1:size(xval,2))
        if ( xval(i,j) ) then
          rval(i,j) = 1
        else
          rval(i,j) = 0
        end if
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval)
      deallocate(rval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_logical_2d

  subroutine clm_writevar_logical_3d(ncid,vname,xval)
    implicit none
    integer(ik4) :: j, k
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:), intent(in) :: xval
    integer(ik4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      allocate(rval(size(xval,1),size(xval,2),size(xval,3)))
      do concurrent (i = 1:size(xval,1), j = 1:size(xval,2), &
                     k = 1:size(xval,3))
        if ( xval(i,j,k) ) then
          rval(i,j,k) = 1
        else
          rval(i,j,k) = 0
        end if
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval)
      deallocate(rval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_logical_3d

  subroutine clm_writevar_logical_4d(ncid,vname,xval)
    implicit none
    integer(ik4) :: j, k, l
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:,:), intent(in) :: xval
    integer(ik4), dimension(:,:,:,:), allocatable :: rval
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      allocate(rval(size(xval,1),size(xval,2),size(xval,3),size(xval,4)))
      do concurrent (i = 1:size(xval,1), j = 1:size(xval,2), &
                     k = 1:size(xval,3), l = 1:size(xval,4))
        if ( xval(i,j,k,l) ) then
          rval(i,j,k,l) = 1
        else
          rval(i,j,k,l) = 0
        end if
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval)
      deallocate(rval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_logical_4d

  subroutine clm_writevar_integer_0d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), intent(in) :: xval
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_integer_0d

  ! Forward the optional source flag; clm_put_var resolves the build default.
  subroutine clm_writevar_integer_1d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_integer_1d

  subroutine clm_writevar_integer_2d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_integer_2d

  subroutine clm_writevar_integer_3d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_integer_3d

  subroutine clm_writevar_integer_4d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:,:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_integer_4d

  subroutine clm_writevar_real4_0d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), intent(in) :: xval
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_real4_0d

  subroutine clm_writevar_real4_1d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_real4_1d

  subroutine clm_writevar_real4_2d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_real4_2d

  subroutine clm_writevar_real4_3d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_real4_3d

  subroutine clm_writevar_real4_4d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:,:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_real4_4d

  subroutine clm_writevar_real8_0d(ncid,vname,xval)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), intent(in) :: xval
    integer(ik4) :: ivarid
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_real8_0d

  subroutine clm_writevar_real8_1d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_real8_1d

  subroutine clm_writevar_real8_2d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_real8_2d

  subroutine clm_writevar_real8_3d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_real8_3d

  subroutine clm_writevar_real8_4d(ncid,vname,xval,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:,:), intent(in) :: xval
    integer(ik4) :: ivarid
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writevar_real8_4d

  subroutine clm_writerec_logical_0d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid
    integer(ik4) :: rval
    if ( myid /= iocpu ) return
    istart(1) = nt
    icount(1) = 1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      rval = 0
      if ( xval ) rval = 1
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:1),icount(1:1))
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_logical_0d

  subroutine clm_writerec_logical_1d(ncid,vname,xval,nt)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, nv1
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    istart(2) = nt
    istart(1) = 1
    icount(2) = 1
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      allocate(rval(nv1))
      do concurrent (i = 1:nv1)
        if ( xval(i) ) then
          rval(i) = 1
        else
          rval(i) = 0
        end if
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:2),icount(1:2))
      deallocate(rval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_logical_1d

  subroutine clm_writerec_logical_2d(ncid,vname,xval,nt)
    implicit none
    integer(ik4) :: i, j
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, nv1, nv2
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    nv2 = size(xval,2)
    istart(3) = nt
    istart(2) = 1
    istart(1) = 1
    icount(3) = 1
    icount(2) = nv2
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      allocate(rval(nv1,nv2))
      do concurrent (i = 1:nv1, j = 1:nv2)
        if ( xval(i,j) ) then
          rval(i,j) = 1
        else
          rval(i,j) = 0
        end if
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:3),icount(1:3))
      deallocate(rval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_logical_2d

  subroutine clm_writerec_logical_3d(ncid,vname,xval,nt)
    implicit none
    integer(ik4) :: i, j, k
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, nv1, nv2, nv3
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    istart(4) = nt
    istart(3) = 1
    istart(2) = 1
    istart(1) = 1
    icount(4) = 1
    icount(3) = nv3
    icount(2) = nv2
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      allocate(rval(nv1,nv2,nv3))
      do concurrent (i = 1:nv1, j = 1:nv2, k = 1:nv3)
        if ( xval(i,j,k) ) then
          rval(i,j,k) = 1
        else
          rval(i,j,k) = 0
        end if
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:4),icount(1:4))
      deallocate(rval)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_logical_3d

  subroutine clm_writerec_integer_0d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid
    integer(ik4) :: rval
    if ( myid /= iocpu ) return
    istart(1) = nt
    icount(1) = 1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      rval = xval
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:1),icount(1:1))
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_integer_0d

  subroutine clm_writerec_integer_1d(ncid,vname,xval,nt,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    istart(2) = nt
    istart(1) = 1
    icount(2) = 1
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,istart(1:2),icount(1:2),host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_integer_1d

  subroutine clm_writerec_integer_2d(ncid,vname,xval,nt,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    nv2 = size(xval,2)
    istart(3) = nt
    istart(2) = 1
    istart(1) = 1
    icount(3) = 1
    icount(2) = nv2
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,istart(1:3),icount(1:3),host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_integer_2d

  subroutine clm_writerec_integer_3d(ncid,vname,xval,nt,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2, nv3
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    istart(4) = nt
    istart(3) = 1
    istart(2) = 1
    istart(1) = 1
    icount(4) = 1
    icount(3) = nv3
    icount(2) = nv2
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,istart(1:4),icount(1:4),host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_integer_3d

  subroutine clm_writerec_real4_0d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid
    real(rk4) :: rval
    if ( myid /= iocpu ) return
    istart(1) = nt
    icount(1) = 1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      rval = xval
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:1),icount(1:1))
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_real4_0d

  subroutine clm_writerec_real4_1d(ncid,vname,xval,nt,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    istart(2) = nt
    istart(1) = 1
    icount(2) = 1
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,istart(1:2),icount(1:2),host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_real4_1d

  subroutine clm_writerec_real4_2d(ncid,vname,xval,nt,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    nv2 = size(xval,2)
    istart(3) = nt
    istart(2) = 1
    istart(1) = 1
    icount(3) = 1
    icount(2) = nv2
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,istart(1:3),icount(1:3),host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_real4_2d

  subroutine clm_writerec_real4_3d(ncid,vname,xval,nt,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2, nv3
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    istart(4) = nt
    istart(3) = 1
    istart(2) = 1
    istart(1) = 1
    icount(4) = 1
    icount(3) = nv3
    icount(2) = nv2
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,istart(1:4),icount(1:4),host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_real4_3d

  subroutine clm_writerec_real8_0d(ncid,vname,xval,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid
    real(rk8) :: rval
    if ( myid /= iocpu ) return
    istart(1) = nt
    icount(1) = 1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      rval = xval
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:1),icount(1:1))
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_real8_0d

  subroutine clm_writerec_real8_1d(ncid,vname,xval,nt,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    istart(2) = nt
    istart(1) = 1
    icount(2) = 1
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,istart(1:2),icount(1:2),host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_real8_1d

  subroutine clm_writerec_real8_2d(ncid,vname,xval,nt,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    nv2 = size(xval,2)
    istart(3) = nt
    istart(2) = 1
    istart(1) = 1
    icount(3) = 1
    icount(2) = nv2
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,istart(1:3),icount(1:3),host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_real8_2d

  subroutine clm_writerec_real8_3d(ncid,vname,xval,nt,host_source)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:), intent(in) :: xval
    integer(ik4), intent(in) :: nt
    integer(ik4) :: ivarid, nv1, nv2, nv3
    logical, intent(in), optional :: host_source
    if ( myid /= iocpu ) return
    nv1 = size(xval,1)
    nv2 = size(xval,2)
    nv3 = size(xval,3)
    istart(4) = nt
    istart(3) = 1
    istart(2) = 1
    istart(1) = 1
    icount(4) = 1
    icount(3) = nv3
    icount(2) = nv2
    icount(1) = nv1
    ivarid = searchvar(ncid,vname)
    if ( ivarid < 0 ) then
      incstat = nf90_enotvar
    else
      incstat = clm_put_var(ncid%ncid,ivarid,xval,istart(1:4),icount(1:4),host_source=host_source)
    end if
    call clm_checkncerr(__FILE__,__LINE__, &
      'Error write '//vname//' to file '//trim(ncid%fname))
  end subroutine clm_writerec_real8_3d

  subroutine copy_filetype(ncid2,ncid1)
    implicit none
    type(clm_filetype), intent(in) :: ncid1
    type(clm_filetype), intent(out) :: ncid2
    ncid2%ncid = ncid1%ncid
    ncid2%fname = ncid1%fname
    ncid2%idimlast = ncid1%idimlast
    ncid2%ivarlast = ncid1%ivarlast
    ncid2%dimids = ncid1%dimids
    ncid2%dimhash = ncid1%dimhash
    ncid2%dimname = ncid1%dimname
    ncid2%varids = ncid1%varids
    ncid2%varhash = ncid1%varhash
    ncid2%varname = ncid1%varname
  end subroutine copy_filetype

  subroutine clm_writevar_logical_1d_par_sg(ncid,vname,xval,sg)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr
    integer(ik4), dimension(:), allocatable :: rval
    logical, dimension(:), allocatable :: lval
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(sg%ns))
      allocate(rval(sg%ns))
    else
      allocate(lval(1))
    end if
    call mpi_gatherv(xval,sg%ic(myid+1),mpi_logical, &
                     lval,sg%ic,sg%id,mpi_logical,iocpu,sg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      do concurrent (i = 1:sg%ns)
        if ( lval(i) ) then
          rval(i) = 1
        else
          rval(i) = 0
        end if
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
      deallocate(rval)
    end if
    deallocate(lval)
  end subroutine clm_writevar_logical_1d_par_sg

  subroutine clm_writevar_logical_2d_par_sg(ncid,vname,xval,sg)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr, nv1, k, kk
    integer(ik4), dimension(:,:), allocatable :: rval
    logical, dimension(:), allocatable :: lval
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(sg%ns))
      allocate(rval(sg%ns,nv1))
    else
      allocate(lval(1))
    end if
    do k = 1, nv1
      kk = lbound(xval,2)+(k-1)
      call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_logical, &
                       lval,sg%ic,sg%id,mpi_logical,iocpu,sg%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
      if ( myid == iocpu ) then
        do concurrent (i = 1:sg%ns)
          if ( lval(i) ) then
            rval(i,k) = 1
          else
            rval(i,k) = 0
          end if
        end do
      end if
    end do
    deallocate(lval)
    if ( myid == iocpu ) then
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
      deallocate(rval)
    end if
  end subroutine clm_writevar_logical_2d_par_sg

  subroutine clm_writevar_logical_3d_par_sg(ncid,vname,xval,sg)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr, nv1, nv2, n, k, nn, kk
    integer(ik4), dimension(:,:,:), allocatable :: rval
    logical, dimension(:), allocatable :: lval
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(sg%ns))
      allocate(rval(sg%ns,nv1,nv2))
    else
      allocate(lval(1))
    end if
    do n = 1, nv2
      nn = lbound(xval,3)+(n-1)
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_logical,    &
                         lval,sg%ic,sg%id,mpi_logical,iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
        if ( myid == iocpu ) then
          do concurrent (i = 1:sg%ns)
            if ( lval(i) ) then
              rval(i,k,n) = 1
            else
              rval(i,k,n) = 0
            end if
          end do
        end if
      end do
    end do
    deallocate(lval)
    if ( myid == iocpu ) then
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
      deallocate(rval)
    end if
  end subroutine clm_writevar_logical_3d_par_sg

  subroutine clm_writevar_logical_4d_par_sg(ncid,vname,xval,sg)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr, nv1, nv2, nv3, n, k, l
    integer(ik4) :: nn, kk, ll
    integer(ik4), dimension(:,:,:,:), allocatable :: rval
    logical, dimension(:), allocatable :: lval
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    nv3 = size(xval,4)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(sg%ns))
      allocate(rval(sg%ns,nv1,nv2,nv3))
    else
      allocate(lval(1))
    end if
    do l = 1, nv3
      ll = lbound(xval,4)+(l-1)
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn,ll),sg%ic(myid+1),mpi_logical,    &
                           lval,sg%ic,sg%id,mpi_logical,iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
          if ( myid == iocpu ) then
            do concurrent (i = 1:sg%ns)
              if ( lval(i) ) then
                rval(i,k,n,l) = 1
              else
                rval(i,k,n,l) = 0
              end if
            end do
          end if
        end do
      end do
    end do
    deallocate(lval)
    if ( myid == iocpu ) then
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
      deallocate(rval)
    end if
  end subroutine clm_writevar_logical_4d_par_sg

  subroutine clm_writevar_integer_1d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr
    integer(ik4), dimension(:), allocatable :: rval
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns))
    else
      allocate(rval(1))
    end if
    call mpi_gatherv(xval,sg%ic(myid+1),mpi_integer4, &
                     rval,sg%ic,sg%id,mpi_integer4,   &
                     iocpu,sg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(rval)
  end subroutine clm_writevar_integer_1d_par_sg

  subroutine clm_writevar_integer_2d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr, nv1, k, kk
    integer(ik4), dimension(:,:), allocatable :: rval
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1))
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_integer4, &
                         rval(:,k),sg%ic,sg%id,mpi_integer4,    &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1))
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_integer4, &
                         rval,sg%ic,sg%id,mpi_integer4,         &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
    end if
    deallocate(rval)
  end subroutine clm_writevar_integer_2d_par_sg

  subroutine clm_writevar_integer_3d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr, nv1, nv2, n, k, kk, nn
    integer(ik4), dimension(:,:,:), allocatable :: rval
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1,nv2))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_integer4, &
                           rval(:,k,n),sg%ic,sg%id,mpi_integer4,     &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1,1))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_integer4, &
                           rval,sg%ic,sg%id,mpi_integer4,            &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_writevar_integer_3d_par_sg

  subroutine clm_writevar_integer_4d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr, nv1, nv2, nv3, n, k, l
    integer(ik4) :: kk, nn, ll
    integer(ik4), dimension(:,:,:,:), allocatable :: rval
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    nv3 = size(xval,4)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1,nv2,nv3))
      do l = 1, nv3
        ll = lbound(xval,4)+(l-1)
        do n = 1, nv2
          nn = lbound(xval,3)+(n-1)
          do k = 1, nv1
            kk = lbound(xval,2)+(k-1)
            call mpi_gatherv(xval(:,kk,nn,ll),sg%ic(myid+1),mpi_integer4, &
                             rval(:,k,n,l),sg%ic,sg%id,mpi_integer4,      &
                             iocpu,sg%icomm,mpierr)
            if ( mpierr /= mpi_success ) then
              call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
            end if
          end do
        end do
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1,1,1))
      do l = 1, nv3
        ll = lbound(xval,4)+(l-1)
        do n = 1, nv2
          nn = lbound(xval,3)+(n-1)
          do k = 1, nv1
            kk = lbound(xval,2)+(k-1)
            call mpi_gatherv(xval(:,kk,nn,ll),sg%ic(myid+1),mpi_integer4, &
                             rval,sg%ic,sg%id,mpi_integer4,               &
                             iocpu,sg%icomm,mpierr)
            if ( mpierr /= mpi_success ) then
              call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
            end if
          end do
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_writevar_integer_4d_par_sg

  subroutine clm_writevar_real4_1d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr
    real(rk4), dimension(:), allocatable :: rval
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns))
    else
      allocate(rval(1))
    end if
    call mpi_gatherv(xval,sg%ic(myid+1),mpi_real4, &
                     rval,sg%ic,sg%id,mpi_real4,   &
                     iocpu,sg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(rval)
  end subroutine clm_writevar_real4_1d_par_sg

  subroutine clm_writevar_real4_2d_par_sg(ncid,vname,xval,sg,switchdim)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    logical, optional, intent(in) :: switchdim
    integer(ik4) :: ivarid, mpierr, nv1, k, kk
    real(rk4), dimension(:,:), allocatable :: rval
    real(rk4), dimension(:,:), allocatable :: sval
    logical :: doswitch
    doswitch = .false.
    nv1 = size(xval,2)
    if ( present(switchdim) ) then
      if ( switchdim ) then
        doswitch = .true.
      end if
    end if
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1))
      if ( doswitch ) then
        allocate(sval(nv1,sg%ns))
      end if
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_real4, &
                         rval(:,k),sg%ic,sg%id,mpi_real4,    &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
      if ( doswitch ) then
        !$acc kernels
        sval(:,:) = transpose(rval)
        !$acc end kernels
        incstat = clm_put_var(ncid%ncid,ivarid,sval, &
          host_source=.true.)
        deallocate(sval)
      else
        incstat = clm_put_var(ncid%ncid,ivarid,rval, &
          host_source=.true.)
      end if
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1))
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_real4, &
                         rval,sg%ic,sg%id,mpi_real4,         &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
    end if
    deallocate(rval)
  end subroutine clm_writevar_real4_2d_par_sg

  subroutine clm_writevar_real4_3d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr, nv1, nv2, n, k, nn, kk
    real(rk4), dimension(:,:,:), allocatable :: rval
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1,nv2))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_real4, &
                           rval(:,k,n),sg%ic,sg%id,mpi_real4,     &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1,1))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_real4, &
                           rval,sg%ic,sg%id,mpi_real4,            &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_writevar_real4_3d_par_sg

  subroutine clm_writevar_real4_4d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr, nv1, nv2, nv3, n, k, l
    integer(ik4) :: nn, kk, ll
    real(rk4), dimension(:,:,:,:), allocatable :: rval
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    nv3 = size(xval,4)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1,nv2,nv3))
      do l = 1, nv3
        ll = lbound(xval,4)+(l-1)
        do n = 1, nv2
          nn = lbound(xval,3)+(n-1)
          do k = 1, nv1
            kk = lbound(xval,2)+(k-1)
            call mpi_gatherv(xval(:,kk,nn,ll),sg%ic(myid+1),mpi_real4, &
                             rval(:,k,n,l),sg%ic,sg%id,mpi_real4,      &
                             iocpu,sg%icomm,mpierr)
            if ( mpierr /= mpi_success ) then
              call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
            end if
          end do
        end do
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1,1,1))
      do l = 1, nv3
        ll = lbound(xval,4)+(l-1)
        do n = 1, nv2
          nn = lbound(xval,3)+(n-1)
          do k = 1, nv1
            kk = lbound(xval,2)+(k-1)
            call mpi_gatherv(xval(:,kk,nn,ll),sg%ic(myid+1),mpi_real4, &
                             rval(:,k,n,l),sg%ic,sg%id,mpi_real4,      &
                             iocpu,sg%icomm,mpierr)
            if ( mpierr /= mpi_success ) then
              call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
            end if
          end do
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_writevar_real4_4d_par_sg

  subroutine clm_writevar_real8_1d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr
    real(rk8), dimension(:), allocatable :: rval
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns))
    else
      allocate(rval(1))
    end if
    call mpi_gatherv(xval,sg%ic(myid+1),mpi_real8, &
                     rval,sg%ic,sg%id,mpi_real8,   &
                     iocpu,sg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(rval)
  end subroutine clm_writevar_real8_1d_par_sg

  subroutine clm_writevar_real8_2d_par_sg(ncid,vname,xval,sg,switchdim)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    logical, optional, intent(in) :: switchdim
    integer(ik4) :: ivarid, mpierr, nv1, k, kk
    real(rk8), dimension(:,:), allocatable :: rval
    real(rk8), dimension(:,:), allocatable :: sval
    logical :: doswitch
    doswitch = .false.
    nv1 = size(xval,2)
    if ( present(switchdim) ) then
      if ( switchdim ) then
        doswitch = .true.
      end if
    end if
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1))
      if ( doswitch ) then
        allocate(sval(nv1,sg%ns))
      end if
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_real8, &
                         rval(:,k),sg%ic,sg%id,mpi_real8,    &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
      if ( doswitch ) then
        do concurrent (i = 1:sg%ns, k = 1:nv1)
          sval(k,i) = rval(i,k)
        end do
        incstat = clm_put_var(ncid%ncid,ivarid,sval, &
          host_source=.true.)
        deallocate(sval)
      else
        incstat = clm_put_var(ncid%ncid,ivarid,rval, &
          host_source=.true.)
      end if
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1))
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_real8, &
                         rval,sg%ic,sg%id,mpi_real8,         &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
    end if
    deallocate(rval)
  end subroutine clm_writevar_real8_2d_par_sg

  subroutine clm_writevar_real8_3d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr, nv1, nv2, n, k, nn, kk
    real(rk8), dimension(:,:,:), allocatable :: rval
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1,nv2))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_real8, &
                           rval(:,k,n),sg%ic,sg%id,mpi_real8,     &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1,1))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_real8, &
                           rval,sg%ic,sg%id,mpi_real8,            &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_writevar_real8_3d_par_sg

  subroutine clm_writevar_real8_4d_par_sg(ncid,vname,xval,sg)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4) :: ivarid, mpierr, nv1, nv2, nv3, n, k, l
    integer(ik4) :: kk, nn, ll
    real(rk8), dimension(:,:,:,:), allocatable :: rval
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    nv3 = size(xval,4)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1,nv2,nv3))
      do l = 1, nv3
        ll = lbound(xval,4)+(l-1)
        do n = 1, nv2
          nn = lbound(xval,3)+(n-1)
          do k = 1, nv1
            kk = lbound(xval,2)+(k-1)
            call mpi_gatherv(xval(:,kk,nn,ll),sg%ic(myid+1),mpi_real8, &
                             rval(:,k,n,l),sg%ic,sg%id,mpi_real8,      &
                             iocpu,sg%icomm,mpierr)
            if ( mpierr /= mpi_success ) then
              call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
            end if
          end do
        end do
      end do
      incstat = clm_put_var(ncid%ncid,ivarid,rval, &
        host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1,1,1))
      do l = 1, nv3
        ll = lbound(xval,4)+(l-1)
        do n = 1, nv2
          nn = lbound(xval,3)+(n-1)
          do k = 1, nv1
            kk = lbound(xval,2)+(k-1)
            call mpi_gatherv(xval(:,kk,nn,ll),sg%ic(myid+1),mpi_real8, &
                             rval,sg%ic,sg%id,mpi_real8,               &
                             iocpu,sg%icomm,mpierr)
            if ( mpierr /= mpi_success ) then
              call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
            end if
          end do
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_writevar_real8_4d_par_sg

  subroutine clm_writerec_logical_1d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    logical, dimension(:), allocatable :: lval
    integer(ik4), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(sg%ns))
      allocate(rval(sg%ns))
    else
      allocate(lval(1))
    end if
    call mpi_gatherv(xval,sg%ic(myid+1),mpi_logical, &
                     lval,sg%ic,sg%id,mpi_logical,   &
                     iocpu,sg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      do concurrent (i = 1:sg%ns)
        if ( lval(i) ) then
          rval(i) = 1
        else
          rval(i) = 0
        end if
      end do
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
      deallocate(rval)
    end if
    deallocate(lval)
  end subroutine clm_writerec_logical_1d_par_sg

  subroutine clm_writerec_logical_2d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    logical, dimension(:), allocatable :: lval
    integer(ik4), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, nv1, k, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(sg%ns))
      allocate(rval(sg%ns,nv1))
    else
      allocate(lval(1))
    end if
    do k = 1, nv1
      kk = lbound(xval,2)+(k-1)
      call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_logical, &
                       lval,sg%ic,sg%id,mpi_logical,   &
                       iocpu,sg%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
      if ( myid == iocpu ) then
        do concurrent (i = 1:sg%ns)
          if ( lval(i) ) then
            rval(i,k) = 1
          else
            rval(i,k) = 0
          end if
        end do
      end if
    end do
    deallocate(lval)
    if ( myid == iocpu ) then
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
      deallocate(rval)
    end if
  end subroutine clm_writerec_logical_2d_par_sg

  subroutine clm_writerec_logical_3d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    logical, dimension(:), allocatable :: lval
    integer(ik4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, nv1, nv2, n, k, nn, kk
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(sg%ns))
      allocate(rval(sg%ns,nv1,nv2))
    else
      allocate(lval(1))
    end if
    do n = 1, nv2
      nn = lbound(xval,3)+(n-1)
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_logical, &
                         lval,sg%ic,sg%id,mpi_logical,            &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
        if ( myid == iocpu ) then
          do concurrent (i = 1:sg%ns)
            if ( lval(i) ) then
              rval(i,k,n) = 1
            else
              rval(i,k,n) = 0
            end if
          end do
        end if
      end do
    end do
    deallocate(lval)
    if ( myid == iocpu ) then
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv2
      icount(2) = nv1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
      deallocate(rval)
    end if
  end subroutine clm_writerec_logical_3d_par_sg

  subroutine clm_writerec_integer_1d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns))
    else
      allocate(rval(1))
    end if
    call mpi_gatherv(xval,sg%ic(myid+1),mpi_integer4, &
                     rval,sg%ic,sg%id,mpi_integer4,   &
                     iocpu,sg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(rval)
  end subroutine clm_writerec_integer_1d_par_sg

  subroutine clm_writerec_integer_2d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, nv1, k, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1))
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_integer4, &
                         rval(:,k),sg%ic,sg%id,mpi_integer4,    &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1))
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_integer4, &
                         rval,sg%ic,sg%id,mpi_integer4,         &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
    end if
    deallocate(rval)
  end subroutine clm_writerec_integer_2d_par_sg

  subroutine clm_writerec_integer_3d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, nv1, nv2, n, k, nn, kk
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1,nv2))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_integer4, &
                           rval(:,k,n),sg%ic,sg%id,mpi_integer4,     &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv2
      icount(2) = nv1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1,1))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_integer4, &
                           rval,sg%ic,sg%id,mpi_integer4,            &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_writerec_integer_3d_par_sg

  subroutine clm_writerec_real4_1d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk4), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns))
    else
      allocate(rval(1))
    end if
    call mpi_gatherv(xval,sg%ic(myid+1),mpi_real4, &
                     rval,sg%ic,sg%id,mpi_real4,   &
                     iocpu,sg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
#ifdef DEBUG
      do concurrent (i = 1:sg%ns)
        if ( (rval(i) /= rval(i)) .or. &
             ((rval(i) > 0.0_rk4) .eqv. (rval(i) <= 0.0_rk4)) ) then
          rval(i) = 0.0_rk4
        end if
      end do
#endif
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(rval)
  end subroutine clm_writerec_real4_1d_par_sg

  subroutine clm_writerec_real4_2d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk4), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, nv1, k, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1))
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_real4, &
                         rval(:,k),sg%ic,sg%id,mpi_real4,    &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
#ifdef DEBUG
      do concurrent (i = 1:sg%ns, k = 1:nv1)
        if ( (rval(i,k) /= rval(i,k)) .or. &
             ((rval(i,k) > 0.0_rk4) .eqv. (rval(i,k) <= 0.0_rk4)) ) then
          rval(i,k) = 0.0_rk4
        end if
      end do
#endif
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1))
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_real4, &
                         rval,sg%ic,sg%id,mpi_real4,         &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
    end if
    deallocate(rval)
  end subroutine clm_writerec_real4_2d_par_sg

  subroutine clm_writerec_real4_3d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk4), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, nv1, nv2, n, k, nn, kk
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1,nv2))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_real4, &
                           rval(:,k,n),sg%ic,sg%id,mpi_real4,     &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
#ifdef DEBUG
      do concurrent (i = 1:sg%ns, k = 1:nv1, n = 1:nv2)
        if ( (rval(i,k,n) /= rval(i,k,n)) .or. &
             ((rval(i,k,n) > 0.0_rk4) .eqv. (rval(i,k,n) <= 0.0_rk4)) ) then
          rval(i,k,n) = 0.0_rk4
        end if
      end do
#endif
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv2
      icount(2) = nv1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1,1))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_real4, &
                           rval,sg%ic,sg%id,mpi_real4,            &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_writerec_real4_3d_par_sg

  subroutine clm_writerec_real8_1d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk8), dimension(:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns))
    else
      allocate(rval(1))
    end if
    call mpi_gatherv(xval,sg%ic(myid+1),mpi_real8, &
                     rval,sg%ic,sg%id,mpi_real8,   &
                     iocpu,sg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
#ifdef DEBUG
      do concurrent (i = 1:sg%ns)
        if ( (rval(i) /= rval(i)) .or. &
             ((rval(i) > 0.0_rk8) .eqv. (rval(i) <= 0.0_rk8)) ) then
          rval(i) = 0.0_rk8
        end if
      end do
#endif
      do concurrent (i = 1:sg%ns)
        if ( abs(rval(i)) > huge(0.0_rk8) ) rval(i) = huge(0.0_rk8)
        if ( (rval(i) /= rval(i)) .or. &
             ((rval(i) > 0.0_rk8) .eqv. (rval(i) <= 0.0_rk8)) ) then
          rval(i) = 1.0e20_rk8
        end if
      end do
      istart(2) = nt
      istart(1) = 1
      icount(2) = 1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:2),icount(1:2))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(rval)
  end subroutine clm_writerec_real8_1d_par_sg

  subroutine clm_writerec_real8_2d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk8), dimension(:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, nv1, k, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1))
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_real8, &
                         rval(:,k),sg%ic,sg%id,mpi_real8,    &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
#ifdef DEBUG
      do concurrent (i = 1:sg%ns, k = 1:nv1)
        if ( (rval(i,k) /= rval(i,k)) .or. &
             ((rval(i,k) > 0.0_rk8) .eqv. (rval(i,k) <= 0.0_rk8)) ) then
          rval(i,k) = 0.0_rk8
        end if
      end do
#endif
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = nv1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1))
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk),sg%ic(myid+1),mpi_real8, &
                         rval,sg%ic,sg%id,mpi_real8,         &
                         iocpu,sg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
      end do
    end if
    deallocate(rval)
  end subroutine clm_writerec_real8_2d_par_sg

  subroutine clm_writerec_real8_3d_par_sg(ncid,vname,xval,sg,nt)
    implicit none
    integer(ik4) :: i
    type(clm_filetype), intent(in) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:), intent(in) :: xval
    type(subgrid_type), intent(in) :: sg
    integer(ik4), intent(in) :: nt
    real(rk8), dimension(:,:,:), allocatable :: rval
    integer(ik4) :: ivarid, mpierr, nv1, nv2, n, k, nn, kk
    nv1 = size(xval,2)
    nv2 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(rval(sg%ns,nv1,nv2))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_real8, &
                           rval(:,k,n),sg%ic,sg%id,mpi_real8,     &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
#ifdef DEBUG
      do concurrent (i = 1:sg%ns, k = 1:nv1, n = 1:nv2)
        if ( (rval(i,k,n) /= rval(i,k,n)) .or. &
             ((rval(i,k,n) > 0.0_rk8) .eqv. (rval(i,k,n) <= 0.0_rk8)) ) then
          rval(i,k,n) = 0.0_rk8
        end if
      end do
#endif
      istart(4) = nt
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = nv2
      icount(2) = nv1
      icount(1) = sg%ns
      incstat = clm_put_var(ncid%ncid,ivarid,rval,istart(1:4),icount(1:4))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    else
      allocate(rval(1,1,1))
      do n = 1, nv2
        nn = lbound(xval,3)+(n-1)
        do k = 1, nv1
          kk = lbound(xval,2)+(k-1)
          call mpi_gatherv(xval(:,kk,nn),sg%ic(myid+1),mpi_real8, &
                           rval,sg%ic,sg%id,mpi_real8,            &
                           iocpu,sg%icomm,mpierr)
          if ( mpierr /= mpi_success ) then
            call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
          end if
        end do
      end do
    end if
    deallocate(rval)
  end subroutine clm_writerec_real8_3d_par_sg

  ! Packing reuses the gridcell IDs built during surface-grid initialization.
  subroutine clm_writevar_logical_2d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    integer(ik4), pointer, contiguous :: packed(:,:)
    logical, dimension(:), allocatable :: lval
    integer(ik4) :: i, j, ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(numg))
    else
      allocate(lval(1))
    end if
    call mpi_gatherv(xval,gg%gc(myid+1),mpi_logical, &
                     lval,gg%gc,gg%gd,mpi_logical,   &
                     iocpu,gg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      gridmask_id => gg%gcmask_id
      packed => ncid%i4buf
      do concurrent (i = iout1:iout2, j = jout1:jout2)
        if ( gridmask_id(j,i) > 0 ) then
          if ( lval(gridmask_id(j,i)) ) then
            packed(j,i) = 1
          else
            packed(j,i) = 0
          end if
        end if
      end do
      istart(2) = 1
      istart(1) = 1
      icount(2) = niout
      icount(1) = njout
      incstat = clm_put_var(ncid%ncid,ivarid,ncid%i4buf, &
                             istart(1:2),icount(1:2), &
                               host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(lval)
  end subroutine clm_writevar_logical_2d_par_gg

  subroutine clm_writevar_logical_3d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    integer(ik4), pointer, contiguous :: packed(:,:)
    logical, dimension(:), allocatable :: lval
    integer(ik4) :: i, j, k, nv1, ivarid, mpierr, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(numg))
    else
      allocate(lval(1))
    end if
    do k = 1, nv1
      kk = lbound(xval,2)+(k-1)
      call mpi_gatherv(xval(:,kk),gg%gc(myid+1),mpi_logical, &
                       lval,gg%gc,gg%gd,mpi_logical,   &
                       iocpu,gg%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
      if ( myid == iocpu ) then
        gridmask_id => gg%gcmask_id
        packed => ncid%i4buf
        do concurrent (i = iout1:iout2, j = jout1:jout2)
          if ( gridmask_id(j,i) > 0 ) then
            if ( lval(gridmask_id(j,i)) ) then
              packed(j,i) = 1
            else
              packed(j,i) = 0
            end if
          end if
        end do
        istart(3) = k
        istart(2) = 1
        istart(1) = 1
        icount(3) = 1
        icount(2) = niout
        icount(1) = njout
        incstat = clm_put_var(ncid%ncid,ivarid,ncid%i4buf, &
                               istart(1:3),icount(1:3), &
                                 host_source=.true.)
        call clm_checkncerr(__FILE__,__LINE__, &
          'Error write '//vname//' to file '//trim(ncid%fname))
      end if
    end do
    deallocate(lval)
  end subroutine clm_writevar_logical_3d_par_gg

  subroutine clm_writevar_logical_4d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    integer(ik4), pointer, contiguous :: packed(:,:)
    logical, dimension(:), allocatable :: lval
    integer(ik4) :: i, j, k, l, nv1, nv3, ivarid, mpierr
    integer(ik4) :: kk, ll
    nv1 = size(xval,2)
    nv3 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(numg))
    else
      allocate(lval(1))
    end if
    do l = 1, nv3
      ll = lbound(xval,3)+(l-1)
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk,ll),gg%gc(myid+1),mpi_logical, &
                         lval,gg%gc,gg%gd,mpi_logical,            &
                         iocpu,gg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
        if ( myid == iocpu ) then
          gridmask_id => gg%gcmask_id
          packed => ncid%i4buf
          do concurrent (i = iout1:iout2, j = jout1:jout2)
            if ( gridmask_id(j,i) > 0 ) then
              if ( lval(gridmask_id(j,i)) ) then
                packed(j,i) = 1
              else
                packed(j,i) = 0
              end if
            end if
          end do
          istart(4) = l
          istart(3) = k
          istart(2) = 1
          istart(1) = 1
          icount(4) = 1
          icount(3) = 1
          icount(2) = niout
          icount(1) = njout
          incstat = clm_put_var(ncid%ncid,ivarid,ncid%i4buf, &
                                 istart(1:4),icount(1:4), &
                                   host_source=.true.)
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error write '//vname//' to file '//trim(ncid%fname))
        end if
      end do
    end do
    deallocate(lval)
  end subroutine clm_writevar_logical_4d_par_gg

  subroutine clm_writevar_integer_2d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    integer(ik4), pointer, contiguous :: packed(:,:)
    integer(ik4), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    call mpi_gatherv(xval,gg%gc(myid+1),mpi_integer4, &
                     ival,gg%gc,gg%gd,mpi_integer4,   &
                     iocpu,gg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      gridmask_id => gg%gcmask_id
      packed => ncid%i4buf
      do concurrent (i = iout1:iout2, j = jout1:jout2)
        if ( gridmask_id(j,i) > 0 ) then
          packed(j,i) = ival(gridmask_id(j,i))
        end if
      end do
      istart(2) = 1
      istart(1) = 1
      icount(2) = niout
      icount(1) = njout
      incstat = clm_put_var(ncid%ncid,ivarid,ncid%i4buf, &
                             istart(1:2),icount(1:2), &
                               host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(ival)
  end subroutine clm_writevar_integer_2d_par_gg

  subroutine clm_writevar_integer_3d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    integer(ik4), pointer, contiguous :: packed(:,:)
    integer(ik4), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, k, nv1, ivarid, mpierr, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    do k = 1, nv1
      kk = lbound(xval,2)+(k-1)
      call mpi_gatherv(xval(:,kk),gg%gc(myid+1),mpi_integer4, &
                       ival,gg%gc,gg%gd,mpi_integer4,         &
                       iocpu,gg%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
      if ( myid == iocpu ) then
        gridmask_id => gg%gcmask_id
        packed => ncid%i4buf
        do concurrent (i = iout1:iout2, j = jout1:jout2)
          if ( gridmask_id(j,i) > 0 ) then
            packed(j,i) = ival(gridmask_id(j,i))
          end if
        end do
        istart(3) = k
        istart(2) = 1
        istart(1) = 1
        icount(3) = 1
        icount(2) = niout
        icount(1) = njout
        incstat = clm_put_var(ncid%ncid,ivarid,ncid%i4buf, &
                               istart(1:3),icount(1:3), &
                                 host_source=.true.)
        call clm_checkncerr(__FILE__,__LINE__, &
          'Error write '//vname//' to file '//trim(ncid%fname))
      end if
    end do
    deallocate(ival)
  end subroutine clm_writevar_integer_3d_par_gg

  subroutine clm_writevar_integer_4d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    integer(ik4), pointer, contiguous :: packed(:,:)
    integer(ik4), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, k, l, nv1, nv3, ivarid, mpierr
    integer(ik4) :: kk, ll
    nv1 = size(xval,2)
    nv3 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    do l = 1, nv3
      ll = lbound(xval,3)+(l-1)
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk,ll),gg%gc(myid+1),mpi_integer4, &
                         ival,gg%gc,gg%gd,mpi_integer4,            &
                         iocpu,gg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
        if ( myid == iocpu ) then
          gridmask_id => gg%gcmask_id
          packed => ncid%i4buf
          do concurrent (i = iout1:iout2, j = jout1:jout2)
            if ( gridmask_id(j,i) > 0 ) then
              packed(j,i) = ival(gridmask_id(j,i))
            end if
          end do
          istart(4) = l
          istart(3) = k
          istart(2) = 1
          istart(1) = 1
          icount(4) = 1
          icount(3) = 1
          icount(2) = niout
          icount(1) = njout
          incstat = clm_put_var(ncid%ncid,ivarid,ncid%i4buf, &
                                 istart(1:4),icount(1:4), &
                                   host_source=.true.)
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error write '//vname//' to file '//trim(ncid%fname))
        end if
      end do
    end do
    deallocate(ival)
  end subroutine clm_writevar_integer_4d_par_gg

  subroutine clm_writevar_real4_2d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    real(rk4), pointer, contiguous :: packed(:,:)
    real(rk4), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    call mpi_gatherv(xval,gg%gc(myid+1),mpi_real4, &
                     ival,gg%gc,gg%gd,mpi_real4,   &
                     iocpu,gg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      gridmask_id => gg%gcmask_id
      packed => ncid%r4buf
      do concurrent (i = iout1:iout2, j = jout1:jout2)
        if ( gridmask_id(j,i) > 0 ) then
          packed(j,i) = ival(gridmask_id(j,i))
        end if
      end do
      istart(2) = 1
      istart(1) = 1
      icount(2) = niout
      icount(1) = njout
      incstat = clm_put_var(ncid%ncid,ivarid,ncid%r4buf, &
                             istart(1:2),icount(1:2), &
                               host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(ival)
  end subroutine clm_writevar_real4_2d_par_gg

  subroutine clm_writevar_real4_3d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    real(rk4), pointer, contiguous :: packed(:,:)
    real(rk4), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, k, nv1, ivarid, mpierr, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    do k = 1, nv1
      kk = lbound(xval,2)+(k-1)
      call mpi_gatherv(xval(:,kk),gg%gc(myid+1),mpi_real4, &
                       ival,gg%gc,gg%gd,mpi_real4,         &
                       iocpu,gg%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
      if ( myid == iocpu ) then
        gridmask_id => gg%gcmask_id
        packed => ncid%r4buf
        do concurrent (i = iout1:iout2, j = jout1:jout2)
          if ( gridmask_id(j,i) > 0 ) then
            packed(j,i) = ival(gridmask_id(j,i))
          end if
        end do
        istart(3) = k
        istart(2) = 1
        istart(1) = 1
        icount(3) = 1
        icount(2) = niout
        icount(1) = njout
        incstat = clm_put_var(ncid%ncid,ivarid,ncid%r4buf, &
                               istart(1:3),icount(1:3), &
                                 host_source=.true.)
        call clm_checkncerr(__FILE__,__LINE__, &
          'Error write '//vname//' to file '//trim(ncid%fname))
      end if
    end do
    deallocate(ival)
  end subroutine clm_writevar_real4_3d_par_gg

  subroutine clm_writevar_real4_4d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    real(rk4), pointer, contiguous :: packed(:,:)
    real(rk4), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, k, l, nv1, nv3, ivarid, mpierr
    integer(ik4) :: kk, ll
    nv1 = size(xval,2)
    nv3 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    do l = 1, nv3
      ll = lbound(xval,3)+(l-1)
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk,ll),gg%gc(myid+1),mpi_real4, &
                         ival,gg%gc,gg%gd,mpi_real4,            &
                         iocpu,gg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
        if ( myid == iocpu ) then
          gridmask_id => gg%gcmask_id
          packed => ncid%r4buf
          do concurrent (i = iout1:iout2, j = jout1:jout2)
            if ( gridmask_id(j,i) > 0 ) then
              packed(j,i) = ival(gridmask_id(j,i))
            end if
          end do
          istart(4) = l
          istart(3) = k
          istart(2) = 1
          istart(1) = 1
          icount(4) = 1
          icount(3) = 1
          icount(2) = niout
          icount(1) = njout
          incstat = clm_put_var(ncid%ncid,ivarid,ncid%r4buf, &
                                 istart(1:4),icount(1:4), &
                                   host_source=.true.)
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error write '//vname//' to file '//trim(ncid%fname))
        end if
      end do
    end do
    deallocate(ival)
  end subroutine clm_writevar_real4_4d_par_gg

  subroutine clm_writevar_real8_2d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    real(rk8), pointer, contiguous :: packed(:,:)
    real(rk8), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    call mpi_gatherv(xval,gg%gc(myid+1),mpi_real8, &
                     ival,gg%gc,gg%gd,mpi_real8,   &
                     iocpu,gg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      gridmask_id => gg%gcmask_id
      packed => ncid%r8buf
      do concurrent (i = iout1:iout2, j = jout1:jout2)
        if ( gridmask_id(j,i) > 0 ) then
          packed(j,i) = ival(gridmask_id(j,i))
        end if
      end do
      istart(2) = 1
      istart(1) = 1
      icount(2) = niout
      icount(1) = njout
      incstat = clm_put_var(ncid%ncid,ivarid,ncid%r8buf, &
                             istart(1:2),icount(1:2), &
                               host_source=.true.)
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(ival)
  end subroutine clm_writevar_real8_2d_par_gg

  subroutine clm_writevar_real8_3d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    real(rk8), pointer, contiguous :: packed(:,:)
    real(rk8), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, k, nv1, ivarid, mpierr, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    do k = 1, nv1
      kk = lbound(xval,2)+(k-1)
      call mpi_gatherv(xval(:,kk),gg%gc(myid+1),mpi_real8, &
                       ival,gg%gc,gg%gd,mpi_real8,         &
                       iocpu,gg%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
      if ( myid == iocpu ) then
        gridmask_id => gg%gcmask_id
        packed => ncid%r8buf
        do concurrent (i = iout1:iout2, j = jout1:jout2)
          if ( gridmask_id(j,i) > 0 ) then
            packed(j,i) = ival(gridmask_id(j,i))
          end if
        end do
        istart(3) = k
        istart(2) = 1
        istart(1) = 1
        icount(3) = 1
        icount(2) = niout
        icount(1) = njout
        incstat = clm_put_var(ncid%ncid,ivarid,ncid%r8buf, &
                               istart(1:3),icount(1:3), &
                                 host_source=.true.)
        call clm_checkncerr(__FILE__,__LINE__, &
          'Error write '//vname//' to file '//trim(ncid%fname))
      end if
    end do
    deallocate(ival)
  end subroutine clm_writevar_real8_3d_par_gg

  subroutine clm_writevar_real8_4d_par_gg(ncid,vname,xval,gg)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    real(rk8), pointer, contiguous :: packed(:,:)
    real(rk8), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, k, l, nv1, nv3, ivarid, mpierr
    integer(ik4) :: kk, ll
    nv1 = size(xval,2)
    nv3 = size(xval,3)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    do l = 1, nv3
      ll = lbound(xval,3)+(l-1)
      do k = 1, nv1
        kk = lbound(xval,2)+(k-1)
        call mpi_gatherv(xval(:,kk,ll),gg%gc(myid+1),mpi_real8, &
                         ival,gg%gc,gg%gd,mpi_real8,            &
                         iocpu,gg%icomm,mpierr)
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
        end if
        if ( myid == iocpu ) then
          gridmask_id => gg%gcmask_id
          packed => ncid%r8buf
          do concurrent (i = iout1:iout2, j = jout1:jout2)
            if ( gridmask_id(j,i) > 0 ) then
              packed(j,i) = ival(gridmask_id(j,i))
            end if
          end do
          istart(4) = l
          istart(3) = k
          istart(2) = 1
          istart(1) = 1
          icount(4) = 1
          icount(3) = 1
          icount(2) = niout
          icount(1) = njout
          incstat = clm_put_var(ncid%ncid,ivarid,ncid%r8buf, &
                                 istart(1:4),icount(1:4), &
                                   host_source=.true.)
          call clm_checkncerr(__FILE__,__LINE__, &
            'Error write '//vname//' to file '//trim(ncid%fname))
        end if
      end do
    end do
    deallocate(ival)
  end subroutine clm_writevar_real8_4d_par_gg

  subroutine clm_writerec_logical_2d_par_gg(ncid,vname,xval,gg,nt)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    integer(ik4), pointer, contiguous :: packed(:,:)
    integer(ik4), intent(in) :: nt
    logical, dimension(:), allocatable :: lval
    integer(ik4) :: i, j, ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(numg))
    else
      allocate(lval(1))
    end if
    call mpi_gatherv(xval,gg%gc(myid+1),mpi_logical, &
                     lval,gg%gc,gg%gd,mpi_logical,   &
                     iocpu,gg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      gridmask_id => gg%gcmask_id
      packed => ncid%i4buf
      do concurrent (i = iout1:iout2, j = jout1:jout2)
        if ( gridmask_id(j,i) > 0 ) then
          if ( lval(gridmask_id(j,i)) ) then
            packed(j,i) = 1
          else
            packed(j,i) = 0
          end if
        end if
      end do
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = niout
      icount(1) = njout
      incstat = clm_put_var(ncid%ncid,ivarid,ncid%i4buf, &
                             istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(lval)
  end subroutine clm_writerec_logical_2d_par_gg

  subroutine clm_writerec_integer_2d_par_gg(ncid,vname,xval,gg,nt)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    integer(ik4), pointer, contiguous :: packed(:,:)
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    call mpi_gatherv(xval,gg%gc(myid+1),mpi_integer4, &
                     ival,gg%gc,gg%gd,mpi_integer4,   &
                     iocpu,gg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      gridmask_id => gg%gcmask_id
      packed => ncid%i4buf
      do concurrent (i = iout1:iout2, j = jout1:jout2)
        if ( gridmask_id(j,i) > 0 ) then
          packed(j,i) = ival(gridmask_id(j,i))
        end if
      end do
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = niout
      icount(1) = njout
      incstat = clm_put_var(ncid%ncid,ivarid,ncid%i4buf, &
                             istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(ival)
  end subroutine clm_writerec_integer_2d_par_gg

  subroutine clm_writerec_logical_3d_par_gg(ncid,vname,xval,gg,nt)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    logical, dimension(:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    integer(ik4), pointer, contiguous :: packed(:,:)
    integer(ik4), intent(in) :: nt
    logical, dimension(:), allocatable :: lval
    integer(ik4) :: i, j, k, nv1, ivarid, mpierr, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(lval(numg))
    else
      allocate(lval(1))
    end if
    do k = 1, nv1
      kk = lbound(xval,2)+(k-1)
      call mpi_gatherv(xval(:,kk),gg%gc(myid+1),mpi_logical, &
                       lval,gg%gc,gg%gd,mpi_logical,         &
                       iocpu,gg%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
      if ( myid == iocpu ) then
        gridmask_id => gg%gcmask_id
        packed => ncid%i4buf
        do concurrent (i = iout1:iout2, j = jout1:jout2)
          if ( gridmask_id(j,i) > 0 ) then
            if ( lval(gridmask_id(j,i)) ) then
              packed(j,i) = 1
            else
              packed(j,i) = 0
            end if
          end if
        end do
        istart(4) = nt
        istart(3) = k
        istart(2) = 1
        istart(1) = 1
        icount(4) = 1
        icount(3) = 1
        icount(2) = niout
        icount(1) = njout
        incstat = clm_put_var(ncid%ncid,ivarid,ncid%i4buf, &
                               istart(1:4),icount(1:4))
        call clm_checkncerr(__FILE__,__LINE__, &
          'Error write '//vname//' to file '//trim(ncid%fname))
      end if
    end do
    deallocate(lval)
  end subroutine clm_writerec_logical_3d_par_gg

  subroutine clm_writerec_integer_3d_par_gg(ncid,vname,xval,gg,nt)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    integer(ik4), dimension(:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    integer(ik4), pointer, contiguous :: packed(:,:)
    integer(ik4), intent(in) :: nt
    integer(ik4), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, k, nv1, ivarid, mpierr, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    do k = 1, nv1
      kk = lbound(xval,2)+(k-1)
      call mpi_gatherv(xval(:,kk),gg%gc(myid+1),mpi_integer4, &
                       ival,gg%gc,gg%gd,mpi_integer4,         &
                       iocpu,gg%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
      if ( myid == iocpu ) then
        gridmask_id => gg%gcmask_id
        packed => ncid%i4buf
        do concurrent (i = iout1:iout2, j = jout1:jout2)
          if ( gridmask_id(j,i) > 0 ) then
            packed(j,i) = ival(gridmask_id(j,i))
          end if
        end do
        istart(4) = nt
        istart(3) = k
        istart(2) = 1
        istart(1) = 1
        icount(4) = 1
        icount(3) = 1
        icount(2) = niout
        icount(1) = njout
        incstat = clm_put_var(ncid%ncid,ivarid,ncid%i4buf, &
                               istart(1:4),icount(1:4))
        call clm_checkncerr(__FILE__,__LINE__, &
          'Error write '//vname//' to file '//trim(ncid%fname))
      end if
    end do
    deallocate(ival)
  end subroutine clm_writerec_integer_3d_par_gg

  subroutine clm_writerec_real4_2d_par_gg(ncid,vname,xval,gg,nt)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    real(rk4), pointer, contiguous :: packed(:,:)
    integer(ik4), intent(in) :: nt
    real(rk4), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    call mpi_gatherv(xval,gg%gc(myid+1),mpi_real4, &
                     ival,gg%gc,gg%gd,mpi_real4,   &
                     iocpu,gg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      gridmask_id => gg%gcmask_id
      packed => ncid%r4buf
      do concurrent (i = iout1:iout2, j = jout1:jout2)
        if ( gridmask_id(j,i) > 0 ) then
          packed(j,i) = ival(gridmask_id(j,i))
        end if
      end do
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = niout
      icount(1) = njout
      incstat = clm_put_var(ncid%ncid,ivarid,ncid%r4buf, &
                             istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(ival)
  end subroutine clm_writerec_real4_2d_par_gg

  subroutine clm_writerec_real4_3d_par_gg(ncid,vname,xval,gg,nt)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    real(rk4), dimension(:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    real(rk4), pointer, contiguous :: packed(:,:)
    integer(ik4), intent(in) :: nt
    real(rk4), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, k, nv1, ivarid, mpierr, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    do k = 1, nv1
      kk = lbound(xval,2)+(k-1)
      call mpi_gatherv(xval(:,kk),gg%gc(myid+1),mpi_real4, &
                       ival,gg%gc,gg%gd,mpi_real4,         &
                       iocpu,gg%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
      if ( myid == iocpu ) then
        gridmask_id => gg%gcmask_id
        packed => ncid%r4buf
        do concurrent (i = iout1:iout2, j = jout1:jout2)
          if ( gridmask_id(j,i) > 0 ) then
            packed(j,i) = ival(gridmask_id(j,i))
          end if
        end do
        istart(4) = nt
        istart(3) = k
        istart(2) = 1
        istart(1) = 1
        icount(4) = 1
        icount(3) = 1
        icount(2) = niout
        icount(1) = njout
        incstat = clm_put_var(ncid%ncid,ivarid,ncid%r4buf, &
                               istart(1:4),icount(1:4))
        call clm_checkncerr(__FILE__,__LINE__, &
          'Error write '//vname//' to file '//trim(ncid%fname))
      end if
    end do
    deallocate(ival)
  end subroutine clm_writerec_real4_3d_par_gg

  subroutine clm_writerec_real8_2d_par_gg(ncid,vname,xval,gg,nt)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    real(rk8), pointer, contiguous :: packed(:,:)
    integer(ik4), intent(in) :: nt
    real(rk8), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, ivarid, mpierr
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    call mpi_gatherv(xval,gg%gc(myid+1),mpi_real8, &
                     ival,gg%gc,gg%gd,mpi_real8,   &
                     iocpu,gg%icomm,mpierr)
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
    if ( myid == iocpu ) then
      gridmask_id => gg%gcmask_id
      packed => ncid%r8buf
      do concurrent (i = iout1:iout2, j = jout1:jout2)
        if ( gridmask_id(j,i) > 0 ) then
          packed(j,i) = ival(gridmask_id(j,i))
        end if
      end do
      istart(3) = nt
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = niout
      icount(1) = njout
      incstat = clm_put_var(ncid%ncid,ivarid,ncid%r8buf, &
                             istart(1:3),icount(1:3))
      call clm_checkncerr(__FILE__,__LINE__, &
        'Error write '//vname//' to file '//trim(ncid%fname))
    end if
    deallocate(ival)
  end subroutine clm_writerec_real8_2d_par_gg

  subroutine clm_writerec_real8_3d_par_gg(ncid,vname,xval,gg,nt)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: vname
    real(rk8), dimension(:,:), intent(in) :: xval
    type(processor_type), intent(in) :: gg
    integer(ik4), pointer, contiguous :: gridmask_id(:,:)
    real(rk8), pointer, contiguous :: packed(:,:)
    integer(ik4), intent(in) :: nt
    real(rk8), dimension(:), allocatable :: ival
    integer(ik4) :: i, j, k, nv1, ivarid, mpierr, kk
    nv1 = size(xval,2)
    if ( myid == iocpu ) then
      ivarid = searchvar(ncid,vname)
      allocate(ival(numg))
    else
      allocate(ival(1))
    end if
    do k = 1, nv1
      kk = lbound(xval,2)+(k-1)
      call mpi_gatherv(xval(:,kk),gg%gc(myid+1),mpi_real8, &
                       ival,gg%gc,gg%gd,mpi_real8,         &
                       iocpu,gg%icomm,mpierr)
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
      if ( myid == iocpu ) then
        gridmask_id => gg%gcmask_id
        packed => ncid%r8buf
        do concurrent (i = iout1:iout2, j = jout1:jout2)
          if ( gridmask_id(j,i) > 0 ) then
            packed(j,i) = ival(gridmask_id(j,i))
          end if
        end do
        istart(4) = nt
        istart(3) = k
        istart(2) = 1
        istart(1) = 1
        icount(4) = 1
        icount(3) = 1
        icount(2) = niout
        icount(1) = njout
        incstat = clm_put_var(ncid%ncid,ivarid,ncid%r8buf, &
                               istart(1:4),icount(1:4))
        call clm_checkncerr(__FILE__,__LINE__, &
          'Error write '//vname//' to file '//trim(ncid%fname))
      end if
    end do
    deallocate(ival)
  end subroutine clm_writerec_real8_3d_par_gg

  subroutine clm_syncfile(ncid)
    implicit none
    type(clm_filetype), intent(inout) :: ncid
    if ( myid == iocpu ) then
      if ( lsync ) then
#ifdef ASYNC_NETCDF
        if ( clm_queue_writes ) then
          incstat = async_netcdf_sync(ncid%ncid)
        else
          incstat = nf90_sync(ncid%ncid)
        end if
#else
        incstat = nf90_sync(ncid%ncid)
#endif
        call clm_checkncerr(__FILE__,__LINE__,'Error sync '//trim(ncid%fname))
      end if
    end if
  end subroutine clm_syncfile

  subroutine test_clmhelper
    implicit none
    type(clm_filetype) :: ncid
    logical, pointer, contiguous, dimension(:) :: xval
    integer(ik4), pointer, contiguous, dimension(:) :: ival
    call clm_createfile('peppe.nc',ncid)
    call clm_adddim(ncid,'pippo',gcomm_pft%ns)
    call clm_adddim(ncid,'jx',njout)
    call clm_adddim(ncid,'iy',niout)
    call clm_addvar(clmvar_logical,ncid,'test',['pippo'], &
            long_name='pillo',units='pallo')
    call clm_addvar(clmvar_integer,ncid,'mask',['jx','iy'], &
            long_name='mask',units='1')
    call clm_enddef(ncid)
    allocate(xval(gcomm_pft%is:gcomm_pft%ie))
    allocate(ival(procinfo%ncells))
    ival = 1
    xval = .false.
    if ( myid == 1 ) xval = .true.
    call clm_writevar(ncid,'test',xval,gcomm_pft)
    call clm_writevar(ncid,'mask',ival,procinfo)
    deallocate(xval)
    deallocate(ival)
    call clm_closefile(ncid)
  end subroutine test_clmhelper

end module mod_clm_nchelper
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
