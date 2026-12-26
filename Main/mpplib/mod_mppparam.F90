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

module mod_mppparam

  ! ========================================================================
  !
  ! ---------------------------
  ! DEVELOPER NOTE October 2026
  ! ---------------------------
  !
  ! The real(rk8), real(rk4), integer(ik4) and logical versions of most
  ! routines are now generated from the templates mpp_tk_*.inc.
  !                         TK = type/kind
  ! They are written in terms of TK_* macros for data type, MPI datatype,
  ! work buffers and routine names.
  ! Each template is included once per kind, after the mpp_tk_<kind>.inc
  ! header which sets the macros to the names used in the generic
  ! interfaces above. Routines not meaningful for every kind are guarded
  ! in the templates by TK_REAL (real kinds only) or TK_LOGICAL (not for
  ! logical).
  ! This permits shrinking (A LOT) the number of lines, using standard
  ! pre processing. Look below for the relevant include lines.
  ! Strategy is:
  !                 1) Setup the kind type REAL8
  !                 2) Include the methods
  !                 3) Setup the kind type REAL4
  !                 4) Include AGAIN the methods
  !                 5) Only for Collectives, Distribute and Linear, the same
  !                    for the kind types INTEGER and LOGICAL
  !                 6) Cleanup the definitions
  ! Methods are:
  !                 1) Collectives
  !                 2) Distribute
  !                 3) Exchange
  !                 4) Subgrid
  !                 5) Linear
  ! IMPORTANT:
  !             MPI3 Library is now required. Removed untested old code.
  !
  ! ========================================================================

  use mod_intkinds, only : ik4, ik8
  use mod_realkinds, only : rk16, rk4, rk8, rkx
  use mod_dynparam, only : bdy_dm, bdy_nm, bdy_use_lehmann, calendar, clat, &
    clon, cntri, cntrj, dattyp, dayspy, dbgfrq, debug_level, domname, dpd, ds, &
    half_dayspy, high_nudge, i_band, i_crm, ibdyfrq, ical, ice1, ice2, ici1, &
    ici2, icii1, icii2, icross1, icross2, ide1, ide2, idi1, idi2, idii1, &
    idii2, idot1, idot2, idynamic, inpglob, iout1, iout2, ioutsg1, ioutsg2, &
    iproj, iy, iym1, iym1sg, iym2, iym2sg, iym3, iym3sg, iyp, iypsg, iysg, &
    jce1, jce2, jci1, jci2, jcii1, jcii2, jcross1, jcross2, jde1, jde2, jdi1, &
    jdi2, jdii1, jdii2, jdot1, jdot2, jout1, jout2, joutsg1, joutsg2, jx, &
    jxm1, jxm1sg, jxm2, jxm2sg, jxm3, jxm3sg, jxp, jxpsg, jxsg, kz, kzm1, &
    kzm2, kzp1, kzp2, kzp3, kzp4, low_nudge, medium_nudge, mo_a0, mo_divdamp, &
    mo_divfilter, mo_h, mo_lcap, mo_nadv, mo_nsound, mo_spectral_nudge, &
    mo_top_nudge, mo_ztop, mycomm, myid, nicross, nidot, niout, nioutsg, &
    niycpus, njcross, njdot, njout, njoutsg, njxcpus, nnsg, nproc, nsg, nspgd, &
    nspgx, nveg, plat, plon, ptop, sixteenth_dayspy, truelath, truelatl, &
    vernal_equinox
  use mod_constants, only : d_half, d_rfour, dmissval, smissval_r4
  use mod_runparams, only : namelistfile, prgname
  use mod_mpmessage, only : fatal
  use mod_memutil, only : assignpnt, getmem, relmem
  use mod_date, only : rcm_time_and_date, assignment(=), operator(+), &
    operator(-), operator(/=), operator(<), operator(<=), operator(==), &
    operator(>), operator(>=)
  use mod_stdio, only : stderr, stdout
  use netcdf
  use mod_regcm_types, only : masked_comm, model_area, mpi_comm
  use mpi_f08

  implicit none

  private

  public :: get_cartcomm
  public :: subgrid_mask_mean

  integer(ik4), public :: global_cross_istart, global_cross_iend
  integer(ik4), public :: global_cross_jstart, global_cross_jend
  integer(ik4), public :: global_dot_istart, global_dot_iend
  integer(ik4), public :: global_dot_jstart, global_dot_jend

  logical, parameter :: lreorder = .false.

  type(masked_comm), public :: lndcomm
  type(masked_comm), public :: ocncomm

  integer(ik4), public, parameter :: iocpu = 0 ! The id of the cpu doing I/O
  integer(ik4), public, parameter :: italk = 0 ! Who is doing the print ?

  public :: set_nproc, broadcast_params

  type(mpi_comm) :: cartesian_communicator
  type(mpi_comm) :: cartesian_row_communicator
  type(mpi_comm) :: cartesian_column_communicator
  !type(mpi_comm) :: node_local_communicator
  integer(ik4) :: ccid, ccio

  type(mpi_info), public :: ncout_mpi_info = mpi_info_null

  type grid_nc_var2d
    character(len=64) :: varname
    integer(ik4) :: irec = -1
    integer(ik4) :: ncid = -1
    integer(ik4) :: varid = -1
    integer(ik4) :: nx = 0
    integer(ik4) :: ny = 0
    integer(ik4) :: mynx1 = 0
    integer(ik4) :: mynx2 = 0
    integer(ik4) :: myny1 = 0
    integer(ik4) :: myny2 = 0
    real(rk8), pointer, contiguous, dimension(:,:) :: val => null()
    real(rk8), pointer, contiguous, dimension(:,:) :: iobuf => null()
  end type grid_nc_var2d

  type grid_nc_var3d
    character(len=64) :: varname
    integer(ik4) :: irec = -1
    integer(ik4) :: ncid = -1
    integer(ik4) :: varid = -1
    integer(ik4) :: nx = 0
    integer(ik4) :: ny = 0
    integer(ik4) :: mynx1 = 0
    integer(ik4) :: mynx2 = 0
    integer(ik4) :: myny1 = 0
    integer(ik4) :: myny2 = 0
    integer(ik4) :: nz = 0
    real(rk8), pointer, contiguous, dimension(:,:,:) :: val => null()
    real(rk8), pointer, contiguous, dimension(:,:,:) :: iobuf => null()
  end type grid_nc_var3d

  type grid_nc_var4d
    character(len=64) :: varname
    integer(ik4) :: irec = -1
    integer(ik4) :: ncid = -1
    integer(ik4) :: varid = -1
    integer(ik4) :: nx = 0
    integer(ik4) :: ny = 0
    integer(ik4) :: mynx1 = 0
    integer(ik4) :: mynx2 = 0
    integer(ik4) :: myny1 = 0
    integer(ik4) :: myny2 = 0
    integer(ik4) :: nz = 0
    integer(ik4) :: nl = 0
    real(rk8), pointer, contiguous, dimension(:,:,:,:) :: val => null()
    real(rk8), pointer, contiguous, dimension(:,:,:,:) :: iobuf => null()
  end type grid_nc_var4d

  public :: grid_nc_var2d, grid_nc_var3d, grid_nc_var4d

  interface exchange_array
    module procedure exchange_array_r8, &
                     exchange_array_r4
  end interface exchange_array

  interface cyclic_exchange_array
    module procedure cyclic_exchange_array_r8, &
                     cyclic_exchange_array_r4
  end interface cyclic_exchange_array

  interface grid_nc_create
    module procedure grid_nc_create_var2d, &
                     grid_nc_create_var3d, &
                     grid_nc_create_var4d
  end interface grid_nc_create

  interface grid_nc_write
    module procedure grid_nc_write_var2d, &
                     grid_nc_write_var3d, &
                     grid_nc_write_var4d
  end interface grid_nc_write

  interface grid_nc_destroy
    module procedure grid_nc_destroy_var2d, &
                     grid_nc_destroy_var3d, &
                     grid_nc_destroy_var4d
  end interface grid_nc_destroy

  public :: grid_nc_create, grid_nc_write, grid_nc_destroy

  interface grid_distribute
    module procedure real8_2d_distribute,   &
                     real8_3d_distribute,   &
                     real8_4d_distribute,   &
                     real4_2d_distribute,   &
                     real4_3d_distribute,   &
                     real4_4d_distribute,   &
                     integer_2d_distribute, &
                     integer_3d_distribute, &
                     integer_4d_distribute, &
                     logical_2d_distribute, &
                     logical_3d_distribute, &
                     logical_4d_distribute
  end interface grid_distribute

  interface subgrid_distribute
    module procedure real8_2d_sub_distribute,   &
                     real8_3d_sub_distribute,   &
                     real4_2d_sub_distribute,   &
                     real4_3d_sub_distribute,   &
                     integer_2d_sub_distribute, &
                     integer_3d_sub_distribute, &
                     logical_2d_sub_distribute
  end interface subgrid_distribute

  interface grid_collect
    module procedure real8_2d_collect,    &
                     real8_2d_3d_collect, &
                     real8_3d_collect,    &
                     real8_3d_2d_collect, &
                     real8_4d_collect,    &
                     real8_4d_2d_collect, &
                     real4_2d_collect,    &
                     real4_2d_3d_collect, &
                     real4_3d_collect,    &
                     real4_3d_2d_collect, &
                     real4_4d_collect,    &
                     real4_4d_2d_collect, &
                     integer_2d_collect,  &
                     integer_3d_collect,  &
                     integer_4d_collect,  &
                     logical_2d_collect
  end interface grid_collect

  interface subgrid_collect
    module procedure real8_2d_sub_collect,   &
                     real8_3d_sub_collect,   &
                     real4_2d_sub_collect,   &
                     real4_3d_sub_collect,   &
                     integer_2d_sub_collect, &
                     integer_3d_sub_collect, &
                     logical_2d_sub_collect
  end interface subgrid_collect

  interface exchange
    module procedure real8_2d_exchange, &
                     real8_3d_exchange, &
                     real8_4d_exchange, &
                     real4_2d_exchange, &
                     real4_3d_exchange, &
                     real4_4d_exchange
  end interface exchange

  interface exchange_lrbt
    module procedure real8_2d_exchange_left_right_bottom_top, &
                     real8_3d_exchange_left_right_bottom_top, &
                     real8_4d_exchange_left_right_bottom_top, &
                     real4_2d_exchange_left_right_bottom_top, &
                     real4_3d_exchange_left_right_bottom_top, &
                     real4_4d_exchange_left_right_bottom_top
  end interface exchange_lrbt

  interface exchange_lr
    module procedure real8_2d_exchange_left_right, &
                     real8_3d_exchange_left_right, &
                     real8_4d_exchange_left_right, &
                     real4_2d_exchange_left_right, &
                     real4_3d_exchange_left_right, &
                     real4_4d_exchange_left_right
  end interface exchange_lr

  interface exchange_bt
    module procedure real8_2d_exchange_bottom_top, &
                     real8_3d_exchange_bottom_top, &
                     real8_4d_exchange_bottom_top, &
                     real4_2d_exchange_bottom_top, &
                     real4_3d_exchange_bottom_top, &
                     real4_4d_exchange_bottom_top
  end interface exchange_bt

  interface exchange_lb
    module procedure real8_2d_exchange_left_bottom, &
                     real8_3d_exchange_left_bottom, &
                     real8_4d_exchange_left_bottom, &
                     real4_2d_exchange_left_bottom, &
                     real4_3d_exchange_left_bottom, &
                     real4_4d_exchange_left_bottom
  end interface exchange_lb

  interface exchange_rt
    module procedure real8_2d_exchange_right_top, &
                     real8_3d_exchange_right_top, &
                     real8_4d_exchange_right_top, &
                     real4_2d_exchange_right_top, &
                     real4_3d_exchange_right_top, &
                     real4_4d_exchange_right_top
  end interface exchange_rt

  interface exchange_bdy_lr
    module procedure real8_bdy_exchange_left_right, &
                     real4_bdy_exchange_left_right
  end interface exchange_bdy_lr

  interface exchange_bdy_bt
    module procedure real8_bdy_exchange_bottom_top, &
                     real4_bdy_exchange_bottom_top
  end interface exchange_bdy_bt

  interface grid_fill
    module procedure real8_2d_grid_fill_extend1, &
                     real8_2d_grid_fill_extend2, &
                     real4_2d_grid_fill_extend1, &
                     real4_2d_grid_fill_extend2
  end interface grid_fill

  interface bcast
    module procedure bcast_logical,           &
                     bcast_int4,              &
                     bcast_int8,              &
                     bcast_real4,             &
                     bcast_real8,             &
#ifdef QUAD_PRECISION
                     bcast_real16,            &
#endif
                     bcast_arr_logical,       &
                     bcast_arr_character,     &
                     bcast_arr_text_list,     &
                     bcast_arr_int4,          &
                     bcast_arr_int8,          &
                     bcast_arr_real4,         &
                     bcast_arr_real8,         &
                     bcast_matr_real8,        &
                     bcast_matr_real4,        &
                     bcast_rcm_time_and_date, &
                     bcast_arr_rcm_time_and_date
  end interface bcast

#ifdef QUAD_PRECISION
  interface sumall
    module procedure sumall_real16, &
                     sumall_real8, &
                     sumall_real4, &
                     sumall_1D_real8, &
                     sumall_1D_real4, &
                     sumall_int4,  &
                     sumall_int4_array, &
                     sumall_int8, &
                     sumall_int8_array
  end interface sumall
#else
  interface sumall
    module procedure sumall_real8, &
                     sumall_real4, &
                     sumall_1D_real8, &
                     sumall_1D_real4, &
                     sumall_int4,  &
                     sumall_int4_array, &
                     sumall_int8, &
                     sumall_int8_array
  end interface sumall
#endif

  interface c2l_ss
    module procedure cartesian_to_linear_integer_subgrid_subgrid,  &
                     cartesian_to_linear_logical_subgrid_subgrid,  &
                     cartesian_to_linear_real8_subgrid_subgrid,    &
                     cartesian_to_linear_real8_subgrid_subgrid_4d, &
                     cartesian_to_linear_real4_subgrid_subgrid,    &
                     cartesian_to_linear_real4_subgrid_subgrid_4d
  end interface c2l_ss

  interface c2l_gs
    module procedure cartesian_to_linear_integer_grid_subgrid, &
                     cartesian_to_linear_logical_grid_subgrid, &
                     cartesian_to_linear_real8_grid_subgrid,   &
                     cartesian_to_linear_real4_grid_subgrid
  end interface c2l_gs

  interface l2c_ss
    module procedure linear_to_cartesian_integer_subgrid_subgrid,  &
                     linear_to_cartesian_logical_subgrid_subgrid,  &
                     linear_to_cartesian_real8_subgrid_subgrid,    &
                     linear_to_cartesian_real8_subgrid_subgrid_4d, &
                     linear_to_cartesian_real4_subgrid_subgrid,    &
                     linear_to_cartesian_real4_subgrid_subgrid_4d
  end interface l2c_ss

  interface glb_c2l_ss
    module procedure global_to_linear_integer_subgrid_subgrid,       &
                     global_to_linear_logical_subgrid_subgrid,       &
                     global_to_linear_real8_subgrid_subgrid,         &
                     global_to_linear_real8_subgrid_subgrid_4d,      &
                     global_to_linear_real4_subgrid_subgrid,         &
                     global_to_linear_real4_subgrid_subgrid_4d,      &
                     global_to_linear_real4_real8_subgrid_subgrid,   &
                     global_to_linear_real4_real8_subgrid_subgrid_4d
  end interface glb_c2l_ss

  interface glb_c2l_gs
    module procedure global_to_linear_integer_grid_subgrid,    &
                     global_to_linear_logical_grid_subgrid,    &
                     global_to_linear_real8_grid_subgrid,      &
                     global_to_linear_real4_grid_subgrid,      &
                     global_to_linear_real4_real8_grid_subgrid
  end interface glb_c2l_gs

  interface glb_l2c_ss
    module procedure linear_to_global_integer_subgrid_subgrid,      &
                     linear_to_global_logical_subgrid_subgrid,      &
                     linear_to_global_real8_subgrid_subgrid,        &
                     linear_to_global_real8_subgrid_subgrid_4d,     &
                     linear_to_global_real4_subgrid_subgrid,        &
                     linear_to_global_real4_subgrid_subgrid_4d,     &
                     linear_to_global_real8_real4_subgrid_subgrid,  &
                     linear_to_global_real8_real4_subgrid_subgrid_4d
  end interface glb_l2c_ss

  interface reorder_glb_subgrid
     module procedure reorder_logical_global_subgrid_2d
  end interface reorder_glb_subgrid

  interface reorder_subgrid
    module procedure reorder_subgrid_2d_real8,   &
                     reorder_subgrid_2d3d_real8, &
                     reorder_subgrid_3d_real8,   &
                     reorder_subgrid_4d_real8,   &
                     reorder_subgrid_2d_real4,   &
                     reorder_subgrid_2d3d_real4, &
                     reorder_subgrid_3d_real4,   &
                     reorder_subgrid_4d_real4,   &
                     reorder_subgrid_2d_logical
  end interface reorder_subgrid

  interface reorder_add_subgrid
    module procedure reorder_add_subgrid_2d_real8,  &
                     reorder_add_subgrid_2d3d_real8, &
                     reorder_add_subgrid_3d_real8,   &
                     reorder_add_subgrid_2d_real4,   &
                     reorder_add_subgrid_2d3d_real4, &
                     reorder_add_subgrid_3d_real4
  end interface reorder_add_subgrid

  interface input_reorder
    module procedure input_reorder_real8, &
                     input_reorder_real4
  end interface input_reorder

  interface mypack
    module procedure mypack_logical_grid,        &
                     mypack_logical_subgrid,     &
                     mypack_integer_grid,        &
                     mypack_integer_subgrid,     &
                     mypack_real8_grid,          &
                     mypack_real8_subgrid,       &
                     mypack_real8_subgrid_4d,    &
                     mypack_real8_subgrid_slice, &
                     mypack_real4_grid,          &
                     mypack_real4_subgrid,       &
                     mypack_real4_subgrid_4d,    &
                     mypack_real4_subgrid_slice
  end interface mypack

  interface myunpack
    module procedure myunpack_logical_grid,              &
                     myunpack_logical_subgrid,           &
                     myunpack_integer_grid,              &
                     myunpack_integer_subgrid,           &
                     myunpack_real8_grid,                &
                     myunpack_real8_subgrid,             &
                     myunpack_real8_subgrid_4d,          &
                     myunpack_real8_subgrid_slice,       &
                     myunpack_real4_grid,                &
                     myunpack_real4_subgrid,             &
                     myunpack_real4_subgrid_4d,          &
                     myunpack_real4_subgrid_slice,       &
                     myunpack_real8_real4_grid,          &
                     myunpack_real8_real4_subgrid,       &
                     myunpack_real8_real4_subgrid_4d,    &
                     myunpack_real8_real4_subgrid_slice
  end interface myunpack

  interface mypack_global
    module procedure mypack_global_logical_grid,            &
                     mypack_global_logical_subgrid,         &
                     mypack_global_integer_grid,            &
                     mypack_global_integer_subgrid,         &
                     mypack_global_real8_grid,              &
                     mypack_global_real8_subgrid,           &
                     mypack_global_real8_subgrid_4d,        &
                     mypack_global_real8_subgrid_slice,     &
                     mypack_global_real4_grid,              &
                     mypack_global_real4_subgrid,           &
                     mypack_global_real4_subgrid_4d,        &
                     mypack_global_real4_subgrid_slice,     &
                     mypack_global_real4_real8_grid,        &
                     mypack_global_real4_real8_subgrid,     &
                     mypack_global_real4_real8_subgrid_4d,  &
                     mypack_global_real4_real8_subgrid_slice
  end interface mypack_global

  interface myunpack_global
    module procedure myunpack_global_logical_grid,              &
                     myunpack_global_logical_subgrid,           &
                     myunpack_global_integer_grid,              &
                     myunpack_global_integer_subgrid,           &
                     myunpack_global_real8_grid,                &
                     myunpack_global_real8_subgrid,             &
                     myunpack_global_real8_subgrid_4d,          &
                     myunpack_global_real8_subgrid_slice,       &
                     myunpack_global_real4_grid,                &
                     myunpack_global_real4_subgrid,             &
                     myunpack_global_real4_subgrid_4d,          &
                     myunpack_global_real4_subgrid_slice,       &
                     myunpack_global_real8_real4_grid,          &
                     myunpack_global_real8_real4_subgrid,       &
                     myunpack_global_real8_real4_subgrid_4d,    &
                     myunpack_global_real8_real4_subgrid_slice
  end interface myunpack_global

  interface cl_setup
    module procedure cl_setup_real8
    module procedure cl_setup_real4
  end interface cl_setup

  interface maxall
    module procedure maxall_real8
    module procedure maxall_real4
    module procedure maxall_integer4
  end interface maxall

  interface minall
    module procedure minall_real8
    module procedure minall_real4
    module procedure minall_integer4
  end interface minall


  interface cross2dot
    module procedure cross2dot2d
    module procedure cross2dot3d
  end interface cross2dot

  interface column_reduce
    module procedure real8_column_reduce
    module procedure real4_column_reduce
    module procedure int8_column_reduce
  end interface column_reduce

  interface row_reduce
    module procedure real8_row_reduce
    module procedure real4_row_reduce
    module procedure int8_row_reduce
  end interface row_reduce

  ! Sums that do not depend on the domain decomposition: each term is
  ! rounded to a 64 bit integer at a common power of two scale, and the
  ! integer sums are exact in any order.
  interface reproducible_sumall
    module procedure reproducible_sumall_1d
    module procedure reproducible_sumall_profile
  end interface reproducible_sumall

  interface reprosum_shift
    module procedure reprosum_shift_scalar
    module procedure reprosum_shift_array
  end interface reprosum_shift

  type(model_area), public :: ma

  real(rk8), pointer, contiguous, dimension(:) :: r8vector1 => null( )
  real(rk8), pointer, contiguous, dimension(:) :: r8vector2 => null( )
  real(rk4), pointer, contiguous, dimension(:) :: r4vector1 => null( )
  real(rk4), pointer, contiguous, dimension(:) :: r4vector2 => null( )
  integer(ik4), pointer, contiguous, dimension(:) :: i4vector1 => null( )
  integer(ik4), pointer, contiguous, dimension(:) :: i4vector2 => null( )
  logical, pointer, contiguous, dimension(:) :: lvector1 => null( )
  logical, pointer, contiguous, dimension(:) :: lvector2 => null( )
  integer(ik4), dimension(4) :: window
  integer(ik4), pointer, contiguous, dimension(:) :: windows
  integer(ik4), dimension(1), target :: ifake
  integer(ik4), pointer, contiguous, dimension(:) :: wincount
  integer(ik4), pointer, contiguous, dimension(:) :: windispl
  integer(ik4), allocatable :: collect_source(:,:)
  integer(ik4), allocatable :: collect_layout(:), collect_displ(:)
  integer(ik4) :: collect_bounds(4) = 0
  integer(ik4), parameter :: collect_batch_limit = 4
  integer(ik4) :: mpierr
  real(rk8), pointer, contiguous, dimension(:,:,:) :: r8subgrid
  real(rk4), pointer, contiguous, dimension(:,:,:) :: r4subgrid
  integer(ik4), pointer, contiguous, dimension(:,:,:) :: i4subgrid
  logical, pointer, contiguous, dimension(:,:,:) :: lsubgrid
  real(rk8), pointer, contiguous, dimension(:,:,:) :: global_r8subgrid
  real(rk4), pointer, contiguous, dimension(:,:,:) :: global_r4subgrid
  integer(ik4), pointer, contiguous, dimension(:,:,:) :: global_i4subgrid
  logical, pointer, contiguous, dimension(:,:,:) :: global_lsubgrid
  real(rk8), pointer, contiguous, dimension(:,:) :: global_r8grid
  real(rk4), pointer, contiguous, dimension(:,:) :: global_r4grid
  integer(ik4), pointer, contiguous, dimension(:,:) :: global_i4grid
  logical, pointer, contiguous, dimension(:,:) :: global_lgrid

  integer(ik4), parameter :: tag_bt = 1 ! FROM bottom TO top
  integer(ik4), parameter :: tag_tb = 2 ! FROM top TO bottom
  integer(ik4), parameter :: tag_lr = 3 ! FROM left TO right
  integer(ik4), parameter :: tag_rl = 4 ! FROM right TO left
  integer(ik4), parameter :: tag_brtl = 5 ! FROM bottomrigth TO topleft
  integer(ik4), parameter :: tag_tlbr = 6 ! FROM topleft TO bottomright
  integer(ik4), parameter :: tag_bltr = 7 ! FROM bottomleft TO topright
  integer(ik4), parameter :: tag_trbl = 8 ! FROM topright TO bottomleft

  public :: exchange, exchange_lb, exchange_rt
  public :: exchange_lr, exchange_bt, exchange_lrbt
  public :: exchange_bdy_lr, exchange_bdy_bt
  public :: grid_distribute, grid_collect, grid_fill
  public :: subgrid_distribute, subgrid_collect
  public :: uvcross2dot, uvdot2cross, cross2dot, psc2psd
  public :: tenxtouvten, uvtentotenx
  public :: bcast, sumall, maxall, minall
  public :: gather_r, gather_i
  public :: allgather_r, allgather_i
  public :: row_reduce, column_reduce
  public :: reproducible_sumall, reprosum_shift
  public :: reprosum_int, reprosum_real
  public :: reorder_subgrid, reorder_glb_subgrid, reorder_add_subgrid
  public :: input_reorder
  public :: trueforall
  public :: allsync
  public :: cl_setup, cl_dispose
  public :: c2l_gs, c2l_ss, l2c_ss
  public :: glb_c2l_gs, glb_c2l_ss, glb_l2c_ss
  public :: glb_l2c_ss2, glb_l2c_ss4

  logical, save, public :: on_device = .false.

  contains

  subroutine bcast_int8(ival)
    implicit none
    integer(ik8), intent(inout) :: ival
    call mpi_bcast(ival,1,mpi_integer8,iocpu,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_bcast error.')
    end if
#endif
  end subroutine bcast_int8

#include "mpp_tk_real8.inc"
#include "mpp_tk_collectives.inc"
#include "mpp_tk_real4.inc"
#include "mpp_tk_collectives.inc"
#include "mpp_tk_integer.inc"
#include "mpp_tk_collectives.inc"
#include "mpp_tk_logical.inc"
#include "mpp_tk_collectives.inc"
#include "mpp_tk_clear.inc"

#ifdef QUAD_PRECISION
  subroutine bcast_real16(rval)
    implicit none
    real(rk16), intent(inout) :: rval
    call mpi_bcast(rval,1,mpi_real16,iocpu,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_bcast error.')
    end if
#endif
  end subroutine bcast_real16
#endif

  subroutine bcast_arr_character(cval,is)
    implicit none
    character(len=*), intent(inout) :: cval
    integer(ik4), intent(in) :: is
    call mpi_bcast(cval,is,mpi_character,iocpu,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_bcast error.')
    end if
#endif
  end subroutine bcast_arr_character

  subroutine bcast_arr_text_list(cval,is)
    implicit none
    character(len=*), intent(inout), dimension(:) :: cval
    integer(ik4), intent(in) :: is
    call mpi_bcast(cval,is*size(cval),mpi_character,iocpu,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_bcast error.')
    end if
#endif
  end subroutine bcast_arr_text_list

  subroutine bcast_arr_int8(ival)
    implicit none
    integer(rk8), dimension(:), intent(inout) :: ival
    call mpi_bcast(ival,size(ival),mpi_integer8,iocpu,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_bcast error.')
    end if
#endif
  end subroutine bcast_arr_int8

  subroutine bcast_arr_rcm_time_and_date(x)
    implicit none
    type (rcm_time_and_date), dimension(:), intent(inout) :: x
    integer(ik4) :: n
    do n = 1, size(x)
      call bcast(x(n)%calendar)
      call bcast(x(n)%days_from_reference)
      call bcast(x(n)%second_of_day)
    end do
  end subroutine bcast_arr_rcm_time_and_date

  subroutine bcast_rcm_time_and_date(x)
    implicit none
    type (rcm_time_and_date), intent(inout) :: x
    call bcast(x%calendar)
    call bcast(x%days_from_reference)
    call bcast(x%second_of_day)
  end subroutine bcast_rcm_time_and_date

  subroutine trueforall(rlval,rtval)
    implicit none
    logical, intent(in) :: rlval
    logical, intent(out) :: rtval
    call mpi_allreduce(rlval,rtval,1,mpi_logical,mpi_lor,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_allreduce error.')
    end if
#endif
  end subroutine trueforall

#ifdef QUAD_PRECISION
  subroutine sumall_real16(rlval,rtval)
    implicit none
    real(rk16), intent(in) :: rlval
    real(rk16), intent(out) :: rtval
    call mpi_allreduce(rlval,rtval,1,mpi_real16,mpi_sum,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_allreduce error.')
    end if
#endif
  end subroutine sumall_real16
#endif

  subroutine sumall_int4_array(ilval,itval)
    implicit none
    integer(ik4), dimension(:), intent(in) :: ilval
    integer(ik4), dimension(:), intent(out) :: itval
    call mpi_allreduce(ilval,itval,size(itval),mpi_integer4, &
                       mpi_sum,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_allreduce error.')
    end if
#endif
  end subroutine sumall_int4_array

  subroutine sumall_int8(ilval,itval)
    implicit none
    integer(ik8), intent(in) :: ilval
    integer(ik8), intent(out) :: itval
    call mpi_allreduce(ilval,itval,1,mpi_integer8,mpi_sum,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_allreduce error.')
    end if
#endif
  end subroutine sumall_int8

  subroutine sumall_int8_array(ilval,itval)
    implicit none
    integer(ik8), dimension(:), intent(in) :: ilval
    integer(ik8), dimension(:), intent(out) :: itval
    call mpi_allreduce(ilval,itval,size(itval),mpi_integer8, &
                       mpi_sum,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_allreduce error.')
    end if
#endif
  end subroutine sumall_int8_array

  subroutine int8_column_reduce(m,g)
    implicit none
    integer(ik8), pointer, contiguous, dimension(:,:,:), intent(in) :: m
    integer(ik8), pointer, contiguous, dimension(:,:,:), intent(inout) :: g
    !$acc host_data use_device(m,g)
    call mpi_allreduce(m,g,size(m),mpi_integer8,mpi_sum, &
                       cartesian_column_communicator,mpierr)
    !$acc end host_data
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_allreduce error.')
    end if
#endif
  end subroutine int8_column_reduce

  subroutine int8_row_reduce(m,g)
    implicit none
    integer(ik8), pointer, contiguous, dimension(:,:,:), intent(in) :: m
    integer(ik8), pointer, contiguous, dimension(:,:,:), intent(inout) :: g
    !$acc host_data use_device(m,g)
    call mpi_allreduce(m,g,size(m),mpi_integer8,mpi_sum, &
                       cartesian_row_communicator,mpierr)
    !$acc end host_data
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_allreduce error.')
    end if
#endif
  end subroutine int8_row_reduce
  !
  ! Scale of a reproducible sum. amax is the local maximum of the absolute
  ! value of the terms, nterm a bound on the number of terms summed over
  ! all processors (the same on all of them). The returned shift is the
  ! same on all processors: the terms times 2**shift are below
  ! 2**62/nterm, so the sum of their nearest integers cannot overflow.
  !
  subroutine reprosum_shift_scalar(amax,nterm,shift)
    implicit none
    real(rk8), intent(in) :: amax
    integer(ik8), intent(in) :: nterm
    integer(ik4), intent(out) :: shift
    real(rk8) :: gmax
    call mpi_allreduce(amax,gmax,1,mpi_real8,mpi_max,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_allreduce error.')
    end if
#endif
    shift = shift_of(gmax,nterm)
  end subroutine reprosum_shift_scalar

  subroutine reprosum_shift_array(amax,nterm,shift)
    implicit none
    real(rk8), dimension(:), intent(in) :: amax
    integer(ik8), intent(in) :: nterm
    integer(ik4), dimension(:), intent(out) :: shift
    real(rk8), dimension(size(amax)) :: gmax
    integer(ik4) :: k
    call mpi_allreduce(amax,gmax,size(amax),mpi_real8,mpi_max, &
                       mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_allreduce error.')
    end if
#endif
    do k = 1, size(amax)
      shift(k) = shift_of(gmax(k),nterm)
    end do
  end subroutine reprosum_shift_array

  pure integer(ik4) function shift_of(gmax,nterm)
    implicit none
    real(rk8), intent(in) :: gmax
    integer(ik8), intent(in) :: nterm
    if ( gmax > 0.0_rk8 ) then
      ! gmax < 2**exponent(gmax), nterm < 2**exponent(nterm)
      shift_of = 62 - exponent(gmax) - exponent(real(max(nterm,1_ik8),rk8))
    else
      shift_of = 0
    end if
  end function shift_of

  ! A term of a reproducible sum, as an integer.
  pure elemental integer(ik8) function reprosum_int(x,shift)
!$acc routine seq
    implicit none
    real(rk8), intent(in) :: x
    integer(ik4), intent(in) :: shift
    reprosum_int = nint(scale(x,shift),ik8)
  end function reprosum_int

  ! The value of an integer sum of terms.
  pure elemental real(rk8) function reprosum_real(n,shift)
!$acc routine seq
    implicit none
    integer(ik8), intent(in) :: n
    integer(ik4), intent(in) :: shift
    reprosum_real = scale(real(n,rk8),-shift)
  end function reprosum_real
  !
  ! Sum over all the processors of the local terms x.
  !
  subroutine reproducible_sumall_1d(x,gsum)
    implicit none
    real(rk8), dimension(:), intent(in) :: x
    real(rk8), intent(out) :: gsum
    integer(ik8) :: nloc, nterm, isum, gisum
    integer(ik4) :: shift, n
    nloc = size(x)
    call sumall(nloc,nterm)
    call reprosum_shift(maxval(abs(x)),nterm,shift)
    isum = 0_ik8
    do n = 1, size(x)
      isum = isum + reprosum_int(x(n),shift)
    end do
    call sumall(isum,gisum)
    gsum = reprosum_real(gisum,shift)
  end subroutine reproducible_sumall_1d
  !
  ! Profile of the sums over all processors of f(j1:j2,i1:i2,k), for
  ! k = 1, size(gsum).
  !
  subroutine reproducible_sumall_profile(f,j1,j2,i1,i2,gsum)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(in) :: f
    integer(ik4), intent(in) :: j1, j2, i1, i2
    real(rk8), dimension(:), intent(out) :: gsum
    real(rk8), dimension(size(gsum)) :: amax
    integer(ik8), dimension(size(gsum)) :: isum, gisum
    integer(ik4), dimension(size(gsum)) :: shift
    integer(ik8) :: nloc, nterm
    integer(ik4) :: i, j, k
    nloc = int(j2-j1+1,ik8)*int(i2-i1+1,ik8)
    call sumall(nloc,nterm)
    do k = 1, size(gsum)
      amax(k) = 0.0_rk8
      do i = i1, i2
        do j = j1, j2
          amax(k) = max(amax(k),abs(real(f(j,i,k),rk8)))
        end do
      end do
    end do
    call reprosum_shift(amax,nterm,shift)
    do k = 1, size(gsum)
      isum(k) = 0_ik8
      do i = i1, i2
        do j = j1, j2
          isum(k) = isum(k) + reprosum_int(real(f(j,i,k),rk8),shift(k))
        end do
      end do
    end do
    call sumall(isum,gisum)
    do k = 1, size(gsum)
      gsum(k) = reprosum_real(gisum(k),shift(k))
    end do
  end subroutine reproducible_sumall_profile

  subroutine set_nproc
    implicit none
    integer(ik4), dimension(2) :: cpus_per_dim
    logical, dimension(2) :: dim_period
    integer(ik4), dimension(2) :: isearch
    integer(ik4) :: imaxcpus, imax1, imax2, imiss
    integer(ik4) :: row_color, col_color
    integer(ik4) :: maximum_buffer_size, batch_buffer_size
    data dim_period /.false.,.false./

    ma%bandflag    = (i_band == 1 .or. i_crm  == 1)
    ma%crmflag     = (i_crm  == 1)
    ma%top         = mpi_proc_null
    ma%bottom      = mpi_proc_null
    ma%left        = mpi_proc_null
    ma%right       = mpi_proc_null
    ma%bottomleft  = mpi_proc_null
    ma%bottomright = mpi_proc_null
    ma%topleft     = mpi_proc_null
    ma%topright    = mpi_proc_null

    ma%has_bdyright       = .false.
    ma%has_bdyleft        = .false.
    ma%has_bdytop         = .false.
    ma%has_bdybottom      = .false.
    ma%has_bdytopleft     = .false.
    ma%has_bdytopright    = .false.
    ma%has_bdybottomleft  = .false.
    ma%has_bdybottomright = .false.

    if ( nproc == 1 ) then
      cpus_per_dim(1) = 1
      cpus_per_dim(2) = 1
      jxp =  jx
      iyp =  iy

      global_dot_jstart = 1
      global_dot_istart = 1
      global_dot_jend = jx
      global_dot_iend = iy

      global_cross_jstart = 1
      global_cross_istart = 1
      if ( ma%bandflag ) then
        global_cross_jend = jx
      else
        global_cross_jend = jx-1
      end if
      if ( ma%crmflag ) then
        global_cross_iend = iy
      else
        global_cross_iend = iy-1
      end if

      if ( ma%crmflag ) then
        dim_period(1) = .true.
        dim_period(2) = .true.
        ma%left  = myid
        ma%right = myid
        ma%top  = myid
        ma%bottom = myid
        ma%bottomleft  = myid
        ma%bottomright = myid
        ma%topleft     = myid
        ma%topright    = myid
        ma%has_bdy = .false.
      else
        dim_period(1) = .true.
        ma%has_bdytop    = .true.
        ma%has_bdybottom = .true.
        if ( ma%bandflag ) then
          ma%left  = myid
          ma%right = myid
        else
          ma%has_bdyright       = .true.
          ma%has_bdyleft        = .true.
          ma%has_bdytopleft     = .true.
          ma%has_bdytopright    = .true.
          ma%has_bdybottomleft  = .true.
          ma%has_bdybottomright = .true.
        end if
        ma%has_bdy = .true.
      end if

      call mpi_cart_create(mycomm,2,cpus_per_dim,dim_period,lreorder, &
                           cartesian_communicator,mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_cart_create error.')
      end if
#endif
      call mpi_comm_rank(cartesian_communicator,ccid,mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_comm_rank error.')
      end if
#endif
      call mpi_cart_coords(cartesian_communicator,ccid,2,ma%location,mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_cart_coords error.')
      end if
#endif
      ccio = iocpu

      ! The row and the column of a single process contain only itself
      call mpi_comm_dup(cartesian_communicator, &
                        cartesian_row_communicator,mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_comm_dup error.')
      end if
#endif
      call mpi_comm_dup(cartesian_communicator, &
                        cartesian_column_communicator,mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_comm_dup error.')
      end if
#endif

    else

      if ( ma%bandflag ) dim_period(1) = .true.
      if ( ma%crmflag  ) then
        dim_period(1) = .true.
        dim_period(2) = .true.
      end if
      if ( njxcpus > 0 .or. niycpus > 0 ) then
        ! Force just the number of CPUs in J direction
        if ( njxcpus > 0 .and. niycpus <= 0 ) then
          cpus_per_dim(1) = njxcpus
          cpus_per_dim(2) = nproc/njxcpus
        else if ( njxcpus <= 0 .and. niycpus > 0 ) then
          cpus_per_dim(2) = niycpus
          cpus_per_dim(1) = nproc/niycpus
        else
          cpus_per_dim(1) = njxcpus
          cpus_per_dim(2) = niycpus
        end if
        if ( cpus_per_dim(1) * cpus_per_dim(2) /= nproc ) then
          write (stderr,*) 'Requested ', cpus_per_dim(1), 'x', &
                           cpus_per_dim(2), ' CPUS'
          write (stderr,*) 'Available from MPI commandline ', nproc
          call fatal(__FILE__,__LINE__,'CPU/RCPU mismatch')
        end if
      else
        if ( nproc < 4 ) then
          cpus_per_dim(1) = nproc
          cpus_per_dim(2) = 1
        else if ( nproc >= 4 ) then
          cpus_per_dim(1) = (nint(sqrt(dble(nproc)))/2)*2
          if ( iy > int(1.5*dble(jx)) ) then
            cpus_per_dim(1) = cpus_per_dim(1) - 1
            do while ( mod(nproc,cpus_per_dim(1)) /= 0 )
              cpus_per_dim(1) = cpus_per_dim(1) - 1
            end do
          else if ( jx > int(1.5*dble(iy)) ) then
            cpus_per_dim(1) = cpus_per_dim(1) + 1
            do while ( mod(nproc,cpus_per_dim(1)) /= 0 )
              cpus_per_dim(1) = cpus_per_dim(1) + 1
            end do
          else
            do while ( mod(nproc,cpus_per_dim(1)) /= 0 )
              cpus_per_dim(1) = cpus_per_dim(1) + 1
            end do
          end if
          cpus_per_dim(2) = nproc/cpus_per_dim(1)
          imaxcpus = cpus_per_dim(1)*cpus_per_dim(2)
          if ( mod(nproc,imaxcpus) /= 0 ) then
            write(stderr,*) 'Work does not evenly divide.'
            write(stderr,*) 'I have calculated : '
            write(stderr,*) 'CPUS DIM1 = ', cpus_per_dim(1)
            write(stderr,*) 'CPUS DIM2 = ', cpus_per_dim(2)
            imax1 = ((jx/3)/2)*2
            imax2 = ((iy/3)/2)*2
            write(stderr,*) 'Suggested maximum number of CPUS jx: ', imax1
            write(stderr,*) 'Suggested maximum number of CPUS iy: ', imax2
            write(stderr,*) 'Closest number : ', imaxcpus
            call fatal(__FILE__,__LINE__,'CPU/WORK mismatch')
          end if
        end if
      end if

      call mpi_cart_create(mycomm,2,cpus_per_dim,dim_period,lreorder, &
                           cartesian_communicator,mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_cart_create error.')
      end if
#endif
      call mpi_comm_rank(cartesian_communicator,ccid,mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_comm_rank error.')
      end if
#endif
      call mpi_cart_coords(cartesian_communicator,ccid,2,ma%location,mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_cart_coords error.')
      end if
#endif
      !call mpi_comm_split_type(cartesian_communicator,mpi_comm_type_shared, &
      !                         0, mpi_info_null,node_local_communicator, &
      !                         mpierr)
#ifdef DEBUG
      !if ( mpierr /= mpi_success ) then
      !  call fatal(__FILE__,__LINE__,'mpi_comm_split_type error.')
      !end if
#endif
      !call mpi_comm_rank(node_local_communicator,myidshm,mpierr)
#ifdef DEBUG
      !if ( mpierr /= mpi_success ) then
      !  call fatal(__FILE__,__LINE__,'mpi_comm_rank error.')
      !end if
#endif
      !call mpi_comm_size(node_local_communicator, nprocshm, mpierr)
#ifdef DEBUG
      !if ( mpierr /= mpi_success ) then
      !  call fatal(__FILE__,__LINE__,'mpi_comm_size error.')
      !end if
#endif

      row_color = myid - (myid/cpus_per_dim(2))*cpus_per_dim(2)
      col_color = myid / cpus_per_dim(2)

      call mpi_comm_split(cartesian_communicator, row_color, &
                          nproc, cartesian_row_communicator, mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_comm_split error.')
      end if
#endif
      call mpi_comm_split(cartesian_communicator, col_color, &
                          nproc, cartesian_column_communicator, mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_comm_spli error.')
      end if
#endif

      if ( myid == iocpu ) ccio = ccid

      call bcast(ccio)

      call mpi_cart_shift(cartesian_communicator, 0, 1, &
        ma%left, ma%right, mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_cart_shift error.')
      end if
#endif
      call mpi_cart_shift(cartesian_communicator, 1, 1, &
        ma%bottom, ma%top, mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_cart_shift error.')
      end if
#endif

      ! Set coordinates in the grid for the other processors
      if ( ma%top /= mpi_proc_null .and. ma%right /= mpi_proc_null ) then
        isearch(1) = ma%location(1)+1
        isearch(2) = ma%location(2)+1
        call mpi_cart_rank(cartesian_communicator,isearch,ma%topright,mpierr)
#ifdef DEBUG
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_cart_rank error.')
        end if
#endif
      end if
      if ( ma%top /= mpi_proc_null .and. ma%left /= mpi_proc_null ) then
        isearch(1) = ma%location(1)-1
        isearch(2) = ma%location(2)+1
        call mpi_cart_rank(cartesian_communicator,isearch,ma%topleft,mpierr)
#ifdef DEBUG
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_cart_rank error.')
        end if
#endif
      end if
      if ( ma%bottom /= mpi_proc_null .and. ma%right /= mpi_proc_null ) then
        isearch(1) = ma%location(1)+1
        isearch(2) = ma%location(2)-1
        call mpi_cart_rank(cartesian_communicator,isearch,ma%bottomright,mpierr)
#ifdef DEBUG
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_cart_rank error.')
        end if
#endif
      end if
      if ( ma%bottom /= mpi_proc_null .and. ma%left /= mpi_proc_null ) then
        isearch(1) = ma%location(1)-1
        isearch(2) = ma%location(2)-1
        call mpi_cart_rank(cartesian_communicator,isearch,ma%bottomleft,mpierr)
#ifdef DEBUG
        if ( mpierr /= mpi_success ) then
          call fatal(__FILE__,__LINE__,'mpi_cart_rank error.')
        end if
#endif
      end if

      ma%has_bdytop    = (ma%top    == mpi_proc_null)
      ma%has_bdybottom = (ma%bottom == mpi_proc_null)
      ma%has_bdyright  = (ma%right  == mpi_proc_null)
      ma%has_bdyleft   = (ma%left   == mpi_proc_null)
      ma%has_bdy       = ( ma%has_bdytop .or. ma%has_bdybottom .or. &
                           ma%has_bdyright .or. ma%has_bdyleft )
      ma%has_bdytopleft     = (ma%has_bdytop .and. ma%has_bdyleft)
      ma%has_bdytopright    = (ma%has_bdytop .and. ma%has_bdyright)
      ma%has_bdybottomleft  = (ma%has_bdybottom .and. ma%has_bdyleft)
      ma%has_bdybottomright = (ma%has_bdybottom .and. ma%has_bdyright)

      jxp =  jx/cpus_per_dim(1)
      iyp =  iy/cpus_per_dim(2)

      global_dot_jstart = ma%location(1)*jxp+1
      global_dot_istart = ma%location(2)*iyp+1

      if ( jxp * cpus_per_dim(1) < jx ) then
        imiss = jx - jxp * cpus_per_dim(1)
        if ( ma%location(1) < imiss ) then
          global_dot_jstart = global_dot_jstart + ma%location(1)
          jxp = jxp + 1
        else
          global_dot_jstart = global_dot_jstart + imiss
        end if
      end if
      if ( iyp * cpus_per_dim(2) < iy ) then
        imiss = iy - iyp * cpus_per_dim(2)
        if ( ma%location(2) < imiss ) then
          global_dot_istart = global_dot_istart + ma%location(2)
          iyp = iyp + 1
        else
          global_dot_istart = global_dot_istart + imiss
        end if
      end if

      global_dot_jend = global_dot_jstart+jxp-1
      global_dot_iend = global_dot_istart+iyp-1
      if ( global_dot_iend > iy .or. global_dot_jend > jx ) then
        write(stderr,*) 'Cannot evenly divide!!!!'
        write(stderr,*) 'Processor ',myid,' has I : ', global_dot_istart, &
                                                       global_dot_iend
        write(stderr,*) 'Processor ',myid,' has J : ', global_dot_jstart, &
                                                       global_dot_jend
        call fatal(__FILE__,__LINE__,'DECOMPOSITION ERROR')
      end if

      global_cross_istart = global_dot_istart
      global_cross_iend = global_dot_iend
      if ( .not. ma%crmflag ) then
        if ( global_dot_iend == iy ) then
          ! South-North direction: Cross grid is one internal to the dot one.
          global_cross_iend = global_cross_iend - 1
        end if
      end if

      global_cross_jstart = global_dot_jstart
      global_cross_jend = global_dot_jend
      if ( .not. ma%bandflag ) then
        if ( global_dot_jend == jx ) then
          ! West-East direction: Cross grid is one internal to the dot one.
          global_cross_jend = global_cross_jend - 1
        end if
      end if
    end if
    !
    ! Check the results to be fit (minum for the advection is to have 3 points
    !
    if ( jxp < 3 .or. iyp < 3 ) then
      write(stderr,*) 'CPUS DIM1 = ', cpus_per_dim(1)
      write(stderr,*) 'CPUS DIM2 = ', cpus_per_dim(2)
      write(stderr,*) 'Cannot have one processor with less than 3x3 points.'
      write(stderr,*) 'Processor ',myid,' has ',jxp*iyp,' (',jxp,'x',iyp,')'
      call fatal(__FILE__,__LINE__,'Too much processors')
    end if

    jxpsg  = jxp * nsg
    iypsg  = iyp * nsg

    if ( myid == italk ) then
      write(stdout,*) 'CPUS DIM1 = ', cpus_per_dim(1)
      write(stdout,*) 'CPUS DIM2 = ', cpus_per_dim(2)
      write(stdout,*)
    end if
    if ( nproc > 1 ) then
      if ( myid == ccio ) then
        call getmem(windows,1,nproc*4,'set_nproc:windows')
      else
        windows => ifake
      end if
      call getmem(wincount,1,nproc*4,'set_nproc:wincount')
      call getmem(windispl,1,nproc*4,'set_nproc:windispl')
      ! Allocate to something should fit all
      maximum_buffer_size = jxsg*iysg
      maximum_buffer_size = max(maximum_buffer_size,jxpsg*iypsg*kzp1)
      batch_buffer_size = max(maximum_buffer_size, &
                              collect_batch_limit*jxsg*iysg)
      call getmem(r8vector1,1,batch_buffer_size,'set_nproc:r8vector1')
      call getmem(r8vector2,1,batch_buffer_size,'set_nproc:r8vector2')
      call getmem(r4vector1,1,batch_buffer_size,'set_nproc:r4vector1')
      call getmem(r4vector2,1,batch_buffer_size,'set_nproc:r4vector2')
      call getmem(i4vector1,1,batch_buffer_size,'set_nproc:i4vector1')
      call getmem(i4vector2,1,batch_buffer_size,'set_nproc:i4vector2')
      call getmem(lvector1,1,maximum_buffer_size,'set_nproc:lvector1')
      call getmem(lvector2,1,maximum_buffer_size,'set_nproc:lvector2')
    end if
  end subroutine set_nproc

  subroutine broadcast_params
    implicit none

    call bcast(namelistfile,256)
    call bcast(prgname,256)

    call bcast(iy)
    call bcast(jx)
    call bcast(kz)
    call bcast(nsg)
    call bcast(njxcpus)
    call bcast(niycpus)
    call bcast(nveg)

    call bcast(idynamic)

    call bcast(iproj,6)
    call bcast(ds)
    call bcast(ptop)
    call bcast(clat)
    call bcast(clon)
    call bcast(cntri)
    call bcast(cntrj)
    call bcast(plat)
    call bcast(plon)
    call bcast(truelatl)
    call bcast(truelath)
    call bcast(i_band)
    call bcast(i_crm)

    call bcast(domname,64)
    call bcast(dattyp,5)

    call bcast(debug_level)
    call bcast(dbgfrq)
    call bcast(inpglob,256)

    call bcast(bdy_use_lehmann)
    call bcast(nspgx)
    call bcast(nspgd)
    call bcast(high_nudge)
    call bcast(medium_nudge)
    call bcast(low_nudge)
    call bcast(bdy_nm)
    call bcast(bdy_dm)

    call bcast(calendar,12)
    call bcast(ical)
    call bcast(dayspy)
    call bcast(vernal_equinox)

    call bcast(ibdyfrq)

    if ( idynamic == 3 ) then
      call bcast(mo_a0)
      call bcast(mo_h)
      call bcast(mo_ztop)
      call bcast(mo_lcap)
!$acc update device(mo_lcap)
      call bcast(mo_divfilter)
      call bcast(mo_divdamp)
      call bcast(mo_spectral_nudge)
      call bcast(mo_top_nudge)
      call bcast(mo_nadv)
      call bcast(mo_nsound)
    end if

    ! Setup all convenience dimensions
    ! The IOCPU has performed this previously.

    if ( myid /= iocpu ) then
      iym1 = iy - 1
      iym2 = iy - 2
      iym3 = iy - 3
      jxm1 = jx - 1
      jxm2 = jx - 2
      jxm3 = jx - 3
      kzm1 = kz - 1
      kzm2 = kz - 2
      kzp1 = kz + 1
      kzp2 = kz + 2
      kzp3 = kz + 3
      kzp4 = kz + 4
      iysg = iy * nsg
      jxsg = jx * nsg
      iym1sg = iym1 * nsg
      jxm1sg = jxm1 * nsg
      iym2sg = iym2 * nsg
      jxm2sg = jxm2 * nsg
      iym3sg = iym3 * nsg
      jxm3sg = jxm3 * nsg
      nnsg = nsg*nsg
      jdot1 = 1
      jdot2 = jx
      jcross1 = 1
      if ( i_band == 1 ) then
        jcross2 = jx
        jout1 = 1
        jout2 = jx
        joutsg1 = 1
        joutsg2 = jx*nsg
      else
        jcross2 = jxm1
        jout1 = 2
        jout2 = jxm2
        joutsg1 = nsg+1
        joutsg2 = jxm2*nsg
      end if
      idot1 = 1
      idot2 = iy
      icross1 = 1
      if ( i_crm == 1) then
        icross2 = iy
        iout1 = 1
        iout2 = iy
        ioutsg1 = 1
        ioutsg2 = iy*nsg
      else
        icross2 = iym1
        iout1 = 2
        iout2 = iym2
        ioutsg1 = nsg+1
        ioutsg2 = iym2*nsg
      end if
      njcross = jcross2-jcross1+1
      nicross = icross2-icross1+1
      njdot = jdot2-jdot1+1
      nidot = idot2-idot1+1
      njout = jout2-jout1+1
      niout = iout2-iout1+1
      njoutsg = joutsg2-joutsg1+1
      nioutsg = ioutsg2-ioutsg1+1
      dpd = 360.0_rkx/dayspy
      half_dayspy = dayspy/2.0_rkx
      sixteenth_dayspy = dayspy/16.0_rkx
    end if
  end subroutine broadcast_params

  integer(ik4) function glosplitw(j1,j2,i1,i2,ls) result(tsize)
    implicit none
    integer(ik4), intent(in) :: j1, j2, i1, i2
    logical, intent(in), optional :: ls
    integer(ik4) :: isize, jsize, lsize, icpu, isub
    tsize = 0
    if ( nproc == 1 ) return
    isub = 1
    if ( present(ls) ) then
      if ( ls ) isub = nnsg
    end if
    isize = i2-i1+1
    jsize = j2-j1+1
    tsize = isize*jsize*isub
    window(1) = i1
    window(2) = window(1)+isize-1
    window(3) = j1
    window(4) = window(3)+jsize-1
    if ( ccid == ccio ) then
      !$acc update device(windows)
    end if
    call mpi_gather(window,4,mpi_integer4, &
                    windows,4,mpi_integer4,ccio,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gather error.')
    end if
#endif
    if ( ccid == ccio ) then
      !$acc update host(windows,wincount,windispl)
      do icpu = 0, nproc-1
        window = windows(icpu*4+1:icpu*4+4)
        isize = window(2)-window(1)+1
        jsize = window(4)-window(3)+1
        lsize = isize*jsize*isub
        wincount(icpu+1) = lsize
        windispl(icpu+1) = sum(wincount(1:icpu))
      end do
    end if
  end function glosplitw

  integer(ik4) function collect_plane_count(remaining) result(nplane)
    implicit none
    integer(ik4), intent(in) :: remaining
    nplane = min(collect_batch_limit,remaining)
    if ( nplane == 3 ) nplane = 2
  end function collect_plane_count

  subroutine prepare_collect_unpack(j1,j2,i1,i2)
    implicit none
    integer(ik4), intent(in) :: j1, j2, i1, i2
    integer(ik4) :: icpu, i, j, w1, w2, w3, w4

    if ( allocated(collect_source) ) then
      if ( size(collect_layout) == 4*nproc ) then
        if ( all(collect_bounds == [j1,j2,i1,i2]) .and. &
             all(collect_layout == windows(1:4*nproc)) .and. &
             all(collect_displ == windispl(1:nproc)) ) return
      end if
      deallocate(collect_source,collect_layout,collect_displ)
    end if
    allocate(collect_source(j1:j2,i1:i2))
    allocate(collect_layout(4*nproc),collect_displ(nproc))
    collect_bounds = [j1,j2,i1,i2]
    collect_layout = windows(1:4*nproc)
    collect_displ = windispl(1:nproc)
    collect_source = 0
    do icpu = 0, nproc-1
      w1 = windows(4*icpu+1)
      w2 = windows(4*icpu+2)
      w3 = windows(4*icpu+3)
      w4 = windows(4*icpu+4)
      do i = w1, w2
        do j = w3, w4
          collect_source(j,i) = windispl(icpu+1) + &
                               (i-w1)*(w4-w3+1) + j-w3+1
        end do
      end do
    end do
    !$acc update device(collect_source)
  end subroutine prepare_collect_unpack

#include "mpp_tk_real8.inc"
#include "mpp_tk_distribute.inc"
#include "mpp_tk_real4.inc"
#include "mpp_tk_distribute.inc"
#include "mpp_tk_integer.inc"
#include "mpp_tk_distribute.inc"
#include "mpp_tk_logical.inc"
#include "mpp_tk_distribute.inc"
#include "mpp_tk_clear.inc"

#include "mpp_tk_real8.inc"
#include "mpp_tk_exchange.inc"
#include "mpp_tk_real4.inc"
#include "mpp_tk_exchange.inc"
#include "mpp_tk_clear.inc"

  subroutine uvtentotenx(u,v,ux,vx)
    implicit none
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: u, v
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: ux, vx
    integer(ik4) :: i, j, k

    call exchange_lr(u,2,jdi1,jdi2,ici1,ici2,1,kz)
    call exchange_bt(v,2,jci1,jci2,idi1,idi2,1,kz)
    ! Back to wind points
    do concurrent ( j = jcii1:jcii2, i = ici1:ici2, k = 1:kz )
      ux(j,i,k) = 0.5625_rkx * (u(j+1,i,k)+u(j,i,k)) - &
                  0.0625_rkx * (u(j+2,i,k)+u(j-1,i,k))
    end do
    if ( ma%has_bdyleft ) then
      do concurrent ( i = ici1:ici2, k = 1:kz )
        ux(jci1,i,k) = 0.5_rkx * (u(jdi1,i,k)+u(jdii1,i,k))
      end do
    end if
    if ( ma%has_bdyright ) then
      do concurrent ( i = ici1:ici2, k = 1:kz )
        ux(jci2,i,k) = 0.5_rkx*(u(jdi2,i,k) + u(jdii2,i,k))
      end do
    end if
    do concurrent ( j = jci1:jci2, i = icii1:icii2, k = 1:kz )
      vx(j,i,k) = 0.5625_rkx * (v(j,i+1,k)+v(j,i,k)) - &
                  0.0625_rkx * (v(j,i+2,k)+v(j,i-1,k))
    end do
    if ( ma%has_bdybottom ) then
      do concurrent( j = jci1:jci2, k = 1:kz )
        vx(j,ici1,k) = 0.5_rkx * (v(j,idi1,k)+v(j,idii1,k))
      end do
    end if
    if ( ma%has_bdytop ) then
      do concurrent( j = jci1:jci2, k = 1:kz )
        vx(j,ici2,k) = 0.5_rkx*(v(j,idi2,k) + v(j,idii2,k))
      end do
    end if
  end subroutine uvtentotenx

  subroutine tenxtouvten(ux,vx,u,v)
    implicit none
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: ux, vx
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: u, v
    integer(ik4) :: i, j, k

    call exchange_lr(ux,2,jce1,jce2,ice1,ice2,1,kz)
    call exchange_bt(vx,2,jce1,jce2,ice1,ice2,1,kz)

    ! Back to wind points: U (fourth order)
    do concurrent ( j = jdii1:jdii2, i = ici1:ici2, k = 1:kz )
      u(j,i,k) = 0.5625_rkx * (ux(j,i,k)  +ux(j-1,i,k)) - &
                 0.0625_rkx * (ux(j+1,i,k)+ux(j-2,i,k))
    end do
    ! Back to wind points: V (fourth order)
    do concurrent ( j = jci1:jci2, i = idii1:idii2, k = 1:kz )
      v(j,i,k) = 0.5625_rkx * (vx(j,i,k)  +vx(j,i-1,k)) - &
                 0.0625_rkx * (vx(j,i+1,k)+vx(j,i-2,k))
    end do
  end subroutine tenxtouvten
  !
  ! Takes u and v tendencies on the cross grid (as t, qv, qc, etc.)
  ! and interpolates the u and v to the dot grid.
  ! This routine sheilds the user of the function from the need to worry
  ! about the details of the domain decomposition.
  !
  ! Written by Travis A. O'Brien 01/04/11.
  !
  subroutine uvcross2dot(ux,vx,ud,vd)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(inout) :: ux, vx
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(inout) :: ud, vd
    integer(ik4) :: i, j, k

    call exchange(ux,1,jce1,jce2,ice1,ice2,1,kz)
    call exchange(vx,1,jce1,jce2,ice1,ice2,1,kz)

    !
    !  o     o     o     o     o     o     o
    !
    !     x     x     x     x     x     x
    !
    !  o     o     o     o     o     o     o
    !         (i-1,j-1)     (i,j-1)
    !     x     x     x-----x     x     x
    !                 |(i,j)|
    !  o     o     o  |  o  |  o     o     o
    !                 |     |
    !     x     x     x-----x     x     x
    !           (i-1,j)     (i,j)
    !  o     o     o     o     o     o     o
    !
    !     x     x     x     x     x     x
    !
    !  o     o     o     o     o     o     o

    ! Perform the bilinear interpolation necessary
    ! to put the u and v variables on the dot grid.

    do concurrent ( j = jdi1:jdi2, i = idi1:idi2, k = 1:kz )
      ud(j,i,k) =  d_rfour*(ux(j,i,k) + ux(j-1,i,k) +   &
                            ux(j,i-1,k) + ux(j-1,i-1,k))
      vd(j,i,k) =  d_rfour*(vx(j,i,k) + vx(j-1,i,k) +   &
                            vx(j,i-1,k) + vx(j-1,i-1,k))
    end do
  end subroutine uvcross2dot

  subroutine uvdot2cross(ud,vd,ux,vx)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(inout) :: ud, vd
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(inout) :: ux, vx
    integer(ik4) :: i, j, k

    call exchange(ud,1,jdi1,jdi2,idi1,idi2,1,kz)
    call exchange(vd,1,jdi1,jdi2,idi1,idi2,1,kz)

    !
    !     o     o     o     o     o     o
    !
    !        x     x     x     x     x
    !           (i+1,j)   (i+1,j+1)
    !     o     o     o-----o     o     o
    !                 |(i,j)|
    !        x     x  |  x  |  x     x
    !                 |     |
    !     o     o     o-----o     o     o
    !             (i,j)     (i,j+1)
    !        x     x     x     x     x
    !
    !     o     o     o     o     o     o
    !

    ! Perform the bilinear interpolation necessary
    ! to put the u and v variables on the cross grid.

    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      ux(j,i,k) =  d_rfour*(ud(j,i,  k) + ud(j+1,i,  k) + &
                            ud(j,i+1,k) + ud(j+1,i+1,k))
      vx(j,i,k) =  d_rfour*(vd(j,i  ,k) + vd(j+1,i  ,k) + &
                            vd(j,i+1,k) + vd(j+1,i+1,k))
    end do
  end subroutine uvdot2cross

  subroutine cross2dot2d(x,d)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: x
    real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: d
    integer(ik4) :: i, j

    call exchange(x,1,jci1,jci2,ici1,ici2)

    do concurrent ( j = jdii1:jdii2, i = idii1:idii2 )
      d(j,i) =  d_rfour*(x(j,i)   + x(j-1,i)   + &
                           x(j,i-1) + x(j-1,i-1))
    end do
    if ( ma%has_bdyleft ) then
      do i = idii1, idii2
        d(jdi1,i) = d_half*(x(jci1,i) + x(jci1,i-1))
      end do
    end if
    if ( ma%has_bdyright ) then
      do i = idii1, idii2
        d(jdi2,i) = d_half*(x(jci2,i) + x(jci2,i-1))
      end do
    end if
    if ( ma%has_bdytop ) then
      do j = jdii1, jdii2
        d(j,idi2) = d_half*(x(j,ici2) + x(j-1,ici2))
      end do
    end if
    if ( ma%has_bdybottom ) then
      do j = jdii1, jdii2
        d(j,idi1) = d_half*(x(j,ici1) + x(j-1,ici1))
      end do
    end if
    if ( ma%has_bdytopleft ) then
      d(jdi1,idi2) = x(jci1,ici2)
    end if
    if ( ma%has_bdybottomleft ) then
      d(jdi1,idi1) = x(jci1,ici1)
    end if
    if ( ma%has_bdytopright ) then
      d(jdi2,idi2) = x(jci2,ici2)
    end if
    if ( ma%has_bdybottomright ) then
      d(jdi2,idi1) = x(jci2,ici1)
    end if
  end subroutine cross2dot2d

  subroutine cross2dot3d(x,d)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(inout) :: x
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(inout) :: d
    integer(ik4) :: i, j, k

    call exchange(x,1,jci1,jci2,ici1,ici2,1,kz)

    do concurrent ( j = jdii1:jdii2, i = idii1:idii2, k = 1:kz )
      d(j,i,k) =  d_rfour*(x(j,i,k)   + x(j-1,i,k)   + &
                           x(j,i-1,k) + x(j-1,i-1,k))
    end do
    if ( ma%has_bdyleft ) then
      do k = 1, kz
        do i = idii1, idii2
          d(jdi1,i,k) = d_half*(x(jci1,i,k) + x(jci1,i-1,k))
        end do
      end do
    end if
    if ( ma%has_bdyright ) then
      do k = 1, kz
        do i = idii1, idii2
          d(jdi2,i,k) = d_half*(x(jci2,i,k) + x(jci2,i-1,k))
        end do
      end do
    end if
    if ( ma%has_bdytop ) then
      do k = 1, kz
        do j = jdii1, jdii2
          d(j,idi2,k) = d_half*(x(j,ici2,k) + x(j-1,ici2,k))
        end do
      end do
    end if
    if ( ma%has_bdybottom ) then
      do k = 1, kz
        do j = jdii1, jdii2
          d(j,idi1,k) = d_half*(x(j,ici1,k) + x(j-1,ici1,k))
        end do
      end do
    end if
    if ( ma%has_bdytopleft ) then
      do k = 1, kz
        d(jdi1,idi2,k) = x(jci1,ici2,k)
      end do
    end if
    if ( ma%has_bdybottomleft ) then
      do k = 1, kz
        d(jdi1,idi1,k) = x(jci1,ici1,k)
      end do
    end if
    if ( ma%has_bdytopright ) then
      do k = 1, kz
        d(jdi2,idi2,k) = x(jci2,ici2,k)
      end do
    end if
    if ( ma%has_bdybottomright ) then
      do k = 1, kz
        d(jdi2,idi1,k) = x(jci2,ici1,k)
      end do
    end if
  end subroutine cross2dot3d

  subroutine psc2psd(pc,pd)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:), intent(in)  :: pc
    real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: pd
    integer(ik4) :: i, j
    !
    ! Internal points
    !
    do concurrent ( j = jdi1:jdi2, i = idi1:idi2 )
      pd(j,i) = (pc(j,i)+pc(j,i-1)+pc(j-1,i)+pc(j-1,i-1))*d_rfour
    end do
    !
    ! Boundaries
    !
    if ( ma%has_bdytop ) then
      do j = jdi1, jdi2
        pd(j,ide2) = (pc(j,ice2)+pc(j-1,ice2))*d_half
      end do
    end if
    if ( ma%has_bdybottom ) then
      do j = jdi1, jdi2
        pd(j,ide1)  = (pc(j,ice1)+pc(j-1,ice1))*d_half
      end do
    end if
    if ( ma%has_bdyleft ) then
      do i = idi1, idi2
        pd(jde1,i) = (pc(jce1,i)+pc(jce1,i-1))*d_half
      end do
    end if
    if ( ma%has_bdyright ) then
      do i = idi1, idi2
        pd(jde2,i) = (pc(jce2,i)+pc(jce2,i-1))*d_half
      end do
    end if
    !
    ! Corner points
    !
    if ( ma%has_bdybottomleft ) then
      pd(jde1,ide1) = pc(jce1,ice1)
    end if
    if ( ma%has_bdytopleft ) then
      pd(jde1,ide2) = pc(jce1,ice2)
    end if
    if ( ma%has_bdybottomright ) then
      pd(jde2,ide1) = pc(jce2,ice1)
    end if
    if ( ma%has_bdytopright ) then
      pd(jde2,ide2) = pc(jce2,ice2)
    end if
  end subroutine psc2psd

  subroutine grid_nc_create_var2d(varname,ldot,val,xvar)
    implicit none
    character(len=*), intent(in) :: varname
    logical, intent(in) :: ldot
    real(rk8), pointer, contiguous, dimension(:,:), intent(in) :: val
    type (grid_nc_var2d), intent(inout) :: xvar
    integer(ik4) :: istat
    integer(ik4), dimension(3) :: idims

    xvar%varname = varname
    call assignpnt(val,xvar%val)

    if ( ldot ) then
      xvar%nx = njdot
      xvar%ny = nidot
      xvar%mynx1 = jde1
      if ( lbound(val,1) > jde1 ) xvar%mynx1 = lbound(val,1)
      xvar%mynx2 = jde2
      if ( ubound(val,1) < jde2 ) xvar%mynx2 = ubound(val,1)
      xvar%myny1 = ide1
      if ( lbound(val,2) > ide1 ) xvar%myny1 = lbound(val,2)
      xvar%myny2 = ide2
      if ( ubound(val,2) < ide2 ) xvar%myny2 = ubound(val,2)
    else
      xvar%nx = njcross
      xvar%ny = nicross
      xvar%mynx1 = jce1
      if ( lbound(val,1) > jce1 ) xvar%mynx1 = lbound(val,1)
      xvar%mynx2 = jce2
      if ( ubound(val,1) < jce2 ) xvar%mynx2 = ubound(val,1)
      xvar%myny1 = ice1
      if ( lbound(val,2) > ice1 ) xvar%myny1 = lbound(val,2)
      xvar%myny2 = ice2
      if ( ubound(val,2) < ice2 ) xvar%myny2 = ubound(val,2)
    end if
    xvar%irec = 1
    if ( myid /= iocpu ) return
    istat = nf90_create(trim(xvar%varname)//'.nc',nf90_clobber,xvar%ncid)
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'JX', xvar%nx, idims(1))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'IY', xvar%ny, idims(2))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'KTAU', nf90_unlimited, idims(3))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_var(xvar%ncid,xvar%varname,nf90_double,idims,xvar%varid)
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_enddef(xvar%ncid)
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    call getmem(xvar%iobuf,1,xvar%nx,1,xvar%ny,'var2d:iobuf')
  end subroutine grid_nc_create_var2d

  subroutine grid_nc_write_var2d(xvar)
    implicit none
    type (grid_nc_var2d), intent(inout) :: xvar
    integer(ik4) :: istat
    integer(ik4), dimension(3) :: istart, icount
    if ( .not. associated(xvar%val) .or. xvar%irec < 1 ) then
      return
    end if
    call grid_collect(xvar%val,xvar%iobuf, &
                      xvar%mynx1,xvar%mynx2,xvar%myny1,xvar%myny2)
    if ( myid == iocpu ) then
      istart(3) = xvar%irec
      istart(2) = 1
      istart(1) = 1
      icount(3) = 1
      icount(2) = xvar%ny
      icount(1) = xvar%nx
      istat = nf90_put_var(xvar%ncid,xvar%varid,xvar%iobuf,istart,icount)
      if ( istat /= nf90_noerr ) then
        write(stderr, *) nf90_strerror(istat)
        return
      end if
      istat = nf90_sync(xvar%ncid)
      if ( istat /= nf90_noerr ) then
        write(stderr, *) nf90_strerror(istat)
        return
      end if
    end if
    xvar%irec = xvar%irec + 1
  end subroutine grid_nc_write_var2d

  subroutine grid_nc_destroy_var2d(xvar)
    implicit none
    type (grid_nc_var2d), intent(inout) :: xvar
    integer(ik4) :: istat
    if ( myid == iocpu ) then
      istat = nf90_close(xvar%ncid)
      if ( istat /= nf90_noerr ) then
        write(stderr, *) nf90_strerror(istat)
        return
      end if
    end if
    xvar%ncid = -1
    xvar%irec = -1
    nullify(xvar%val)
    call relmem(xvar%iobuf)
  end subroutine grid_nc_destroy_var2d

  subroutine grid_nc_create_var3d(varname,ldot,val,xvar)
    implicit none
    character(len=*), intent(in) :: varname
    logical, intent(in) :: ldot
    real(rk8), pointer, contiguous, dimension(:,:,:), intent(in) :: val
    type (grid_nc_var3d), intent(inout) :: xvar
    integer(ik4) :: istat
    integer(ik4), dimension(4) :: idims

    xvar%varname = varname
    call assignpnt(val,xvar%val)

    if ( ldot ) then
      xvar%nx = njdot
      xvar%ny = nidot
      xvar%mynx1 = jde1
      if ( lbound(val,1) > jde1 ) xvar%mynx1 = lbound(val,1)
      xvar%mynx2 = jde2
      if ( ubound(val,1) < jde2 ) xvar%mynx2 = ubound(val,1)
      xvar%myny1 = ide1
      if ( lbound(val,2) > ide1 ) xvar%myny1 = lbound(val,2)
      xvar%myny2 = ide2
      if ( ubound(val,2) < ide2 ) xvar%myny2 = ubound(val,2)
    else
      xvar%nx = njcross
      xvar%ny = nicross
      xvar%mynx1 = jce1
      if ( lbound(val,1) > jce1 ) xvar%mynx1 = lbound(val,1)
      xvar%mynx2 = jce2
      if ( ubound(val,1) < jce2 ) xvar%mynx2 = ubound(val,1)
      xvar%myny1 = ice1
      if ( lbound(val,2) > ice1 ) xvar%myny1 = lbound(val,2)
      xvar%myny2 = ice2
      if ( ubound(val,2) < ice2 ) xvar%myny2 = ubound(val,2)
    end if
    xvar%nz = size(xvar%val,3)
    xvar%irec = 1
    if ( myid /= iocpu ) return
    istat = nf90_create(trim(xvar%varname)//'.nc',nf90_clobber,xvar%ncid)
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'JX', xvar%nx, idims(1))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'IY', xvar%ny, idims(2))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'KZ', xvar%nz, idims(3))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'KTAU', nf90_unlimited, idims(4))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_var(xvar%ncid,xvar%varname,nf90_double,idims,xvar%varid)
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_enddef(xvar%ncid)
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    call getmem(xvar%iobuf,1,xvar%nx,1,xvar%ny,1,xvar%nz,'var3d:iobuf')
  end subroutine grid_nc_create_var3d

  subroutine grid_nc_write_var3d(xvar)
    implicit none
    type (grid_nc_var3d), intent(inout) :: xvar
    integer(ik4) :: istat
    integer(ik4), dimension(4) :: istart, icount
    if ( .not. associated(xvar%val) .or. xvar%irec < 1 ) then
      return
    end if
    call grid_collect(xvar%val,xvar%iobuf, &
                      xvar%mynx1,xvar%mynx2,xvar%myny1,xvar%myny2,1,xvar%nz)
    if ( myid == iocpu ) then
      istart(4) = xvar%irec
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(4) = 1
      icount(3) = xvar%nz
      icount(2) = xvar%ny
      icount(1) = xvar%nx
      istat = nf90_put_var(xvar%ncid,xvar%varid,xvar%iobuf,istart,icount)
      if ( istat /= nf90_noerr ) then
        write(stderr, *) nf90_strerror(istat)
        return
      end if
      istat = nf90_sync(xvar%ncid)
      if ( istat /= nf90_noerr ) then
        write(stderr, *) nf90_strerror(istat)
        return
      end if
    end if
    xvar%irec = xvar%irec + 1
  end subroutine grid_nc_write_var3d

  subroutine grid_nc_destroy_var3d(xvar)
    implicit none
    type (grid_nc_var3d), intent(inout) :: xvar
    integer(ik4) :: istat
    if ( myid == iocpu ) then
      istat = nf90_close(xvar%ncid)
      if ( istat /= nf90_noerr ) then
        write(stderr, *) nf90_strerror(istat)
        return
      end if
    end if
    xvar%ncid = -1
    xvar%irec = -1
    nullify(xvar%val)
    call relmem(xvar%iobuf)
  end subroutine grid_nc_destroy_var3d

  subroutine grid_nc_create_var4d(varname,ldot,val,xvar)
    implicit none
    character(len=*), intent(in) :: varname
    logical, intent(in) :: ldot
    real(rk8), pointer, contiguous, dimension(:,:,:,:), intent(in) :: val
    type (grid_nc_var4d), intent(inout) :: xvar
    integer(ik4) :: istat
    integer(ik4), dimension(5) :: idims

    xvar%varname = varname
    call assignpnt(val,xvar%val)

    if ( ldot ) then
      xvar%nx = njdot
      xvar%ny = nidot
      xvar%mynx1 = jde1
      if ( lbound(val,1) > jde1 ) xvar%mynx1 = lbound(val,1)
      xvar%mynx2 = jde2
      if ( ubound(val,1) < jde2 ) xvar%mynx2 = ubound(val,1)
      xvar%myny1 = ide1
      if ( lbound(val,2) > ide1 ) xvar%myny1 = lbound(val,2)
      xvar%myny2 = ide2
      if ( ubound(val,2) < ide2 ) xvar%myny2 = ubound(val,2)
    else
      xvar%nx = njcross
      xvar%ny = nicross
      xvar%mynx1 = jce1
      if ( lbound(val,1) > jce1 ) xvar%mynx1 = lbound(val,1)
      xvar%mynx2 = jce2
      if ( ubound(val,1) < jce2 ) xvar%mynx2 = ubound(val,1)
      xvar%myny1 = ice1
      if ( lbound(val,2) > ice1 ) xvar%myny1 = lbound(val,2)
      xvar%myny2 = ice2
      if ( ubound(val,2) < ice2 ) xvar%myny2 = ubound(val,2)
    end if
    xvar%nz = size(xvar%val,3)
    xvar%nl = size(xvar%val,4)
    xvar%irec = 1
    if ( myid /= iocpu ) return
    istat = nf90_create(trim(xvar%varname)//'.nc',nf90_clobber,xvar%ncid)
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'JX', xvar%nx, idims(1))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'IY', xvar%ny, idims(2))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'KZ', xvar%nz, idims(3))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'LL', xvar%nl, idims(4))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_dim(xvar%ncid, 'KTAU', nf90_unlimited, idims(5))
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_def_var(xvar%ncid,xvar%varname,nf90_double,idims,xvar%varid)
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    istat = nf90_enddef(xvar%ncid)
    if ( istat /= nf90_noerr ) then
      write(stderr, *) nf90_strerror(istat)
      return
    end if
    call getmem(xvar%iobuf,1,xvar%nx,1,xvar%ny,1,xvar%nz, &
                  1,xvar%nl,'var3d:iobuf')
  end subroutine grid_nc_create_var4d

  subroutine grid_nc_write_var4d(xvar)
    implicit none
    type (grid_nc_var4d), intent(inout) :: xvar
    integer(ik4) :: istat
    integer(ik4), dimension(5) :: istart, icount
    if ( .not. associated(xvar%val) .or. xvar%irec < 1 ) then
      return
    end if
    call grid_collect(xvar%val,xvar%iobuf, &
                      xvar%mynx1,xvar%mynx2,xvar%myny1,xvar%myny2, &
                      1,xvar%nz,1,xvar%nl)
    if ( myid == iocpu ) then
      istart(5) = xvar%irec
      istart(4) = 1
      istart(3) = 1
      istart(2) = 1
      istart(1) = 1
      icount(5) = 1
      icount(4) = xvar%nl
      icount(3) = xvar%nz
      icount(2) = xvar%ny
      icount(1) = xvar%nx
      istat = nf90_put_var(xvar%ncid,xvar%varid,xvar%iobuf,istart,icount)
      if ( istat /= nf90_noerr ) then
        write(stderr, *) nf90_strerror(istat)
        return
      end if
      istat = nf90_sync(xvar%ncid)
      if ( istat /= nf90_noerr ) then
        write(stderr, *) nf90_strerror(istat)
        return
      end if
    end if
    xvar%irec = xvar%irec + 1
  end subroutine grid_nc_write_var4d

  subroutine grid_nc_destroy_var4d(xvar)
    implicit none
    type (grid_nc_var4d), intent(inout) :: xvar
    integer(ik4) :: istat
    if ( myid == iocpu ) then
      istat = nf90_close(xvar%ncid)
      if ( istat /= nf90_noerr ) then
        write(stderr, *) nf90_strerror(istat)
        return
      end if
    end if
    xvar%ncid = -1
    xvar%irec = -1
    nullify(xvar%val)
    call relmem(xvar%iobuf)
  end subroutine grid_nc_destroy_var4d

  subroutine gather_r(f_collect,f_sub)
    implicit none
    real(rk8), dimension(:), intent(out) :: f_collect
    real(rk8), intent(in) :: f_sub
    real(rk8), dimension(1) :: tmp
    tmp(1) = f_sub
    call mpi_gather(tmp,      1,mpi_real8, &
                    f_collect,1,mpi_real8,iocpu,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) THEN
      call fatal(__FILE__,__LINE__,'error in mpi_gather!!')
    end if
#endif
  end subroutine gather_r

  subroutine gather_i(i_collect,i_sub)
    implicit none
    integer(ik4), dimension(:), intent(out) :: i_collect
    integer(ik4), intent(in) :: i_sub
    integer(ik4), dimension(1) :: tmp
    tmp(1) = i_sub
    call mpi_gather(tmp,      1,mpi_integer4, &
                    i_collect,1,mpi_integer4,iocpu,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) THEN
      call fatal(__FILE__,__LINE__,'error in mpi_gather!!')
    end if
#endif
  end subroutine gather_i

  subroutine allgather_r(f_collect,f_sub)
    implicit none
    real(rk8), dimension(:), intent(out) :: f_collect
    real(rk8), intent(in) :: f_sub
    real(rk8), dimension(1) :: tmp
    tmp(1) = f_sub
    call mpi_allgather(tmp,      1,mpi_real8, &
                       f_collect,1,mpi_real8,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) THEN
      call fatal(__FILE__,__LINE__,'error in mpi_allgather!!')
    end if
#endif
  end subroutine allgather_r

  subroutine allgather_i(i_collect,i_sub)
    implicit none
    integer(ik4), dimension(:), intent(out) :: i_collect
    integer(ik4), intent(in) :: i_sub
    integer(ik4), dimension(1) :: tmp
    tmp(1) = i_sub
    call mpi_allgather(tmp,      1,mpi_integer4, &
                       i_collect,1,mpi_integer4,mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) THEN
      call fatal(__FILE__,__LINE__,'error in mpi_allgather!!')
    end if
#endif
  end subroutine allgather_i

#include "mpp_tk_real8.inc"
#include "mpp_tk_subgrid.inc"
#include "mpp_tk_real4.inc"
#include "mpp_tk_subgrid.inc"
#include "mpp_tk_clear.inc"

  subroutine reorder_logical_global_subgrid_2d(var3,var2)
    implicit none
    logical, pointer, contiguous, dimension(:,:,:), intent(in) :: var3
    logical, pointer, contiguous, dimension(:,:), intent(inout) :: var2
    integer(ik4) :: i, j, n1, n2
    do concurrent (n1 = 1:nsg, n2 = 1:nsg, j = jout1:jout2, i = iout1:iout2)
      var2((j-1)*nsg+n1,(i-1)*nsg+n2) = var3((n2-1)*nsg+n1,j,i)
    end do
  end subroutine reorder_logical_global_subgrid_2d

  subroutine reorder_subgrid_2d_logical(var3,var2)
    implicit none
    logical, pointer, contiguous, dimension(:,:,:), intent(in) :: var3
    logical, pointer, contiguous, dimension(:,:), intent(inout) :: var2
    integer(ik4) :: i, j, ii, jj, n1, n2
    do i = ici1, ici2
      do j = jci1, jci2
        do n2 = 1, nsg
          ii = (i-1) * nsg + n2
          do n1 = 1, nsg
            jj = (j-1) * nsg + n1
            var2(jj,ii) = var3((n2-1)*nsg+n1,j,i)
          end do
        end do
      end do
    end do
  end subroutine reorder_subgrid_2d_logical

  subroutine allsync
    implicit none
    call mpi_barrier(mycomm,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_barrier error.')
    end if
#endif
  end subroutine allsync

  subroutine clset(ncart_tot_g,ncart_tot_sg,cl)
    implicit none
    type(masked_comm), intent(inout) :: cl
    integer(ik4), intent(in) :: ncart_tot_g, ncart_tot_sg
    integer(ik4) :: linp, nrem, np, ntotg
    integer(ik4), dimension(1) :: tmp
    tmp(1) = ncart_tot_g
    call mpi_allgather(tmp,1,mpi_integer4,                   &
                       cl%cartesian_npoint_g,1,mpi_integer4, &
                       cartesian_communicator,mpierr)
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_allgather error.')
    end if
#endif
    cl%cartesian_displ_g(:) = 0
    do np = 2, nproc
      cl%cartesian_displ_g(np) = cl%cartesian_displ_g(np-1) + &
                                 cl%cartesian_npoint_g(np-1)
    end do
    cl%linear_npoint_g(:) = 0
    ntotg = sum(cl%cartesian_npoint_g)
    if ( nproc == 1 ) then
      cl%linear_npoint_g(1) = ntotg
    else if ( ntotg < nproc ) then
      cl%linear_npoint_g(2) = ntotg
    else
      linp = ntotg / nproc
      cl%linear_npoint_g(:) = linp
      nrem = ntotg - linp*nproc
      if ( nrem > 0 ) then
        np = 2
        do while (nrem > 0)
          cl%linear_npoint_g(np) = cl%linear_npoint_g(np) + 1
          nrem = nrem - 1
          np = np + 1
        end do
      end if
    end if
    cl%linear_displ_g(:) = 0
    do np = 2, nproc
      cl%linear_displ_g(np) = cl%linear_displ_g(np-1) + &
                              cl%linear_npoint_g(np-1)
    end do
    if ( nsg > 1 ) then
      tmp(1) = ncart_tot_sg
      call mpi_allgather(tmp,1,mpi_integer4,                    &
                         cl%cartesian_npoint_sg,1,mpi_integer4, &
                         cartesian_communicator,mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_allgather error.')
      end if
#endif
      cl%cartesian_displ_sg(:) = 0
      do np = 2, nproc
        cl%cartesian_displ_sg(np) = cl%cartesian_displ_sg(np-1) + &
                                    cl%cartesian_npoint_sg(np-1)
      end do
      cl%linear_npoint_sg(:) = 0
      ntotg = sum(cl%cartesian_npoint_sg)
      if ( ntotg < nproc ) then
        cl%linear_npoint_sg(2) = ntotg
      else
        linp = ntotg / nproc
        cl%linear_npoint_sg(:) = linp
        nrem = ntotg - linp*nproc
        if ( nrem > 0 ) then
          np = 2
          do while (nrem > 0)
            cl%linear_npoint_sg(np) = cl%linear_npoint_sg(np) + 1
            nrem = nrem - 1
            np = np + 1
          end do
        end if
      end if
      cl%linear_displ_sg(:) = 0
      do np = 2, nproc
        cl%linear_displ_sg(np) = cl%linear_displ_sg(np-1) + &
                                 cl%linear_npoint_sg(np-1)
      end do
    else
      cl%cartesian_npoint_sg = cl%cartesian_npoint_g
      cl%cartesian_displ_sg = cl%cartesian_displ_g
      cl%linear_npoint_sg = cl%linear_npoint_g
      cl%linear_displ_sg = cl%linear_displ_g
    end if
    call getmem(r8subgrid,1,nnsg,jci1,jci2,ici1,ici2,'mpp:r8subgrid')
    call getmem(r4subgrid,1,nnsg,jci1,jci2,ici1,ici2,'mpp:r4subgrid')
    call getmem(i4subgrid,1,nnsg,jci1,jci2,ici1,ici2,'mpp:i4subgrid')
    call getmem(lsubgrid,1,nnsg,jci1,jci2,ici1,ici2,'mpp:lsubgrid')
    call getmem(global_r8subgrid,1,nnsg,jout1,jout2, &
            iout1,iout2,'mpp:global_r8subgrid')
    call getmem(global_r4subgrid,1,nnsg,jout1,jout2, &
            iout1,iout2,'mpp:global_r4subgrid')
    call getmem(global_i4subgrid,1,nnsg,jout1,jout2, &
            iout1,iout2,'mpp:global_i4subgrid')
    call getmem(global_lsubgrid,1,nnsg,jout1,jout2, &
            iout1,iout2,'mpp:global_lsubgrid')
    call getmem(global_r8grid,jout1,jout2,iout1,iout2,'mpp:global_r8grid')
    call getmem(global_r4grid,jout1,jout2,iout1,iout2,'mpp:global_r4grid')
    call getmem(global_i4grid,jout1,jout2,iout1,iout2,'mpp:global_i4grid')
    call getmem(global_lgrid,jout1,jout2,iout1,iout2,'mpp:global_lgrid')
  end subroutine clset

#include "mpp_tk_real8.inc"
#include "mpp_tk_linear.inc"
#include "mpp_tk_real4.inc"
#include "mpp_tk_linear.inc"
#include "mpp_tk_integer.inc"
#include "mpp_tk_linear.inc"
#include "mpp_tk_logical.inc"
#include "mpp_tk_linear.inc"
#include "mpp_tk_clear.inc"

  subroutine glb_l2c_ss2(cl,vector1,matrix1,vector2,matrix2)
    !@acc use nvtx
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), contiguous, intent(in) :: vector1(:)
    real(rkx), intent(inout) :: matrix1(nnsg,jci1:jci2,ici1:ici2)
    real(rk8), contiguous, intent(in) :: vector2(:)
    real(rkx), intent(inout) :: matrix2(nnsg,jci1:jci2,ici1:ici2)
    integer(ik4) :: p, n, j, i, iv, npt
    !@acc call nvtxStartRange("l2g_real8_ss2")
    if ( nproc == 1 ) then
      do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
        iv = cl%global_sgmask_id(n,j,i)
        if ( iv > 0 ) then
          matrix1(n,j,i) = vector1(iv)
          matrix2(n,j,i) = vector2(iv)
        end if
      end do
    else
      npt = cl%linear_npoint_sg(myid+1)
      do concurrent ( p = 1:npt )
        r8vector1(2*(p-1)+1) = vector1(p)
        r8vector1(2*(p-1)+2) = vector2(p)
      end do
      call linear_to_global_real8_subgrid_batch(cl,2)
      do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
        p = (i-ici1)*(jci2-jci1+1)*nnsg + (j-jci1)*nnsg + n
        if ( cl%sgmask(n,j,i) ) then
          matrix1(n,j,i) = r8vector2(2*(p-1)+1)
          matrix2(n,j,i) = r8vector2(2*(p-1)+2)
        end if
      end do
    end if
    !@acc call nvtxEndRange
  end subroutine glb_l2c_ss2

  subroutine glb_l2c_ss4(cl,vector1,matrix1,vector2,matrix2, &
                            vector3,matrix3,vector4,matrix4)
    !@acc use nvtx
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), contiguous, intent(in) :: vector1(:)
    real(rkx), intent(inout) :: matrix1(nnsg,jci1:jci2,ici1:ici2)
    real(rk8), contiguous, intent(in) :: vector2(:)
    real(rkx), intent(inout) :: matrix2(nnsg,jci1:jci2,ici1:ici2)
    real(rk8), contiguous, intent(in) :: vector3(:)
    real(rkx), intent(inout) :: matrix3(nnsg,jci1:jci2,ici1:ici2)
    real(rk8), contiguous, intent(in) :: vector4(:)
    real(rkx), intent(inout) :: matrix4(nnsg,jci1:jci2,ici1:ici2)
    integer(ik4) :: p, n, j, i, iv, npt
    !@acc call nvtxStartRange("l2g_real8_ss4")
    if ( nproc == 1 ) then
      do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
        iv = cl%global_sgmask_id(n,j,i)
        if ( iv > 0 ) then
          matrix1(n,j,i) = vector1(iv)
          matrix2(n,j,i) = vector2(iv)
          matrix3(n,j,i) = vector3(iv)
          matrix4(n,j,i) = vector4(iv)
        end if
      end do
    else
      npt = cl%linear_npoint_sg(myid+1)
      do concurrent ( p = 1:npt )
        r8vector1(4*(p-1)+1) = vector1(p)
        r8vector1(4*(p-1)+2) = vector2(p)
        r8vector1(4*(p-1)+3) = vector3(p)
        r8vector1(4*(p-1)+4) = vector4(p)
      end do
      call linear_to_global_real8_subgrid_batch(cl,4)
      do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
        p = (i-ici1)*(jci2-jci1+1)*nnsg + (j-jci1)*nnsg + n
        if ( cl%sgmask(n,j,i) ) then
          matrix1(n,j,i) = r8vector2(4*(p-1)+1)
          matrix2(n,j,i) = r8vector2(4*(p-1)+2)
          matrix3(n,j,i) = r8vector2(4*(p-1)+3)
          matrix4(n,j,i) = r8vector2(4*(p-1)+4)
        end if
      end do
    end if
    !@acc call nvtxEndRange
  end subroutine glb_l2c_ss4

  subroutine linear_to_global_real8_subgrid_batch(cl,nfield)
    !@acc use nvtx
    implicit none
    type(masked_comm), intent(in) :: cl
    integer(ik4), intent(in) :: nfield
    integer(ik4) :: linear_count(nproc), linear_displ(nproc)
    integer(ik4) :: tile_count(nproc), tile_displ(nproc)
    integer(ik4) :: tsize, npt, icpu, w1, w2, w3, w4
    integer(ik4) :: f, n, j, i, iv, ib, iboffset

    tsize = glosplitw(jci1,jci2,ici1,ici2,.true.)
    npt = cl%linear_npoint_sg(myid+1)
    linear_count = nfield*cl%linear_npoint_sg
    linear_displ = nfield*cl%linear_displ_sg
    tile_count = 0
    tile_displ = 0
    if ( myid == ccio ) then
      tile_count = nfield*wincount(1:nproc)
      tile_displ = nfield*windispl(1:nproc)
    end if
    !@acc call nvtxStartRange("mpi_gatherv")
    call mpi_gatherv(r8vector1,nfield*npt,mpi_real8, &
                     r8vector2,linear_count,linear_displ, &
                     mpi_real8,iocpu,cl%linear_communicator,mpierr)
    !@acc call nvtxEndRange
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
#endif
    !@acc call nvtxStartRange("subgrid_pack")
    if ( myid == iocpu ) then
      iboffset = 0
      do icpu = 0, nproc-1
        w1 = windows(icpu*4+1)
        w2 = windows(icpu*4+2)
        w3 = windows(icpu*4+3)
        w4 = windows(icpu*4+4)
        do concurrent ( f = 1:nfield, n = 1:nnsg, j = w3:w4, i = w1:w2 )
          ib = iboffset + (i-w1)*nnsg*(w4-w3+1) + (j-w3)*nnsg + n
          iv = cl%global_sgmask_id(n,j,i)
          if ( iv > 0 ) then
            r8vector1(nfield*(ib-1)+f) = r8vector2(nfield*(iv-1)+f)
          else
            r8vector1(nfield*(ib-1)+f) = 0.0_rk8
          end if
        end do
        iboffset = iboffset + nnsg*(w4-w3+1)*(w2-w1+1)
      end do
    end if
    !@acc call nvtxEndRange
    !@acc call nvtxStartRange("mpi_scatterv")
    call mpi_scatterv(r8vector1,tile_count,tile_displ,mpi_real8, &
                      r8vector2,nfield*tsize,mpi_real8,ccio,mycomm,mpierr)
    !@acc call nvtxEndRange
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_scatterv error.')
    end if
#endif
  end subroutine linear_to_global_real8_subgrid_batch

  subroutine global_to_linear_real4_real8_subgrid_subgrid(cl,matrix,vector)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk4), pointer, contiguous, dimension(:,:,:), intent(in) :: matrix
    real(rk8), pointer, contiguous, dimension(:), intent(inout) :: vector
    integer(ik4) :: npt
    if ( nproc == 1 ) then
      call mypack_global(cl,matrix,vector)
      return
    end if
    !$acc data create(global_r4subgrid)
    call subgrid_collect(matrix,global_r4subgrid,jci1,jci2,ici1,ici2)
    !$acc data create(r8vector1)
    call mypack_global(cl,global_r4subgrid,r8vector1)
    npt  = cl%linear_npoint_sg(myid+1)
    !$acc host_data use_device(r8vector1,vector)
    call mpi_scatterv(r8vector1,cl%linear_npoint_sg,cl%linear_displ_sg, &
                      mpi_real8,vector,npt,mpi_real8,                   &
                      iocpu,cl%linear_communicator,mpierr)
    !$acc end host_data
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_scatterv error.')
    end if
#endif
    !$acc end data
    !$acc end data
  end subroutine global_to_linear_real4_real8_subgrid_subgrid

  subroutine linear_to_global_real8_real4_subgrid_subgrid(cl,vector,matrix)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), pointer, contiguous, dimension(:), intent(in) :: vector
    real(rk4), pointer, contiguous, dimension(:,:,:), intent(inout) :: matrix
    if ( nproc == 1 ) then
      call myunpack_global(cl,vector,matrix)
      return
    end if
    !$acc data create(global_r4subgrid)
    !$acc data create(r8vector1)
    !$acc host_data use_device(vector,r8vector1)
    call mpi_gatherv(vector,cl%linear_npoint_sg(myid+1),mpi_real8,     &
                     r8vector1,cl%linear_npoint_sg,cl%linear_displ_sg, &
                     mpi_real8,iocpu,cl%linear_communicator,mpierr)
    !$acc end host_data
#ifdef DEBUG
    if ( mpierr /= mpi_success ) then
      call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
    end if
#endif
    call myunpack_global(cl,r8vector1,global_r4subgrid)
    !$acc end data
    call subgrid_distribute(global_r4subgrid,matrix, &
            jci1,jci2,ici1,ici2,cl%sgmask)
    !$acc end data
  end subroutine linear_to_global_real8_real4_subgrid_subgrid

  subroutine global_to_linear_real4_real8_subgrid_subgrid_4d(cl,matrix,vector)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk4), pointer, contiguous, dimension(:,:,:,:), intent(in) :: matrix
    real(rk8), pointer, contiguous, dimension(:,:), intent(inout) :: vector
    integer(ik4) :: npt, k, nlev
    integer(ik4) :: i, j, n
    nlev = size(matrix,4)
    if ( nproc == 1 ) then
      call mypack_global(cl,matrix,vector,nlev)
      return
    end if
    npt  = cl%linear_npoint_sg(myid+1)
    !$acc data create(r4subgrid,global_r4subgrid)
    do k = 1, nlev
      do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
        r4subgrid(n,j,i) = matrix(n,j,i,k)
      end do
      call subgrid_collect(r4subgrid,global_r4subgrid,jci1,jci2,ici1,ici2)
      !$acc data create(r8vector1)
      call mypack_global(cl,global_r4subgrid,r8vector1)
      !$acc host_data use_device(r8vector1,vector)
      call mpi_scatterv(r8vector1,cl%linear_npoint_sg,cl%linear_displ_sg, &
                        mpi_real8,vector(:,k),npt,mpi_real8,              &
                        iocpu,cl%linear_communicator,mpierr)
      !$acc end host_data
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_scatterv error.')
      end if
#endif
      !$acc end data
    end do
    !$acc end data
  end subroutine global_to_linear_real4_real8_subgrid_subgrid_4d

  subroutine linear_to_global_real8_real4_subgrid_subgrid_4d(cl,vector,matrix)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), pointer, contiguous, dimension(:,:), intent(in) :: vector
    real(rk4), pointer, contiguous, dimension(:,:,:,:), intent(inout) :: matrix
    integer(ik4) :: npt, nlev, k
    integer(ik4) :: i, j, n
    nlev = size(vector,2)
    if ( nproc == 1 ) then
      call myunpack(cl,vector,matrix,nlev)
      return
    end if
    npt  = cl%linear_npoint_sg(myid+1)
    !$acc data create(global_r4subgrid,r4subgrid)
    do k = 1, nlev
      !$acc data create(r8vector1)
      !$acc host_data use_device(vector,r8vector1)
      call mpi_gatherv(vector(:,k),npt,mpi_real8,                        &
                       r8vector1,cl%linear_npoint_sg,cl%linear_displ_sg, &
                       mpi_real8,iocpu,cl%linear_communicator,mpierr)
      !$acc end host_data
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_gatherv error.')
      end if
#endif
      call myunpack_global(cl,r8vector1,global_r4subgrid)
      !$acc end data
      call subgrid_distribute(global_r4subgrid,r4subgrid, &
              jci1,jci2,ici1,ici2,cl%sgmask)
      do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
        if ( cl%sgmask(n,j,i) ) matrix(n,j,i,k) = r4subgrid(n,j,i)
      end do
    end do
    !$acc end data
  end subroutine linear_to_global_real8_real4_subgrid_subgrid_4d

  subroutine global_to_linear_real4_real8_grid_subgrid(cl,matrix,vector)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk4), pointer, contiguous, dimension(:,:), intent(in) :: matrix
    real(rk8), pointer, contiguous, dimension(:), intent(inout) :: vector
    integer(ik4) :: i, j, n
    !$acc data create(r4subgrid)
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      r4subgrid(n,j,i) = matrix(j,i)
    end do
    call global_to_linear_real4_real8_subgrid_subgrid(cl,r4subgrid,vector)
    !$acc end data
  end subroutine global_to_linear_real4_real8_grid_subgrid

  ! Mean of a subgrid field over the subgrid points of the mask of cl in
  ! each cell, weighted with the subgrid area. A cell without such points
  ! takes the plain mean of its subgrid.
  subroutine subgrid_mask_mean(cl,area,f,fm)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(in) :: area
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(in) :: f
    real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: fm
    integer(ik4) :: i, j, n
    real(rkx) :: sa, sf
    do i = ici1, ici2
      do j = jci1, jci2
        sa = 0.0_rkx
        sf = 0.0_rkx
        do n = 1, nnsg
          if ( cl%sgmask(n,j,i) ) then
            sa = sa + area(n,j,i)
            sf = sf + area(n,j,i)*f(n,j,i)
          end if
        end do
        if ( sa > 0.0_rkx ) then
          fm(j,i) = sf/sa
        else
          fm(j,i) = sum(f(1:nnsg,j,i))/real(nnsg,rkx)
        end if
      end do
    end do
  end subroutine subgrid_mask_mean

  subroutine cl_dispose(cl)
    implicit none
    type(masked_comm), intent(inout) :: cl
    if ( associated(cl%linear_npoint_g) ) then
      call relmem(cl%linear_npoint_g)
      call relmem(cl%linear_displ_g)
      call relmem(cl%cartesian_npoint_g)
      call relmem(cl%cartesian_displ_g)
      call relmem(cl%linear_npoint_sg)
      call relmem(cl%linear_displ_sg)
      call relmem(cl%cartesian_npoint_sg)
      call relmem(cl%cartesian_displ_sg)
      call relmem(cl%gmask)
      call relmem(cl%gmask_id)
      call relmem(cl%sgmask)
      call relmem(cl%sgmask_id)
      call relmem(cl%global_gmask)
      call relmem(cl%global_gmask_id)
      call relmem(cl%global_sgmask)
      call relmem(cl%global_sgmask_id)
      call relmem(cl%global_out_sgmask)
      call mpi_comm_free(cl%linear_communicator,mpierr)
#ifdef DEBUG
      if ( mpierr /= mpi_success ) then
        call fatal(__FILE__,__LINE__,'mpi_comm_free error.')
      end if
#endif
    end if
  end subroutine cl_dispose

  subroutine myunpack_real8_real4_grid(cl,vector,matrix)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), pointer, contiguous, dimension(:), intent(in) :: vector
    real(rk4), pointer, contiguous, dimension(:,:), intent(inout) :: matrix
    integer(ik4) :: i, j, iv
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      iv = cl%gmask_id(j,i)
      if ( iv > 0 ) then
        matrix(j,i) = real(vector(iv),rk4)
      end if
    end do
  end subroutine myunpack_real8_real4_grid

  subroutine myunpack_real8_real4_subgrid(cl,vector,matrix)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), pointer, contiguous, dimension(:), intent(in) :: vector
    real(rk4), pointer, contiguous, dimension(:,:,:), intent(inout) :: matrix
    integer(ik4) :: i, j, n, iv
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      iv = cl%sgmask_id(n,j,i)
      if ( iv > 0 ) then
        matrix(n,j,i) = real(vector(iv),rk4)
      end if
    end do
  end subroutine myunpack_real8_real4_subgrid

  subroutine myunpack_real8_real4_subgrid_4d(cl,vector,matrix,klev)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), pointer, contiguous, dimension(:,:), intent(in) :: vector
    real(rk4), pointer, contiguous, dimension(:,:,:,:), intent(inout) :: matrix
    integer(ik4), intent(in) :: klev
    integer(ik4) :: i, j, k, n, iv
    do k = 1, klev
      do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
        iv = cl%sgmask_id(n,j,i)
        if ( iv > 0 ) then
          matrix(n,j,i,k) = real(vector(iv,k),rk4)
        end if
      end do
    end do
  end subroutine myunpack_real8_real4_subgrid_4d

  subroutine myunpack_real8_real4_subgrid_slice(cl,vector,matrix,k)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), pointer, contiguous, dimension(:), intent(in) :: vector
    real(rk4), pointer, contiguous, dimension(:,:,:,:), intent(inout) :: matrix
    integer(ik4), intent(in) :: k
    integer(ik4) :: i, j, n, iv
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      iv = cl%sgmask_id(n,j,i)
      if ( iv > 0 ) then
        matrix(n,j,i,k) = real(vector(iv),rk4)
      end if
    end do
  end subroutine myunpack_real8_real4_subgrid_slice

  subroutine mypack_global_real4_real8_grid(cl,matrix,vector)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk4), pointer, contiguous, dimension(:,:), intent(in) :: matrix
    real(rk8), pointer, contiguous, dimension(:), intent(inout) :: vector
    integer(ik4) :: i, j, iv
    do concurrent ( j = jout1:jout2, i = iout1:iout2 )
      iv = cl%global_gmask_id(j,i)
      if ( iv > 0 ) then
        vector(iv) = real(matrix(j,i),rk8)
      end if
    end do
  end subroutine mypack_global_real4_real8_grid

  subroutine mypack_global_real4_real8_subgrid(cl,matrix,vector)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk4), pointer, contiguous, dimension(:,:,:), intent(in) :: matrix
    real(rk8), pointer, contiguous, dimension(:), intent(inout) :: vector
    integer(ik4) :: i, j, n, iv
    do concurrent ( n = 1:nnsg, j = jout1:jout2, i = iout1:iout2 )
      iv = cl%global_sgmask_id(n,j,i)
      if ( iv > 0 ) then
        vector(iv) = real(matrix(n,j,i),rk8)
      end if
    end do
  end subroutine mypack_global_real4_real8_subgrid

  subroutine mypack_global_real4_real8_subgrid_4d(cl,matrix,vector,klev)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk4), pointer, contiguous, dimension(:,:,:,:), intent(in) :: matrix
    real(rk8), pointer, contiguous, dimension(:,:), intent(inout) :: vector
    integer(ik4), intent(in) :: klev
    integer(ik4) :: i, j, k, n, iv
    do k = 1, klev
      do concurrent ( n = 1:nnsg, j = jout1:jout2, i = iout1:iout2 )
        iv = cl%global_sgmask_id(n,j,i)
        if ( iv > 0 ) then
          vector(iv,k) = real(matrix(n,j,i,k),rk8)
        end if
      end do
    end do
  end subroutine mypack_global_real4_real8_subgrid_4d

  subroutine mypack_global_real4_real8_subgrid_slice(cl,matrix,vector,k)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk4), pointer, contiguous, dimension(:,:,:,:), intent(in) :: matrix
    real(rk8), pointer, contiguous, dimension(:), intent(inout) :: vector
    integer(ik4), intent(in) :: k
    integer(ik4) :: i, j, n, iv
    do concurrent ( n = 1:nnsg, j = jout1:jout2, i = iout1:iout2 )
      iv = cl%global_sgmask_id(n,j,i)
      if ( iv > 0 ) then
        vector(iv) = real(matrix(n,j,i,k),rk8)
      end if
    end do
  end subroutine mypack_global_real4_real8_subgrid_slice

  subroutine myunpack_global_real8_real4_grid(cl,vector,matrix)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), pointer, contiguous, dimension(:), intent(in) :: vector
    real(rk4), pointer, contiguous, dimension(:,:), intent(inout) :: matrix
    integer(ik4) :: i, j, iv
    do concurrent ( j = jout1:jout2, i = iout1:iout2 )
      iv = cl%global_gmask_id(j,i)
      if ( iv > 0 ) then
        matrix(j,i) = real(vector(iv),rk4)
      end if
    end do
  end subroutine myunpack_global_real8_real4_grid

  subroutine myunpack_global_real8_real4_subgrid(cl,vector,matrix)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), pointer, contiguous, dimension(:), intent(in) :: vector
    real(rk4), pointer, contiguous, dimension(:,:,:), intent(inout) :: matrix
    integer(ik4) :: i, j, n, iv
    do concurrent ( n = 1:nnsg, j = jout1:jout2, i = iout1:iout2 )
      iv = cl%global_sgmask_id(n,j,i)
      if ( iv > 0 ) then
        matrix(n,j,i) = real(vector(iv),rk4)
      end if
    end do
  end subroutine myunpack_global_real8_real4_subgrid

  subroutine myunpack_global_real8_real4_subgrid_4d(cl,vector,matrix,klev)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), pointer, contiguous, dimension(:,:), intent(in) :: vector
    real(rk4), pointer, contiguous, dimension(:,:,:,:), intent(inout) :: matrix
    integer(ik4), intent(in) :: klev
    integer(ik4) :: i, j, k, n, iv
    do k = 1, klev
      do concurrent ( n = 1:nnsg, j = jout1:jout2, i = iout1:iout2 )
        iv = cl%global_sgmask_id(n,j,i)
        if ( iv > 0 ) then
          matrix(n,j,i,k) = real(vector(iv,k),rk4)
        end if
      end do
    end do
  end subroutine myunpack_global_real8_real4_subgrid_4d

  subroutine myunpack_global_real8_real4_subgrid_slice(cl,vector,matrix,k)
    implicit none
    type(masked_comm), intent(in) :: cl
    real(rk8), pointer, contiguous, dimension(:), intent(in) :: vector
    real(rk4), pointer, contiguous, dimension(:,:,:,:), intent(inout) :: matrix
    integer(ik4), intent(in) :: k
    integer(ik4) :: i, j, n, iv
    do concurrent ( n = 1:nnsg, j = jout1:jout2, i = iout1:iout2 )
      iv = cl%global_sgmask_id(n,j,i)
      if ( iv > 0 ) then
        matrix(n,j,i,k) = real(vector(iv),rk4)
      end if
    end do
  end subroutine myunpack_global_real8_real4_subgrid_slice

  type(mpi_comm) function get_cartcomm( ) result(cc)
    implicit none
    cc = cartesian_communicator
  end function get_cartcomm

end module mod_mppparam
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
