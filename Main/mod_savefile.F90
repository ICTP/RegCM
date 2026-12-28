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

module mod_savefile

  use mod_nchelper, only : regcm_vartype
  use mod_intkinds, only : ik4, ik8
  use mod_realkinds, only : rk16, rk4, rk8, rkx
  use mod_date, only : c10wcal, rcm_time_and_date, tochar, tochar10, &
    assignment(=), operator(+), operator(-), operator(/=), operator(<), &
    operator(<=), operator(==), operator(>), operator(>=)
  use mod_stdio, only : stderr, stdout
  use mod_dynparam, only : debug_level, dirout, domname, ical, ice1, ice2, &
    ici1, ici2, icross1, icross2, ide1, ide2, idot1, idot2, idynamic, jce1, &
    jce2, jci1, jci2, jcross1, jcross2, jde1, jde2, jdot1, jdot2, kz, kzp1, &
    myid, ncfilter, ncfilter_nparams, ncfilter_params, ndpmax, nnsg, ntr, &
    num_soil_layers, prestr, pthsep
  use mod_runparams, only : declin, do_parallel_save, do_restore_sst, &
    iaerosol, ibltyp, ichdrdepo, ichecold, ichem, icldfrac, iclimao3, &
    icup, idcsst, ifupr, iindirect, ioasiscpl, iocncpl, ipptls, irrtm, &
    iseaice, islab_ocean, iwavcpl, lakemod, lcuforcing, nqx, nsplit, &
    rcmtimer, solcon, &
    stepcount
  use mod_mpmessage, only : fatal
  use mod_mppparam, only : get_cartcomm, iocpu, ncout_mpi_info
  use mod_memutil, only : getmem
  use mod_atm_interface, only : tmask
  use mod_che_mppio, only : ccn_io, chia_io, chib_io, chifxuw_io, cra_io, &
    drydepflx_io, drydepv_io, duflux_io, rainout_io, remdrd_io, sfracb2d_io, &
    sfracs2d_io, ssw2da_io, svegfrac2d_io, sxlai2d_io, trac_io, voflux_io, &
    washout_io, wetdepflx_io
  use mod_massck, only : dryerror, dryini, waterror, watini
#ifdef ECLM
  use mod_oasis_params, only : oasis_nlevsoi
#endif
  use netcdf
  use mpi_f08, only : mpi_comm, mpi_comm_self

  implicit none

  private

#ifndef QUAD_PRECISION
  integer, parameter :: wrkp = rk8
#else
  integer, parameter :: wrkp = rk16
#endif

  public :: allocate_mod_savefile
  public :: read_savefile
  public :: write_savefile

  integer(ik4), parameter :: maxdims = 19
  integer(ik4), parameter :: maxvars = 192
  integer(ik4) :: ncstatus

#ifdef PNETCDF
  integer(ik4) :: npvars
  integer(ik4), dimension(maxvars) :: ireq , istat
  ! PnetCDF and MPI-IO do not reliably support requests above INT_MAX bytes.
  integer(ik8), parameter :: maxreqbytes = 2147483647_ik8
  ! Bytes posted by nonblocking puts and not yet completed by a wait_all.
  integer(ik8) :: pendbytes = 0_ik8
#endif

  integer(ik4), parameter :: idjcross = 1
  integer(ik4), parameter :: idicross = 2
  integer(ik4), parameter :: idjdot = 3
  integer(ik4), parameter :: ididot = 4
  integer(ik4), parameter :: idkh = 5
  integer(ik4), parameter :: idkf = 6
  integer(ik4), parameter :: idnsplit = 7
  integer(ik4), parameter :: idnnsg = 8
  integer(ik4), parameter :: idmonth = 9
  integer(ik4), parameter :: idnqx = 10
  integer(ik4), parameter :: idabsem = 12
  integer(ik4), parameter :: idntr = 13
  integer(ik4), parameter :: iddpt = 15
  integer(ik4), parameter :: ikern = 16
  integer(ik4), parameter :: indep = 17
  integer(ik4), parameter :: idndu = 18
  integer(ik4), parameter :: idnls = 19

  integer(ik4), public, pointer, contiguous, dimension(:,:,:) :: &
      ldmsk1_io => null( )
  integer(ik4), public, pointer, contiguous, dimension(:,:) :: &
      ldmsk_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm_u_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm_v_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm_w_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm_pai_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm_dens_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm_t_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm_tke_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm_cfp_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:,:) :: &
      atm_qx_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: ps_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm1_u_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm2_u_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm1_v_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm2_v_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm1_t_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm2_t_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm1_w_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm2_w_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm1_pp_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm2_pp_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:,:) :: &
      atm1_qx_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:,:) :: &
      atm2_qx_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm1_tke_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      atm2_tke_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      tke_pbl_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:) :: psa_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: psb_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:) :: hfx_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: qfx_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: tgbb_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: uvdrag_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: q2m_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: u10m_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: v10m_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: w10m_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: br_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: ram_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: rah_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: ustar_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: zo_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: dtrnof_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: ldew_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: snag_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: sncv_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      sfice_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      snwm_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: gwet_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:,:) :: sw_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: tsoi_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      swvol_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: taf_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: tgrd_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      tgbrd_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: tlef_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      emisv_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: um10_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: eta_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: hi_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:,:) :: &
      tlak_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:) :: flw_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: flwd_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: fsw_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: sinc_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: solvs_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: solvsd_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: solvl_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: solvld_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      tskin_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      tdeltas_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      deltas_io => null( )

  integer(ik4), public, pointer, contiguous, dimension(:,:) :: &
      kpbl_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:) :: zpbl_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:) :: cbmf2d_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      cutpbl_io => null( ), cuqpbl_io => null( ), &
      cutdyn_io => null( ), cuqdyn_io => null( )


  real(rk8), public, pointer, contiguous, dimension(:,:,:) :: &
      absemin_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      heatrt_io => null( )
  real(rk8), public, pointer, contiguous, dimension(:,:,:) :: &
      o3prof_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      dstor_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      hstor_io => null( )


  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      cu_avg_ww_io => null( )

  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
    qflux_restore_sst_io => null( )


  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      swdiralb_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      swdifalb_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      lwdiralb_io => null( )
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: &
      lwdifalb_io => null( )

  interface myputvar
    module procedure myputvar2dd
    module procedure myputvar2ddf
    module procedure myputvar3dd4
    module procedure myputvar3dd8
    module procedure myputvar4dd4
    module procedure myputvar4dd8
    module procedure myputvar1dif
    module procedure myputvar2di
    module procedure myputvar3di
  end interface myputvar

  interface mygetvar
    module procedure mygetvar2dd
    module procedure mygetvar2ddf
    module procedure mygetvar3dd4
    module procedure mygetvar3dd8
    module procedure mygetvar4dd4
    module procedure mygetvar4dd8
    module procedure mygetvar1dif
    module procedure mygetvar2di
    module procedure mygetvar3di
  end interface mygetvar

  contains

  subroutine allocate_mod_savefile
    implicit none

    if ( do_parallel_save ) then
      if ( idynamic == 3 ) then
        call getmem(atm_u_io,jde1,jde2,ice1,ice2,1,kz,'atm_u_io')
        call getmem(atm_v_io,jce1,jce2,ide1,ide2,1,kz,'atm_v_io')
        call getmem(atm_t_io,jce1,jce2,ice1,ice2,1,kz,'atm_t_io')
        call getmem(atm_pai_io,jce1,jce2,ice1,ice2,1,kz,'atm_pai_io')
        call getmem(atm_dens_io,jce1,jce2,ice1,ice2,1,kz,'atm_dens_io')
        call getmem(atm_w_io,jce1,jce2,ice1,ice2,1,kzp1,'atm_w_io')
        call getmem(atm_qx_io,jce1,jce2,ice1,ice2,1,kz,1,nqx,'atm_qx_io')
        if ( ibltyp == 2 ) then
          call getmem(atm_tke_io,jce1,jce2,ice1,ice2,1,kzp1,'atm_tke_io')
        end if
        if ( icldfrac == 8 ) then
          call getmem(atm_cfp_io,jce1,jce2,ice1,ice2,1,kz,'atm_cfp_io')
        end if
        call getmem(ps_io,jce1,jce2,ice1,ice2,'ps_io')
      else
        call getmem(atm1_u_io,jde1,jde2,ide1,ide2,1,kz,'atm1_u_io')
        call getmem(atm1_v_io,jde1,jde2,ide1,ide2,1,kz,'atm1_v_io')
        call getmem(atm1_t_io,jce1,jce2,ice1,ice2,1,kz,'atm1_t_io')
        call getmem(atm1_qx_io,jce1,jce2,ice1,ice2,1,kz,1,nqx,'atm1_qx_io')
        call getmem(atm2_u_io,jde1,jde2,ide1,ide2,1,kz,'atm2_u_io')
        call getmem(atm2_v_io,jde1,jde2,ide1,ide2,1,kz,'atm2_v_io')
        call getmem(atm2_t_io,jce1,jce2,ice1,ice2,1,kz,'atm2_t_io')
        call getmem(atm2_qx_io,jce1,jce2,ice1,ice2,1,kz,1,nqx,'atm2_qx_io')
        if ( ibltyp == 2 ) then
          call getmem(atm1_tke_io,jce1,jce2,ice1,ice2,1,kzp1,'atm1_tke_io')
          call getmem(atm2_tke_io,jce1,jce2,ice1,ice2,1,kzp1,'atm2_tke_io')
        end if
        call getmem(psa_io,jce1,jce2,ice1,ice2,'psa_io')
        call getmem(psb_io,jce1,jce2,ice1,ice2,'psb_io')
      end if
      if ( ibltyp == 4 .or. ibltyp == 5 ) then
        call getmem(tke_pbl_io,jci1,jci2,ici1,ici2,1,kz,'tke_pbl_io')
      end if
      if ( idynamic == 2 ) then
        call getmem(atm1_w_io,jce1,jce2,ice1,ice2,1,kzp1,'atm1_w_io')
        call getmem(atm2_w_io,jce1,jce2,ice1,ice2,1,kzp1,'atm2_w_io')
        call getmem(atm1_pp_io,jce1,jce2,ice1,ice2,1,kz,'atm1_pp_io')
        call getmem(atm2_pp_io,jce1,jce2,ice1,ice2,1,kz,'atm2_pp_io')
      end if

      call getmem(hfx_io,jci1,jci2,ici1,ici2,'hfx_io')
      call getmem(qfx_io,jci1,jci2,ici1,ici2,'qfx_io')
      call getmem(tgbb_io,jci1,jci2,ici1,ici2,'tgbb_io')
      call getmem(uvdrag_io,jci1,jci2,ici1,ici2,'uvdrag_io')
      call getmem(q2m_io,jci1,jci2,ici1,ici2,'q2m_io')
      call getmem(u10m_io,jci1,jci2,ici1,ici2,'u10m_io')
      call getmem(v10m_io,jci1,jci2,ici1,ici2,'v10m_io')
      call getmem(w10m_io,jci1,jci2,ici1,ici2,'w10m_io')
      call getmem(br_io,jci1,jci2,ici1,ici2,'br_io')
      call getmem(ram_io,jci1,jci2,ici1,ici2,'ram_io')
      call getmem(rah_io,jci1,jci2,ici1,ici2,'rah_io')
      call getmem(ustar_io,jci1,jci2,ici1,ici2,'ustar_io')
      call getmem(zo_io,jci1,jci2,ici1,ici2,'zo_io')
      if ( iocncpl == 1 .or. iwavcpl == 1 ) then
        call getmem(dtrnof_io,jci1,jci2,ici1,ici2,'dtrnof_io')
      end if
#ifdef CLM45
      if ( ichem == 1 ) then
        call getmem(tsoi_io,jci1,jci2,ici1,ici2, &
                            1,num_soil_layers,'tsoi_io')
        call getmem(swvol_io,jci1,jci2,ici1,ici2, &
                            1,num_soil_layers,'swvol_io')
      end if
#else
      call getmem(gwet_io,1,nnsg,jci1,jci2,ici1,ici2,'gwet_io')
      call getmem(ldew_io,1,nnsg,jci1,jci2,ici1,ici2,'ldew_io')
      call getmem(taf_io,1,nnsg,jci1,jci2,ici1,ici2,'taf_io')
#endif
#ifdef ECLM
      if ( ichem == 1 ) then
        call getmem(tsoi_io,jci1,jci2,ici1,ici2, &
                            1,oasis_nlevsoi,'tsoi_io')
        call getmem(swvol_io,jci1,jci2,ici1,ici2, &
                            1,oasis_nlevsoi,'swvol_io')
      end if
#endif
      call getmem(sncv_io,1,nnsg,jci1,jci2,ici1,ici2,'sncv_io')
      call getmem(sfice_io,1,nnsg,jci1,jci2,ici1,ici2,'sfice_io')
      if ( iseaice == 1 .or. lakemod == 1 ) then
        call getmem(snwm_io,1,nnsg,jci1,jci2,ici1,ici2,'snwm_io')
      end if
      call getmem(snag_io,1,nnsg,jci1,jci2,ici1,ici2,'snag_io')
      call getmem(sw_io,1,nnsg,jci1,jci2,ici1,ici2, &
                          1,num_soil_layers,'sw_io')
      call getmem(tgrd_io,1,nnsg,jci1,jci2,ici1,ici2,'tgrd_io')
      call getmem(tgbrd_io,1,nnsg,jci1,jci2,ici1,ici2,'tgbrd_io')
      call getmem(tlef_io,1,nnsg,jci1,jci2,ici1,ici2,'tlef_io')
      call getmem(emisv_io,1,nnsg,jci1,jci2,ici1,ici2,'emisv_io')
      call getmem(um10_io,1,nnsg,jci1,jci2,ici1,ici2,'um10_io')
      call getmem(ldmsk1_io,1,nnsg,jci1,jci2,ici1,ici2,'ldmsk1')
      call getmem(ldmsk_io,jci1,jci2,ici1,ici2,'ldmsk_io')
      if ( ioasiscpl == 1 ) then
        call getmem(flw_io,jci1,jci2,ici1,ici2,'flw_io')
        call getmem(flwd_io,jci1,jci2,ici1,ici2,'flwd_io')
        call getmem(fsw_io,jci1,jci2,ici1,ici2,'fsw_io')
        call getmem(sinc_io,jci1,jci2,ici1,ici2,'sinc_io')
        call getmem(solvs_io,jci1,jci2,ici1,ici2,'solvs_io')
        call getmem(solvsd_io,jci1,jci2,ici1,ici2,'solvsd_io')
        call getmem(solvl_io,jci1,jci2,ici1,ici2,'solvl_io')
        call getmem(solvld_io,jci1,jci2,ici1,ici2,'solvld_io')
      end if
      if ( ibltyp == 2 ) then
        call getmem(kpbl_io,jci1,jci2,ici1,ici2,'kpbl_io')
      end if
      if ( idcsst == 1 ) then
        call getmem(tskin_io,1,nnsg,jci1,jci2,ici1,ici2,'tskin_io')
        call getmem(deltas_io,1,nnsg,jci1,jci2,ici1,ici2,'deltas_io')
        call getmem(tdeltas_io,1,nnsg,jci1,jci2,ici1,ici2,'tdeltas_io')
      end if
      if ( any(icup == 4) ) then
        call getmem(cbmf2d_io,jci1,jci2,ici1,ici2,'cbmf2d_io')
      end if
      if ( lcuforcing ) then
        call getmem(cutpbl_io,jci1,jci2,ici1,ici2,1,kz,'cutpbl_io')
        call getmem(cuqpbl_io,jci1,jci2,ici1,ici2,1,kz,'cuqpbl_io')
        call getmem(cutdyn_io,jci1,jci2,ici1,ici2,1,kz,'cutdyn_io')
        call getmem(cuqdyn_io,jci1,jci2,ici1,ici2,1,kz,'cuqdyn_io')
      end if

      if ( idynamic == 1 ) then
        call getmem(dstor_io,jde1,jde2,ide1,ide2,1,nsplit,'dstor_io')
        call getmem(hstor_io,jde1,jde2,ide1,ide2,1,nsplit,'hstor_io')
      end if

      if ( irrtm == 0 ) then
        call getmem(absemin_io,jci1,jci2,ici1,ici2,1,10*kz+3,'absemin_io')
      end if

      call getmem(heatrt_io,jci1,jci2,ici1,ici2,1,kz,'heatrt_io')
      if ( iclimao3 == 0 ) then
        call getmem(o3prof_io,jci1,jci2,ici1,ici2,1,kzp1,'o3prof_io')
      end if

      if ( islab_ocean == 1 .and. do_restore_sst ) then
        call getmem(qflux_restore_sst_io,jci1,jci2,ici1,ici2, &
                      1,12,'qflux_restore_sst_io')
      end if

      call getmem(zpbl_io,jci1,jci2,ici1,ici2,'zpbl_io')
      if ( any(icup == 6) .or. any(icup == 5) ) then
        call getmem(cu_avg_ww_io,jci1,jci2,ici1,ici2,1,kz,'cu_avg_ww_io')
      end if
      if ( lakemod == 1 ) then
        call getmem(eta_io,1,nnsg,jci1,jci2,ici1,ici2,'eta_io')
        call getmem(hi_io,1,nnsg,jci1,jci2,ici1,ici2,'hi_io')
        call getmem(tlak_io,1,nnsg,jci1,jci2,ici1,ici2,1,ndpmax,'tlak_io')
      end if
      call getmem(swdiralb_io,1,nnsg,jci1,jci2,ici1,ici2,'swdiralb')
      call getmem(swdifalb_io,1,nnsg,jci1,jci2,ici1,ici2,'swdifalb')
      call getmem(lwdiralb_io,1,nnsg,jci1,jci2,ici1,ici2,'lwdiralb')
      call getmem(lwdifalb_io,1,nnsg,jci1,jci2,ici1,ici2,'lwdifalb')
      return
    else
      if ( myid == iocpu ) then
        if ( idynamic == 3 ) then
          call getmem(atm_u_io,jdot1,jdot2,icross1,icross2,1,kz,'atm_u_io')
          call getmem(atm_v_io,jcross1,jcross2,idot1,idot2,1,kz,'atm_v_io')
          call getmem(atm_t_io,jcross1,jcross2, &
                                 icross1,icross2,1,kz,'atm_t_io')
          call getmem(atm_pai_io,jcross1,jcross2, &
                                   icross1,icross2,1,kz,'atm_pai_io')
          call getmem(atm_dens_io,jcross1,jcross2, &
                                   icross1,icross2,1,kz,'atm_dens_io')
          call getmem(atm_w_io,jcross1,jcross2, &
                                 icross1,icross2,1,kzp1,'atm_w_io')
          call getmem(atm_qx_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,1,nqx,'atm_qx_io')
          if ( ibltyp == 2 ) then
            call getmem(atm_tke_io,jcross1,jcross2, &
                          icross1,icross2,1,kzp1,'atm_tke_io')
          end if
          if ( icldfrac == 8 ) then
            call getmem(atm_cfp_io,jcross1,jcross2, &
                          icross1,icross2,1,kz,'atm_cfp_io')
          end if
          call getmem(ps_io,jcross1,jcross2,icross1,icross2,'ps_io')
        else
          call getmem(atm1_u_io,jdot1,jdot2,idot1,idot2,1,kz,'atm1_u_io')
          call getmem(atm1_v_io,jdot1,jdot2,idot1,idot2,1,kz,'atm1_v_io')
          call getmem(atm1_t_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,'atm1_t_io')
          call getmem(atm1_qx_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,1,nqx,'atm1_qx_io')
          call getmem(atm2_u_io,jdot1,jdot2,idot1,idot2,1,kz,'atm2_u_io')
          call getmem(atm2_v_io,jdot1,jdot2,idot1,idot2,1,kz,'atm2_v_io')
          call getmem(atm2_t_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,'atm2_t_io')
          call getmem(atm2_qx_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,1,nqx,'atm2_qx_io')
          if ( ibltyp == 2 ) then
            call getmem(atm1_tke_io,jcross1,jcross2, &
                          icross1,icross2,1,kzp1,'atm1_tke_io')
            call getmem(atm2_tke_io,jcross1,jcross2, &
                          icross1,icross2,1,kzp1,'atm2_tke_io')
          end if
          call getmem(psa_io,jcross1,jcross2,icross1,icross2,'psa_io')
          call getmem(psb_io,jcross1,jcross2,icross1,icross2,'psb_io')
        end if
        if ( ibltyp == 4 .or. ibltyp == 5 ) then
          call getmem(tke_pbl_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,'tke_pbl_io')
        end if
        if ( idynamic == 2 ) then
          call getmem(atm1_w_io,jcross1,jcross2, &
                        icross1,icross2,1,kzp1,'atm1_w_io')
          call getmem(atm2_w_io,jcross1,jcross2, &
                        icross1,icross2,1,kzp1,'atm2_w_io')
          call getmem(atm1_pp_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,'atm1_pp_io')
          call getmem(atm2_pp_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,'atm2_pp_io')
        end if
        call getmem(hfx_io,jcross1,jcross2,icross1,icross2,'hfx_io')
        call getmem(qfx_io,jcross1,jcross2,icross1,icross2,'qfx_io')
        call getmem(tgbb_io,jcross1,jcross2,icross1,icross2,'tgbb_io')
        call getmem(uvdrag_io,jcross1,jcross2,icross1,icross2,'uvdrag_io')
        call getmem(q2m_io,jcross1,jcross2,icross1,icross2,'q2m_io')
        call getmem(u10m_io,jcross1,jcross2,icross1,icross2,'u10m_io')
        call getmem(v10m_io,jcross1,jcross2,icross1,icross2,'v10m_io')
        call getmem(w10m_io,jcross1,jcross2,icross1,icross2,'w10m_io')
        call getmem(br_io,jcross1,jcross2,icross1,icross2,'br_io')
        call getmem(ram_io,jcross1,jcross2,icross1,icross2,'ram_io')
        call getmem(rah_io,jcross1,jcross2,icross1,icross2,'rah_io')
        call getmem(ustar_io,jcross1,jcross2,icross1,icross2,'ustar_io')
        call getmem(zo_io,jcross1,jcross2,icross1,icross2,'zo_io')
        if ( iocncpl == 1 .or. iwavcpl == 1 ) then
          call getmem(dtrnof_io,jcross1,jcross2,icross1,icross2,'dtrnof_io')
        end if
#ifdef CLM45
        if ( ichem == 1 ) then
          call getmem(tsoi_io,jcross1,jcross2,icross1,icross2, &
                              1,num_soil_layers,'tsoi_io')
          call getmem(swvol_io,jcross1,jcross2,icross1,icross2, &
                              1,num_soil_layers,'swvol_io')
        end if
#else
        call getmem(gwet_io,1,nnsg,jcross1,jcross2,icross1,icross2,'gwet_io')
        call getmem(ldew_io,1,nnsg,jcross1,jcross2,icross1,icross2,'ldew_io')
        call getmem(taf_io,1,nnsg,jcross1,jcross2,icross1,icross2,'taf_io')
#endif
#ifdef ECLM
        if ( ichem == 1 ) then
          call getmem(tsoi_io,jcross1,jcross2,icross1,icross2, &
                              1,oasis_nlevsoi,'tsoi_io')
          call getmem(swvol_io,jcross1,jcross2,icross1,icross2, &
                              1,oasis_nlevsoi,'swvol_io')
        end if
#endif
        call getmem(sncv_io,1,nnsg,jcross1,jcross2,icross1,icross2,'sncv_io')
        call getmem(sfice_io,1,nnsg,jcross1,jcross2, &
                                      icross1,icross2,'sfice_io')
        if ( iseaice == 1 .or. lakemod == 1 ) then
          call getmem(snwm_io,1,nnsg,jcross1,jcross2, &
                                        icross1,icross2,'snwm_io')
        end if
        call getmem(snag_io,1,nnsg,jcross1,jcross2,icross1,icross2,'snag_io')
        call getmem(sw_io,1,nnsg,jcross1,jcross2,icross1,icross2, &
                            1,num_soil_layers,'sw_io')
        call getmem(tgrd_io,1,nnsg,jcross1,jcross2,icross1,icross2,'tgrd_io')
        call getmem(tgbrd_io,1,nnsg,jcross1,jcross2, &
                                      icross1,icross2,'tgbrd_io')
        call getmem(tlef_io,1,nnsg,jcross1,jcross2,icross1,icross2,'tlef_io')
        call getmem(emisv_io,1,nnsg,jcross1,jcross2, &
                                      icross1,icross2,'emisv_io')
        call getmem(um10_io,1,nnsg,jcross1,jcross2,icross1,icross2,'um10_io')
        call getmem(ldmsk1_io,1,nnsg,jcross1,jcross2,icross1,icross2,'ldmsk1')
        call getmem(ldmsk_io,jcross1,jcross2,icross1,icross2,'ldmsk_io')
        if ( ioasiscpl == 1 ) then
          call getmem(flw_io,jcross1,jcross2,icross1,icross2,'flw_io')
          call getmem(flwd_io,jcross1,jcross2,icross1,icross2,'flwd_io')
          call getmem(fsw_io,jcross1,jcross2,icross1,icross2,'fsw_io')
          call getmem(sinc_io,jcross1,jcross2,icross1,icross2,'sinc_io')
          call getmem(solvs_io,jcross1,jcross2,icross1,icross2,'solvs_io')
          call getmem(solvsd_io,jcross1,jcross2,icross1,icross2,'solvsd_io')
          call getmem(solvl_io,jcross1,jcross2,icross1,icross2,'solvl_io')
          call getmem(solvld_io,jcross1,jcross2,icross1,icross2,'solvld_io')
        end if
        if ( ibltyp == 2 ) then
          call getmem(kpbl_io,jcross1,jcross2,icross1,icross2,'kpbl_io')
        end if
        if ( idcsst == 1 ) then
          call getmem(tskin_io,1,nnsg,jcross1,jcross2, &
                                        icross1,icross2,'tskin_io')
          call getmem(deltas_io,1,nnsg,jcross1,jcross2, &
                                         icross1,icross2,'deltas_io')
          call getmem(tdeltas_io,1,nnsg,jcross1,jcross2, &
                                          icross1,icross2,'tdeltas_io')
        end if

        if ( any(icup == 4) ) then
          call getmem(cbmf2d_io,jcross1,jcross2,icross1,icross2,'cbmf2d_io')
        end if
        if ( lcuforcing ) then
          call getmem(cutpbl_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,'cutpbl_io')
          call getmem(cuqpbl_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,'cuqpbl_io')
          call getmem(cutdyn_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,'cutdyn_io')
          call getmem(cuqdyn_io,jcross1,jcross2, &
                        icross1,icross2,1,kz,'cuqdyn_io')
        end if

        if ( idynamic == 1 ) then
          call getmem(dstor_io,jdot1,jdot2,idot1,idot2,1,nsplit,'dstor_io')
          call getmem(hstor_io,jdot1,jdot2,idot1,idot2,1,nsplit,'hstor_io')
        end if

        if ( irrtm == 0 ) then
          call getmem(absemin_io,jcross1,jcross2, &
                        icross1,icross2,1,10*kz+3,'absemin_io')
        end if

        call getmem(heatrt_io,jcross1,jcross2, &
                      icross1,icross2,1,kz,'heatrt_io')
        if ( iclimao3 == 0 ) then
          call getmem(o3prof_io,jcross1,jcross2, &
                        icross1,icross2,1,kzp1,'o3prof_io')
        end if

        if ( islab_ocean == 1 .and. do_restore_sst ) then
          call getmem(qflux_restore_sst_io,jcross1,jcross2, &
                        icross1,icross2,1,12,'qflux_restore_sst_io')
        end if

        call getmem(zpbl_io,jcross1,jcross2,icross1,icross2,'zpbl_io')
        if ( any(icup == 6) .or. any(icup == 5) ) then
          call getmem(cu_avg_ww_io,jcross1,jcross2, &
                                     icross1,icross2,1,kz,'cu_avg_ww_io')
        end if
        if ( lakemod == 1 ) then
          call getmem(eta_io,1,nnsg,jcross1,jcross2,icross1,icross2,'eta_io')
          call getmem(hi_io,1,nnsg,jcross1,jcross2,icross1,icross2,'hi_io')
          call getmem(tlak_io,1,nnsg,jcross1,jcross2, &
                                icross1,icross2,1,ndpmax,'tlak_io')
        end if
        call getmem(swdiralb_io,1,nnsg,jcross1,jcross2, &
                                         icross1,icross2,'swdiralb')
        call getmem(swdifalb_io,1,nnsg,jcross1,jcross2, &
                                         icross1,icross2,'swdifalb')
        call getmem(lwdiralb_io,1,nnsg,jcross1,jcross2, &
                                         icross1,icross2,'lwdiralb')
        call getmem(lwdifalb_io,1,nnsg,jcross1,jcross2, &
                                         icross1,icross2,'lwdifalb')
      endif
    end if
  end subroutine allocate_mod_savefile

  subroutine read_savefile(idate)
#ifdef PNETCDF
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    type (rcm_time_and_date), intent(in) :: idate
    integer(ik4) :: ncid
    character(256) :: ffin
    character(32) :: fbname

    if ( .not. do_parallel_save ) then
      if ( myid /= iocpu ) then
        return
      end if
    end if

    write (fbname, '(a,a)') 'SAV.', trim(tochar10(idate))
    ffin = trim(dirout)//pthsep//trim(prestr)//trim(domname)// &
           '_'//trim(fbname)//'.nc'

    call saveopen(ffin,ncid)

    if ( idynamic == 3 ) then
      call mygetvar(ncid,'atm_u',atm_u_io)
      call mygetvar(ncid,'atm_v',atm_v_io)
      call mygetvar(ncid,'atm_w',atm_w_io)
      call mygetvar(ncid,'atm_t',atm_t_io)
      call mygetvar(ncid,'atm_pai',atm_pai_io)
      call mygetvar(ncid,'atm_dens',atm_dens_io)
      call mygetvar(ncid,'atm_qx',atm_qx_io)
      if ( ibltyp == 2 ) then
        call mygetvar(ncid,'atm_tke',atm_tke_io)
      end if
      if ( icldfrac == 8 ) then
        call mygetvar(ncid,'atm_cfp',atm_cfp_io)
      end if
      call mygetvar(ncid,'ps',ps_io)
    else
      call mygetvar(ncid,'atm1_u',atm1_u_io)
      call mygetvar(ncid,'atm2_u',atm2_u_io)
      call mygetvar(ncid,'atm1_v',atm1_v_io)
      call mygetvar(ncid,'atm2_v',atm2_v_io)
      call mygetvar(ncid,'atm1_t',atm1_t_io)
      call mygetvar(ncid,'atm2_t',atm2_t_io)
      call mygetvar(ncid,'atm1_qx',atm1_qx_io)
      call mygetvar(ncid,'atm2_qx',atm2_qx_io)
      if ( ibltyp == 2 ) then
        call mygetvar(ncid,'atm1_tke',atm1_tke_io)
        call mygetvar(ncid,'atm2_tke',atm2_tke_io)
      end if
      call mygetvar(ncid,'psa',psa_io)
      call mygetvar(ncid,'psb',psb_io)
    end if
    if ( ibltyp == 2 ) then
      call mygetvar(ncid,'kpbl',kpbl_io)
    else if ( ibltyp == 4 ) then
      call mygetvar(ncid,'tke_pbl',tke_pbl_io)
    else if ( ibltyp == 5 ) then
      call mygetvar(ncid,'tke_pbl',tke_pbl_io)
    end if
    if ( idynamic == 2 ) then
      call mygetvar(ncid,'atm1_w',atm1_w_io)
      call mygetvar(ncid,'atm2_w',atm2_w_io)
      call mygetvar(ncid,'atm1_pp',atm1_pp_io)
      call mygetvar(ncid,'atm2_pp',atm2_pp_io)
    end if
    call mygetvar(ncid,'hfx',hfx_io)
    call mygetvar(ncid,'qfx',qfx_io)
    call mygetvar(ncid,'tgbb',tgbb_io)
    call mygetvar(ncid,'uvdrag',uvdrag_io)
    call mygetvar(ncid,'q2m',q2m_io)
    call mygetvar(ncid,'u10m',u10m_io)
    call mygetvar(ncid,'v10m',v10m_io)
    call mygetvar(ncid,'w10m',w10m_io)
    call mygetvar(ncid,'br',br_io)
    call mygetvar(ncid,'ram',ram_io)
    call mygetvar(ncid,'rah',rah_io)
    call mygetvar(ncid,'ustar',ustar_io)
    call mygetvar(ncid,'zo',zo_io)
    if ( iocncpl == 1 .or. iwavcpl == 1 ) then
      call mygetvar(ncid,'dtrnof',dtrnof_io)
    end if
    if ( any(icup == 4) ) then
      call mygetvar(ncid,'cbmf2d',cbmf2d_io)
    end if
    if ( lcuforcing ) then
      call mygetvar(ncid,'cutpbl',cutpbl_io)
      call mygetvar(ncid,'cuqpbl',cuqpbl_io)
      call mygetvar(ncid,'cutdyn',cutdyn_io)
      call mygetvar(ncid,'cuqdyn',cuqdyn_io)
    end if
    if ( any(icup == 6) .or. any(icup == 5) ) then
      call mygetvar(ncid,'cu_avg_ww',cu_avg_ww_io)
    end if
    if ( idcsst == 1 ) then
      call mygetvar(ncid,'tskin',tskin_io)
      call mygetvar(ncid,'deltas',deltas_io)
      call mygetvar(ncid,'tdeltas',tdeltas_io)
    end if
    if ( irrtm == 0 ) then
      call mygetvar(ncid,'absemin',absemin_io)
    end if
    if ( ioasiscpl == 1 ) then
      call mygetvar(ncid,'solvs',solvs_io)
      call mygetvar(ncid,'solvsd',solvsd_io)
      call mygetvar(ncid,'solvl',solvl_io)
      call mygetvar(ncid,'solvld',solvld_io)
    end if
    call mygetvar(ncid,'sw',sw_io)
    call mygetvar(ncid,'tlef',tlef_io)
    call mygetvar(ncid,'tgrd',tgrd_io)
    call mygetvar(ncid,'tgbrd',tgbrd_io)
    call mygetvar(ncid,'sncv',sncv_io)
#ifdef CLM45
    if ( ichem == 1 .and. ichecold == 0 ) then
      call mygetvar(ncid,'tsoi',tsoi_io)
      call mygetvar(ncid,'swvol',swvol_io)
    end if
#else
    call mygetvar(ncid,'gwet',gwet_io)
    call mygetvar(ncid,'ldew',ldew_io)
    call mygetvar(ncid,'taf',taf_io)
#endif
#ifdef ECLM
    if ( ichem == 1 .and. ichecold == 0 ) then
      call mygetvar(ncid,'tsoi',tsoi_io)
      call mygetvar(ncid,'swvol',swvol_io)
    end if
#endif
    call mygetvar(ncid,'sfice',sfice_io)
    if ( iseaice == 1 .or. lakemod == 1 ) then
      call mygetvar(ncid,'snwm',snwm_io)
    end if
    call mygetvar(ncid,'snag',snag_io)
    call mygetvar(ncid,'ldmsk1',ldmsk1_io)
    call mygetvar(ncid,'emiss',emisv_io)
    call mygetvar(ncid,'um10',um10_io)
    if ( lakemod == 1 ) then
      call mygetvar(ncid,'eta',eta_io)
      call mygetvar(ncid,'hi',hi_io)
      call mygetvar(ncid,'tlak',tlak_io)
    end if
    call mygetvar(ncid,'heatrt',heatrt_io)
    if ( iclimao3 == 0 ) then
      call mygetvar(ncid,'o3prof',o3prof_io)
    end if
    if ( ioasiscpl == 1 ) then
      call mygetvar(ncid,'flw',flw_io)
      call mygetvar(ncid,'flwd',flwd_io)
      call mygetvar(ncid,'fsw',fsw_io)
      call mygetvar(ncid,'sinc',sinc_io)
    end if
    call mygetvar(ncid,'ldmsk',ldmsk_io)
    call mygetvar(ncid,'zpbl',zpbl_io)
    if ( ichem == 1 .and. ichecold == 0 ) then
      if ( idynamic == 3 ) then
        call mygetvar(ncid,'trac',trac_io)
      else
        call mygetvar(ncid,'chia',chia_io)
        call mygetvar(ncid,'chib',chib_io)
      end if
      call mygetvar(ncid,'rainout',rainout_io)
      call mygetvar(ncid,'washout',washout_io)
      call mygetvar(ncid,'remdrd',remdrd_io)
      call mygetvar(ncid,'ssw2da',ssw2da_io)
#if defined(CLM45) || defined(ECLM)
      call mygetvar(ncid,'duflux',duflux_io)
      call mygetvar(ncid,'voflux',voflux_io)
#else
      call mygetvar(ncid,'svegfrac2d',svegfrac2d_io)
#endif
      call mygetvar(ncid,'sfracb2d',sfracb2d_io)
      call mygetvar(ncid,'sfracs2d',sfracs2d_io)
      call mygetvar(ncid,'sxlai2d',sxlai2d_io)
      call mygetvar(ncid,'cra',cra_io)
      if ( iaerosol == 1 .and. iindirect == 2 ) then
        call mygetvar(ncid,'ccn',ccn_io)
      end if
      if ( ichdrdepo == 2 ) then
        call mygetvar(ncid,'drydepv',drydepv_io)
        if ( ibltyp == 2 ) then
          call mygetvar(ncid,'chifxuw',chifxuw_io)
        end if
      end if
#ifdef CLM45
      call mygetvar(ncid,'wetdepflx',wetdepflx_io)
      call mygetvar(ncid,'drydepflx',drydepflx_io)
#endif
    end if
    if ( idynamic == 1 ) then
      call mygetvar(ncid,'dstor',dstor_io)
      call mygetvar(ncid,'hstor',hstor_io)
    end if
    if ( islab_ocean == 1 .and. do_restore_sst ) then
      call mygetvar(ncid,'qflux_restore_sst',qflux_restore_sst_io)
      call mygetvar(ncid,'stepcount',stepcount,get_varid(ncid,'stepcount'))
    end if
    call mygetvar(ncid,'swdiralb',swdiralb_io)
    call mygetvar(ncid,'swdifalb',swdifalb_io)
    call mygetvar(ncid,'lwdiralb',lwdiralb_io)
    call mygetvar(ncid,'lwdifalb',lwdifalb_io)
    if ( idynamic == 2 .and. ifupr == 1 ) then
      call mygetvar(ncid,'tmask',tmask,get_varid(ncid,'tmask'))
    end if
    call saveclose(ffin,ncid)
  end subroutine read_savefile

  subroutine write_savefile(idate)
    use netcdf
    implicit none
    type(rcm_time_and_date), intent(in) :: idate
    integer(ik4) :: ncid, ivcc
    integer(ik4), dimension(maxdims) :: dimids
    integer(ik4), dimension(maxdims) :: wrkdim
    integer(ik4), dimension(maxvars) :: varids
    character(256) :: ffout
    character(32) :: fbname

    if ( .not. do_parallel_save ) then
      if ( myid /= iocpu ) then
        return
      end if
    end if

    write (fbname, '(a,a)') 'SAV.', trim(tochar10(idate))
    ffout = trim(dirout)//pthsep//trim(prestr)//trim(domname)// &
            '_'//trim(fbname)//'.nc'
    call savecreate(ffout,ncid)
    dimids(idjcross) = savedefdim(ncid,'jcross',jcross2-jcross1+1)
    dimids(idicross) = savedefdim(ncid,'icross',icross2-icross1+1)
    dimids(idjdot) = savedefdim(ncid,'jdot',jdot2-jdot1+1)
    dimids(ididot) = savedefdim(ncid,'idot',idot2-idot1+1)
    dimids(idkh) = savedefdim(ncid,'khalf',kz)
    dimids(idkf) = savedefdim(ncid,'kfull',kz+1)
    if ( idynamic == 1 ) then
      dimids(idnsplit) = savedefdim(ncid,'nsplit',nsplit)
    end if
    dimids(idnnsg) = savedefdim(ncid,'nnsg',nnsg)
    dimids(idmonth) = savedefdim(ncid,'month',12)
    dimids(idnqx) = savedefdim(ncid,'nqx',nqx)
    if ( irrtm == 0 ) then
      dimids(idabsem) = savedefdim(ncid,'nabsem',10*kz+3)
    end if
    if ( ichem == 1 ) then
      dimids(idntr) = savedefdim(ncid,'ntr',ntr)
#if defined(CLM45) || defined(ECLM)
      dimids(idndu) = savedefdim(ncid,'ndust',4)
#endif
    end if
    if ( lakemod == 1 ) then
      dimids(iddpt) = savedefdim(ncid,'dpt',ndpmax)
    end if
    if ( idynamic == 2 .and. ifupr == 1 ) then
      dimids(ikern) = savedefdim(ncid,'ikern',13)
    end if
    dimids(indep) = savedefdim(ncid,'soil_layers',num_soil_layers)
#ifdef ECLM
    if ( ichem == 1 ) then
      dimids(idnls) = savedefdim(ncid,'eclm_soil_layers',oasis_nlevsoi)
    end if
#endif

    ivcc = 0
    if ( idynamic == 3 ) then
      wrkdim(1) = dimids(idjdot)
      wrkdim(2) = dimids(idicross)
      wrkdim(3) = dimids(idkh)
      call savedefvar(ncid,'atm_u',regcm_vartype,wrkdim,1,3,varids,ivcc)
      wrkdim(1) = dimids(idjcross)
      wrkdim(2) = dimids(ididot)
      call savedefvar(ncid,'atm_v',regcm_vartype,wrkdim,1,3,varids,ivcc)
      wrkdim(1) = dimids(idjcross)
      wrkdim(2) = dimids(idicross)
      wrkdim(3) = dimids(idkf)
      call savedefvar(ncid,'atm_w',regcm_vartype,wrkdim,1,3,varids,ivcc)
      wrkdim(3) = dimids(idkh)
      call savedefvar(ncid,'atm_t',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'atm_pai',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'atm_dens',regcm_vartype,wrkdim,1,3,varids,ivcc)
      wrkdim(4) = dimids(idnqx)
      call savedefvar(ncid,'atm_qx',regcm_vartype,wrkdim,1,4,varids,ivcc)
      if ( ibltyp == 2 ) then
        wrkdim(3) = dimids(idkf)
        call savedefvar(ncid,'atm_tke',regcm_vartype,wrkdim,1,3,varids,ivcc)
      end if
      if ( icldfrac == 8 ) then
        wrkdim(3) = dimids(idkh)
        call savedefvar(ncid,'atm_cfp',regcm_vartype,wrkdim,1,3,varids,ivcc)
      end if
      call savedefvar(ncid,'ps',regcm_vartype,wrkdim,1,2,varids,ivcc)
    else
      wrkdim(1) = dimids(idjdot)
      wrkdim(2) = dimids(ididot)
      wrkdim(3) = dimids(idkh)
      call savedefvar(ncid,'atm1_u',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'atm2_u',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'atm1_v',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'atm2_v',regcm_vartype,wrkdim,1,3,varids,ivcc)
      wrkdim(1) = dimids(idjcross)
      wrkdim(2) = dimids(idicross)
      wrkdim(3) = dimids(idkh)
      call savedefvar(ncid,'atm1_t',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'atm2_t',regcm_vartype,wrkdim,1,3,varids,ivcc)
      wrkdim(4) = dimids(idnqx)
      call savedefvar(ncid,'atm1_qx',regcm_vartype,wrkdim,1,4,varids,ivcc)
      call savedefvar(ncid,'atm2_qx',regcm_vartype,wrkdim,1,4,varids,ivcc)
      if ( ibltyp == 2 ) then
        wrkdim(3) = dimids(idkf)
        call savedefvar(ncid,'atm1_tke',regcm_vartype,wrkdim,1,3,varids,ivcc)
        call savedefvar(ncid,'atm2_tke',regcm_vartype,wrkdim,1,3,varids,ivcc)
      end if
      call savedefvar(ncid,'psa',regcm_vartype,wrkdim,1,2,varids,ivcc)
      call savedefvar(ncid,'psb',regcm_vartype,wrkdim,1,2,varids,ivcc)
    end if
    if ( ibltyp == 2 ) then
      call savedefvar(ncid,'kpbl',nf90_int,wrkdim,1,2,varids,ivcc)
    else if ( ibltyp == 4 ) then
      wrkdim(3) = dimids(idkh)
      call savedefvar(ncid,'tke_pbl',regcm_vartype,wrkdim,1,3,varids,ivcc)
    else if ( ibltyp == 5 ) then
      wrkdim(3) = dimids(idkh)
      call savedefvar(ncid,'tke_pbl',regcm_vartype,wrkdim,1,3,varids,ivcc)
    end if
    if ( idynamic == 2 ) then
      wrkdim(3) = dimids(idkf)
      call savedefvar(ncid,'atm1_w',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'atm2_w',regcm_vartype,wrkdim,1,3,varids,ivcc)
      wrkdim(3) = dimids(idkh)
      call savedefvar(ncid,'atm1_pp',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'atm2_pp',regcm_vartype,wrkdim,1,3,varids,ivcc)
    end if
    call savedefvar(ncid,'hfx',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'qfx',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'tgbb',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'uvdrag',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'q2m',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'u10m',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'v10m',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'w10m',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'br',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'ram',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'rah',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'ustar',regcm_vartype,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'zo',regcm_vartype,wrkdim,1,2,varids,ivcc)
    if ( iocncpl == 1 .or. iwavcpl == 1 ) then
      call savedefvar(ncid,'dtrnof',regcm_vartype,wrkdim,1,2,varids,ivcc)
    end if
    wrkdim(3) = dimids(idkh)
    if ( any(icup == 6) .or. any(icup == 5) ) then
      call savedefvar(ncid,'cu_avg_ww',regcm_vartype,wrkdim,1,3,varids,ivcc)
    end if
    if ( any(icup == 4) ) then
      call savedefvar(ncid,'cbmf2d',regcm_vartype,wrkdim,1,2,varids,ivcc)
    end if
    if ( lcuforcing ) then
      call savedefvar(ncid,'cutpbl',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'cuqpbl',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'cutdyn',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'cuqdyn',regcm_vartype,wrkdim,1,3,varids,ivcc)
    end if
    if ( irrtm == 0 ) then
      ! Inputs of the last absorptivity/emissivity update, real(rk8) in
      ! every precision build: the tables are rebuilt from them.
      wrkdim(3) = dimids(idabsem)
      call savedefvar(ncid,'absemin',nf90_double,wrkdim,1,3,varids,ivcc)
    end if
    if ( ipptls > 0 ) then
      wrkdim(3) = dimids(idkh)
    end if
    if ( ioasiscpl == 1 ) then
      call savedefvar(ncid,'solvs',regcm_vartype,wrkdim,1,2,varids,ivcc)
      call savedefvar(ncid,'solvsd',regcm_vartype,wrkdim,1,2,varids,ivcc)
      call savedefvar(ncid,'solvl',regcm_vartype,wrkdim,1,2,varids,ivcc)
      call savedefvar(ncid,'solvld',regcm_vartype,wrkdim,1,2,varids,ivcc)
    end if
    wrkdim(1) = dimids(idnnsg)
    wrkdim(2) = dimids(idjcross)
    wrkdim(3) = dimids(idicross)
    wrkdim(4) = dimids(indep)
    call savedefvar(ncid,'sw',regcm_vartype,wrkdim,1,4,varids,ivcc)
    call savedefvar(ncid,'tlef',regcm_vartype,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'tgrd',regcm_vartype,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'tgbrd',regcm_vartype,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'sncv',regcm_vartype,wrkdim,1,3,varids,ivcc)
#ifdef CLM45
    wrkdim(1) = dimids(idjcross)
    wrkdim(2) = dimids(idicross)
    wrkdim(3) = dimids(indep)
    if ( ichem == 1 ) then
      call savedefvar(ncid,'tsoi',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'swvol',regcm_vartype,wrkdim,1,3,varids,ivcc)
    end if
#else
    call savedefvar(ncid,'gwet',regcm_vartype,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'ldew',regcm_vartype,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'taf',regcm_vartype,wrkdim,1,3,varids,ivcc)
#endif
#ifdef ECLM
    if ( ichem == 1 ) then
      wrkdim(1) = dimids(idjcross)
      wrkdim(2) = dimids(idicross)
      wrkdim(3) = dimids(idnls)
      call savedefvar(ncid,'tsoi',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'swvol',regcm_vartype,wrkdim,1,3,varids,ivcc)
    end if
#endif
    wrkdim(1) = dimids(idnnsg)
    wrkdim(2) = dimids(idjcross)
    wrkdim(3) = dimids(idicross)
    wrkdim(4) = dimids(indep)
    call savedefvar(ncid,'sfice',regcm_vartype,wrkdim,1,3,varids,ivcc)
    if ( iseaice == 1 .or. lakemod == 1 ) then
      call savedefvar(ncid,'snwm',regcm_vartype,wrkdim,1,3,varids,ivcc)
    end if
    call savedefvar(ncid,'snag',regcm_vartype,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'ldmsk1',nf90_int,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'emiss',regcm_vartype,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'um10',regcm_vartype,wrkdim,1,3,varids,ivcc)
    if ( idcsst == 1 ) then
      call savedefvar(ncid,'tskin',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'deltas',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'tdeltas',regcm_vartype,wrkdim,1,3,varids,ivcc)
    end if
    if ( lakemod == 1 ) then
      call savedefvar(ncid,'eta',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'hi',regcm_vartype,wrkdim,1,3,varids,ivcc)
      wrkdim(4) = dimids(iddpt)
      call savedefvar(ncid,'tlak',regcm_vartype,wrkdim,1,4,varids,ivcc)
    end if
    wrkdim(1) = dimids(idjcross)
    wrkdim(2) = dimids(idicross)
    wrkdim(3) = dimids(idkh)
    call savedefvar(ncid,'heatrt',regcm_vartype,wrkdim,1,3,varids,ivcc)
    wrkdim(3) = dimids(idkf)
    if ( iclimao3 == 0 ) then
      ! o3prof_io is also always real(rk8).
      call savedefvar(ncid,'o3prof',nf90_double,wrkdim,1,3,varids,ivcc)
    end if
    if ( ioasiscpl == 1 ) then
      call savedefvar(ncid,'flw',regcm_vartype,wrkdim,1,2,varids,ivcc)
      call savedefvar(ncid,'flwd',regcm_vartype,wrkdim,1,2,varids,ivcc)
      call savedefvar(ncid,'fsw',regcm_vartype,wrkdim,1,2,varids,ivcc)
      call savedefvar(ncid,'sinc',regcm_vartype,wrkdim,1,2,varids,ivcc)
    end if
    call savedefvar(ncid,'ldmsk',nf90_int,wrkdim,1,2,varids,ivcc)
    call savedefvar(ncid,'zpbl',regcm_vartype,wrkdim,1,2,varids,ivcc)
    if ( ichem == 1 ) then
      wrkdim(3) = dimids(idkh)
      wrkdim(4) = dimids(idntr)
      if ( idynamic == 3 ) then
        call savedefvar(ncid,'trac',regcm_vartype,wrkdim,1,4,varids,ivcc)
      else
        call savedefvar(ncid,'chia',regcm_vartype,wrkdim,1,4,varids,ivcc)
        call savedefvar(ncid,'chib',regcm_vartype,wrkdim,1,4,varids,ivcc)
      end if
      wrkdim(3) = dimids(idkh)
      wrkdim(4) = dimids(idntr)
      call savedefvar(ncid,'rainout',regcm_vartype,wrkdim,1,4,varids,ivcc)
      call savedefvar(ncid,'washout',regcm_vartype,wrkdim,1,4,varids,ivcc)
      wrkdim(3) = dimids(idntr)
      call savedefvar(ncid,'remdrd',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'ssw2da',regcm_vartype,wrkdim,1,2,varids,ivcc)
#if defined(CLM45) || defined(ECLM)
      wrkdim(3) = dimids(idndu)
      call savedefvar(ncid,'duflux',regcm_vartype,wrkdim,1,3,varids,ivcc)
      wrkdim(3) = dimids(idntr)
      call savedefvar(ncid,'voflux',regcm_vartype,wrkdim,1,3,varids,ivcc)
#else
      call savedefvar(ncid,'svegfrac2d',regcm_vartype,wrkdim,1,2,varids,ivcc)
#endif
      call savedefvar(ncid,'sfracb2d',regcm_vartype,wrkdim,1,2,varids,ivcc)
      call savedefvar(ncid,'sfracs2d',regcm_vartype,wrkdim,1,2,varids,ivcc)
      call savedefvar(ncid,'sxlai2d',regcm_vartype,wrkdim,1,2,varids,ivcc)
      call savedefvar(ncid,'cra',regcm_vartype,wrkdim,1,2,varids,ivcc)
      if ( ichdrdepo == 2 ) then
        call savedefvar(ncid,'drydepv',regcm_vartype,wrkdim,1,3,varids,ivcc)
        if ( ibltyp == 2 ) then
          call savedefvar(ncid,'chifxuw',regcm_vartype, &
                          wrkdim,1,3,varids,ivcc)
        end if
      end if
#ifdef CLM45
      call savedefvar(ncid,'wetdepflx',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'drydepflx',regcm_vartype,wrkdim,1,3,varids,ivcc)
#endif
      if ( iaerosol == 1 .and. iindirect == 2 ) then
        wrkdim(3) = dimids(idkh)
        call savedefvar(ncid,'ccn',regcm_vartype,wrkdim,1,3,varids,ivcc)
      end if
    end if
    if ( idynamic == 1 ) then
      wrkdim(1) = dimids(idjdot)
      wrkdim(2) = dimids(ididot)
      wrkdim(3) = dimids(idnsplit)
      call savedefvar(ncid,'dstor',regcm_vartype,wrkdim,1,3,varids,ivcc)
      call savedefvar(ncid,'hstor',regcm_vartype,wrkdim,1,3,varids,ivcc)
    end if
    if ( islab_ocean == 1 .and. do_restore_sst ) then
      wrkdim(1) = dimids(idjcross)
      wrkdim(2) = dimids(idicross)
      wrkdim(3) = dimids(idmonth)
      call savedefvar(ncid,'qflux_restore_sst',regcm_vartype, &
                    wrkdim,1,3,varids,ivcc)
      wrkdim(1) = dimids(idmonth)
      call savedefvar(ncid,'stepcount',nf90_int,wrkdim,1,1,varids,ivcc)
    end if
    wrkdim(1) = dimids(idnnsg)
    wrkdim(2) = dimids(idjcross)
    wrkdim(3) = dimids(idicross)
    call savedefvar(ncid,'swdiralb',regcm_vartype,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'swdifalb',regcm_vartype,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'lwdiralb',regcm_vartype,wrkdim,1,3,varids,ivcc)
    call savedefvar(ncid,'lwdifalb',regcm_vartype,wrkdim,1,3,varids,ivcc)
    if ( idynamic == 2 .and. ifupr == 1 ) then
      wrkdim(1) = dimids(ikern)
      wrkdim(2) = dimids(ikern)
      call savedefvar(ncid,'tmask',regcm_vartype,wrkdim,1,2,varids,ivcc)
    end if

#ifdef PNETCDF
    npvars = ivcc
    ireq(:) = 0
    istat(:) = 0
    pendbytes = 0_ik8
#endif
    call saveready(ffout,idate,ncid)

    ivcc = 0

    if ( idynamic == 3 ) then
      call myputvar(ncid,'atm_u',atm_u_io,varids,ivcc)
      call myputvar(ncid,'atm_v',atm_v_io,varids,ivcc)
      call myputvar(ncid,'atm_w',atm_w_io,varids,ivcc)
      call myputvar(ncid,'atm_t',atm_t_io,varids,ivcc)
      call myputvar(ncid,'atm_pai',atm_pai_io,varids,ivcc)
      call myputvar(ncid,'atm_dens',atm_dens_io,varids,ivcc)
      call myputvar(ncid,'atm_qx',atm_qx_io,varids,ivcc)
      if ( ibltyp == 2 ) then
        call myputvar(ncid,'atm_tke',atm_tke_io,varids,ivcc)
      end if
      if ( icldfrac == 8 ) then
        call myputvar(ncid,'atm_cfp',atm_cfp_io,varids,ivcc)
      end if
      call myputvar(ncid,'ps',ps_io,varids,ivcc)
    else
      call myputvar(ncid,'atm1_u',atm1_u_io,varids,ivcc)
      call myputvar(ncid,'atm2_u',atm2_u_io,varids,ivcc)
      call myputvar(ncid,'atm1_v',atm1_v_io,varids,ivcc)
      call myputvar(ncid,'atm2_v',atm2_v_io,varids,ivcc)
      call myputvar(ncid,'atm1_t',atm1_t_io,varids,ivcc)
      call myputvar(ncid,'atm2_t',atm2_t_io,varids,ivcc)
      call myputvar(ncid,'atm1_qx',atm1_qx_io,varids,ivcc)
      call myputvar(ncid,'atm2_qx',atm2_qx_io,varids,ivcc)
      if ( ibltyp == 2 ) then
        call myputvar(ncid,'atm1_tke',atm1_tke_io,varids,ivcc)
        call myputvar(ncid,'atm2_tke',atm2_tke_io,varids,ivcc)
      end if
      call myputvar(ncid,'psa',psa_io,varids,ivcc)
      call myputvar(ncid,'psb',psb_io,varids,ivcc)
    end if
    if ( ibltyp == 2 ) then
      call myputvar(ncid,'kpbl',kpbl_io,varids,ivcc)
    else if ( ibltyp == 4 ) then
      call myputvar(ncid,'tke_pbl',tke_pbl_io,varids,ivcc)
    else if ( ibltyp == 5 ) then
      call myputvar(ncid,'tke_pbl',tke_pbl_io,varids,ivcc)
    end if
    if ( idynamic == 2 ) then
      call myputvar(ncid,'atm1_w',atm1_w_io,varids,ivcc)
      call myputvar(ncid,'atm2_w',atm2_w_io,varids,ivcc)
      call myputvar(ncid,'atm1_pp',atm1_pp_io,varids,ivcc)
      call myputvar(ncid,'atm2_pp',atm2_pp_io,varids,ivcc)
    end if
    call myputvar(ncid,'hfx',hfx_io,varids,ivcc)
    call myputvar(ncid,'qfx',qfx_io,varids,ivcc)
    call myputvar(ncid,'tgbb',tgbb_io,varids,ivcc)
    call myputvar(ncid,'uvdrag',uvdrag_io,varids,ivcc)
    call myputvar(ncid,'q2m',q2m_io,varids,ivcc)
    call myputvar(ncid,'u10m',u10m_io,varids,ivcc)
    call myputvar(ncid,'v10m',v10m_io,varids,ivcc)
    call myputvar(ncid,'w10m',w10m_io,varids,ivcc)
    call myputvar(ncid,'br',br_io,varids,ivcc)
    call myputvar(ncid,'ram',ram_io,varids,ivcc)
    call myputvar(ncid,'rah',rah_io,varids,ivcc)
    call myputvar(ncid,'ustar',ustar_io,varids,ivcc)
    call myputvar(ncid,'zo',zo_io,varids,ivcc)
    if ( iocncpl == 1 .or. iwavcpl == 1 ) then
      call myputvar(ncid,'dtrnof',dtrnof_io,varids,ivcc)
    end if
    if ( any(icup == 6) .or. any(icup == 5) ) then
      call myputvar(ncid,'cu_avg_ww',cu_avg_ww_io,varids,ivcc)
    end if
    if ( any(icup == 4) ) then
      call myputvar(ncid,'cbmf2d',cbmf2d_io,varids,ivcc)
    end if
    if ( lcuforcing ) then
      call myputvar(ncid,'cutpbl',cutpbl_io,varids,ivcc)
      call myputvar(ncid,'cuqpbl',cuqpbl_io,varids,ivcc)
      call myputvar(ncid,'cutdyn',cutdyn_io,varids,ivcc)
      call myputvar(ncid,'cuqdyn',cuqdyn_io,varids,ivcc)
    end if
    if ( irrtm == 0 ) then
      call myputvar(ncid,'absemin',absemin_io,varids,ivcc)
    end if
    if ( ioasiscpl == 1 ) then
      call myputvar(ncid,'solvs',solvs_io,varids,ivcc)
      call myputvar(ncid,'solvsd',solvsd_io,varids,ivcc)
      call myputvar(ncid,'solvl',solvl_io,varids,ivcc)
      call myputvar(ncid,'solvld',solvld_io,varids,ivcc)
    end if
    call myputvar(ncid,'sw',sw_io,varids,ivcc)
    call myputvar(ncid,'tlef',tlef_io,varids,ivcc)
    call myputvar(ncid,'tgrd',tgrd_io,varids,ivcc)
    call myputvar(ncid,'tgbrd',tgbrd_io,varids,ivcc)
    call myputvar(ncid,'sncv',sncv_io,varids,ivcc)
#ifdef CLM45
    if ( ichem == 1 ) then
      call myputvar(ncid,'tsoi',tsoi_io,varids,ivcc)
      call myputvar(ncid,'swvol',swvol_io,varids,ivcc)
    end if
#else
    call myputvar(ncid,'gwet',gwet_io,varids,ivcc)
    call myputvar(ncid,'ldew',ldew_io,varids,ivcc)
    call myputvar(ncid,'taf',taf_io,varids,ivcc)
#endif
#ifdef ECLM
    if ( ichem == 1 ) then
      call myputvar(ncid,'tsoi',tsoi_io,varids,ivcc)
      call myputvar(ncid,'swvol',swvol_io,varids,ivcc)
    end if
#endif
    call myputvar(ncid,'sfice',sfice_io,varids,ivcc)
    if ( iseaice == 1 .or. lakemod == 1 ) then
      call myputvar(ncid,'snwm',snwm_io,varids,ivcc)
    end if
    call myputvar(ncid,'snag',snag_io,varids,ivcc)
    call myputvar(ncid,'ldmsk1',ldmsk1_io,varids,ivcc)
    call myputvar(ncid,'emiss',emisv_io,varids,ivcc)
    call myputvar(ncid,'um10',um10_io,varids,ivcc)
    if ( idcsst == 1 ) then
      call myputvar(ncid,'tskin',tskin_io,varids,ivcc)
      call myputvar(ncid,'deltas',deltas_io,varids,ivcc)
      call myputvar(ncid,'tdeltas',tdeltas_io,varids,ivcc)
    end if
    if ( lakemod == 1 ) then
      call myputvar(ncid,'eta',eta_io,varids,ivcc)
      call myputvar(ncid,'hi',hi_io,varids,ivcc)
      call myputvar(ncid,'tlak',tlak_io,varids,ivcc)
    end if
    call myputvar(ncid,'heatrt',heatrt_io,varids,ivcc)
    if ( iclimao3 == 0 ) then
      call myputvar(ncid,'o3prof',o3prof_io,varids,ivcc)
    end if
    if ( ioasiscpl == 1 ) then
      call myputvar(ncid,'flw',flw_io,varids,ivcc)
      call myputvar(ncid,'flwd',flwd_io,varids,ivcc)
      call myputvar(ncid,'fsw',fsw_io,varids,ivcc)
      call myputvar(ncid,'sinc',sinc_io,varids,ivcc)
    end if
    call myputvar(ncid,'ldmsk',ldmsk_io,varids,ivcc)
    call myputvar(ncid,'zpbl',zpbl_io,varids,ivcc)
    if ( ichem == 1 ) then
      if ( idynamic == 3 ) then
        call myputvar(ncid,'trac',trac_io,varids,ivcc)
      else
        call myputvar(ncid,'chia',chia_io,varids,ivcc)
        call myputvar(ncid,'chib',chib_io,varids,ivcc)
      end if
      call myputvar(ncid,'rainout',rainout_io,varids,ivcc)
      call myputvar(ncid,'washout',washout_io,varids,ivcc)
      call myputvar(ncid,'remdrd',remdrd_io,varids,ivcc)
      call myputvar(ncid,'ssw2da',ssw2da_io,varids,ivcc)
#if defined(CLM45) || defined(ECLM)
      call myputvar(ncid,'duflux',duflux_io,varids,ivcc)
      call myputvar(ncid,'voflux',voflux_io,varids,ivcc)
#else
      call myputvar(ncid,'svegfrac2d',svegfrac2d_io,varids,ivcc)
#endif
      call myputvar(ncid,'sfracb2d',sfracb2d_io,varids,ivcc)
      call myputvar(ncid,'sfracs2d',sfracs2d_io,varids,ivcc)
      call myputvar(ncid,'sxlai2d',sxlai2d_io,varids,ivcc)
      call myputvar(ncid,'cra',cra_io,varids,ivcc)
      if ( iaerosol == 1 .and. iindirect == 2 ) then
        call myputvar(ncid,'ccn',ccn_io,varids,ivcc)
      end if
      if ( ichdrdepo == 2 ) then
        call myputvar(ncid,'drydepv',drydepv_io,varids,ivcc)
        if ( ibltyp == 2 ) then
          call myputvar(ncid,'chifxuw',chifxuw_io,varids,ivcc)
        end if
      end if
#ifdef CLM45
      call myputvar(ncid,'wetdepflx',wetdepflx_io,varids,ivcc)
      call myputvar(ncid,'drydepflx',drydepflx_io,varids,ivcc)
#endif
    end if
    if ( idynamic == 1 ) then
      call myputvar(ncid,'dstor',dstor_io,varids,ivcc)
      call myputvar(ncid,'hstor',hstor_io,varids,ivcc)
    end if
    if ( islab_ocean == 1 .and. do_restore_sst ) then
      call myputvar(ncid,'qflux_restore_sst',qflux_restore_sst_io,varids,ivcc)
      call myputvar(ncid,'stepcount',stepcount,size(stepcount),varids,ivcc)
    end if
    call myputvar(ncid,'swdiralb',swdiralb_io,varids,ivcc)
    call myputvar(ncid,'swdifalb',swdifalb_io,varids,ivcc)
    call myputvar(ncid,'lwdiralb',lwdiralb_io,varids,ivcc)
    call myputvar(ncid,'lwdifalb',lwdifalb_io,varids,ivcc)
    if ( idynamic == 2 .and. ifupr == 1 ) then
      call myputvar(ncid,'tmask',tmask, &
                    size(tmask,1),size(tmask,2),varids,ivcc)
    end if

    call saveclose(ffout,ncid)


    if ( myid == iocpu ) then
      write(stdout,*) 'SAV variables written at ', rcmtimer%str( )
    end if
  end subroutine write_savefile

  subroutine check_ok(f,l,m1)
#ifdef PNETCDF
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    character(*), intent(in) :: f, m1
    integer(ik4), intent(in) :: l
    if ( ncstatus /= nf90_noerr ) then
      write (stderr,*) trim(m1)
#ifdef PNETCDF
      write (stderr,*) nf90mpi_strerror(ncstatus)
#else
      write (stderr,*) nf90_strerror(ncstatus)
#endif
      call fatal(f,l,'SAVEFILE')
    end if
  end subroutine check_ok

  integer(ik4) function get_varid(ncid,vname) result(varid)
#ifdef PNETCDF
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*) , intent(in) :: vname
#ifdef PNETCDF
    ncstatus = nf90mpi_inq_varid(ncid,vname,varid)
#else
    ncstatus = nf90_inq_varid(ncid,vname,varid)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot find variable '//trim(vname))
  end function get_varid

  subroutine savedefvar(ncid,str,ityp,idims,i1,i2,ivar,iivar)
#ifdef PNETCDF
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid, ityp, i1, i2
    integer(ik4), intent(inout) :: iivar
    integer(ik4), dimension(:), intent(in) :: idims
    integer(ik4), dimension(:), intent(inout) :: ivar
    character(len=*), intent(in) :: str

    iivar = iivar + 1
#ifdef PNETCDF
    ncstatus = nf90mpi_def_var(ncid,str,ityp,idims(i1:i2),ivar(iivar))
#else
    ncstatus = nf90_def_var(ncid,str,ityp,idims(i1:i2),ivar(iivar))
#endif
    call check_ok(__FILE__,__LINE__,'Cannot create var '//trim(str))
#if defined (NETCDF4_HDF5)
#if defined (NETCDF4_COMPRESS)
    ncstatus = nf90_def_var_filter(ncid,ivar(iivar), &
                  ncfilter,ncfilter_nparams,ncfilter_params)
    call check_ok(__FILE__,__LINE__, &
      'Cannot set compression level to variable '//trim(str))
#endif
#endif
  end subroutine savedefvar

#ifdef PNETCDF
  ! Size in bytes of the whole variable as defined in the file, and length
  ! of its last dimension. Every rank gets the same values, so that all of
  ! them issue the same sequence of collective calls.
  subroutine savevarsize(ncid,varid,nbyte,nb,nlast)
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
    implicit none
    integer(ik4), intent(in) :: ncid, varid, nbyte
    integer(ik8), intent(out) :: nb, nlast
    integer(ik4), dimension(maxdims) :: vdimids
    integer(ik4) :: nd, i
    integer(kind=mpi_offset_kind) :: dlen
    ncstatus = nf90mpi_inquire_variable(ncid,varid,ndims=nd,dimids=vdimids)
    call check_ok(__FILE__,__LINE__,'Cannot inquire savefile variable')
    nb = nbyte
    nlast = 1
    do i = 1, nd
      ncstatus = nf90mpi_inquire_dimension(ncid,vdimids(i),len=dlen)
      call check_ok(__FILE__,__LINE__,'Cannot inquire savefile dimension')
      nb = nb * dlen
      nlast = dlen
    end do
  end subroutine savevarsize

  ! PnetCDF merges all the pending puts into one request at wait_all, and
  ! the limit applies to the merged request. Complete what is pending
  ! before a new variable would pass the limit. The sizes are global, so
  ! every rank calls the collective wait_all at the same point. Slots
  ! 1:iivar-1 hold the requests posted before the variable iivar.
  subroutine savequeue(ncid,varid,iivar,nbyte)
    use pnetcdf
    implicit none
    integer(ik4), intent(in) :: ncid, varid, iivar, nbyte
    integer(ik8) :: nb, nlast
    call savevarsize(ncid,varid,nbyte,nb,nlast)
    if ( pendbytes > 0_ik8 .and. pendbytes + nb > maxreqbytes ) then
      ncstatus = nf90mpi_wait_all(ncid,iivar-1,ireq,istat)
      call check_ok(__FILE__,__LINE__,'Error wait nonblock for savefile')
      ireq(1:iivar-1) = nf90_req_null
      pendbytes = 0_ik8
    end if
    pendbytes = pendbytes + nb
  end subroutine savequeue

  ! Part of the levels l:l+nslab-1 of the last dimension that this rank
  ! owns. The last dimension may be decomposed: a rank without levels in
  ! this range takes part in the collective call with a zero count.
  subroutine saveslab(l,nslab,istart,icount,sstart,scount)
    use mpi_f08, only : mpi_offset_kind
    implicit none
    integer(ik8), intent(in) :: l, nslab
    integer(kind=mpi_offset_kind), dimension(:), intent(in) :: istart, icount
    integer(kind=mpi_offset_kind), dimension(:), intent(out) :: sstart, scount
    integer(ik4) :: n
    n = size(istart)
    sstart = istart
    scount = icount
    sstart(n) = max(istart(n),l)
    scount(n) = min(istart(n)+icount(n),l+nslab) - sstart(n)
    if ( scount(n) <= 0 ) then
      sstart(n) = istart(n)
      scount(n) = 0
    end if
  end subroutine saveslab
#endif

  subroutine myputvar2dd(ncid,str,var,ivar,iivar)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rkx), pointer, contiguous, dimension(:,:), intent(in) :: var
    integer(ik4), dimension(:), intent(in) :: ivar
    integer(ik4), intent(inout) :: iivar
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(2) :: istart, icount
#else
    integer(ik4), dimension(2) :: istart, icount
#endif
    iivar = iivar + 1
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
#ifdef PNETCDF
    call savequeue(ncid,ivar(iivar),iivar,storage_size(var)/8)
    ncstatus = nf90mpi_iput_var(ncid,ivar(iivar),var,ireq(iivar),istart,icount)
#else
    ncstatus = nf90_put_var(ncid,ivar(iivar),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
  end subroutine myputvar2dd

  subroutine mygetvar2dd(ncid,str,var,skippable)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: var
    logical, intent(in), optional :: skippable
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(2) :: istart, icount
#else
    integer(ik4), dimension(2) :: istart, icount
#endif
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
#ifdef PNETCDF
    ncstatus = nf90mpi_get_var_all(ncid,get_varid(ncid,str),var,istart,icount)
#else
    ncstatus = nf90_get_var(ncid,get_varid(ncid,str),var,istart,icount)
#endif
    if ( present(skippable) ) then
      if ( skippable ) then
        if ( ncstatus /= nf90_noerr ) then
          var(:,:) = 0.0_rk8
          return
        end if
      else
        call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
      end if
    else
      call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
    end if
  end subroutine mygetvar2dd

  subroutine myputvar2ddf(ncid,str,var,nx,ny,ivar,iivar)
#ifdef PNETCDF
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid, nx, ny
    character(len=*), intent(in) :: str
    real(rkx), dimension(nx,ny), intent(inout) :: var
    integer(ik4), dimension(:), intent(in) :: ivar
    integer(ik4), intent(inout) :: iivar
    iivar = iivar + 1
#ifdef PNETCDF
    call savequeue(ncid,ivar(iivar),iivar,storage_size(var)/8)
    ncstatus = nf90mpi_iput_var(ncid,ivar(iivar),var,ireq(iivar))
#else
    ncstatus = nf90_put_var(ncid,ivar(iivar),var)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
  end subroutine myputvar2ddf

  subroutine mygetvar2ddf(ncid,str,var,ivar)
#ifdef PNETCDF
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rkx), dimension(:,:), intent(inout) :: var
    integer(ik4), intent(in) :: ivar
#ifdef PNETCDF
    ncstatus = nf90mpi_get_var_all(ncid,ivar,var)
#else
    ncstatus = nf90_get_var(ncid,ivar,var)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
  end subroutine mygetvar2ddf

  subroutine myputvar3dd4(ncid,str,var,ivar,iivar)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rk4), pointer, contiguous, dimension(:,:,:), intent(in) :: var
    integer(ik4), dimension(:), intent(in) :: ivar
    integer(ik4), intent(inout) :: iivar
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(3) :: istart, icount
    integer(kind=mpi_offset_kind), dimension(3) :: sstart, scount
    integer(ik8) :: nb, nlast, nslab, l, l1, l2
#else
    integer(ik4), dimension(3) :: istart, icount
#endif
    iivar = iivar + 1
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    istart(3) = lbound(var,3)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
    icount(3) = ubound(var,3)-istart(3)+1
#ifdef PNETCDF
    call savevarsize(ncid,ivar(iivar),storage_size(var)/8,nb,nlast)
    if ( nb > maxreqbytes ) then
      ! Too big for one request: write it in slabs with blocking puts. The
      ! null request makes the final wait_all skip this variable.
      ireq(iivar) = nf90_req_null
      nslab = max(1_ik8,maxreqbytes/(nb/nlast))
      do l = 1, nlast, nslab
        call saveslab(l,nslab,istart,icount,sstart,scount)
        l1 = sstart(3)
        l2 = l1 + scount(3) - 1
        ncstatus = nf90mpi_put_var_all(ncid,ivar(iivar), &
                                       var(:,:,l1:l2),sstart,scount)
        call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
      end do
    else
      call savequeue(ncid,ivar(iivar),iivar,storage_size(var)/8)
      ncstatus = nf90mpi_iput_var(ncid,ivar(iivar),var,ireq(iivar), &
                                  istart,icount)
    end if
#else
    ncstatus = nf90_put_var(ncid,ivar(iivar),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
  end subroutine myputvar3dd4

  subroutine myputvar3dd8(ncid,str,var,ivar,iivar)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rk8), pointer, contiguous, dimension(:,:,:), intent(in) :: var
    integer(ik4), dimension(:), intent(in) :: ivar
    integer(ik4), intent(inout) :: iivar
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(3) :: istart, icount
    integer(kind=mpi_offset_kind), dimension(3) :: sstart, scount
    integer(ik8) :: nb, nlast, nslab, l, l1, l2
#else
    integer(ik4), dimension(3) :: istart, icount
#endif
    iivar = iivar + 1
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    istart(3) = lbound(var,3)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
    icount(3) = ubound(var,3)-istart(3)+1
#ifdef PNETCDF
    call savevarsize(ncid,ivar(iivar),storage_size(var)/8,nb,nlast)
    if ( nb > maxreqbytes ) then
      ! Too big for one request: write it in slabs with blocking puts. The
      ! null request makes the final wait_all skip this variable.
      ireq(iivar) = nf90_req_null
      nslab = max(1_ik8,maxreqbytes/(nb/nlast))
      do l = 1, nlast, nslab
        call saveslab(l,nslab,istart,icount,sstart,scount)
        l1 = sstart(3)
        l2 = l1 + scount(3) - 1
        ncstatus = nf90mpi_put_var_all(ncid,ivar(iivar), &
                                       var(:,:,l1:l2),sstart,scount)
        call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
      end do
    else
      call savequeue(ncid,ivar(iivar),iivar,storage_size(var)/8)
      ncstatus = nf90mpi_iput_var(ncid,ivar(iivar),var,ireq(iivar), &
                                  istart,icount)
    end if
#else
    ncstatus = nf90_put_var(ncid,ivar(iivar),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
  end subroutine myputvar3dd8

  subroutine mygetvar3dd4(ncid,str,var)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rk4), pointer, contiguous, dimension(:,:,:), intent(inout) :: var
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(3) :: istart, icount
    integer(kind=mpi_offset_kind), dimension(3) :: sstart, scount
    integer(ik8) :: nb, nlast, nslab, l, l1, l2
    integer(ik4) :: ivar
#else
    integer(ik4), dimension(3) :: istart, icount
#endif
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    istart(3) = lbound(var,3)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
    icount(3) = ubound(var,3)-istart(3)+1
#ifdef PNETCDF
    ivar = get_varid(ncid,str)
    call savevarsize(ncid,ivar,storage_size(var)/8,nb,nlast)
    if ( nb > maxreqbytes ) then
      ! Too big for one request: read it in slabs.
      nslab = max(1_ik8,maxreqbytes/(nb/nlast))
      do l = 1, nlast, nslab
        call saveslab(l,nslab,istart,icount,sstart,scount)
        l1 = sstart(3)
        l2 = l1 + scount(3) - 1
        ncstatus = nf90mpi_get_var_all(ncid,ivar, &
                                       var(:,:,l1:l2),sstart,scount)
        call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
      end do
    else
      ncstatus = nf90mpi_get_var_all(ncid,ivar,var,istart,icount)
    end if
#else
    ncstatus = nf90_get_var(ncid,get_varid(ncid,str),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
  end subroutine mygetvar3dd4

  subroutine mygetvar3dd8(ncid,str,var)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rk8), pointer, contiguous, dimension(:,:,:), intent(inout) :: var
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(3) :: istart, icount
    integer(kind=mpi_offset_kind), dimension(3) :: sstart, scount
    integer(ik8) :: nb, nlast, nslab, l, l1, l2
    integer(ik4) :: ivar
#else
    integer(ik4), dimension(3) :: istart, icount
#endif
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    istart(3) = lbound(var,3)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
    icount(3) = ubound(var,3)-istart(3)+1
#ifdef PNETCDF
    ivar = get_varid(ncid,str)
    call savevarsize(ncid,ivar,storage_size(var)/8,nb,nlast)
    if ( nb > maxreqbytes ) then
      ! Too big for one request: read it in slabs.
      nslab = max(1_ik8,maxreqbytes/(nb/nlast))
      do l = 1, nlast, nslab
        call saveslab(l,nslab,istart,icount,sstart,scount)
        l1 = sstart(3)
        l2 = l1 + scount(3) - 1
        ncstatus = nf90mpi_get_var_all(ncid,ivar, &
                                       var(:,:,l1:l2),sstart,scount)
        call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
      end do
    else
      ncstatus = nf90mpi_get_var_all(ncid,ivar,var,istart,icount)
    end if
#else
    ncstatus = nf90_get_var(ncid,get_varid(ncid,str),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
  end subroutine mygetvar3dd8

  subroutine myputvar4dd8(ncid,str,var,ivar,iivar)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rk8), pointer, contiguous, dimension(:,:,:,:), intent(in) :: var
    integer(ik4), dimension(:), intent(in) :: ivar
    integer(ik4), intent(inout) :: iivar
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(4) :: istart, icount
    integer(kind=mpi_offset_kind), dimension(4) :: sstart, scount
    integer(ik8) :: nb, nlast, nslab, l, l1, l2
#else
    integer(ik4), dimension(4) :: istart, icount
#endif
    iivar = iivar + 1
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    istart(3) = lbound(var,3)
    istart(4) = lbound(var,4)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
    icount(3) = ubound(var,3)-istart(3)+1
    icount(4) = ubound(var,4)-istart(4)+1
#ifdef PNETCDF
    call savevarsize(ncid,ivar(iivar),storage_size(var)/8,nb,nlast)
    if ( nb > maxreqbytes ) then
      ! Too big for one request: write it in slabs with blocking puts. The
      ! null request makes the final wait_all skip this variable.
      ireq(iivar) = nf90_req_null
      nslab = max(1_ik8,maxreqbytes/(nb/nlast))
      do l = 1, nlast, nslab
        call saveslab(l,nslab,istart,icount,sstart,scount)
        l1 = sstart(4)
        l2 = l1 + scount(4) - 1
        ncstatus = nf90mpi_put_var_all(ncid,ivar(iivar), &
                                       var(:,:,:,l1:l2),sstart,scount)
        call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
      end do
    else
      call savequeue(ncid,ivar(iivar),iivar,storage_size(var)/8)
      ncstatus = nf90mpi_iput_var(ncid,ivar(iivar),var,ireq(iivar), &
                                  istart,icount)
    end if
#else
    ncstatus = nf90_put_var(ncid,ivar(iivar),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
  end subroutine myputvar4dd8

  subroutine myputvar4dd4(ncid,str,var,ivar,iivar)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rk4), pointer, contiguous, dimension(:,:,:,:), intent(in) :: var
    integer(ik4), dimension(:), intent(in) :: ivar
    integer(ik4), intent(inout) :: iivar
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(4) :: istart, icount
    integer(kind=mpi_offset_kind), dimension(4) :: sstart, scount
    integer(ik8) :: nb, nlast, nslab, l, l1, l2
#else
    integer(ik4), dimension(4) :: istart, icount
#endif
    iivar = iivar + 1
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    istart(3) = lbound(var,3)
    istart(4) = lbound(var,4)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
    icount(3) = ubound(var,3)-istart(3)+1
    icount(4) = ubound(var,4)-istart(4)+1
#ifdef PNETCDF
    call savevarsize(ncid,ivar(iivar),storage_size(var)/8,nb,nlast)
    if ( nb > maxreqbytes ) then
      ! Too big for one request: write it in slabs with blocking puts. The
      ! null request makes the final wait_all skip this variable.
      ireq(iivar) = nf90_req_null
      nslab = max(1_ik8,maxreqbytes/(nb/nlast))
      do l = 1, nlast, nslab
        call saveslab(l,nslab,istart,icount,sstart,scount)
        l1 = sstart(4)
        l2 = l1 + scount(4) - 1
        ncstatus = nf90mpi_put_var_all(ncid,ivar(iivar), &
                                       var(:,:,:,l1:l2),sstart,scount)
        call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
      end do
    else
      call savequeue(ncid,ivar(iivar),iivar,storage_size(var)/8)
      ncstatus = nf90mpi_iput_var(ncid,ivar(iivar),var,ireq(iivar), &
                                  istart,icount)
    end if
#else
    ncstatus = nf90_put_var(ncid,ivar(iivar),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
  end subroutine myputvar4dd4

  subroutine mygetvar4dd8(ncid,str,var)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rk8), pointer, contiguous, dimension(:,:,:,:), intent(inout) :: var
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(4) :: istart, icount
    integer(kind=mpi_offset_kind), dimension(4) :: sstart, scount
    integer(ik8) :: nb, nlast, nslab, l, l1, l2
    integer(ik4) :: ivar
#else
    integer(ik4), dimension(4) :: istart, icount
#endif
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    istart(3) = lbound(var,3)
    istart(4) = lbound(var,4)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
    icount(3) = ubound(var,3)-istart(3)+1
    icount(4) = ubound(var,4)-istart(4)+1
#ifdef PNETCDF
    ivar = get_varid(ncid,str)
    call savevarsize(ncid,ivar,storage_size(var)/8,nb,nlast)
    if ( nb > maxreqbytes ) then
      ! Too big for one request: read it in slabs.
      nslab = max(1_ik8,maxreqbytes/(nb/nlast))
      do l = 1, nlast, nslab
        call saveslab(l,nslab,istart,icount,sstart,scount)
        l1 = sstart(4)
        l2 = l1 + scount(4) - 1
        ncstatus = nf90mpi_get_var_all(ncid,ivar, &
                                       var(:,:,:,l1:l2),sstart,scount)
        call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
      end do
    else
      ncstatus = nf90mpi_get_var_all(ncid,ivar,var,istart,icount)
    end if
#else
    ncstatus = nf90_get_var(ncid,get_varid(ncid,str),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
  end subroutine mygetvar4dd8

  subroutine mygetvar4dd4(ncid,str,var)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    real(rk4), pointer, contiguous, dimension(:,:,:,:), intent(inout) :: var
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(4) :: istart, icount
    integer(kind=mpi_offset_kind), dimension(4) :: sstart, scount
    integer(ik8) :: nb, nlast, nslab, l, l1, l2
    integer(ik4) :: ivar
#else
    integer(ik4), dimension(4) :: istart, icount
#endif
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    istart(3) = lbound(var,3)
    istart(4) = lbound(var,4)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
    icount(3) = ubound(var,3)-istart(3)+1
    icount(4) = ubound(var,4)-istart(4)+1
#ifdef PNETCDF
    ivar = get_varid(ncid,str)
    call savevarsize(ncid,ivar,storage_size(var)/8,nb,nlast)
    if ( nb > maxreqbytes ) then
      ! Too big for one request: read it in slabs.
      nslab = max(1_ik8,maxreqbytes/(nb/nlast))
      do l = 1, nlast, nslab
        call saveslab(l,nslab,istart,icount,sstart,scount)
        l1 = sstart(4)
        l2 = l1 + scount(4) - 1
        ncstatus = nf90mpi_get_var_all(ncid,ivar, &
                                       var(:,:,:,l1:l2),sstart,scount)
        call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
      end do
    else
      ncstatus = nf90mpi_get_var_all(ncid,ivar,var,istart,icount)
    end if
#else
    ncstatus = nf90_get_var(ncid,get_varid(ncid,str),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
  end subroutine mygetvar4dd4

  subroutine myputvar1dif(ncid,str,var,nx,ivar,iivar)
#ifdef PNETCDF
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid, nx
    character(len=*), intent(in) :: str
    integer(ik4), dimension(nx), intent(inout) :: var
    integer(ik4), dimension(:), intent(in) :: ivar
    integer(ik4), intent(inout) :: iivar
    iivar = iivar + 1
#ifdef PNETCDF
    call savequeue(ncid,ivar(iivar),iivar,storage_size(var)/8)
    ncstatus = nf90mpi_iput_var(ncid,ivar(iivar),var,ireq(iivar))
#else
    ncstatus = nf90_put_var(ncid,ivar(iivar),var)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
  end subroutine myputvar1dif

  subroutine mygetvar1dif(ncid,str,var,ivar)
#ifdef PNETCDF
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    integer(ik4), dimension(:), intent(inout) :: var
    integer(ik4), intent(in) :: ivar
#ifdef PNETCDF
    ncstatus = nf90mpi_get_var_all(ncid,ivar,var)
#else
    ncstatus = nf90_get_var(ncid,ivar,var)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
  end subroutine mygetvar1dif

  subroutine myputvar2di(ncid,str,var,ivar,iivar)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    integer(ik4), pointer, contiguous, dimension(:,:), intent(in) :: var
    integer(ik4), dimension(:), intent(in) :: ivar
    integer(ik4), intent(inout) :: iivar
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(2) :: istart, icount
#else
    integer(ik4), dimension(2) :: istart, icount
#endif
    iivar = iivar + 1
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
#ifdef PNETCDF
    call savequeue(ncid,ivar(iivar),iivar,storage_size(var)/8)
    ncstatus = nf90mpi_iput_var(ncid,ivar(iivar),var,ireq(iivar),istart,icount)
#else
    ncstatus = nf90_put_var(ncid,ivar(iivar),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
  end subroutine myputvar2di

  subroutine mygetvar2di(ncid,str,var)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    integer(ik4), pointer, contiguous, dimension(:,:), intent(inout) :: var
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(2) :: istart, icount
#else
    integer(ik4), dimension(2) :: istart, icount
#endif
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
#ifdef PNETCDF
    ncstatus = nf90mpi_get_var_all(ncid,get_varid(ncid,str),var,istart,icount)
#else
    ncstatus = nf90_get_var(ncid,get_varid(ncid,str),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
  end subroutine mygetvar2di

  subroutine myputvar3di(ncid,str,var,ivar,iivar)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    integer(ik4), pointer, contiguous, dimension(:,:,:), intent(in) :: var
    integer(ik4), dimension(:), intent(in) :: ivar
    integer(ik4), intent(inout) :: iivar
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(3) :: istart, icount
#else
    integer(ik4), dimension(3) :: istart, icount
#endif
    iivar = iivar + 1
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    istart(3) = lbound(var,3)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
    icount(3) = ubound(var,3)-istart(3)+1
#ifdef PNETCDF
    call savequeue(ncid,ivar(iivar),iivar,storage_size(var)/8)
    ncstatus = nf90mpi_iput_var(ncid,ivar(iivar),var,ireq(iivar),istart,icount)
#else
    ncstatus = nf90_put_var(ncid,ivar(iivar),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot write var '//trim(str))
  end subroutine myputvar3di

  subroutine mygetvar3di(ncid,str,var)
#ifdef PNETCDF
    use mpi_f08, only : mpi_offset_kind
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid
    character(len=*), intent(in) :: str
    integer(ik4), pointer, contiguous, dimension(:,:,:), intent(inout) :: var
#ifdef PNETCDF
    integer(kind=mpi_offset_kind), dimension(3) :: istart, icount
#else
    integer(ik4), dimension(3) :: istart, icount
#endif
    istart(1) = lbound(var,1)
    istart(2) = lbound(var,2)
    istart(3) = lbound(var,3)
    icount(1) = ubound(var,1)-istart(1)+1
    icount(2) = ubound(var,2)-istart(2)+1
    icount(3) = ubound(var,3)-istart(3)+1
#ifdef PNETCDF
    ncstatus = nf90mpi_get_var_all(ncid,get_varid(ncid,str),var,istart,icount)
#else
    ncstatus = nf90_get_var(ncid,get_varid(ncid,str),var,istart,icount)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot read var '//trim(str))
  end subroutine mygetvar3di

  subroutine saveopen(sname,ncid)
#ifdef PNETCDF
    use pnetcdf
    use mpi_f08, only : mpi_comm_self
#else
    use netcdf
#endif
    implicit none
    character(len=*), intent(in) :: sname
    integer(ik4), intent(out) :: ncid
    integer(ik4) :: imode
    character (len=11) :: ctemp
    integer(ik4) :: ical
    type(rcm_time_and_date) :: idatex
    type(mpi_comm) :: ccom
    real(rk8) :: rtmp
    imode = nf90_nowrite
    if ( do_parallel_save ) then
      ccom = get_cartcomm( )
#ifdef PNETCDF
      ncstatus = nf90mpi_open(ccom%mpi_val,sname,imode, &
                              ncout_mpi_info%mpi_val,ncid)
#else
#ifdef NETCDF4_HDF5
      imode = ior(imode,nf90_share)
      ncstatus = nf90_open(sname,imode,ncid,comm=ccom%mpi_val, &
                           info=ncout_mpi_info%mpi_val)
#endif
#ifdef PNETCDF_IN_NETCDF
      ncstatus = nf90_open(sname,imode,ncid=ncid,comm=ccom%mpi_val, &
                           info=ncout_mpi_info%mpi_val)
#endif
#endif
    else
#ifdef PNETCDF
      ncstatus = nf90mpi_open(mpi_comm_self%mpi_val,sname,imode, &
                              ncout_mpi_info%mpi_val,ncid)
#else
      ncstatus = nf90_open(sname, imode, ncid)
#endif
    end if
    call check_ok(__FILE__,__LINE__,'Cannot open savefile '//trim(sname))

#ifdef PNETCDF
    ncstatus = nf90mpi_get_att(ncid,nf90_global,'idatex',ctemp)
#else
    ncstatus = nf90_get_att(ncid,nf90_global,'idatex',ctemp)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot get attribute idatex')
#ifdef PNETCDF
    ncstatus = nf90mpi_get_att(ncid,nf90_global,'calendar',ical)
#else
    ncstatus = nf90_get_att(ncid,nf90_global,'calendar',ical)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot get attribute calendar')
#ifdef PNETCDF
    ncstatus = nf90mpi_get_att(ncid,nf90_global,'declin',declin)
#else
    ncstatus = nf90_get_att(ncid,nf90_global,'declin',declin)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot get attribute declin')
#ifdef PNETCDF
    ncstatus = nf90mpi_get_att(ncid,nf90_global,'solcon',solcon)
#else
    ncstatus = nf90_get_att(ncid,nf90_global,'solcon',solcon)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot get attribute solcon')
    if ( debug_level > 0 ) then
      ! Do no give any error. User may have increased debug just now.
#ifdef PNETCDF
      ncstatus = nf90mpi_get_att(ncid,nf90_global,'dryini',rtmp)
#else
      ncstatus = nf90_get_att(ncid,nf90_global,'dryini',rtmp)
#endif
      if ( ncstatus == nf90_noerr ) then
        dryini = real(rtmp,wrkp)
      else
        dryini = 0.0_wrkp
      end if
#ifdef PNETCDF
      ncstatus = nf90mpi_get_att(ncid,nf90_global,'watini',rtmp)
#else
      ncstatus = nf90_get_att(ncid,nf90_global,'watini',rtmp)
#endif
      if ( ncstatus == nf90_noerr ) then
        watini = real(rtmp,wrkp)
      else
        watini = 0.0_wrkp
      end if
#ifdef PNETCDF
      ncstatus = nf90mpi_get_att(ncid,nf90_global,'dryerror',dryerror)
#else
      ncstatus = nf90_get_att(ncid,nf90_global,'dryerror',dryerror)
#endif
      if ( ncstatus /= nf90_noerr ) dryerror = 0.0_rk8
#ifdef PNETCDF
      ncstatus = nf90mpi_get_att(ncid,nf90_global,'waterror',waterror)
#else
      ncstatus = nf90_get_att(ncid,nf90_global,'waterror',waterror)
#endif
      if ( ncstatus /= nf90_noerr ) waterror = 0.0_rk8
    end if
    idatex = c10wcal(ctemp,ical)
    if ( idatex /= rcmtimer%idate ) then
      write(stderr,*) 'Mismatch in dates namelist vs SAV file'
      write(stderr,*) 'idate1 in namelist is ', rcmtimer%str( )
      write(stderr,*) 'idate  in SAV file is ', tochar(idatex)
      call fatal(__FILE__,__LINE__,'SAV FILE DO NOT MATCH IDATE1')
    end if
  end subroutine saveopen

  subroutine savecreate(sname,ncid)
#ifdef PNETCDF
    use pnetcdf
    use mpi_f08, only : mpi_comm_self
#else
    use netcdf
#endif
    implicit none
    character(len=*), intent(in) :: sname
    integer(ik4), intent(out) :: ncid
    integer(ik4) :: imode, iofmod
    type(mpi_comm) :: ccom
#ifndef PNETCDF
#ifdef NETCDF4_HDF5
    imode = ior(nf90_clobber, nf90_netcdf4)
#else
#ifdef NETCDF_CDF5
    imode = ior(nf90_clobber, nf90_cdf5)
#else
    imode = nf90_clobber
#endif
#endif
#else
    imode = ior(nf90_clobber, nf90_64bit_data)
#endif
    if ( do_parallel_save ) then
      ccom = get_cartcomm( )
#ifdef PNETCDF
      ncstatus = nf90mpi_create(ccom%mpi_val,sname,imode, &
                                ncout_mpi_info%mpi_val,ncid)
#else
#ifdef NETCDF4_HDF5
      imode = ior(imode,nf90_mpiio)
      ncstatus = nf90_create(sname,imode,ncid,comm=ccom%mpi_val, &
                             info=ncout_mpi_info%mpi_val)
#endif
#ifdef PNETCDF_IN_NETCDF
      imode = ior(imode,nf90_mpiio)
      ncstatus = nf90_create_par(sname,imode, &
                             ccom%mpi_val,ncout_mpi_info%mpi_val,ncid)
#endif
#endif
    else
#ifdef PNETCDF
      ncstatus = nf90mpi_create(mpi_comm_self%mpi_val,sname,imode, &
                                ncout_mpi_info%mpi_val,ncid)
#else
      ncstatus = nf90_create(sname, imode, ncid)
#endif
    end if
    call check_ok(__FILE__,__LINE__,'Cannot create savefile '//trim(sname))

#ifdef PNETCDF
    ncstatus = nf90mpi_set_fill(ncid, nf90_nofill, iofmod)
#else
    ncstatus = nf90_set_fill(ncid, nf90_nofill, iofmod)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot set fill mode on '//trim(sname))
  end subroutine savecreate

  subroutine saveready(sname,idate,ncid)
#ifdef PNETCDF
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    character(len=*), intent(in) :: sname
    type (rcm_time_and_date), intent(in) :: idate
    integer(ik4), intent(in) :: ncid
    character (len=11) :: ctemp
    ctemp = tochar10(idate)
#ifdef PNETCDF
    ncstatus = nf90mpi_put_att(ncid,nf90_global,'idatex',ctemp)
#else
    ncstatus = nf90_put_att(ncid,nf90_global,'idatex',ctemp)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot save idatex')
#ifdef PNETCDF
    ncstatus = nf90mpi_put_att(ncid,nf90_global,'calendar',idate%calendar)
#else
    ncstatus = nf90_put_att(ncid,nf90_global,'calendar',idate%calendar)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot save calendar')
#ifdef PNETCDF
    ncstatus = nf90mpi_put_att(ncid,nf90_global,'declin',declin)
#else
    ncstatus = nf90_put_att(ncid,nf90_global,'declin',declin)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot save declin')
#ifdef PNETCDF
    ncstatus = nf90mpi_put_att(ncid,nf90_global,'solcon',solcon)
#else
    ncstatus = nf90_put_att(ncid,nf90_global,'solcon',solcon)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot save solcon')
    if ( debug_level > 0 ) then
#ifdef dvPNETCDF
      ncstatus = nf90mpi_put_att(ncid,nf90_global,'dryini',real(dryini,rk8))
#else
      ncstatus = nf90_put_att(ncid,nf90_global,'dryini',real(dryini,rk8))
#endif
      call check_ok(__FILE__,__LINE__,'Cannot save dryini')
#ifdef PNETCDF
      ncstatus = nf90mpi_put_att(ncid,nf90_global,'watini',real(watini,rk8))
#else
      ncstatus = nf90_put_att(ncid,nf90_global,'watini',real(watini,rk8))
#endif
      call check_ok(__FILE__,__LINE__,'Cannot save watini')
#ifdef PNETCDF
      ncstatus = nf90mpi_put_att(ncid,nf90_global,'dryerror',dryerror)
#else
      ncstatus = nf90_put_att(ncid,nf90_global,'dryerror',dryerror)
#endif
      call check_ok(__FILE__,__LINE__,'Cannot save dryerror')
#ifdef PNETCDF
      ncstatus = nf90mpi_put_att(ncid,nf90_global,'waterror',waterror)
#else
      ncstatus = nf90_put_att(ncid,nf90_global,'waterror',waterror)
#endif
      call check_ok(__FILE__,__LINE__,'Cannot save waterror')
    end if

#ifdef PNETCDF
    ncstatus = nf90mpi_enddef(ncid)
    call check_ok(__FILE__,__LINE__,'Cannot enable savefile '//trim(sname))
#else
    ncstatus = nf90_enddef(ncid)
    call check_ok(__FILE__,__LINE__,'Cannot enable savefile '//trim(sname))
#endif
  end subroutine saveready

  integer(ik4) function savedefdim(ncid,dname,dlen) result(dimid)
#ifdef PNETCDF
    use pnetcdf
    use mpi_f08, only : mpi_offset_kind
#else
    use netcdf
#endif
    implicit none
    integer(ik4), intent(in) :: ncid, dlen
    character(len=*), intent(in) :: dname
#ifdef PNETCDF
    integer(kind=mpi_offset_kind) :: xlen
    xlen = dlen
    ncstatus = nf90mpi_def_dim(ncid,dname,xlen,dimid)
#else
    ncstatus = nf90_def_dim(ncid,dname,dlen,dimid)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot create dimension '//trim(dname))
  end function savedefdim

  subroutine saveclose(sname,ncid)
#ifdef PNETCDF
    use pnetcdf
#else
    use netcdf
#endif
    implicit none
    character(len=*), intent(in) :: sname
    integer(ik4), intent(inout) :: ncid
#ifdef PNETCDF
    ncstatus = nf90mpi_wait_all(ncid, npvars, ireq, istat)
    call check_ok(__FILE__,__LINE__, &
      'Error wait nonblock for savefile '//trim(sname))
    ncstatus = nf90mpi_close(ncid)
#else
    ncstatus = nf90_close(ncid)
#endif
    call check_ok(__FILE__,__LINE__,'Cannot close savefile '//trim(sname))
  end subroutine saveclose

end module mod_savefile
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
