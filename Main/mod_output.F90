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

module mod_output

  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_constants, only : d_10, d_100, d_1000, d_half, d_one, d_rfour, &
    d_zero, dmissval, ep1, ep2, regrav, rovg, rtice, rtwat, rtwat_rtice_r, &
    rwat, secph, smissval, tzero, wlhs, wlhv
  use mod_dynparam, only : atmfrq, clat, clon, debug_level, dirout, domname, &
    ice1, ice2, ici1, ici2, ide1, ide2, idynamic, ifsave, iproj, iy, iysg, &
    jce1, jce2, jci1, jci2, jde1, jde2, jx, jxsg, kz, kzm1, kzp1, myid, &
    ndpmax, nnsg, &
    nsg, ntr, num_soil_layers, plat, plon, prestr, pthsep, ptop, savfrq, &
    truelath, truelatl
  use mod_runparams, only : alarm_day, alarm_out_atm, alarm_out_che, &
    alarm_out_lak, alarm_out_nwf, alarm_out_opt, alarm_out_rad, &
    alarm_out_sav, alarm_out_shf, alarm_out_srf, alarm_out_sts, &
    alarm_out_sub, cqc, cqn, cqr, diaghf, diaghfs, do_parallel_save, &
    do_restore_sst, doing_restart, dsigma, dtsrf, dx, iaerosol, ibltyp, &
    ichdrdepo, ichem, icldfrac, iclimao3, icosp, icup, idate2, idcsst, &
    idiag, iindirect, ioasiscpl, iocncpl, ipptls, iqc, lcuforcing, &
    iqg, iqh, iqi, iqlst, iqr, iqs, iqv, irrtm, iseaice, islab_ocean, &
    iwavcpl, lakemod, nqx, nsplit, rcmtimer, rhmax, rhmin, rnrad_for_optfrq, &
    rnrad_for_radfrq, rnsrf_for_day, rnsrf_for_lakfrq, rnsrf_for_srffrq, &
    rnsrf_for_subfrq, sigma, stats, uvrotate
  use mod_header, only : checktime
  use mod_stdio, only : stderr, stdout
  use mod_date, only : lfdomonth, lmidnight, rcm_time_and_date, tochar10, &
    assignment(=), operator(+), operator(-), operator(/=), operator(<), &
    operator(<=), operator(==), operator(>), operator(>=)
  use mod_memutil, only : assignpnt, getmem
  use mod_outvars, only : area_out, atm_autoconvr_out, atm_ccnnum_out, &
    atm_kth_out, atm_kzm_out, atm_nc_out, atm_nn_out, atm_nr_out, &
    atm_omega_out, atm_pai_out, atm_pp_out, atm_q_detr_out, atm_qc_out, &
    atm_qcrit_out, atm_qg_out, atm_qh_out, atm_qi_out, atm_qincl_out, &
    atm_qr_out, atm_qs_out, atm_qten_adh_out, atm_qten_adi_out, &
    atm_qten_adv_out, atm_qten_bdy_out, atm_qten_con_out, atm_qten_dif_out, &
    atm_qten_lsc_out, atm_qten_tbl_out, atm_qv_out, atm_raincc_out, &
    atm_rainls_out, atm_rh_out, atm_stats_autocc_out, atm_stats_autocw_out, &
    atm_stats_con1c_out, atm_stats_con1w_out, atm_stats_dep_out, &
    atm_stats_detc_out, atm_stats_detw_out, atm_stats_eroc_out, &
    atm_stats_erow_out, atm_stats_evc_out, atm_stats_evw_out, &
    atm_stats_frz_out, atm_stats_melt_out, atm_stats_rainev_out, &
    atm_stats_snowev_out, atm_stats_supc_out, atm_stats_supw_out, atm_t_out, &
    atm_tgb_out, atm_tke_out, atm_tpr_out, atm_tten_adh_out, &
    atm_tten_adi_out, atm_tten_adv_out, atm_tten_bdy_out, atm_tten_con_out, &
    atm_tten_dif_out, atm_tten_lsc_out, atm_tten_rad_out, atm_tten_tbl_out, &
    atm_u_out, atm_v_out, atm_w_out, che_pai_out, che_pp_out, lak_evp_out, &
    lak_fld_out, lak_flw_out, lak_fsw_out, lak_scv_out, lak_sena_out, &
    lak_sina_out, lak_tpr_out, mask_out, opt_aassrlrf_out, opt_aastalrf_out, &
    opt_aastoarf_out, opt_aastsrrf_out, opt_acssrlrf_out, opt_acstalrf_out, &
    opt_acstoarf_out, opt_acstsrrf_out, opt_pai_out, opt_pp_out, p0_out, &
    ps_out, rad_cld_out, rad_clrls_out, rad_clrlt_out, rad_clrss_out, &
    rad_clrst_out, rad_clwp_out, rad_frla_out, rad_frsa_out, rad_higcl_out, &
    rad_lowcl_out, rad_lwout_out, rad_midcl_out, rad_o3_out, rad_pai_out, &
    rad_pp_out, rad_qrl_out, rad_qrs_out, rad_solin_out, rad_solout_out, &
    rad_totci_out, rad_totcl_out, rad_totwv_out, shf_pcpavg_out, &
    shf_pcpmax_out, shf_pcprcv_out, shf_twetb_out, srf_cape_out, srf_cin_out, &
    srf_dew_out, srf_evp_out, srf_evpot_out, srf_fld_out, srf_flw_out, &
    srf_fsw_out, srf_grau_out, srf_hail_out, srf_hus50_out, srf_lena_out, &
    srf_li_out, srf_pcpmax_out, srf_prcv_out, srf_scv_out, srf_sena_out, &
    srf_sina_out, srf_snow_out, srf_snowmelt_out, srf_srunoff_out, &
    srf_sund_out, srf_ta50_out, srf_taux_out, srf_tauy_out, srf_totcf_out, &
    srf_tpr_out, srf_tprw_out, srf_trunoff_out, srf_twetb_out, srf_u10m_out, &
    srf_ua100_out, srf_ua150_out, srf_ua50_out, srf_uflw_out, srf_ufsw_out, &
    srf_v10m_out, srf_va100_out, srf_va150_out, srf_va50_out, srf_wspd_out, &
    srf_zpbl_out, sts_pcpavg_out, sts_pcpmax_out, sts_psavg_out, &
    sts_psmin_out, sts_srunoff_out, sts_sund_out, sts_t2avg_out, &
    sts_t2max_out, sts_t2min_out, sts_tgmax_out, sts_tgmin_out, &
    sts_trunoff_out, sts_w10max_out, sts_wsgsmax_out, sub_area_out, &
    sub_evp_out, sub_mask_out, sub_ps_out, sub_scv_out, sub_sena_out, &
    sub_srunoff_out, sub_topo_out, sub_trunoff_out, sub_u10m_out, &
    sub_v10m_out, sub_xlat_bnds_out, sub_xlat_out, sub_xlon_bnds_out, &
    sub_xlon_out, topo_out, xlat_bnds_out, xlat_out, xlon_bnds_out, xlon_out
  use mod_mppparam, only : exchange, grid_collect, italk, reorder_subgrid, &
    subgrid_collect
#ifdef DEBUG
  use mod_service, only : dbgslen, time_begin, time_end
#endif
  use mod_projections, only : anyprojparams, regcm_projection
  use mod_atm_interface, only : atm0, atm1, atm2, atms, ccn, cuqpbl, cutpbl, &
    cuqdyn, cutdyn, &
    drydepflx, dstor, flw, flwd, fsw, heatrt, hstor, kpbl, mddom, mdsub, &
    mo_atm, omega, q_detr, qdiag, rain_cc, rain_ls, sfracb2d, sfracs2d, sfs, &
    sinc, solvl, solvld, solvs, solvsd, ssw2da, svegfrac2d, sxlai2d, tdiag, &
    wetdepflx, zpbl
#if defined(CLM45) || defined(ECLM)
  use mod_atm_interface, only : dustflx_clm, sw_vol, tsoi, voc_em_clm
#endif
  use mod_che_interface, only : ccn_io, chia_io, chib_io, chifxuw, &
    chifxuw_io, cra, cra_io, drydepflx_io, drydepv, drydepv_io, duflux_io, &
    rainout, rainout_io, remdrd, remdrd_io, sfracb2d_io, sfracs2d_io, &
    ssw2da_io, svegfrac2d_io, sxlai2d_io, trac_io, voflux_io, washout, &
    washout_io, wetdepflx_io
  use mod_che_output, only : fill_chem_outvars
  use mod_lm_interface, only : lms
  use mod_rad_interface, only : absemin, o3prof
  use mod_rad_cosp, only : cosp_output
  use mod_cu_interface, only : avg_ww, cbmf2d
  use mod_pbl_interface, only : uwstate
  use mod_micro_interface, only : ngs
  use mod_ncout, only : atm_stream, begin_output_streams_async_batch, &
    che_stream, end_output_streams_async_batch, lak_stream, &
    lock_output_streams_netcdf, newoutfiles, opt_stream, rad_stream, &
    shf_stream, slaboc_stream, srf_stream, sts_stream, sub_stream, &
    unlock_output_streams_netcdf, write_record_output_stream, &
    write_vars_slaboc_stream
  use mod_savefile, only : absemin_io, atm1_pp_io, atm1_qx_io, atm1_t_io, &
    atm1_tke_io, atm1_u_io, atm1_v_io, atm1_w_io, atm2_pp_io, atm2_qx_io, &
    atm2_t_io, atm2_tke_io, atm2_u_io, atm2_v_io, atm2_w_io, atm_pai_io, &
    atm_qx_io, atm_t_io, atm_tke_io, atm_u_io, atm_v_io, atm_w_io, br_io, &
    atm_cfp_io, atm_dens_io, &
    cbmf2d_io, cu_avg_ww_io, cuqpbl_io, cutpbl_io, cuqdyn_io, cutdyn_io, &
    deltas_io, dstor_io, &
    dtrnof_io, &
    emisv_io, eta_io, flw_io, flwd_io, fsw_io, gwet_io, heatrt_io, hfx_io, &
    hi_io, hstor_io, kpbl_io, ldew_io, ldmsk1_io, ldmsk_io, lwdifalb_io, &
    lwdiralb_io, o3prof_io, ps_io, psa_io, psb_io, q2m_io, &
    qflux_restore_sst_io, qfx_io, rah_io, ram_io, sfice_io, sinc_io, snag_io, &
    sncv_io, snwm_io, solvl_io, solvld_io, solvs_io, solvsd_io, sw_io, &
    swdifalb_io, swdiralb_io, swvol_io, taf_io, tdeltas_io, tgbb_io, &
    tgbrd_io, tgrd_io, tke_pbl_io, tlak_io, tlef_io, tskin_io, tsoi_io, &
    u10m_io, um10_io, ustar_io, uvdrag_io, v10m_io, w10m_io, write_savefile, &
    zo_io, zpbl_io
  use mod_slabocean, only : fill_slaboc_outvars, qflux_restore_sst
  use mod_capecin, only : getcape_new, otlift
  use mod_timer, only : rcm_alarm, operator(/)
#ifdef ECLM
  use mod_oasis_params, only : oasis_nlevsoi
#endif

  implicit none

  private

  public :: output, init_output

  type(rcm_time_and_date), save, public :: lastout

  interface uvrot
    module procedure uvrot2d
    module procedure uvrot3d
  end interface uvrot

  real(rkx), pointer, contiguous, dimension(:,:,:) :: p1d, t1d, rh1d, td
  real(rkx), pointer, contiguous, dimension(:,:,:) :: pi, q, th, thv, z
  real(rkx), dimension(:,:,:), pointer, contiguous :: qv
  real(rkx), dimension(:,:), pointer, contiguous :: temp500
  real(rkx), dimension(:,:,:), pointer, contiguous :: tli, qli, tvli
  type(regcm_projection), save :: pj
  ! The subgrid has its own projection: nsg points per cell and direction
  type(regcm_projection), save :: pjsg

  contains

  subroutine init_output
    implicit none
    if ( idynamic == 3 ) then
      call assignpnt(mo_atm%qx,qv,iqv)
    else
      call assignpnt(atm1%qx,qv,iqv)
    end if
    if ( associated(srf_li_out) ) then
      call getmem(temp500,jci1,jci2,ici1,ici2,'output:temp500')
      if ( idynamic /= 3 ) then
        call getmem(tli,jci1,jci2,ici1,ici2,1,kz,'output:tli')
        call getmem(qli,jci1,jci2,ici1,ici2,1,kz,'output:qli')
        call getmem(tvli,jci1,jci2,ici1,ici2,1,kz,'output:tvli')
      end if
    end if
    if ( associated(srf_cape_out) .and. associated(srf_cin_out) ) then
      call getmem(p1d,jci1,jci2,ici1,ici2,1,kz,'output:p1d')
      call getmem(t1d,jci1,jci2,ici1,ici2,1,kz,'output:t1d')
      call getmem(rh1d,jci1,jci2,ici1,ici2,1,kz,'output:rh1d')
      call getmem(td,jci1,jci2,ici1,ici2,1,kz,'output:td')
      call getmem(pi,jci1,jci2,ici1,ici2,1,kz,'output:pi')
      call getmem(q,jci1,jci2,ici1,ici2,1,kz,'output:q')
      call getmem(th,jci1,jci2,ici1,ici2,1,kz,'output:th')
      call getmem(thv,jci1,jci2,ici1,ici2,1,kz,'output:thv')
      call getmem(z,jci1,jci2,ici1,ici2,1,kz,'output:z')
    end if
    if ( uvrotate ) then
      call alpharot_compute(pj,dx,jx,iy,1)
      if ( nsg > 1 ) then
        call alpharot_compute(pjsg,dx/real(nsg,rkx),jxsg,iysg,nsg)
      end if
    end if
  end subroutine init_output

  subroutine output
    !@acc use nvtx
    implicit none
    logical :: ldoatm, ldosrf, ldorad, ldoche, ldoopt
    logical :: ldosav, ldolak, ldosub, ldosts, ldoshf, lnewf
    logical :: ldoslab
    logical :: lstartup
    logical :: lasync_batch
    integer(ik4) :: i, j, k, n, kk, itr
    integer(ik4) :: jsg1, jsg2, isg1, isg2
    real(rkx) :: srffac, radfac, lakfac, subfac, optfac, stsfac
    real(rkx) :: wmass, rtot, wv, wl, wi
    logical, save :: diag_hf_started = .false.
#ifdef DEBUG
    character(len=dbgslen) :: subroutine_name = 'output'
    integer(ik4), save :: idindx = 0
    call time_begin(subroutine_name,idindx)
#endif
    !@acc call nvtxStartRange("output")

    lstartup = .false.
    if ( rcmtimer%start( ) .or. doing_restart ) then
      !
      ! Set up static variables (first time in)
      !
      if ( associated(xlon_out) ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2 )
          xlon_out(j,i) = mddom%xlon(j,i)
          xlat_out(j,i) = mddom%xlat(j,i)
          mask_out(j,i) = mddom%mask(j,i)
          area_out(j,i) = mddom%area(j,i)
          topo_out(j,i) = mddom%ht(j,i)
        end do
        topo_out = topo_out*regrav
        ! CF cell-bound coordinates: full-domain data lives on rank 0 only.
        ! Point the output pointers at the domain type arrays; newoutfiles
        ! will write them via outstream_writevar_rank0.
        if ( myid == 0 ) then
          if ( associated(mddom%xlon_bnds) ) &
            xlon_bnds_out => mddom%xlon_bnds
          if ( associated(mddom%xlat_bnds) ) &
            xlat_bnds_out => mddom%xlat_bnds
        end if
      end if
      if ( associated(sub_xlon_out) ) then
        call reorder_subgrid(mdsub%xlon,sub_xlon_out)
        call reorder_subgrid(mdsub%xlat,sub_xlat_out)
        call reorder_subgrid(mdsub%mask,sub_mask_out)
        call reorder_subgrid(mdsub%area,sub_area_out)
        call reorder_subgrid(mdsub%ht,sub_topo_out)
        sub_topo_out = sub_topo_out*regrav
        if ( myid == 0 ) then
          if ( associated(mdsub%xlon_bnds) ) &
            sub_xlon_bnds_out => mdsub%xlon_bnds
          if ( associated(mdsub%xlat_bnds) ) &
            sub_xlat_bnds_out => mdsub%xlat_bnds
        end if
      end if
      if ( idynamic == 2 ) then
        if ( associated(p0_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            p0_out(j,i) = atm0%ps(j,i) + ptop*d_1000
          end do
        end if
      end if
      !
      ! Reset the accumulation arrays
      !
      if ( associated(sts_tgmax_out) )   sts_tgmax_out   = -1.e30_rkx
      if ( associated(sts_tgmin_out) )   sts_tgmin_out   =  1.e30_rkx
      if ( associated(sts_wsgsmax_out) ) sts_wsgsmax_out = -1.e30_rkx
      if ( associated(sts_t2max_out) )   sts_t2max_out   = -1.e30_rkx
      if ( associated(sts_t2min_out) )   sts_t2min_out   =  1.e30_rkx
      if ( associated(sts_w10max_out) )  sts_w10max_out  = -1.e30_rkx
      if ( associated(sts_psmin_out) )   sts_psmin_out   =  1.e30_rkx
      if ( associated(sts_pcpmax_out) )  sts_pcpmax_out  = -1.e30_rkx
      call newoutfiles(rcmtimer%idate)
      lastout = rcmtimer%idate
      lstartup = .true.
      if ( doing_restart ) then
        doing_restart = .false.
        !@acc call nvtxEndRange
#ifdef DEBUG
        call time_end(subroutine_name,idindx)
#endif
        return
      end if
    end if

    lnewf = .false.
    ldoatm = .false.
    ldosrf = .false.
    ldolak = .false.
    ldosub = .false.
    ldorad = .false.
    ldoopt = .false.
    ldoche = .false.
    ldosav = .false.
    ldoslab = .false.
    ldosts = .false.
    ldoshf = .false.

    ! Undocumented debug - keep it undocumented.
    if ( idiag > 0 ) then
      if ( diaghfs > 0 .and. diaghf > 0.0_rkx ) then
        if ( .not. diag_hf_started ) then
          if ( rcmtimer%idate >= diaghfs ) then
            if ( myid == italk ) then
              write(stderr, *) 'HIGH FREQUENCY DEBUG OUTPUT ACTIVATED!'
            end if
            alarm_out_atm => rcm_alarm(rcmtimer,diaghf)
            diag_hf_started = .true.
          end if
        end if
      end if
    end if

    if ( rcmtimer%integrating( ) ) then
      if ( associated(alarm_out_nwf) ) then
        if ( alarm_out_nwf%act( ) .and. .not. rcmtimer%reached_endtime ) then
          lnewf = .true.
        end if
      end if
      if ( associated(alarm_out_sav) ) then
        if ( savfrq > d_zero ) then
          if ( rcmtimer%reached_endtime .or. alarm_out_sav%act( ) ) then
            ldosav = .true.
          end if
        else
          if ( rcmtimer%reached_endtime .or. &
               alarm_out_sav%act( ) .or. &
               (lfdomonth(rcmtimer%idate) .and. &
                lmidnight(rcmtimer%idate)) ) then
            ldosav = .true.
          end if
        end if
      else
        if ( ( rcmtimer%reached_endtime ) .or. &
             (lfdomonth(rcmtimer%idate) .and. &
              lmidnight(rcmtimer%idate)) ) then
          ldosav = .true.
        end if
      end if
      if ( alarm_out_atm%act( ) ) then
        ldoatm = .true.
      end if
      if ( alarm_out_srf%act( ) ) then
        ldosrf = .true.
      end if
      if ( alarm_out_sts%act( ) ) then
        ldosts = .true.
      end if
      if ( alarm_out_shf%act( ) ) then
        ldoshf = .true.
      end if
      if ( lakemod == 1 ) then
        if ( alarm_out_lak%act( ) ) then
          ldolak= .true.
        end if
      end if
      if ( nsg > 1 ) then
        if ( alarm_out_sub%act( ) ) then
          ldosub= .true.
        end if
      end if
      if ( alarm_out_rad%act( ) ) then
        ldorad = .true.
      end if
      if ( ichem == 1 ) then
        if ( alarm_out_che%act( ) ) then
          ldoche = .true.
        end if
      end if
      if ( alarm_out_opt%act( ) ) then
        ldoopt = .true.
      end if
      if ( rcmtimer%reached_endtime ) then
        ldoslab = .true.
      end if
    end if

    if ( rcmtimer%start( ) ) then
      ldoatm = .true.
      if ( ichem == 1 ) then
        ldoche = .true.
      end if
    end if

    lasync_batch = ( atm_stream > 0 .and. ldoatm ) .or. &
                   ( srf_stream > 0 .and. ldosrf ) .or. &
                   ( sub_stream > 0 .and. ldosub ) .or. &
                   ( lak_stream > 0 .and. ldolak ) .or. &
                   ( opt_stream > 0 .and. ldoopt ) .or. &
                   ( che_stream > 0 .and. ldoche ) .or. &
                   ( shf_stream > 0 .and. ldoshf ) .or. &
                   ( sts_stream > 0 .and. ldosts ) .or. &
                   ( rad_stream > 0 .and. ldorad ) .or. &
                   ( slaboc_stream > 0 .and. ldoslab )
    if ( lasync_batch ) call begin_output_streams_async_batch()

    if ( atm_stream > 0 ) then
      if ( ldoatm ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2 )
          ps_out(j,i) = sfs%psa(j,i)
        end do
        if ( associated(atm_t_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_t_out(j,i,k) = mo_atm%t(j,i,k)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_t_out(j,i,k) = atm1%t(j,i,k)/ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_u_out) .and. associated(atm_v_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_u_out(j,i,k) = mo_atm%ux(j,i,k)
              atm_v_out(j,i,k) = mo_atm%vx(j,i,k)
            end do
          else
            call exchange(atm1%u,1,jde1,jde2,ide1,ide2,1,kz)
            call exchange(atm1%v,1,jde1,jde2,ide1,ide2,1,kz)
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_u_out(j,i,k) = d_rfour*(atm1%u(j,i,k)+atm1%u(j+1,i,k) + &
                                atm1%u(j,i+1,k)+atm1%u(j+1,i+1,k))/ps_out(j,i)
              atm_v_out(j,i,k) = d_rfour*(atm1%v(j,i,k)+atm1%v(j+1,i,k) + &
                                atm1%v(j,i+1,k)+atm1%v(j+1,i+1,k))/ps_out(j,i)
            end do
          end if
          if ( uvrotate ) then
            call uvrot(pj,atm_u_out,atm_v_out)
          end if
        end if
        if ( associated(atm_omega_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            atm_omega_out(j,i,k) = omega(j,i,k)*d_10
          end do
        end if
        if ( associated(atm_w_out) ) then
          if ( idynamic == 3 ) then
            call wstagtox(mo_atm%w,atm_w_out)
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_w_out(j,i,k) = d_half * (atm1%w(j,i,k+1) + &
                                           atm1%w(j,i,k)) / ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_pai_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            atm_pai_out(j,i,k) = mo_atm%pai(j,i,k)
          end do
        end if
        if ( associated(atm_pp_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            atm_pp_out(j,i,k) = atm1%pp(j,i,k)/ps_out(j,i)
          end do
        end if
        if ( associated(atm_qv_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qv_out(j,i,k) = mo_atm%qx(j,i,k,iqv)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qv_out(j,i,k) = atm1%qx(j,i,k,iqv)/ps_out(j,i)
            end do
          end if
          ! Specific humidity in the output, not mixing ratio
          !$acc kernels
          atm_qv_out(:,:,:) = atm_qv_out(:,:,:)/(d_one+atm_qv_out(:,:,:))
          !$acc end kernels
        end if
        if ( associated(atm_qc_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qc_out(j,i,k) = mo_atm%qx(j,i,k,iqc)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qc_out(j,i,k) = atm1%qx(j,i,k,iqc)/ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_qr_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qr_out(j,i,k) = mo_atm%qx(j,i,k,iqr)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qr_out(j,i,k) = atm1%qx(j,i,k,iqr)/ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_qi_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qi_out(j,i,k) = mo_atm%qx(j,i,k,iqi)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qi_out(j,i,k) = atm1%qx(j,i,k,iqi)/ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_qs_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qs_out(j,i,k) = mo_atm%qx(j,i,k,iqs)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qs_out(j,i,k) = atm1%qx(j,i,k,iqs)/ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_qg_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qg_out(j,i,k) = mo_atm%qx(j,i,k,iqg)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qg_out(j,i,k) = atm1%qx(j,i,k,iqg)/ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_qh_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qh_out(j,i,k) = mo_atm%qx(j,i,k,iqh)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qh_out(j,i,k) = atm1%qx(j,i,k,iqh)/ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_nn_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_nn_out(j,i,k) = mo_atm%qx(j,i,k,cqn)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_nn_out(j,i,k) = atm1%qx(j,i,k,cqn)/ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_nc_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_nc_out(j,i,k) = mo_atm%qx(j,i,k,cqc)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_nc_out(j,i,k) = atm1%qx(j,i,k,cqc)/ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_nr_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_nr_out(j,i,k) = mo_atm%qx(j,i,k,cqr)
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_nr_out(j,i,k) = atm1%qx(j,i,k,cqr)/ps_out(j,i)
            end do
          end if
        end if
        if ( associated(atm_rh_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_rh_out(j,i,k) = d_100 * &
                    min(rhmax,max(rhmin,(mo_atm%qx(j,i,k,iqv) / &
                           pfwsats(mo_atm%t(j,i,k),mo_atm%p(j,i,k)))))
            end do
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_rh_out(j,i,k) = d_100 * min(rhmax,max(rhmin, &
                     (atm1%qx(j,i,k,iqv)/ps_out(j,i)) / &
                     pfwsats(atm1%t(j,i,k)/ps_out(j,i),atm1%pr(j,i,k))))
            end do
          end if
        end if
        if ( ipptls == 2 ) then
          if ( associated(atm_rainls_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_rainls_out(j,i,k) = rain_ls(j,i,k)
            end do
          end if
        end if
        if ( associated(atm_raincc_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            atm_raincc_out(j,i,k) = rain_cc(j,i,k)
          end do
        end if
        if ( associated(atm_q_detr_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            atm_q_detr_out(j,i,k) = q_detr(j,i,k)
          end do
        end if

#ifdef DEBUG
        if ( ipptls == 2 .and. stats ) then
          if ( associated(atm_stats_supw_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_supw_out(j,i,k) = ngs%statssupw(k,j,i)
            end do
          end if
          if ( associated(atm_stats_supc_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_supc_out(j,i,k) = ngs%statssupc(k,j,i)
            end do
          end if
          if ( associated(atm_stats_detw_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_detw_out(j,i,k) = ngs%statsdetrw(k,j,i)
            end do
          end if
          if ( associated(atm_stats_detc_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_detc_out(j,i,k) = ngs%statsdetrc(k,j,i)
            end do
          end if
          if ( associated(atm_stats_erow_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_erow_out(j,i,k) = ngs%statserosw(k,j,i)
            end do
          end if
          if ( associated(atm_stats_eroc_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_eroc_out(j,i,k) = ngs%statserosc(k,j,i)
            end do
          end if
          if ( associated(atm_stats_evw_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_evw_out(j,i,k) = ngs%statsevapw(k,j,i)
            end do
          end if
          if ( associated(atm_stats_evc_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_evc_out(j,i,k) = ngs%statsevapc(k,j,i)
            end do
          end if
          if ( associated(atm_stats_con1w_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_con1w_out(j,i,k) = ngs%statscond1w(k,j,i)
            end do
          end if
          if ( associated(atm_stats_con1c_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_con1c_out(j,i,k) = ngs%statscond1c(k,j,i)
            end do
          end if
          if ( associated(atm_stats_dep_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_dep_out(j,i,k) = ngs%statsdepos(k,j,i)
            end do
          end if
          if ( associated(atm_stats_melt_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_melt_out(j,i,k) = ngs%statsmelt(k,j,i)
            end do
          end if
          if ( associated(atm_stats_frz_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_frz_out(j,i,k) = ngs%statsfrz(k,j,i)
            end do
          end if
          if ( associated(atm_stats_rainev_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_rainev_out(j,i,k) = ngs%statsrainev(k,j,i)
            end do
          end if
          if ( associated(atm_stats_snowev_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_snowev_out(j,i,k) = ngs%statssnowev(k,j,i)
            end do
          end if
          if ( associated(atm_stats_autocw_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_autocw_out(j,i,k) = ngs%statsautocvw(k,j,i)
            end do
          end if
          if ( associated(atm_stats_autocc_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_stats_autocc_out(j,i,k) = ngs%statsautocvc(k,j,i)
            end do
          end if
        end if
#endif

        if ( ibltyp == 2 ) then
          if ( associated(atm_tke_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tke_out(j,i,k) = mo_atm%tke(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tke_out(j,i,k) = atm1%tke(j,i,k)
              end do
            end if
          end if
          if ( associated(atm_kth_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_kth_out(j,i,k) = uwstate%kth(j,i,k)
            end do
          end if
          if ( associated(atm_kzm_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_kzm_out(j,i,k) = uwstate%kzm(j,i,k)
            end do
          end if
        else if ( ibltyp == 4 .or. ibltyp == 5 ) then
          if ( associated(atm_tke_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_tke_out(j,i,k) = atms%tkepbl(j,i,k)
            end do
          end if
        end if

        if ( ichem == 1 .and. iaerosol == 1 .and. iindirect == 2 ) then
          if ( associated(atm_ccnnum_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              ! convert to 1/cm3
              atm_ccnnum_out(j,i,k) = ccn(j,i,k) * 1.e-6_rkx
            end do
          end if
          if ( idiag > 0 ) then
            if ( associated(atm_qcrit_out) ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qcrit_out(j,i,k) = qdiag%qcr(j,i,k)
              end do
            end if
            if ( associated(atm_qincl_out) ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qincl_out(j,i,k) = qdiag%qcl(j,i,k)
              end do
            end if
            if ( associated(atm_autoconvr_out) ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_autoconvr_out(j,i,k) = qdiag%acr(j,i,k)
              end do
            end if
          end if
        end if

        if ( associated(atm_tpr_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            atm_tpr_out(j,i) = (sfs%rainc(j,i)+sfs%rainnc(j,i))/(atmfrq*secph)
          end do
        end if
        if ( associated(atm_tgb_out) .and. rcmtimer%lcount == 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            atm_tgb_out(j,i) = sfs%tgbb(j,i)
          end do
        end if

        ! FAB add tendency diagnostic here
        if ( idiag > 0 ) then
          if ( associated(atm_tten_adh_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_adh_out(j,i,k) = tdiag%adh(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_adh_out(j,i,k) = tdiag%adh(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            tdiag%adh(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_tten_adv_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_tten_adv_out(j,i,k) = tdiag%adv(j,i,k)/ps_out(j,i)
            end do
            !$acc kernels
            tdiag%adv(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_tten_tbl_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_tbl_out(j,i,k) = tdiag%tbl(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_tbl_out(j,i,k) = tdiag%tbl(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            tdiag%tbl(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_tten_dif_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_tten_dif_out(j,i,k) = tdiag%dif(j,i,k)/ps_out(j,i)
            end do
            !$acc kernels
            tdiag%dif(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_tten_bdy_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_bdy_out(j,i,k) = tdiag%bdy(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_bdy_out(j,i,k) = tdiag%bdy(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            tdiag%bdy(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_tten_con_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_con_out(j,i,k) = tdiag%con(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_con_out(j,i,k) = tdiag%con(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            tdiag%con(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_tten_adi_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_tten_adi_out(j,i,k) = tdiag%adi(j,i,k)/ps_out(j,i)
            end do
            !$acc kernels
            tdiag%adi(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_tten_rad_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_rad_out(j,i,k) = tdiag%rad(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_rad_out(j,i,k) = tdiag%rad(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            tdiag%rad(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_tten_lsc_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_lsc_out(j,i,k) = tdiag%lsc(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_tten_lsc_out(j,i,k) = tdiag%lsc(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            tdiag%lsc(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_qten_adh_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qten_adh_out(j,i,k) = qdiag%adh(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qten_adh_out(j,i,k) = qdiag%adh(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            qdiag%adh(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_qten_adv_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qten_adv_out(j,i,k) = qdiag%adv(j,i,k)/ps_out(j,i)
            end do
            !$acc kernels
            qdiag%adv(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_qten_tbl_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qten_tbl_out(j,i,k) = qdiag%tbl(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qten_tbl_out(j,i,k) = qdiag%tbl(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            qdiag%tbl(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_qten_dif_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qten_dif_out(j,i,k) = qdiag%dif(j,i,k)/ps_out(j,i)
            end do
            !$acc kernels
            qdiag%dif(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_qten_bdy_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qten_bdy_out(j,i,k) = qdiag%bdy(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qten_bdy_out(j,i,k) = qdiag%bdy(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            qdiag%bdy(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_qten_con_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qten_con_out(j,i,k) = qdiag%con(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qten_con_out(j,i,k) = qdiag%con(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            qdiag%con(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_qten_adi_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              atm_qten_adi_out(j,i,k) = qdiag%adi(j,i,k)/ps_out(j,i)
            end do
            !$acc kernels
            qdiag%adi(:,:,:) = d_zero
            !$acc end kernels
          end if
          if ( associated(atm_qten_lsc_out) ) then
            if ( idynamic == 3 ) then
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qten_lsc_out(j,i,k) = qdiag%lsc(j,i,k)
              end do
            else
              do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
                atm_qten_lsc_out(j,i,k) = qdiag%lsc(j,i,k)/ps_out(j,i)
              end do
            end if
            !$acc kernels
            qdiag%lsc(:,:,:) = d_zero
            !$acc end kernels
          end if
        end if

        if ( idynamic == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = d_1000*(ps_out(j,i)+ptop)
          end do
        else if ( idynamic == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = atm0%ps(j,i) + ptop*d_1000 + &
                          atm1%pp(j,i,kz)/sfs%psa(j,i)
          end do
        end if

        call write_record_output_stream(atm_stream,alarm_out_atm%idate)
        if ( myid == italk ) &
          write(stdout,*) 'ATM variables written at ', rcmtimer%str( )

        associate (rainc => sfs%rainc, rainnc => sfs%rainnc)
          !$acc kernels copyout(rainc,rainnc)
          rainc(:,:) = d_zero
          rainnc(:,:) = d_zero
          !$acc end kernels
        end associate
      end if
    end if

    if ( srf_stream > 0 ) then
      if ( ldosrf .and. rnsrf_for_srffrq > 0.0_rkx ) then
        srffac = d_one / rnsrf_for_srffrq
        if ( idynamic == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = d_1000*(sfs%psa(j,i)+ptop)
          end do
        else if ( idynamic == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = atm0%ps(j,i) + ptop*d_1000 + &
                          atm1%pp(j,i,kz)/sfs%psa(j,i)
          end do
        else
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = sfs%psa(j,i)
          end do
        end if
        ! Averaged values
        if ( associated(srf_tpr_out) ) then
          !$acc kernels
          srf_tpr_out(:,:) = max(srf_tpr_out(:,:)*srffac,0.0_rkx)
          !$acc end kernels
        end if
        if ( associated(srf_prcv_out) ) then
          !$acc kernels
          srf_prcv_out(:,:) = max(srf_prcv_out(:,:)*srffac,0.0_rkx)
          !$acc end kernels
        end if
        if ( associated(srf_snow_out) ) then
          !$acc kernels
          srf_snow_out(:,:) = max(srf_snow_out(:,:)*srffac,0.0_rkx)
          !$acc end kernels
        end if
        if ( associated(srf_hail_out) ) then
          !$acc kernels
          srf_hail_out(:,:) = max(srf_hail_out(:,:)*srffac,0.0_rkx)
          !$acc end kernels
        end if
        if ( associated(srf_zpbl_out) ) then
          !$acc kernels
          srf_zpbl_out(:,:) = srf_zpbl_out(:,:)*srffac
          !$acc end kernels
        end if
        if ( associated(srf_dew_out) .and. associated(srf_evp_out) ) then
          !$acc kernels
          srf_dew_out(:,:) = max(-(srf_evp_out(:,:)*srffac),0.0_rkx)
          !$acc end kernels
        end if
        if ( associated(srf_evp_out) ) then
          !$acc kernels
          srf_evp_out(:,:) = max(srf_evp_out(:,:)*srffac,0.0_rkx)
          !$acc end kernels
        end if
        if ( associated(srf_scv_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( mddom%ldmsk(j,i) > 0 ) then
              srf_scv_out(j,i) = srf_scv_out(j,i)*srffac
            else
              srf_scv_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(srf_srunoff_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( mddom%ldmsk(j,i) == 1 ) then
              srf_srunoff_out(j,i) = srf_srunoff_out(j,i)*srffac
            else
              srf_srunoff_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(srf_trunoff_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( mddom%ldmsk(j,i) == 1 ) then
              srf_trunoff_out(j,i) = srf_trunoff_out(j,i)*srffac
            else
              srf_trunoff_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(srf_sena_out) ) then
          !$acc kernels
          srf_sena_out(:,:) = srf_sena_out(:,:)*srffac
          !$acc end kernels
        end if
        if ( associated(srf_lena_out) ) then
          !$acc kernels
          srf_lena_out(:,:) = srf_lena_out(:,:)*srffac
          !$acc end kernels
        end if
        if ( associated(srf_flw_out) ) then
          !$acc kernels
          srf_flw_out(:,:) = srf_flw_out(:,:)*srffac
          !$acc end kernels
        end if
        if ( associated(srf_fsw_out) ) then
          !$acc kernels
          srf_fsw_out(:,:) = srf_fsw_out(:,:)*srffac
          !$acc end kernels
        end if
        if ( associated(srf_fld_out) ) then
          !$acc kernels
          srf_fld_out(:,:) = srf_fld_out(:,:)*srffac
          !$acc end kernels
        end if
        if ( associated(srf_sina_out) ) then
          !$acc kernels
          srf_sina_out(:,:) = srf_sina_out(:,:)*srffac
          !$acc end kernels
        end if
        if ( associated(srf_uflw_out) ) then
          if ( associated(srf_fld_out) .and. associated(srf_flw_out) ) then
            !$acc kernels
            srf_uflw_out(:,:) = srf_fld_out(:,:) + srf_flw_out(:,:)
            !$acc end kernels
          else
            !$acc kernels
            srf_uflw_out(:,:) = dmissval
            !$acc end kernels
          end if
        end if
        if ( associated(srf_ufsw_out) ) then
          if ( associated(srf_sina_out) .and. associated(srf_fsw_out) ) then
            !$acc kernels
            srf_ufsw_out(:,:) = srf_sina_out(:,:) - srf_fsw_out(:,:)
            !$acc end kernels
          else
            !$acc kernels
            srf_ufsw_out(:,:) = dmissval
            !$acc end kernels
          end if
        end if
        if ( associated(srf_snowmelt_out) ) then
          !$acc kernels
          srf_snowmelt_out(:,:) = srf_snowmelt_out(:,:)*srffac
          !$acc end kernels
        end if
        if ( associated(srf_totcf_out) ) then
          !$acc kernels
          srf_totcf_out(:,:) = srf_totcf_out(:,:) * srffac * d_100
          !$acc end kernels
        end if
        if ( associated(srf_evpot_out) ) then
          !$acc kernels
          srf_evpot_out(:,:) = srf_evpot_out(:,:) * srffac
          !$acc end kernels
        end if
        if ( associated(srf_taux_out) .and. associated(srf_tauy_out) ) then
          !$acc kernels
          srf_taux_out(:,:) = srf_taux_out(:,:)*srffac
          srf_tauy_out(:,:) = srf_tauy_out(:,:)*srffac
          !$acc end kernels
          if ( uvrotate ) then
            call uvrot(pj,srf_taux_out,srf_tauy_out)
          end if
        end if
        if ( associated(srf_u10m_out) .and. associated(srf_v10m_out) ) then
          if ( associated(srf_wspd_out) ) then
            !$acc kernels
            srf_wspd_out(:,:) = sqrt(srf_u10m_out(:,:,1)*srf_u10m_out(:,:,1) + &
                                     srf_v10m_out(:,:,1)*srf_v10m_out(:,:,1))
            !$acc end kernels
          end if
          if ( uvrotate ) then
            call uvrot(pj,srf_u10m_out,srf_v10m_out)
          end if
        end if

        call windcompute(pj,srf_ua50_out,srf_va50_out,50.0_rkx)
        call windcompute(pj,srf_ua100_out,srf_va100_out,100.0_rkx)
        call windcompute(pj,srf_ua150_out,srf_va150_out,150.0_rkx)
        if ( idynamic == 3 ) then
          call vinterz(mo_atm%t,srf_ta50_out,50.0_rkx)
          call vinterz(qv,srf_hus50_out,50.0_rkx)
        else
          call vinterz(atm1%t,srf_ta50_out,50.0_rkx)
          call vinterz(qv,srf_hus50_out,50.0_rkx)
        end if
        if ( associated(srf_hus50_out) ) then
          !$acc kernels
          srf_hus50_out(:,:,:) = srf_hus50_out(:,:,:) / &
                  (1.0_rkx+srf_hus50_out(:,:,:))
          !$acc end kernels
        end if

        if ( associated(srf_li_out) ) then
          if ( idynamic == 3 ) then
            call vertint(mo_atm%tvirt,mo_atm%p,sfs%psa,temp500,50000.0_rkx)
            call otlift(srf_li_out,mo_atm%t,qv,mo_atm%p,temp500, &
                        jci1,jci2,ici1,ici2,kz)
          else
            do k = 1, kz
              do i = ici1, ici2
                do j = jci1, jci2
                  tli(j,i,k) = atm1%t(j,i,k)/sfs%psa(j,i)
                  qli(j,i,k) = atm1%qx(j,i,k,iqv)/sfs%psa(j,i)
                  tvli(j,i,k) = tli(j,i,k)*(d_one + ep1*qli(j,i,k))
                end do
              end do
            end do
            call vertint(tvli,atm1%pr,sfs%psa,temp500,50000.0_rkx)
            call otlift(srf_li_out,tli,qli,atm1%pr,temp500, &
                        jci1,jci2,ici1,ici2,kz)
          end if
        end if
        if ( associated(srf_cape_out) .and. associated(srf_cin_out) ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              kk = kzp1 - k
              p1d(j,i,k) = mo_atm%p(j,i,kk)
              t1d(j,i,k) = mo_atm%t(j,i,kk)
              rh1d(j,i,k) = min(d_one,max(d_zero,(mo_atm%qx(j,i,kk,iqv) / &
                      pfwsat(mo_atm%t(j,i,kk),mo_atm%p(j,i,kk)))))
            end do
            call getcape_new(jci1,jci2,ici1,ici2,kz,p1d,t1d,rh1d, &
                             srf_cape_out,srf_cin_out,td,pi,q,th,thv,z)
          else
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              kk = kzp1 - k
              p1d(j,i,k) = atm1%pr(j,i,kk)
              t1d(j,i,k) = atm1%t(j,i,kk)/sfs%psa(j,i)
              rh1d(j,i,k) = min(d_one,max(d_zero, &
                     (atm1%qx(j,i,kk,iqv)/ps_out(j,i)) / &
                     pfwsat(atm1%t(j,i,kk)/ps_out(j,i),atm1%pr(j,i,kk))))
            end do
            call getcape_new(jci1,jci2,ici1,ici2,kz,p1d,t1d,rh1d, &
                             srf_cape_out,srf_cin_out,td,pi,q,th,thv,z)
          end if
        end if

        if ( associated(srf_tprw_out) ) then
          !$acc kernels
          srf_tprw_out(:,:) = d_zero
          !$acc end kernels
          do k = 1, kz
            do concurrent ( j = jci1:jci2, i = ici1:ici2 )
              srf_tprw_out(j,i) = srf_tprw_out(j,i) + &
                atms%qxb3d(j,i,k,iqv)*atms%rhob3d(j,i,k)* &
                (atms%zq(j,i,k)-atms%zq(j,i,k+1))
            end do
          end do
        end if

        call write_record_output_stream(srf_stream,alarm_out_srf%idate)
        if ( myid == italk ) &
          write(stdout,*) 'SRF variables written at ', rcmtimer%str( )

        !$acc kernels
        if ( associated(srf_tpr_out) ) srf_tpr_out(:,:) = d_zero
        if ( associated(srf_prcv_out) ) srf_prcv_out(:,:) = d_zero
        if ( associated(srf_snow_out) ) srf_snow_out(:,:) = d_zero
        if ( associated(srf_hail_out) ) srf_hail_out(:,:) = d_zero
        if ( associated(srf_grau_out) ) srf_grau_out(:,:) = d_zero
        if ( associated(srf_zpbl_out) ) srf_zpbl_out(:,:) = d_zero
        if ( associated(srf_evp_out) ) srf_evp_out(:,:) = d_zero
        if ( associated(srf_scv_out) ) srf_scv_out(:,:) = d_zero
        if ( associated(srf_srunoff_out) ) srf_srunoff_out(:,:) = d_zero
        if ( associated(srf_trunoff_out) ) srf_trunoff_out(:,:) = d_zero
        if ( associated(srf_sena_out) ) srf_sena_out(:,:) = d_zero
        if ( associated(srf_lena_out) ) srf_lena_out(:,:) = d_zero
        if ( associated(srf_flw_out) ) srf_flw_out(:,:) = d_zero
        if ( associated(srf_fsw_out) ) srf_fsw_out(:,:) = d_zero
        if ( associated(srf_fld_out) ) srf_fld_out(:,:) = d_zero
        if ( associated(srf_sina_out) ) srf_sina_out(:,:) = d_zero
        if ( associated(srf_taux_out) ) srf_taux_out(:,:) = d_zero
        if ( associated(srf_tauy_out) ) srf_tauy_out(:,:) = d_zero
        if ( associated(srf_snowmelt_out) ) srf_snowmelt_out(:,:) = d_zero
        if ( associated(srf_evpot_out) ) srf_evpot_out(:,:) = d_zero
        if ( associated(srf_sund_out) ) srf_sund_out(:,:) = d_zero
        if ( associated(srf_totcf_out) ) srf_totcf_out(:,:) = d_zero
        if ( associated(srf_pcpmax_out) ) srf_pcpmax_out(:,:) = d_zero
        if ( associated(srf_twetb_out) ) srf_twetb_out(:,:) = d_zero
        !$acc end kernels

        rnsrf_for_srffrq = d_zero

      end if
    end if

    if ( sub_stream > 0 ) then
      if ( ldosub ) then
        subfac = d_one / rnsrf_for_subfrq
        ! The SUB arrays are on the subgrid points, not on the grid cells
        jsg1 = lbound(sub_ps_out,1)
        jsg2 = ubound(sub_ps_out,1)
        isg1 = lbound(sub_ps_out,2)
        isg2 = ubound(sub_ps_out,2)
        !$acc kernels
        sub_ps_out(:,:) = sub_ps_out(:,:)*subfac
        !$acc end kernels

        if ( associated(sub_evp_out) ) then
          !$acc kernels
          sub_evp_out(:,:) = max(sub_evp_out(:,:)*subfac, 0.0_rkx)
          !$acc end kernels
        end if
        if ( associated(sub_scv_out) ) then
          do concurrent ( j = jsg1:jsg2, i = isg1:isg2 )
            if ( sub_scv_out(j,i) < dmissval ) then
              sub_scv_out(j,i) = sub_scv_out(j,i)*subfac
            end if
          end do
        end if
        if ( associated(sub_sena_out) ) then
          !$acc kernels
          sub_sena_out(:,:) = sub_sena_out(:,:)*subfac
          !$acc end kernels
        end if
        if ( associated(sub_srunoff_out) ) then
          do concurrent ( j = jsg1:jsg2, i = isg1:isg2 )
            if ( sub_srunoff_out(j,i) < dmissval ) then
              sub_srunoff_out(j,i) = sub_srunoff_out(j,i)*subfac
            end if
          end do
        end if
        if ( associated(sub_trunoff_out) ) then
          do concurrent ( j = jsg1:jsg2, i = isg1:isg2 )
            if ( sub_trunoff_out(j,i) < dmissval ) then
              sub_trunoff_out(j,i) = sub_trunoff_out(j,i)*subfac
            end if
          end do
        end if

        if ( associated(sub_u10m_out) .and. associated(sub_v10m_out) ) then
          if ( uvrotate ) then
            call uvrot(pjsg,sub_u10m_out,sub_v10m_out)
          end if
        end if
        call write_record_output_stream(sub_stream,alarm_out_sub%idate)
        if ( myid == italk ) &
          write(stdout,*) 'SUB variables written at ', rcmtimer%str( )

        !$acc kernels
        sub_ps_out(:,:) = d_zero
        if ( associated(sub_evp_out) ) sub_evp_out(:,:) = d_zero
        if ( associated(sub_scv_out) ) sub_scv_out(:,:) = d_zero
        if ( associated(sub_sena_out) ) sub_sena_out(:,:) = d_zero
        if ( associated(sub_srunoff_out) ) sub_srunoff_out(:,:) = d_zero
        if ( associated(sub_trunoff_out) ) sub_trunoff_out(:,:) = d_zero
        !$acc end kernels
        rnsrf_for_subfrq = d_zero
      end if
    end if

    if ( lak_stream > 0 ) then
      if ( ldolak ) then
        lakfac = d_one / rnsrf_for_lakfrq

        if ( idynamic == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = d_1000*(sfs%psa(j,i)+ptop)
          end do
        else if ( idynamic == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = atm0%ps(j,i) + ptop*d_1000 + &
                          atm1%pp(j,i,kz) / sfs%psa(j,i)
          end do
        else
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = sfs%psa(j,i)
          end do
        end if
        if ( associated(lak_tpr_out) ) then
          !$acc kernels
          lak_tpr_out(:,:) = lak_tpr_out(:,:)*lakfac
          !$acc end kernels
        end if
        if ( associated(lak_scv_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( mddom%ldmsk(j,i) > 0  ) then
              lak_scv_out(j,i) = lak_scv_out(j,i)*lakfac
            else
              lak_scv_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(lak_sena_out) ) then
          !$acc kernels
          lak_sena_out(:,:) = lak_sena_out(:,:)*lakfac
          !$acc end kernels
        end if
        if ( associated(lak_flw_out) ) then
          !$acc kernels
          lak_flw_out(:,:) = lak_flw_out(:,:)*lakfac
          !$acc end kernels
        end if
        if ( associated(lak_fsw_out) ) then
          !$acc kernels
          lak_fsw_out(:,:) = lak_fsw_out(:,:)*lakfac
          !$acc end kernels
        end if
        if ( associated(lak_fld_out) ) then
          !$acc kernels
          lak_fld_out(:,:) = lak_fld_out(:,:)*lakfac
          !$acc end kernels
        end if
        if ( associated(lak_sina_out) ) then
          !$acc kernels
          lak_sina_out(:,:) = lak_sina_out(:,:)*lakfac
          !$acc end kernels
        end if
        if ( associated(lak_evp_out) ) then
          !$acc kernels
          lak_evp_out(:,:) = max(lak_evp_out(:,:)*lakfac,0.0_rkx)
          !$acc end kernels
        end if

        call write_record_output_stream(lak_stream,alarm_out_lak%idate)
        if ( myid == italk ) &
          write(stdout,*) 'LAK variables written at ', rcmtimer%str( )

        !$acc kernels
        if ( associated(lak_tpr_out) )  lak_tpr_out(:,:) = d_zero
        if ( associated(lak_scv_out) )  lak_scv_out(:,:) = d_zero
        if ( associated(lak_sena_out) ) lak_sena_out(:,:) = d_zero
        if ( associated(lak_flw_out) )  lak_flw_out(:,:) = d_zero
        if ( associated(lak_fsw_out) )  lak_fsw_out(:,:) = d_zero
        if ( associated(lak_fld_out) )  lak_fld_out(:,:) = d_zero
        if ( associated(lak_sina_out) ) lak_sina_out(:,:) = d_zero
        if ( associated(lak_evp_out) )  lak_evp_out(:,:) = d_zero
        !$acc end kernels
        rnsrf_for_lakfrq = d_zero
      end if
    end if

    if ( opt_stream > 0 .and. rcmtimer%integrating( ) ) then
      if ( ldoopt ) then
        optfac = d_one / rnrad_for_optfrq
        if ( idynamic == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = d_1000*(sfs%psa(j,i)+ptop)
          end do
        else if ( idynamic == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = atm0%ps(j,i) + ptop*d_1000 + &
                          atm1%pp(j,i,kz)/sfs%psa(j,i)
          end do
        else
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = sfs%psa(j,i)
          end do
        end if
        if ( associated(opt_pp_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            opt_pp_out(j,i,k) = atm1%pp(j,i,k) / sfs%psa(j,i)
          end do
        end if
        if ( associated(opt_pai_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            opt_pai_out(j,i,k) = mo_atm%pai(j,i,k)
          end do
        end if
        if ( associated(opt_acstoarf_out) ) then
          !$acc kernels
          opt_acstoarf_out(:,:) = opt_acstoarf_out(:,:) * optfac
          !$acc end kernels
        end if
        if ( associated(opt_acstsrrf_out) ) then
          !$acc kernels
          opt_acstsrrf_out(:,:) = opt_acstsrrf_out(:,:) * optfac
          !$acc end kernels
        end if
        if ( associated(opt_acstalrf_out) ) then
          !$acc kernels
          opt_acstalrf_out(:,:) = opt_acstalrf_out(:,:) * optfac
          !$acc end kernels
        end if
        if ( associated(opt_acssrlrf_out) ) then
          !$acc kernels
          opt_acssrlrf_out(:,:) = opt_acssrlrf_out(:,:) * optfac
          !$acc end kernels
        end if
        if ( associated(opt_aastoarf_out) ) then
          !$acc kernels
          opt_aastoarf_out(:,:) = opt_aastoarf_out(:,:) * optfac
          !$acc end kernels
        end if
        if ( associated(opt_aastsrrf_out) ) then
          !$acc kernels
          opt_aastsrrf_out(:,:) = opt_aastsrrf_out(:,:) * optfac
          !$acc end kernels
        end if
        if ( associated(opt_aastalrf_out) ) then
          !$acc kernels
          opt_aastalrf_out(:,:) = opt_aastalrf_out(:,:) * optfac
          !$acc end kernels
        end if
        if ( associated(opt_aassrlrf_out) ) then
          !$acc kernels
          opt_aassrlrf_out(:,:) = opt_aassrlrf_out(:,:) * optfac
          !$acc end kernels
        end if

        call write_record_output_stream(opt_stream,alarm_out_opt%idate)
        if ( myid == italk ) &
          write(stdout,*) 'OPT variables written at ', rcmtimer%str( )
        !$acc kernels
        if ( associated(opt_acstoarf_out) ) opt_acstoarf_out(:,:) = d_zero
        if ( associated(opt_acstsrrf_out) ) opt_acstsrrf_out(:,:) = d_zero
        if ( associated(opt_acstalrf_out) ) opt_acstalrf_out(:,:) = d_zero
        if ( associated(opt_acssrlrf_out) ) opt_acssrlrf_out(:,:) = d_zero
        if ( associated(opt_aastoarf_out) ) opt_aastoarf_out(:,:) = d_zero
        if ( associated(opt_aastsrrf_out) ) opt_aastsrrf_out(:,:) = d_zero
        if ( associated(opt_aastalrf_out) ) opt_aastalrf_out(:,:) = d_zero
        if ( associated(opt_aassrlrf_out) ) opt_aassrlrf_out(:,:) = d_zero
        !$acc end kernels
        rnrad_for_optfrq = d_zero
      end if
    end if

    if ( che_stream > 0 ) then
      if ( ldoche ) then
        if ( idynamic == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = d_1000*(sfs%psa(j,i)+ptop)
          end do
        else if ( idynamic == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = atm0%ps(j,i) + ptop*d_1000 + &
                         atm1%pp(j,i,kz)/sfs%psa(j,i)
          end do
        else
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = sfs%psa(j,i)
          end do
        end if
        if ( associated(che_pp_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            che_pp_out(j,i,k) = atm1%pp(j,i,k) / sfs%psa(j,i)
          end do
        end if
        if ( associated(che_pai_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            che_pai_out(j,i,k) = mo_atm%pai(j,i,k)
          end do
        end if
        do itr = 1, ntr
          call fill_chem_outvars(itr)
          call write_record_output_stream(che_stream,alarm_out_che%idate,itr)
        end do
        if ( myid == italk ) then
          write(stdout,*) 'CHE variables written at ', rcmtimer%str( )
        end if
      end if
    end if

    if ( shf_stream > 0 ) then
      if ( ldoshf ) then
        if ( idynamic == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = d_1000*(sfs%psa(j,i)+ptop)
          end do
        else if ( idynamic == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = atm0%ps(j,i) + ptop*d_1000 + &
                atm1%pp(j,i,kz)/sfs%psa(j,i)
          end do
        else
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = sfs%psa(j,i)
          end do
        end if

        if ( associated(shf_pcpavg_out) ) then
          !$acc kernels
          shf_pcpavg_out(:,:) = shf_pcpavg_out(:,:) * dtsrf/3600.0_rkx
          !$acc end kernels
        end if
        if ( associated(shf_pcprcv_out) ) then
          !$acc kernels
          shf_pcprcv_out(:,:) = shf_pcprcv_out(:,:) * dtsrf/3600.0_rkx
          !$acc end kernels
        end if
        call write_record_output_stream(shf_stream,alarm_out_shf%idate)
        if ( myid == italk ) &
          write(stdout,*) 'SHF variables written at ', rcmtimer%str( )

        !$acc kernels
        if ( associated(shf_pcpavg_out) ) shf_pcpavg_out(:,:) = d_zero
        if ( associated(shf_pcpmax_out) ) shf_pcpmax_out(:,:) = d_zero
        if ( associated(shf_pcprcv_out) ) shf_pcprcv_out(:,:) = d_zero
        if ( associated(shf_twetb_out) ) shf_twetb_out(:,:) = d_zero
        !$acc end kernels
      end if
    end if

    if ( sts_stream > 0 ) then
      if ( ldosts ) then
        stsfac = d_one / rnsrf_for_day
        if ( idynamic == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = d_1000*(sfs%psa(j,i)+ptop)
          end do
        else if ( idynamic == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = atm0%ps(j,i) + ptop*d_1000 + &
                atm1%pp(j,i,kz)/sfs%psa(j,i)
          end do
        else
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = sfs%psa(j,i)
          end do
        end if
        if ( associated(sts_pcpavg_out) ) then
          !$acc kernels
          sts_pcpavg_out(:,:) = sts_pcpavg_out(:,:)*stsfac
          !$acc end kernels
        end if
        if ( associated(sts_t2avg_out) ) then
          !$acc kernels
          sts_t2avg_out(:,:,:) = sts_t2avg_out(:,:,:)*stsfac
          !$acc end kernels
        end if
        if ( associated(sts_psavg_out) ) then
          !$acc kernels
          sts_psavg_out(:,:) = sts_psavg_out(:,:)*stsfac
          !$acc end kernels
        end if
        if ( associated(sts_srunoff_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( mddom%ldmsk(j,i) == 1 ) then
              sts_srunoff_out(j,i) = sts_srunoff_out(j,i)*stsfac
            else
              sts_srunoff_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(sts_trunoff_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( mddom%ldmsk(j,i) == 1 ) then
              sts_trunoff_out(j,i) = sts_trunoff_out(j,i)*stsfac
            else
              sts_trunoff_out(j,i) = dmissval
            end if
          end do
        end if

        call write_record_output_stream(sts_stream,alarm_out_sts%idate)
        if ( myid == italk ) &
          write(stdout,*) 'STS variables written at ', rcmtimer%str( )

        !$acc kernels
        if ( associated(sts_pcpavg_out) )  sts_pcpavg_out(:,:)   = d_zero
        if ( associated(sts_t2avg_out) )   sts_t2avg_out(:,:,:)  = d_zero
        if ( associated(sts_psavg_out) )   sts_psavg_out(:,:)    = d_zero
        if ( associated(sts_tgmax_out) )   sts_tgmax_out(:,:)    = -1.e30_rkx
        if ( associated(sts_tgmin_out) )   sts_tgmin_out(:,:)    =  1.e30_rkx
        if ( associated(sts_wsgsmax_out) ) sts_wsgsmax_out(:,:)  = -1.e30_rkx
        if ( associated(sts_t2max_out) )   sts_t2max_out(:,:,:)  = -1.e30_rkx
        if ( associated(sts_t2min_out) )   sts_t2min_out(:,:,:)  =  1.e30_rkx
        if ( associated(sts_w10max_out) )  sts_w10max_out(:,:,:) = -1.e30_rkx
        if ( associated(sts_psmin_out) )   sts_psmin_out(:,:)    =  1.e30_rkx
        if ( associated(sts_pcpmax_out) )  sts_pcpmax_out(:,:)   = -1.e30_rkx
        if ( associated(sts_sund_out) )    sts_sund_out(:,:)     = d_zero
        if ( associated(sts_srunoff_out) ) sts_srunoff_out(:,:)  = d_zero
        if ( associated(sts_trunoff_out) ) sts_trunoff_out(:,:)  = d_zero
        !$acc end kernels
        rnsrf_for_day = d_zero
      end if
    end if

    if ( rad_stream > 0 ) then
      if ( ldorad ) then
        radfac = d_one / max(rnrad_for_radfrq,d_one)
        if ( idynamic == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = d_1000*(sfs%psa(j,i)+ptop)
          end do
        else if ( idynamic == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = atm0%ps(j,i) + ptop*d_1000 + &
                 atm1%pp(j,i,kz)/sfs%psa(j,i)
          end do
        else
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = sfs%psa(j,i)
          end do
        end if
        if ( associated(rad_pp_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            rad_pp_out(j,i,k) = atm1%pp(j,i,k)/ sfs%psa(j,i)
          end do
        end if
        if ( associated(rad_pai_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            rad_pai_out(j,i,k) = mo_atm%pai(j,i,k)
          end do
        end if
        ! Water vapour, condensed water (liquid and ice) and ice paths at
        ! the output time: grid cell means of the prognostic species.
        ! The layer air mass is divided by 1 + the total water mixing
        ! ratio to give the dry air mass the mixing ratios refer to.
        if ( associated(rad_totwv_out) .or. &
             associated(rad_totcl_out) .or. &
             associated(rad_totci_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            wv = d_zero
            wl = d_zero
            wi = d_zero
            do k = 1, kz
              rtot = d_zero
              do n = 1, iqlst
                if ( idynamic == 3 ) then
                  rtot = rtot + mo_atm%qx(j,i,k,n)
                else
                  rtot = rtot + atm1%qx(j,i,k,n)/sfs%psa(j,i)
                end if
              end do
              if ( idynamic == 3 ) then
                wmass = mo_atm%rho(j,i,k)*mo_atm%dz(j,i,k)/(d_one+rtot)
                wv = wv + wmass*mo_atm%qx(j,i,k,iqv)
                wl = wl + wmass*mo_atm%qx(j,i,k,iqc)
                wi = wi + wmass*mo_atm%qx(j,i,k,iqi)
              else
                wmass = d_1000*dsigma(k)*regrav/(d_one+rtot)
                wv = wv + wmass*atm1%qx(j,i,k,iqv)
                wl = wl + wmass*atm1%qx(j,i,k,iqc)
                wi = wi + wmass*atm1%qx(j,i,k,iqi)
              end if
            end do
            if ( associated(rad_totwv_out) ) rad_totwv_out(j,i) = wv
            if ( associated(rad_totcl_out) ) rad_totcl_out(j,i) = wl + wi
            if ( associated(rad_totci_out) ) rad_totci_out(j,i) = wi
          end do
        end if
        if ( associated(rad_higcl_out) ) then
          !$acc kernels
          rad_higcl_out(:,:) = max(min(rad_higcl_out(:,:) * &
                  radfac,d_one),d_zero) * d_100
          !$acc end kernels
        end if
        if ( associated(rad_midcl_out) ) then
          !$acc kernels
          rad_midcl_out(:,:) = max(min(rad_midcl_out(:,:) * &
                  radfac,d_one),d_zero) * d_100
          !$acc end kernels
        end if
        if ( associated(rad_lowcl_out) ) then
          !$acc kernels
          rad_lowcl_out(:,:) = max(min(rad_lowcl_out(:,:) * &
                  radfac,d_one),d_zero) * d_100
          !$acc end kernels
        end if
        ! Mean radiative fluxes over the output interval
        call mean_rad_out(rad_frsa_out,radfac)
        call mean_rad_out(rad_frla_out,radfac)
        call mean_rad_out(rad_clrst_out,radfac)
        call mean_rad_out(rad_clrss_out,radfac)
        call mean_rad_out(rad_clrlt_out,radfac)
        call mean_rad_out(rad_clrls_out,radfac)
        call mean_rad_out(rad_solin_out,radfac)
        call mean_rad_out(rad_solout_out,radfac)
        call mean_rad_out(rad_lwout_out,radfac)
        call mean_rad_out3(rad_cld_out,radfac)
        call mean_rad_out3(rad_clwp_out,radfac)
        call mean_rad_out3(rad_qrs_out,radfac)
        call mean_rad_out3(rad_qrl_out,radfac)
        call mean_rad_out3(rad_o3_out,radfac)
        ! COSP satellite simulator means over the output interval
        if ( icosp > 0 ) call cosp_output(smissval)
        call write_record_output_stream(rad_stream,alarm_out_rad%idate)
        if ( myid == italk ) &
          write(stdout,*) 'RAD variables written at ', rcmtimer%str( )
        call zero_rad_out(rad_frsa_out)
        call zero_rad_out(rad_frla_out)
        call zero_rad_out(rad_clrst_out)
        call zero_rad_out(rad_clrss_out)
        call zero_rad_out(rad_clrlt_out)
        call zero_rad_out(rad_clrls_out)
        call zero_rad_out(rad_solin_out)
        call zero_rad_out(rad_solout_out)
        call zero_rad_out(rad_lwout_out)
        call zero_rad_out3(rad_cld_out)
        call zero_rad_out3(rad_clwp_out)
        call zero_rad_out3(rad_qrs_out)
        call zero_rad_out3(rad_qrl_out)
        call zero_rad_out3(rad_o3_out)
        !$acc kernels
        if ( associated(rad_higcl_out) ) rad_higcl_out(:,:) = d_zero
        if ( associated(rad_midcl_out) ) rad_midcl_out(:,:) = d_zero
        if ( associated(rad_lowcl_out) ) rad_lowcl_out(:,:) = d_zero
        !$acc end kernels
        rnrad_for_radfrq = d_zero
      end if
    end if

    if ( slaboc_stream > 0 ) then
      if ( ldoslab ) then
        if ( idynamic == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = d_1000*(sfs%psa(j,i)+ptop)
          end do
        else if ( idynamic == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = atm0%ps(j,i) + ptop*d_1000 + &
                atm1%pp(j,i,kz)/sfs%psa(j,i)
          end do
        else
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            ps_out(j,i) = sfs%psa(j,i)
          end do
        end if
        call fill_slaboc_outvars
        call write_vars_slaboc_stream(slaboc_stream)
        if ( myid == italk ) then
          write(stdout,*) 'SOM variables written at ', rcmtimer%str( )
        end if
      end if
    end if

    if ( ifsave ) then
      if ( ldosav ) then
        if ( do_parallel_save ) then
          if ( idynamic == 3 ) then
            do concurrent ( j = jde1:jde2, i = ice1:ice2, k = 1:kz )
              atm_u_io(j,i,k) = mo_atm%u(j,i,k)
            end do
            do concurrent ( j = jce1:jce2, i = ide1:ide2, k = 1:kz )
              atm_v_io(j,i,k) = mo_atm%v(j,i,k)
            end do
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
              atm_t_io(j,i,k) = mo_atm%t(j,i,k)
              atm_pai_io(j,i,k) = mo_atm%pai(j,i,k)
              atm_dens_io(j,i,k) = mo_atm%dens(j,i,k)
            end do
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
              atm_w_io(j,i,k) = mo_atm%w(j,i,k)
            end do
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz, n = 1:nqx )
              atm_qx_io(j,i,k,n) = mo_atm%qx(j,i,k,n)
            end do
            if ( ibltyp == 2 ) then
              do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
                atm_tke_io(j,i,k) = mo_atm%tke(j,i,k)
              end do
            end if
            if ( icldfrac == 8 ) then
              do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
                atm_cfp_io(j,i,k) = mo_atm%cfp(j,i,k)
              end do
            end if
            if ( ichem == 1 ) then
              do concurrent ( j = jce1:jce2, i = ice1:ice2, &
                              k = 1:kz, n = 1:ntr )
                trac_io(j,i,k,n) = mo_atm%trac(j,i,k,n)
              end do
            end if
            do concurrent ( j = jce1:jce2, i = ice1:ice2 )
              ps_io(j,i) = sfs%psa(j,i)
            end do
          else
            do concurrent ( j = jde1:jde2, i = ide1:ide2, k = 1:kz )
              atm1_u_io(j,i,k) = atm1%u(j,i,k)
              atm1_v_io(j,i,k) = atm1%v(j,i,k)
              atm2_u_io(j,i,k) = atm2%u(j,i,k)
              atm2_v_io(j,i,k) = atm2%v(j,i,k)
            end do
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
              atm1_t_io(j,i,k) = atm1%t(j,i,k)
              atm2_t_io(j,i,k) = atm2%t(j,i,k)
            end do
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz, n = 1:nqx )
              atm1_qx_io(j,i,k,n) = atm1%qx(j,i,k,n)
              atm2_qx_io(j,i,k,n) = atm2%qx(j,i,k,n)
            end do
            if ( ibltyp == 2 ) then
              do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
                atm1_tke_io(j,i,k) = atm1%tke(j,i,k)
                atm2_tke_io(j,i,k) = atm2%tke(j,i,k)
              end do
            end if
            if ( ichem == 1 ) then
              do concurrent ( j = jce1:jce2, i = ice1:ice2, &
                      k = 1:kz, n = 1:ntr )
                chia_io(j,i,k,n) = atm1%chi(j,i,k,n)
                chib_io(j,i,k,n) = atm2%chi(j,i,k,n)
              end do
            end if
            do concurrent ( j = jce1:jce2, i = ice1:ice2 )
              psa_io(j,i) = sfs%psa(j,i)
              psb_io(j,i) = sfs%psb(j,i)
            end do
          end if
          if ( ibltyp == 2 ) then
            kpbl_io = kpbl
          end if
          if ( ibltyp == 4 ) then
            tke_pbl_io = atms%tkepbl
          end if
          if ( ibltyp == 5 ) then
            tke_pbl_io = atms%tkepbl
          end if
          if ( idynamic == 2 ) then
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
              atm1_pp_io(j,i,k) = atm1%pp(j,i,k)
              atm2_pp_io(j,i,k) = atm2%pp(j,i,k)
            end do
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
              atm1_w_io(j,i,k) = atm1%w(j,i,k)
              atm2_w_io(j,i,k) = atm2%w(j,i,k)
            end do
          end if
          hfx_io = sfs%hfx
          qfx_io = sfs%qfx
          tgbb_io = sfs%tgbb
          zo_io = sfs%zo
          if ( iocncpl == 1 .or. iwavcpl == 1 ) then
            dtrnof_io = sfs%dtrnof
          end if
          uvdrag_io = sfs%uvdrag
          ram_io = sfs%ram1
          rah_io = sfs%rah1
          br_io = sfs%br
          q2m_io = sfs%q2m
          u10m_io = sfs%u10m
          v10m_io = sfs%v10m
          w10m_io = sfs%w10m
          ustar_io = sfs%ustar
          heatrt_io = heatrt
          if ( iclimao3 == 0 ) then
            o3prof_io = o3prof
          end if
          zpbl_io = zpbl
          if ( any(icup == 4) ) then
            cbmf2d_io = cbmf2d
          end if
          if ( lcuforcing ) then
            cutpbl_io = cutpbl
            cuqpbl_io = cuqpbl
            cutdyn_io = cutdyn
            cuqdyn_io = cuqdyn
          end if
          if ( any(icup == 6) .or. any(icup == 5) ) then
            cu_avg_ww_io = avg_ww
          end if
          if ( irrtm == 0 ) then
            absemin_io = absemin
          end if
          sw_io = lms%sw
#ifdef CLM45
          if ( ichem == 1 ) then
            tsoi_io = tsoi
            swvol_io = sw_vol
          end if
#else
          gwet_io = lms%gwet
          ldew_io = lms%ldew
          taf_io = lms%taf
#endif
#ifdef ECLM
          if ( ichem == 1 ) then
            tsoi_io = tsoi
            swvol_io = sw_vol
          end if
#endif
          tgrd_io = lms%tgrd
          tgbrd_io = lms%tgbrd
          tlef_io = lms%tlef
          sncv_io = lms%sncv
          sfice_io = lms%sfice
          if ( iseaice == 1 .or. lakemod == 1 ) then
            snwm_io = lms%snwm
          end if
          snag_io = lms%snag
          emisv_io = lms%emisv
          um10_io = lms%um10
          swdiralb_io = lms%swdiralb
          swdifalb_io = lms%swdifalb
          lwdiralb_io = lms%lwdiralb
          lwdifalb_io = lms%lwdifalb
          do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
            ldmsk1_io(n,j,i) = mdsub%ldmsk(n,j,i)
          end do
          if ( ioasiscpl == 1 ) then
            solvs_io = solvs
            solvsd_io = solvsd
            solvl_io = solvl
            solvld_io = solvld
            flw_io = flw
            flwd_io = flwd
            fsw_io = fsw
            sinc_io = sinc
          end if
          ldmsk_io = mddom%ldmsk
          if ( lakemod == 1 ) then
            eta_io = lms%eta
            hi_io = lms%hi
            tlak_io = lms%tlake
          end if
          if ( idcsst == 1 ) then
            tskin_io = lms%tskin
            deltas_io = lms%deltas
            tdeltas_io = lms%tdeltas
          end if
          if ( idynamic == 1 ) then
            do concurrent ( j = jce1:jce2, i = ice1:ice2, n = 1:nsplit )
              dstor_io(j,i,n) = dstor(j,i,n)
              hstor_io(j,i,n) = hstor(j,i,n)
            end do
          end if
          if ( ichem == 1 ) then
            rainout_io = rainout
            washout_io = washout
            remdrd_io = remdrd
            ssw2da_io = ssw2da
#if defined(CLM45) || defined(ECLM)
            duflux_io = dustflx_clm
            voflux_io = voc_em_clm
#else
            svegfrac2d_io = svegfrac2d
#endif
            sfracb2d_io = sfracb2d
            sfracs2d_io = sfracs2d
            sxlai2d_io = sxlai2d
            cra_io = cra
            if ( iaerosol == 1 .and. iindirect == 2 ) then
              ccn_io = ccn
            end if
            if ( ichdrdepo == 2 ) then
              drydepv_io = drydepv
              if ( ibltyp == 2 ) then
                chifxuw_io = chifxuw
              end if
            end if
#ifdef CLM45
            wetdepflx_io = wetdepflx
            drydepflx_io = drydepflx
#endif
          end if
          if ( islab_ocean == 1 .and. do_restore_sst ) then
            qflux_restore_sst_io = qflux_restore_sst
          end if
        else
          if ( idynamic == 3 ) then
            call grid_collect(mo_atm%u,atm_u_io,jde1,jde2,ice1,ice2,1,kz)
            call grid_collect(mo_atm%v,atm_v_io,jce1,jce2,ide1,ide2,1,kz)
            call grid_collect(mo_atm%w,atm_w_io,jce1,jce2,ice1,ice2,1,kzp1)
            call grid_collect(mo_atm%t,atm_t_io,jce1,jce2,ice1,ice2,1,kz)
            call grid_collect(mo_atm%pai,atm_pai_io,jce1,jce2,ice1,ice2,1,kz)
            call grid_collect(mo_atm%dens,atm_dens_io, &
                              jce1,jce2,ice1,ice2,1,kz)
            call grid_collect(mo_atm%qx,atm_qx_io, &
                              jce1,jce2,ice1,ice2,1,kz,1,nqx)
            if ( ibltyp == 2 ) then
              call grid_collect(mo_atm%tke,atm_tke_io, &
                                jce1,jce2,ice1,ice2,1,kzp1)
            end if
            if ( icldfrac == 8 ) then
              call grid_collect(mo_atm%cfp,atm_cfp_io, &
                                jce1,jce2,ice1,ice2,1,kz)
            end if
            if ( ichem == 1 ) then
              call grid_collect(mo_atm%trac,trac_io, &
                                jce1,jce2,ice1,ice2,1,kz,1,ntr)
            end if
            call grid_collect(sfs%psa,ps_io,jce1,jce2,ice1,ice2)
          else
            call grid_collect(atm1%u,atm1_u_io,jde1,jde2,ide1,ide2,1,kz)
            call grid_collect(atm1%v,atm1_v_io,jde1,jde2,ide1,ide2,1,kz)
            call grid_collect(atm1%t,atm1_t_io,jce1,jce2,ice1,ice2,1,kz)
            call grid_collect(atm1%qx,atm1_qx_io,jce1,jce2,ice1,ice2,1,kz,1,nqx)
            call grid_collect(atm2%u,atm2_u_io,jde1,jde2,ide1,ide2,1,kz)
            call grid_collect(atm2%v,atm2_v_io,jde1,jde2,ide1,ide2,1,kz)
            call grid_collect(atm2%t,atm2_t_io,jce1,jce2,ice1,ice2,1,kz)
            call grid_collect(atm2%qx,atm2_qx_io,jce1,jce2,ice1,ice2,1,kz,1,nqx)
            if ( ibltyp == 2 ) then
              call grid_collect(atm1%tke,atm1_tke_io,jce1,jce2,ice1,ice2,1,kzp1)
              call grid_collect(atm2%tke,atm2_tke_io,jce1,jce2,ice1,ice2,1,kzp1)
            end if
            if ( ichem == 1 ) then
              call grid_collect(atm1%chi,chia_io,jce1,jce2,ice1,ice2,1,kz,1,ntr)
              call grid_collect(atm2%chi,chib_io,jce1,jce2,ice1,ice2,1,kz,1,ntr)
            end if
            call grid_collect(sfs%psa,psa_io,jce1,jce2,ice1,ice2)
            call grid_collect(sfs%psb,psb_io,jce1,jce2,ice1,ice2)
          end if
          if ( ibltyp == 2 ) then
            call grid_collect(kpbl,kpbl_io,jci1,jci2,ici1,ici2)
          end if
          if ( ibltyp == 4 ) then
            call grid_collect(atms%tkepbl,tke_pbl_io,jci1,jci2,ici1,ici2,1,kz)
          end if
          if ( ibltyp == 5 ) then
            call grid_collect(atms%tkepbl,tke_pbl_io,jci1,jci2,ici1,ici2,1,kz)
          end if
          if ( idynamic == 2 ) then
            call grid_collect(atm1%pp,atm1_pp_io,jce1,jce2,ice1,ice2,1,kz)
            call grid_collect(atm2%pp,atm2_pp_io,jce1,jce2,ice1,ice2,1,kz)
            call grid_collect(atm1%w,atm1_w_io,jce1,jce2,ice1,ice2,1,kzp1)
            call grid_collect(atm2%w,atm2_w_io,jce1,jce2,ice1,ice2,1,kzp1)
          end if
          call grid_collect(sfs%hfx,hfx_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%qfx,qfx_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%tgbb,tgbb_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%zo,zo_io,jci1,jci2,ici1,ici2)
          if ( iocncpl == 1 .or. iwavcpl == 1 ) then
            call grid_collect(sfs%dtrnof,dtrnof_io,jci1,jci2,ici1,ici2)
          end if
          call grid_collect(sfs%uvdrag,uvdrag_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%ram1,ram_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%rah1,rah_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%br,br_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%q2m,q2m_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%u10m,u10m_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%v10m,v10m_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%w10m,w10m_io,jci1,jci2,ici1,ici2)
          call grid_collect(sfs%ustar,ustar_io,jci1,jci2,ici1,ici2)
          call grid_collect(heatrt,heatrt_io,jci1,jci2,ici1,ici2,1,kz)
          if ( iclimao3 == 0 ) then
            call grid_collect(o3prof,o3prof_io,jci1,jci2,ici1,ici2,1,kzp1)
          end if
          call grid_collect(zpbl,zpbl_io,jci1,jci2,ici1,ici2)
          if ( any(icup == 4) ) then
            call grid_collect(cbmf2d,cbmf2d_io,jci1,jci2,ici1,ici2)
          end if
          if ( lcuforcing ) then
            call grid_collect(cutpbl,cutpbl_io,jci1,jci2,ici1,ici2,1,kz)
            call grid_collect(cuqpbl,cuqpbl_io,jci1,jci2,ici1,ici2,1,kz)
            call grid_collect(cutdyn,cutdyn_io,jci1,jci2,ici1,ici2,1,kz)
            call grid_collect(cuqdyn,cuqdyn_io,jci1,jci2,ici1,ici2,1,kz)
          end if
          if ( any(icup == 6) .or. any(icup == 5) ) then
            call grid_collect(avg_ww,cu_avg_ww_io,jci1,jci2,ici1,ici2,1,kz)
          end if
          if ( irrtm == 0 ) then
            call grid_collect(absemin,absemin_io, &
                              jci1,jci2,ici1,ici2,1,10*kz+3)
          end if
          call subgrid_collect(lms%sw,sw_io,jci1,jci2,ici1,ici2, &
                               1,num_soil_layers)
#ifdef CLM45
          if ( ichem == 1 ) then
            call grid_collect(tsoi,tsoi_io,jci1,jci2,ici1,ici2, &
                              1,num_soil_layers)
            call grid_collect(sw_vol,swvol_io,jci1,jci2,ici1,ici2, &
                              1,num_soil_layers)
          end if
#else
          call subgrid_collect(lms%gwet,gwet_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%ldew,ldew_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%taf,taf_io,jci1,jci2,ici1,ici2)
#endif
#ifdef ECLM
          if ( ichem == 1 ) then
            call grid_collect(tsoi,tsoi_io,jci1,jci2,ici1,ici2, &
                              1,oasis_nlevsoi)
            call grid_collect(sw_vol,swvol_io,jci1,jci2,ici1,ici2, &
                              1,oasis_nlevsoi)
          end if
#endif
          call subgrid_collect(lms%tgrd,tgrd_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%tgbrd,tgbrd_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%tlef,tlef_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%sncv,sncv_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%sfice,sfice_io,jci1,jci2,ici1,ici2)
          if ( iseaice == 1 .or. lakemod == 1 ) then
            call subgrid_collect(lms%snwm,snwm_io,jci1,jci2,ici1,ici2)
          end if
          call subgrid_collect(lms%snag,snag_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%emisv,emisv_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%um10,um10_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%swdiralb,swdiralb_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%swdifalb,swdifalb_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%lwdiralb,lwdiralb_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(lms%lwdifalb,lwdifalb_io,jci1,jci2,ici1,ici2)
          call subgrid_collect(mdsub%ldmsk,ldmsk1_io,jci1,jci2,ici1,ici2)
          if ( ioasiscpl == 1 ) then
            call grid_collect(solvs,solvs_io,jci1,jci2,ici1,ici2)
            call grid_collect(solvsd,solvsd_io,jci1,jci2,ici1,ici2)
            call grid_collect(solvl,solvl_io,jci1,jci2,ici1,ici2)
            call grid_collect(solvld,solvld_io,jci1,jci2,ici1,ici2)
            call grid_collect(flw,flw_io,jci1,jci2,ici1,ici2)
            call grid_collect(flwd,flwd_io,jci1,jci2,ici1,ici2)
            call grid_collect(fsw,fsw_io,jci1,jci2,ici1,ici2)
            call grid_collect(sinc,sinc_io,jci1,jci2,ici1,ici2)
          end if
          call grid_collect(mddom%ldmsk,ldmsk_io,jci1,jci2,ici1,ici2)
          if ( lakemod == 1 ) then
            call subgrid_collect(lms%eta,eta_io,jci1,jci2,ici1,ici2)
            call subgrid_collect(lms%hi,hi_io,jci1,jci2,ici1,ici2)
            call subgrid_collect(lms%tlake,tlak_io,jci1,jci2,ici1,ici2,1,ndpmax)
          end if
          if ( idcsst == 1 ) then
            call subgrid_collect(lms%tskin,tskin_io,jci1,jci2,ici1,ici2)
            call subgrid_collect(lms%deltas,deltas_io,jci1,jci2,ici1,ici2)
            call subgrid_collect(lms%tdeltas,tdeltas_io,jci1,jci2,ici1,ici2)
          end if
          if ( idynamic == 1 ) then
            call grid_collect(dstor,dstor_io,jde1,jde2,ide1,ide2,1,nsplit)
            call grid_collect(hstor,hstor_io,jde1,jde2,ide1,ide2,1,nsplit)
          end if
          if ( ichem == 1 ) then
            call grid_collect(rainout,rainout_io,jci1,jci2,ici1,ici2,1,kz,1,ntr)
            call grid_collect(washout,washout_io,jci1,jci2,ici1,ici2,1,kz,1,ntr)
            call grid_collect(remdrd,remdrd_io,jci1,jci2,ici1,ici2,1,ntr)
            call grid_collect(ssw2da,ssw2da_io,jci1,jci2,ici1,ici2)
#if defined(CLM45) || defined(ECLM)
            call grid_collect(dustflx_clm,duflux_io,jci1,jci2,ici1,ici2,1,4)
            call grid_collect(voc_em_clm,voflux_io,jci1,jci2,ici1,ici2,1,ntr)
#else
            call grid_collect(svegfrac2d,svegfrac2d_io,jci1,jci2,ici1,ici2)
#endif
            call grid_collect(sfracb2d,sfracb2d_io,jci1,jci2,ici1,ici2)
            call grid_collect(sfracs2d,sfracs2d_io,jci1,jci2,ici1,ici2)
            call grid_collect(sxlai2d,sxlai2d_io,jci1,jci2,ici1,ici2)
            call grid_collect(cra,cra_io,jci1,jci2,ici1,ici2)
            if ( iaerosol == 1 .and. iindirect == 2 ) then
              call grid_collect(ccn,ccn_io,jci1,jci2,ici1,ici2,1,kz)
            end if
            if ( ichdrdepo == 2 ) then
              call grid_collect(drydepv,drydepv_io, &
                                jci1,jci2,ici1,ici2,1,ntr)
              if ( ibltyp == 2 ) then
                call grid_collect(chifxuw,chifxuw_io, &
                                  jci1,jci2,ici1,ici2,1,ntr)
              end if
            end if
#ifdef CLM45
            call grid_collect(wetdepflx,wetdepflx_io, &
                              jci1,jci2,ici1,ici2,1,ntr)
            call grid_collect(drydepflx,drydepflx_io, &
                              jci1,jci2,ici1,ici2,1,ntr)
#endif
          end if
          if ( islab_ocean == 1 .and. do_restore_sst ) then
            call grid_collect(qflux_restore_sst,qflux_restore_sst_io, &
                              jci1,jci2,ici1,ici2,1,12)
          end if
        end if

        call lock_output_streams_netcdf()
        if ( iocncpl == 1 .or. iwavcpl == 1 ) then
          ! At the end of the day the accumulated runoff goes to the river
          ! model and is reset in RCM_Put, which comes after this save:
          ! after a restart the accumulation must start from zero.
          if ( alarm_day%act( ) .and. associated(dtrnof_io) ) then
            dtrnof_io = d_zero
          end if
        end if
        call write_savefile(rcmtimer%idate)
        call unlock_output_streams_netcdf()

      end if
    end if

    if ( associated(alarm_out_nwf) ) then
      if ( lnewf ) then
        call newoutfiles(rcmtimer%idate)
        call checktime(myid,trim(dirout)//pthsep//trim(prestr)// &
                       trim(domname)//'.'//tochar10(lastout),'period')
        lastout = rcmtimer%idate
      end if
    else
      if ( lfdomonth(rcmtimer%idate) .and. lmidnight(rcmtimer%idate) ) then
        if ( .not. lstartup .and. rcmtimer%idate /= idate2 ) then
          call newoutfiles(rcmtimer%idate)
          call checktime(myid,trim(dirout)//pthsep//trim(prestr)// &
                         trim(domname)//'.'//tochar10(lastout),'month')
          lastout = rcmtimer%idate
        end if
      end if
    end if

    !@acc call nvtxEndRange
#ifdef DEBUG
    call time_end(subroutine_name,idindx)
#endif
    if ( lasync_batch ) call end_output_streams_async_batch()

    contains

#include <saturation.inc>

  end subroutine output

  subroutine vertint(f3,p3,ps,f2,plev)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(in) :: f3
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(in) :: p3
    real(rkx), pointer, contiguous, dimension(:,:), intent(in) :: ps
    real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: f2
    real(rkx), intent(in) :: plev
    integer(ik4) :: i, j, ik
    real(rkx), dimension(kz) :: p1
    real(rkx) :: blw, tlw, tp, s1, s2, s3

    do i = ici1, ici2
      do j = jci1, jci2
        p1 = p3(j,i,:)
        ik = findlev(p1,plev)
        if ( ik < 1 ) then
          ! higher than top
          f2(j,i) = f3(j,i,1)
        else if ( ik > kz-1 ) then
          ! lower than bottom
          f2(j,i) = f3(j,i,kz)
        else
          ! in between two levels
          tp = p3(j,i,1)
          s1 = (plev-tp)/ps(j,i)
          s2 = (p3(j,i,ik)-tp)/ps(j,i)
          s3 = (p3(j,i,ik+1)-tp)/ps(j,i)
          blw = log(s1/s2)/log(s3/s2)
          tlw = d_one - blw
          f2(j,i) = f3(j,i,ik+1)*blw + f3(j,i,ik)*tlw
        end if
      end do
    end do

    contains

    integer(ik4) function findlev(p,plev) result(kk)
      implicit none
      real(rkx), dimension(kz), intent(in) :: p
      real(rkx), intent(in) :: plev
      integer(ik4) :: k
      kk = 0
      if ( plev >= p1(1) ) then
        do k = 1, kz
          if ( p(k) > plev ) exit
          kk = k
        end do
      end if
    end function findlev

  end subroutine vertint
  !
  ! Change U and V from map values (X,Y) to true (N,E)
  !
  subroutine uvrot2d(pj,u,v)
    implicit none
    type(regcm_projection), intent(in) :: pj
    real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: u, v
    call pj%wind2_antirotate(u,v)
  end subroutine uvrot2d

  !
  ! Change U and V from map values (X,Y) to true (N,E)
  !
  subroutine uvrot3d(pj,u,v)
    implicit none
    type(regcm_projection), intent(in) :: pj
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(inout) :: u, v
    call pj%wind_antirotate(u,v)
  end subroutine uvrot3d

  ! Rotation coefficients of a grid of nlon x nlat points spaced ds,
  ! centred as the model grid: the model grid (nsub = 1) or its subgrid
  ! with nsub points per cell and direction
  subroutine alpharot_compute(pj,ds,nlon,nlat,nsub)
    implicit none
    type(regcm_projection), intent(inout) :: pj
    real(rkx), intent(in) :: ds
    integer(ik4), intent(in) :: nlon, nlat, nsub
    type(anyprojparams) :: pjpara
    if ( debug_level > 3 ) then
      if ( myid == italk ) then
        write(stdout,*) 'Computing rotation coefficients'
      end if
    end if
    pjpara%pcode = iproj
    pjpara%ds = ds
    pjpara%clat = clat
    pjpara%clon = clon
    pjpara%plat = plat
    pjpara%plon = plon
    pjpara%trlat1 = truelatl
    pjpara%trlat2 = truelath
    pjpara%nlon = nlon
    pjpara%nlat = nlat
    pjpara%nsub = nsub
    pjpara%rotparam = .true.
    pjpara%staggerx = .false.
    pjpara%staggery = .false.
    call pj%initialize(pjpara)
    if ( debug_level > 3 ) then
      if ( myid == italk ) then
        write(stdout,*) 'Done'
      end if
    end if
  end subroutine alpharot_compute

  subroutine wstagtox(w,wx)
    implicit none
    real(rkx), intent(in), dimension(:,:,:), pointer, contiguous :: w
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: wx
    integer(ik4) :: i, j, k

    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 2:kzm1 )
      wx(j,i,k) = 0.5625_rkx * (w(j,i,k+1)+w(j,i,k)) - &
                  0.0625_rkx * (w(j,i,k+2)+w(j,i,k-1))
    end do
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      wx(j,i,1)  = d_half * (w(j,i,2)+w(j,i,1))
      wx(j,i,kz) = d_half * (w(j,i,kzp1)+w(j,i,kz))
    end do
  end subroutine wstagtox

  subroutine windcompute(pj,u,v,h)
    implicit none
    type(regcm_projection), intent(in) :: pj
    real(rkx), dimension(:,:,:), pointer, contiguous, intent(inout) :: u, v
    real(rkx), intent(in) :: h
    real(rkx) :: cell, zz, zz1, ww, tv
    integer(ik4) :: i, j, k
    if ( associated(u) .and. associated(v) ) then
      if ( idynamic /= 3 ) then
        ! The interpolation to cross points uses the j+1 and i+1 dot points
        call exchange(atm1%u,1,jde1,jde2,ide1,ide2,1,kz)
        call exchange(atm1%v,1,jde1,jde2,ide1,ide2,1,kz)
      end if
      if ( idynamic == 3 ) then
        do i = ici1, ici2
          do j = jci1, jci2
            zz = mo_atm%zeta(j,i,kz)
            if ( zz > h ) then
              u(j,i,1) = mo_atm%ux(j,i,kz)
              v(j,i,1) = mo_atm%vx(j,i,kz)
            else
              vloop1: &
              do k = kz-1, 1, -1
                zz1 = mo_atm%zeta(j,i,k)
                if ( zz1 > h ) then
                  ww = (h-zz)/(zz1-zz)
                  u(j,i,1) = ww*mo_atm%ux(j,i,k)+(d_one-ww)*mo_atm%ux(j,i,k+1)
                  v(j,i,1) = ww*mo_atm%vx(j,i,k)+(d_one-ww)*mo_atm%vx(j,i,k+1)
                  exit vloop1
                end if
                zz = zz1
              end do vloop1
            end if
          end do
        end do
      else if ( idynamic == 2 ) then
        do i = ici1, ici2
          do j = jci1, jci2
            zz = atm0%z(j,i,kz)
            if ( zz > h ) then
              u(j,i,1) = (d_rfour*(atm1%u(j,i,kz)+atm1%u(j+1,i,kz) + &
                              atm1%u(j,i+1,kz)+atm1%u(j+1,i+1,kz)) / &
                              sfs%psa(j,i))
              v(j,i,1) = (d_rfour*(atm1%v(j,i,kz)+atm1%v(j+1,i,kz) + &
                              atm1%v(j,i+1,kz)+atm1%v(j+1,i+1,kz)) / &
                              sfs%psa(j,i))
            else
              vloop2: &
              do k = kz-1, 1, -1
                zz1 = atm0%z(j,i,k)
                if ( zz1 > h ) then
                  ww = (h-zz)/(zz1-zz)
                  u(j,i,1) = ww * &
                           (d_rfour*(atm1%u(j,i,k)+atm1%u(j+1,i,k) + &
                                     atm1%u(j,i+1,k)+atm1%u(j+1,i+1,k)) / &
                                     sfs%psa(j,i)) + &
                        (d_one - ww) * &
                           (d_rfour*(atm1%u(j,i,k+1)+atm1%u(j+1,i,k+1) + &
                                     atm1%u(j,i+1,k+1)+atm1%u(j+1,i+1,k+1)) / &
                                     sfs%psa(j,i))
                  v(j,i,1) = ww * &
                           (d_rfour*(atm1%v(j,i,k)+atm1%v(j+1,i,k) + &
                                     atm1%v(j,i+1,k)+atm1%v(j+1,i+1,k)) / &
                                     sfs%psa(j,i)) + &
                        (d_one - ww) * &
                           (d_rfour*(atm1%v(j,i,k+1)+atm1%v(j+1,i,k+1) + &
                                     atm1%v(j,i+1,k+1)+atm1%v(j+1,i+1,k+1)) / &
                                     sfs%psa(j,i))
                  exit vloop2
                end if
                zz = zz1
              end do vloop2
            end if
          end do
        end do
      else
        do i = ici1, ici2
          do j = jci1, jci2
            cell = ptop / sfs%psa(j,i)
            tv = atm1%t(j,i,kz)/sfs%psa(j,i) * &
                            (d_one + ep1*atm1%qx(j,i,kz,iqv)/sfs%psa(j,i))
            zz = rovg * tv * log((sigma(kzp1)+cell)/(sigma(kz)+cell))
            if ( zz > h ) then
              u(j,i,1) = (d_rfour*(atm1%u(j,i,kz)+atm1%u(j+1,i,kz) + &
                              atm1%u(j,i+1,kz)+atm1%u(j+1,i+1,kz)) / &
                              sfs%psa(j,i))
              v(j,i,1) = (d_rfour*(atm1%v(j,i,kz)+atm1%v(j+1,i,kz) + &
                              atm1%v(j,i+1,kz)+atm1%v(j+1,i+1,kz)) / &
                              sfs%psa(j,i))
            else
              vloop3: &
              do k = kz-1, 1, -1
                tv = atm1%t(j,i,k)/sfs%psa(j,i) * &
                            (d_one + ep1*atm1%qx(j,i,k,iqv)/sfs%psa(j,i))
                zz1 = zz + rovg*tv*log((sigma(k+1)+cell)/(sigma(k)+cell))
                if ( zz1 > h ) then
                  ww = (h-zz)/(zz1-zz)
                  u(j,i,1) = ww * &
                           (d_rfour*(atm1%u(j,i,k)+atm1%u(j+1,i,k) + &
                                     atm1%u(j,i+1,k)+atm1%u(j+1,i+1,k)) / &
                                     sfs%psa(j,i)) + &
                        (d_one - ww) * &
                           (d_rfour*(atm1%u(j,i,k+1)+atm1%u(j+1,i,k+1) + &
                                     atm1%u(j,i+1,k+1)+atm1%u(j+1,i+1,k+1)) / &
                                     sfs%psa(j,i))
                  v(j,i,1) = ww * &
                           (d_rfour*(atm1%v(j,i,k)+atm1%v(j+1,i,k) + &
                                     atm1%v(j,i+1,k)+atm1%v(j+1,i+1,k)) / &
                                     sfs%psa(j,i)) + &
                        (d_one - ww) * &
                           (d_rfour*(atm1%v(j,i,k+1)+atm1%v(j+1,i,k+1) + &
                                     atm1%v(j,i+1,k+1)+atm1%v(j+1,i+1,k+1)) / &
                                     sfs%psa(j,i))
                  exit vloop3
                end if
                zz = zz1
              end do vloop3
            end if
          end do
        end do
      end if
      if ( uvrotate ) then
        call uvrot(pj,u,v)
      end if
    end if
  end subroutine windcompute

  subroutine vinterz(v,vv,h)
    implicit none
    real(rkx), dimension(:,:,:), pointer, contiguous, intent(in) :: v
    real(rkx), dimension(:,:,:), pointer, contiguous, intent(inout) :: vv
    real(rkx), intent(in) :: h
    real(rkx) :: cell, zz, zz1, ww, tv
    integer(ik4) :: i, j, k
    if ( associated(vv) ) then
      if ( idynamic == 3 ) then
        do i = ici1, ici2
          do j = jci1, jci2
            zz = mo_atm%zeta(j,i,kz)
            if ( zz > h ) then
              vv(j,i,1) = v(j,i,kz)
            else
              vloop1: &
              do k = kz-1, 1, -1
                zz1 = mo_atm%zeta(j,i,k)
                if ( zz1 > h ) then
                  ww = (h-zz)/(zz1-zz)
                  vv(j,i,1) = ww*v(j,i,k)+(d_one-ww)*v(j,i,k+1)
                  exit vloop1
                end if
                zz = zz1
              end do vloop1
            end if
          end do
        end do
      else if ( idynamic == 2 ) then
        do i = ici1, ici2
          do j = jci1, jci2
            zz = atm0%z(j,i,kz)
            if ( zz > h ) then
              vv(j,i,1) = v(j,i,kz)/sfs%psa(j,i)
            else
              vloop2: &
              do k = kz-1, 1, -1
                zz1 = atm0%z(j,i,k)
                if ( zz1 > h ) then
                  ww = (h-zz)/(zz1-zz)
                  vv(j,i,1) = (ww*v(j,i,k)+(d_one-ww)*v(j,i,k+1))/sfs%psa(j,i)
                  exit vloop2
                end if
                zz = zz1
              end do vloop2
            end if
          end do
        end do
      else
        do i = ici1, ici2
          do j = jci1, jci2
            cell = ptop / sfs%psa(j,i)
            tv = atm1%t(j,i,kz)/sfs%psa(j,i) * &
                            (d_one + ep1*atm1%qx(j,i,kz,iqv)/sfs%psa(j,i))
            zz = rovg * tv * log((sigma(kzp1)+cell)/(sigma(kz)+cell))
            if ( zz > h ) then
              vv(j,i,1) = v(j,i,kz)/sfs%psa(j,i)
            else
              vloop3: &
              do k = kz-1, 1, -1
                tv = atm1%t(j,i,k)/sfs%psa(j,i) * &
                            (d_one + ep1*atm1%qx(j,i,k,iqv)/sfs%psa(j,i))
                zz1 = zz + rovg*tv*log((sigma(k+1)+cell)/(sigma(k)+cell))
                if ( zz1 > h ) then
                  ww = (h-zz)/(zz1-zz)
                  vv(j,i,1) = (ww*v(j,i,k)+(d_one-ww)*v(j,i,k+1))/sfs%psa(j,i)
                  exit vloop3
                end if
                zz = zz1
              end do vloop3
            end if
          end do
        end do
      end if
    end if
  end subroutine vinterz

  !
  ! Mean of a RAD output field accumulated over the output interval
  !
  subroutine mean_rad_out(f,fac)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: f
    real(rkx), intent(in) :: fac
    if ( associated(f) ) then
      !$acc kernels
      f(:,:) = f(:,:) * fac
      !$acc end kernels
    end if
  end subroutine mean_rad_out

  subroutine zero_rad_out(f)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:), intent(inout) :: f
    if ( associated(f) ) then
      !$acc kernels
      f(:,:) = d_zero
      !$acc end kernels
    end if
  end subroutine zero_rad_out

  subroutine mean_rad_out3(f,fac)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(inout) :: f
    real(rkx), intent(in) :: fac
    if ( associated(f) ) then
      !$acc kernels
      f(:,:,:) = f(:,:,:) * fac
      !$acc end kernels
    end if
  end subroutine mean_rad_out3

  subroutine zero_rad_out3(f)
    implicit none
    real(rkx), pointer, contiguous, dimension(:,:,:), intent(inout) :: f
    if ( associated(f) ) then
      !$acc kernels
      f(:,:,:) = d_zero
      !$acc end kernels
    end if
  end subroutine zero_rad_out3

end module mod_output

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
