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

module mod_params

  use mod_runparams, only : adyndif, ak, alarm_day, alarm_hour, &
    alarm_in_bdy, alarm_out_atm, alarm_out_che, alarm_out_lak, alarm_out_nwf, &
    alarm_out_opt, alarm_out_rad, alarm_out_sav, alarm_out_shf, &
    alarm_out_srf, alarm_out_sts, alarm_out_sub, allocate_mod_runparams, &
    alphae, atwo, auto_rate_kessl, &
    base_state_ts0, bdydate1, betae, bk, budget_compute, carb_aging_control, &
    ccm_h2otab, lcuforcing, icldrei, iccmswcld, &
    chechgact, chemsimtype, chtrname, ckh, cldinhom, cldinhom_ice, clfrcv, &
    coef_ccn, coeffr, coeffs, cpldt, cu, cu_cfmax, czero, damp, detrpen_lnd, &
    detrpen_ocn, diaghf, diaghfs, diffu_hgtf, do_parallel_netcdf_in, &
    do_parallel_netcdf_out, do_parallel_save, do_qflux_adj, do_restore_sst, &
    doing_restart, dsigma, dt, dt2, dtabem, dtau, dtbdys, dtcb, dtche, dtcum, &
    dtmax, dtrad, dtsec, dtsplit, dtsq, dtsrf, dx, dx16, dx2, dx4, dx8, dxsq, &
    elcrit_lnd, elcrit_lnd_max, elcrit_lnd_min, elcrit_ocn, entp, entrdd, &
    entrpen_lnd, entrpen_ocn, entshalp, epmax_lnd, epmax_lnd_max, &
    epmax_lnd_min, epmax_ocn, fixedsolarval, gas_tweak_factors, &
    ghg_year_const, gnu1, gnu2, grell_c0_lnd, grell_c0_ocn, grell_c0_shal, &
    grell_capmax, grell_closure, grell_clwdet, grell_clwdet_shal, &
    grell_edtmax, grell_edtmin, grell_entr, grell_entr_shal, grell_evfact, &
    grell_shallow, grell_tcrit, hsigma, &
    iaerosol, iautoconv, ibltyp, iboudy, iceflglw, iceflgsw, icetriggert, &
    ichbion, ichcumtra, ichdiag, ichdrdepo, ichdustemd, ichdustparam, &
    ichebdy, ichecold, ichem, ichjphcld, ichlinox, ichremcvc, ichremlsc, &
    ichsolver, ichsursrc, icld, icldfrac, iclimaaer, iclimao3, &
    iconvcf, icopcpl, icosp, icup, icup_lnd, icup_ocn, idate0, idate1, &
    idate2, idcsst, idiag, idif, idiffu, idirect, iemiss, ifixsolar, ifrayd, &
    ifrest, ifslaboc, ifupr, igaschem, iindirect, iisoropia, imcica, inflglw, &
    inflgsw, intbdy, intsom, ioasiscpl, iocncpl, iocnflux, ioxclim, ipgf, &
    ipptls, iqc, iqfrst, iqh, iqlst, iqmsl, iqs, irceideal, irng, irrtm, &
    iseaice, islab_ocean, isladvec, ismoke, isnowdark, isocean, isolconst, &
    istochastic, itweak, itweak_greenhouse_gases, itweak_solar_irradiance, &
    itweak_sst, itweak_temperature, iwavcpl, iwhitecap, izengrough, &
    k2_const, kf_convrate, kf_dpp, kf_entrate, kf_max_dtcape, kf_rad_max, &
    kf_rad_min, kf_rhtrig, kf_trigger, kf_radlcl, kf_cldrad, kf_cldwfac, &
    kfac_deep, &
    kfac_shal, lakemod, larcticcorr, lconst2050, lepcld, liqflglw, liqflgsw, &
    lmfcapebl, lmfdd, lmfdudv, lmfmid, lmfpen, lmfscv, lmfsmooth, lmftrac, &
    lmfuvdis, lmfwstar, lmoistn2, lsctop, lstand, lsync, minorig, &
    mo_dzita, moloch_do_test_1, moloch_do_test_2, &
    namelistfile, nbin, nhbet, nhxkd, nqx, nradfo, nsplit, nuk, &
    q_rel_extrema, qcon, rad_sigma, radclimpath, rcapqadv, &
    rayalpha0, rayhd, rayndamp, rayzd, rcldiff, rcldiffp, rcmtimer, rcovpmin, &
    rdeptoff, rovlliqice, &
    rcpec_lnd, rcpec_ocn, rcrit, rcuc_lnd, rcuc_ocn, rdstemfac, rdt, rdx, &
    rdxsq, rh0land, rh0oce, rhebc_lnd, rhebc_ocn, ricr_lnd, &
    ricr_ocn, rkconv, rocemfac, rpecons, rprc_lnd, rprc_ocn, rrtm_extend, &
    rstbl, rtaufac, scenario, sigd, sigd_max, sigd_min, sigma, sigs, &
    sigs_max, sigs_min, skconv, solar_tweak, sst_restore_timescale, &
    sst_tweak, stability_enhance, stats, syncro_che, syncro_cpl, syncro_cum, &
    syncro_dbg, syncro_emi, syncro_rad, syncro_radfor, syncro_rep, &
    syncro_srf, t_extrema, temp_tend_maxval, temperature_tweak, tlcrit, twt, &
    uoffc, upstream_mode, ustarmax, uvrotate, wind_tend_maxval, &
    year_offset, zhnew_fac, zita, zitah, zomax
#if defined(CLM45) || defined(ECLM)
  use mod_runparams, only : rcm_megan_enabled
#endif
  use mod_mppparam, only : bcast, exchange, exchange_bt, exchange_lr, &
    exchange_lrbt, iocpu, italk, ma, maxall, psc2psd
  use mod_mpmessage, only : fatal
  use mod_constants, only : cpd, cvd, d_100, d_1000, d_four, d_half, d_one, &
    d_rfour, d_two, d_zero, degrad, earthrad, egrav, eomeg2, mathpi, raddeg, &
    regrav, rgas, rkx, secpd, secph, secpm
  use mod_stdio, only : stderr, stdout
  use mod_date, only : i8wcal, rcm_time_interval, tochar, tohours, uhrs, &
    umnt, assignment(=), operator(+), operator(-), operator(/=), operator(<), &
    operator(<=), operator(==), operator(>), operator(>=)
#ifdef DEBUG
  use mod_service, only : dbgslen, time_begin, time_end
#endif
  use mod_cu_interface, only : allocate_cumulus, init_cumulus
  use mod_lm_interface, only : allocate_surface_model, dtbat, &
    init_surface_model
  use mod_atm_interface, only : allocate_mod_atm_interface, &
    allocate_v2dbound, allocate_v3dbound, atm0, ba_cr, ba_dt, ba_ud, ba_vd, &
    cross, dot, dpsdxm, dpsdym, dub, dvb, flw, fsw, mddom, mdsub, mo_atm, &
    setup_boundaries, sfs, xpaib, xppb, xpsb, xqb, xtb, xtsb, xwwb
  use mod_che_interface, only : allocate_mod_che_bdyco, &
    allocate_mod_che_bionit, allocate_mod_che_common, allocate_mod_che_dust, &
    allocate_mod_che_mppio, chem_config, init_chem, setup_che_bdycon
  use mod_rad_interface, only : aerclima_nbin, aerclima_ntr, &
    allocate_radiation, init_radiation, set_scenario
  use mod_pbl_interface, only : allocate_pblscheme, init_pblscheme, ricr
#ifdef CLM45
#endif
  use mod_micro_interface, only : allocate_micro, init_micro, rh0
  use mod_split, only : allocate_mod_split
  use mod_slice, only : init_slice
  use mod_bdycod, only : allocate_mod_bdycon, setup_bdycon
  use mod_ncio, only : read_domain_info, read_subdomain_info
  use mod_tendency, only : allocate_mod_tend
  use mod_ncout, only : atm_vars_off, atm_vars_only, che_vars_off, &
    che_vars_only, enable_atm_vars, enable_che_vars, enable_lak_vars, &
    enable_opt_vars, enable_rad_vars, enable_shf_vars, enable_srf_vars, &
    enable_sts_vars, enable_sub_vars, lak_vars_off, lak_vars_only, &
    opt_vars_off, opt_vars_only, rad_vars_off, rad_vars_only, shf_vars_off, &
    shf_vars_only, srf_vars_off, srf_vars_only, sts_vars_off, sts_vars_only, &
    sub_vars_off, sub_vars_only, varname_len
  use mod_advection, only : init_advection
  use mod_sladvection, only : init_sladvection
  use mod_diffusion, only : allocate_mod_diffusion
  use mod_savefile, only : allocate_mod_savefile
  use mod_slabocean, only : allocate_mod_slabocean, init_slabocean
  use mod_sldepparam, only : allocate_mod_sldepparam, atmfrq, &
    base_state_pressure, bdy_dm, bdy_nm, bdy_use_lehmann, chemfrq, clat, &
    clon, cmip6_experiment, dattyp, dbgfrq, debug_level, dirglob, dirout, &
    dirter, domname, ds, globidate1, globidate2, high_nudge, i_band, i_crm, &
    ibdyfrq, ical, ice1, ice2, ici1, ici2, ide1, ide2, idi1, idi2, idynamic, &
    ifatm, ifchem, ifcordex, iflak, ifopt, ifrad, ifsave, ifshf, ifsrf, &
    ifsts, ifsub, ik4, ik8, iproj, iy, iyp, jce1, jce2, jci1, jci2, jde1, &
    jde2, jdi1, jdi2, jx, jxp, kz, kzp1, lakfrq, logp_lrate, low_nudge, &
    medium_nudge, mo_a0, mo_h, mo_lcap, mo_nadv, mo_nsound, mo_ztop, &
    myid, ncfilter, ncfilter_params, nnsg, nsg, nspgd, nspgx, ntr, optfrq, &
    outnwf, plat, plon, prestr, ptop, radfrq, savfrq, srffrq, ssttyp, subfrq, &
    truelath, truelatl, xcone
  use mod_sound, only : allocate_mod_sound
  use mod_timer, only : rcm_alarm, rcm_syncro, rcm_timer, operator(/)
  use mod_zita, only : md_ak, md_bk, md_fmz, md_zeta, model_zitaf, &
    model_zitah, sigmazita
  use mod_moloch, only : allocate_moloch
  use mod_scheme_names, only : scheme_code, scheme_name, unknown_scheme
#ifdef OASIS
  use mod_oasis_interface
#endif

  implicit none

  private

  real(rkx), parameter :: mindt = 1.0_rkx

  public :: param

  contains
  !
  ! This subroutine defines the various model parameters.
  !
  subroutine param
    implicit none
    real(rkx) :: mo_c1, mo_c2, dl, minfrq
    integer(ik4) :: iretval
    integer(ik4) :: i, j, k, ns
    integer(ik8) :: mdate0, mdate1, mdate2
    ! Names of the physics schemes (mod_scheme_names), the integer codes
    ! ibltyp, icup_lnd, icup_ocn, ipptls, icldfrac, irrtm of the model
    character(len=16) :: pbl_scheme, cumulus_land, cumulus_ocean, &
      microphysics, cloud_fraction, radiation_scheme
    integer(ik4) :: hspan, ipunit
    integer(ik4) :: n, len_path
    character(len=32) :: appdat
    type(rcm_time_interval) :: bdif
#ifdef DEBUG
    character(len=dbgslen) :: subroutine_name = 'param'
    integer(ik4), save :: idindx = 0
#endif
    !
    ! namelist:
    !
    namelist /restartparam/ ifrest, mdate0, mdate1, mdate2

    namelist /timeparam/ dtrad, dtsrf, dtcum, dtche, dtabem, dt

    namelist /outparam/ prestr, ifsave, ifatm, ifrad, ifsrf, ifsub, &
      iflak, ifshf, ifsts, ifchem, ifopt, outnwf, savfrq, atmfrq,   &
      srffrq, subfrq, lakfrq, radfrq, chemfrq ,optfrq, dirout,      &
      uvrotate, enable_atm_vars, enable_srf_vars, enable_rad_vars,  &
      enable_sub_vars, enable_sts_vars, enable_lak_vars,            &
      enable_opt_vars, enable_che_vars, enable_shf_vars,            &
      atm_vars_off, atm_vars_only, shf_vars_off, shf_vars_only,     &
      srf_vars_off, srf_vars_only, sts_vars_off, sts_vars_only,     &
      sub_vars_off, sub_vars_only, lak_vars_off, lak_vars_only,     &
      rad_vars_off, rad_vars_only, opt_vars_off, opt_vars_only,     &
      che_vars_off, che_vars_only,                                  &
      lsync, idiag, icosp, ifcordex, chechgact, diaghfs, diaghf,    &
      do_parallel_netcdf_in, do_parallel_netcdf_out

    namelist /physicsparam/ pbl_scheme, iboudy, isladvec, iqmsl,    &
      cumulus_land, cumulus_ocean, lcuforcing, ipgf, iemiss, lakemod, &
      microphysics, idiffu,                                         &
      iocnflux, iocncpl, iwavcpl, icopcpl, izengrough,              &
      ichem, scenario, idcsst, iwhitecap, iseaice,                  &
      cloud_fraction, radiation_scheme, ccm_h2otab,                 &
      iclimao3,                                                     &
      iclimaaer, isolconst, &
      islab_ocean, itweak, temp_tend_maxval,            &
      wind_tend_maxval, ghg_year_const, ifixsolar, fixedsolarval,  &
      irceideal, year_offset, radclimpath, ioasiscpl, lconst2050

    namelist /dynparam/ gnu1, gnu2, diffu_hgtf, ckh, adyndif, &
      upstream_mode, uoffc, stability_enhance, t_extrema,     &
      q_rel_extrema

    namelist /hydroparam/ nsplit, lstand

    namelist /nonhydroparam/ ifupr, nhbet, nhxkd,    &
      ifrayd, rayndamp, rayalpha0, rayhd

    namelist /rrtmparam/ inflgsw, iceflgsw, liqflgsw, inflglw,    &
      iceflglw, liqflglw, icld, irng, imcica, nradfo, rrtm_extend

    namelist /cldparam/ rh0oce, rh0land,  &
      kfac_shal, kfac_deep, k2_const, &
      iconvcf, larcticcorr, cldinhom, cldinhom_ice, rcrit, &
      coef_ccn, icldrei, iccmswcld

    namelist /microparam/ stats, budget_compute, &
      iautoconv, auto_rate_kessl, rkconv, skconv,        &
      rcovpmin, rpecons, rcldiff, rcldiffp, rdeptoff, rovlliqice

    namelist /grellparam/ grell_closure, grell_shallow, grell_clwdet, &
      grell_c0_ocn, grell_c0_lnd, grell_entr, grell_edtmin, grell_edtmax, &
      grell_capmax, grell_evfact, grell_tcrit, grell_c0_shal,             &
      grell_clwdet_shal, grell_entr_shal

    namelist /emanparam/ minorig, elcrit_ocn, elcrit_lnd, tlcrit, &
      entp, sigd, sigs, coeffr, coeffs, cu,                       &
      betae, dtmax, alphae, damp, epmax_ocn, epmax_lnd,           &
      istochastic

    namelist /emanstochastic/ epmax_lnd_min, epmax_lnd_max, &
      elcrit_lnd_min, elcrit_lnd_max, sigs_min, sigs_max,   &
      sigd_min, sigd_max

    namelist /tiedtkeparam/ entrdd, entrpen_lnd, entrpen_ocn, &
      detrpen_lnd, detrpen_ocn, entshalp, rcuc_lnd, rcuc_ocn, &
      rcpec_lnd, rcpec_ocn, rhebc_lnd, rhebc_ocn, rprc_ocn, rprc_lnd, &
      lmfpen, lmfmid, lmfdd, lepcld, lmfdudv, &
      lmfscv, lmfuvdis, lmftrac, lmfsmooth, lmfwstar, lmfcapebl, &
      rtaufac, rcapqadv

    namelist /kfparam/ kf_entrate, kf_dpp, kf_max_dtcape, &
      kf_convrate, kf_trigger, kf_rhtrig, kf_rad_min,  &
      kf_rad_max, kf_radlcl, kf_cldrad, kf_cldwfac, istochastic

    namelist /kfstochastic/ rad_sigma

    namelist /chemparam/ chemsimtype, ichremlsc, ichremcvc, ichdrdepo, &
      ichcumtra, ichsolver, idirect, iindirect, ichdustemd,            &
      ichdiag, ichsursrc, ichebdy, rdstemfac, ichjphcld, ichbion,      &
      ismoke, rocemfac, ichlinox, isnowdark, ichdustparam, ichecold,   &
      carb_aging_control

    namelist /uwparam/ atwo, rstbl, czero, nuk

    namelist /holtslagparam/ ricr_ocn, ricr_lnd, zhnew_fac, &
      lmoistn2, lsctop

    namelist /cplparam/ cpldt, zomax, ustarmax

#ifdef OASIS
    namelist /oasisparam/ l_write_grids, write_restart_option, &
                          oasis_sync_lag
    namelist /oasisparam/ &
      l_cpl_im_sst,  l_cpl_im_wz0,  l_cpl_im_wust, l_cpl_ex_u10m, &
      l_cpl_ex_v10m, l_cpl_ex_wspd, l_cpl_ex_wdir, l_cpl_ex_t2m,  &
      l_cpl_ex_q2m,  l_cpl_ex_slp,  l_cpl_ex_taux, l_cpl_ex_tauy, &
      l_cpl_ex_z0,   l_cpl_ex_ustr, l_cpl_ex_evap, l_cpl_ex_prec, &
      l_cpl_ex_nuwa, l_cpl_ex_ulhf, l_cpl_ex_ushf, l_cpl_ex_uwlw, &
      l_cpl_ex_dwlw, l_cpl_ex_nulw, l_cpl_ex_uwsw, l_cpl_ex_dwsw, &
      l_cpl_ex_ndsw, l_cpl_ex_rhoa
!     l_cpl_im_sit, l_cpl_ex_t10m, l_cpl_ex_q10m
#ifdef ECLM
    namelist /oasisparam/ &
      l_cpl_ex_tatm,    l_cpl_ex_uatm,    l_cpl_ex_vatm,    &
      l_cpl_ex_qatm,    l_cpl_ex_hgt,     l_cpl_ex_patm,    &
      l_cpl_ex_dwrlwf,  l_cpl_ex_swdir,   l_cpl_ex_swdif,   &
      l_cpl_ex_snow,    l_cpl_ex_rainf,   l_cpl_im_tgbb,    &
      l_cpl_im_t2m,     l_cpl_im_q2m,     l_cpl_im_u10m,    &
      l_cpl_im_sent,    l_cpl_im_evpr,    l_cpl_im_ram1,    &
      l_cpl_im_rah1,    l_cpl_im_tauy,    l_cpl_im_taux,    &
      l_cpl_im_sncv,    l_cpl_im_wt,      l_cpl_im_zo,      &
      l_cpl_im_tlef,    l_cpl_im_albei,   l_cpl_im_albed,   &
      l_cpl_im_flxvoc,  l_cpl_im_flxdst,  l_cpl_im_fluxch4, &
      l_cpl_im_ddvel,   l_cpl_im_tlai,    l_cpl_im_roff,    &
      l_cpl_im_srfroff, l_cpl_im_tsoi,    l_cpl_im_snwmelt, &
      l_cpl_im_h2ovol,  l_cpl_im_h2oliq,  l_cpl_im_h2oice,  &
      l_cpl_im_h2o10cm, l_cpl_im_tgrd,    l_cpl_im_albei_2, &
      l_cpl_im_albed_2, l_cpl_im_ustar,   l_cpl_im_br,      &
      l_cpl_im_hfso,    oasis_nlevsoi,    oasis_nddvel,     &
      oasis_megan_cmp
#endif
    ! OASIS field +++
#endif

    namelist /slabocparam/ do_qflux_adj, do_restore_sst, &
      sst_restore_timescale

    namelist /tweakparam/ itweak_temperature, itweak_solar_irradiance, &
             itweak_sst, itweak_greenhouse_gases, temperature_tweak,   &
             sst_tweak, solar_tweak, gas_tweak_factors

#ifdef DEBUG
    call time_begin(subroutine_name,idindx)
#endif
    !
    ! default values for all the options:
    !     (can be overwritten by namelist input).
    !
    ! restartparam ;
    !
    ifrest = .false.     ! Restart?:  t=true; f=false
    idate0 = 1900010100  ! Start date of the initial simulation
    idate1 = 1900010100  ! Start date of this simulation
    idate2 = 1900010100  ! End Date this simulation
    !
    ! timeparam ;
    !
    dt = 100.0_rkx  ! time step in seconds
    dtrad = 0.0_rkx ! time interval in min solar rad caluclated
    dtsrf = 0.0_rkx ! time interval at which bats is called (secs)
    dtcum = 0.0_rkx ! time interval at which cumulus is called (secs)
    dtabem = 0.0_rkx ! time interval absorption-emission calculated (hours)
    dtche = 900.0_rkx ! time interval at which bats is called (secs)
    !
    ! outparam ;
    !
    prestr = ''
    ifcordex = .false.
    ifsave = .true.
    ifatm  = .true.
    ifrad  = .true.
    ifsrf  = .true.
    ifsts  = .true.
    ifshf  = .false.
    ifsub  = .false.
    iflak  = .false.
    ifopt  = .false.
    ifchem = .false.
    outnwf  = 0.0_rkx ! Frequency in days to open new files.
    savfrq  = 0.0_rkx ! time interval for disposing sav output (days)
    atmfrq  = 6.0_rkx ! time interval for disposing atm output (hrs)
    radfrq  = 6.0_rkx ! time interval for disposing rad output (hrs)
    srffrq  = 3.0_rkx ! time interval for disposing srf output (hrs)
    lakfrq  = 6.0_rkx ! time interval for disposing lake output (hrs)
    subfrq  = 6.0_rkx ! time interval for disposing lake output (hrs)
    chemfrq = 6.0_rkx ! time interval for disposing chem output (hrs)
    optfrq =  6.0_rkx ! time interval for disposing opt output (hrs)
    enable_atm_vars(:) = .true.
    enable_srf_vars(:) = .true.
    enable_sts_vars(:) = .true.
    enable_sub_vars(:) = .true.
    enable_lak_vars(:) = .true.
    enable_rad_vars(:) = .true.
    enable_opt_vars(:) = .true.
    enable_che_vars(:) = .true.
    enable_shf_vars(:) = .true.
    dirout = './output'
    lsync = .true.
    uvrotate = .false.
    do_parallel_netcdf_in = .false.
    do_parallel_netcdf_out = .false.
    chechgact = .false.
    diaghfs = -1
    diaghf = -1.0_rkx
    idiag = 0
    icosp = 0
    !
    ! physicsparam ;
    !
    iboudy = 5
    pbl_scheme = 'holtslag'
    isladvec = 0
    iqmsl = 1
    cumulus_land = 'emanuel'
    cumulus_ocean = 'emanuel'
    lcuforcing = .true.
    microphysics = 'noto'
    idiffu = 1
    ipgf = 0
    iemiss = 0
    iocnflux = 1
    izengrough = 1
    iocncpl = 0
    iwavcpl = 0
    icopcpl = 0
    ioasiscpl = 0
    lakemod = 0
    ichem = 0
    scenario = 'RCP4.5'
    ghg_year_const = 1950
    lconst2050 = .false.
    idcsst = 0
    iwhitecap = 0
    iseaice = 0
#ifdef RCEMIP
    cloud_fraction = 'digital'
#else
    cloud_fraction = 'sundqvist'
#endif
    radiation_scheme = 'ccm'
    ccm_h2otab = .true.
    islab_ocean = 0
    iclimao3 = 1
    iclimaaer = 4
    radclimpath = 'OPPMONTH'
    isolconst = 0
    year_offset = 0
    ifixsolar = 0
    fixedsolarval = 343.0_rkx
    irceideal = 0
    temp_tend_maxval = 5.0_rkx*(dt/secpm)
    wind_tend_maxval = 5.0_rkx*(dt/secpm)
    !
    ! Hydrostatic param ;
    !
    nsplit = 2
    lstand = .true.
    !
    ! Non hydrostatic param ;
    !
    ifupr = 1
    nhbet = 0.4_rkx   ! Arakawa beta (MM5 manual, Sec. 2.5.1)
    nhxkd = 0.1_rkx
    ifrayd = 0
    rayndamp = 5
    rayalpha0 = 1.0_rkx/86400.0_rkx
    rayhd = 10000.0_rkx
    !
    ! Rrtm radiation param ;
    !
    inflgsw  = 2
    iceflgsw = 3
    liqflgsw = 1
    inflglw  = 2
    iceflglw = 3
    liqflglw = 1
    icld  = 1
    imcica = 1
    irng = 0
    nradfo = 4
    rrtm_extend = .true.
    !
    ! Subexparam ;
    ! From Pal et al, 2000
    !
    !
    ! Cloud fraction control algorithm
    !
    rh0land   = 0.85_rkx   ! Relative humidity threshold for land at surface
    rh0oce    = 0.80_rkx   ! Relative humidity threshold for ocean at surface
    k2_const  = 500.0_rkx  ! K2 CF factor relation with updraft mass flux
    kfac_shal = 0.035_rkx  ! Conv. cf factor in relation with updraft mass flux
    kfac_deep = 0.07_rkx   ! Conv. cf factor in relation with updraft mass flux
    iconvcf   = 0          ! Conv. cf formula: 0 log of mfu, 1 Xu-Krueger
    larcticcorr = .true.   ! Vavrus and Waliser Arctic cloud correction
    cldinhom  = 0.4_rkx    ! Factor on the in-cloud water seen by radiation
    cldinhom_ice = -1.0_rkx ! Same for the ice part, < 0 : by scheme
    icldrei   = -1         ! Ice radius: 0 Sun 2001, 1 WRF, 2 Sun no lat
    iccmswcld = 0          ! CCM SW partial cloud: 0 default, 1 CCM3.6.6
    rcrit     = 13.5_rkx   ! Mean critical radius
    coef_ccn  = 2.5e+20_rkx ! Coefficient determined by assuming a lognormal PMD
    !
    ! microparam ;
    ! From original Nogerotto settings
    !
    stats = .false.
    budget_compute = .false. ! Verify enthalpy and moisture conservation
               ! 0 => No scheme
               ! 1 => Tompkins
               ! 2 => Lohmann and Karcher
               ! 3 => Gierens
    iautoconv = 2 !  Choose the autoconversion paramaterization
                  ! => 1 Kessler (1969)
                  ! => 2 Sundqvist
    auto_rate_kessl = 1.e-3_rkx
    rkconv = 0.5e-4_rkx ! 1.0/20000.0
    skconv = 1.0e-3_rkx
    rcldiff = 1.0e-6_rkx
    rcldiffp = 6.0e-5_rkx
    rdeptoff = 5.0_rkx
    rovlliqice = 0.65_rkx
    rcovpmin = 0.1_rkx
    rpecons = 5.547e-5_rkx
    !
    ! grellparam ;
    ! Grell-Freitas-Li scheme, WRF 4.8.1
    !
    grell_closure = 0        ! Deep closure: 0 ensemble mean of the 16
    grell_shallow = .true.   ! Grell-Freitas-Li shallow convection
    grell_clwdet = 0.02_rkx  ! Condensate detrainment / mass detrainment
    grell_c0_ocn = 0.004_rkx ! Autoconversion rate (1/m), ocean
    grell_c0_lnd = 0.002_rkx ! Autoconversion rate (1/m), land
    grell_entr = 7.0e-5_rkx  ! Updraft entrainment rate (1/m)
    grell_edtmin = 0.1_rkx   ! Min downdraft/updraft base mass flux
    grell_edtmax = 1.0_rkx   ! Max downdraft/updraft base mass flux
    grell_capmax = 75.0_rkx  ! Max capping inversion depth (hPa)
    grell_evfact = 0.25_rkx  ! Rain evaporation factor
    grell_tcrit = 258.0_rkx  ! Detrained condensate is ice below (K)
    grell_c0_shal = 0.001_rkx      ! Shallow autoconversion rate (1/m)
    grell_clwdet_shal = 0.001_rkx  ! Shallow condensate detrainment
    grell_entr_shal = 1.0e-3_rkx   ! Shallow entrainment rate (1/m)
    !
    ! emanparam ;
    ! From Kerry Emanuel convect 4.3c original code
    !
    minorig = 1
    elcrit_ocn = 0.0011_rkx ! Autoconversion threshold water content (gm/gm)
    elcrit_lnd = 0.0011_rkx ! Autoconversion threshold water content (gm/gm)
    tlcrit = -55.0_rkx    ! Below tlcrit auto-conversion threshold is zero
    entp = 0.50_rkx       ! Coefficient of mixing in the entrainment formulation
    sigd = 0.05_rkx       ! Fractional area covered by unsaturated dndraft
    sigs = 0.12_rkx       ! Fraction of precipitation falling outside of cloud
    coeffr = 1.0_rkx      ! Coefficient governing the rate of rain evaporation
    coeffs = 0.8_rkx      ! Coefficient governing the rate of snow evaporation
    cu = 0.7_rkx          ! Coefficient governing convective momentum transport
    betae = 10.0_rkx      ! Controls downdraft velocity scale
    dtmax = 0.90_rkx    ! Max negative parcel temperature perturbation below LFC
    alphae = 0.01_rkx   ! Controls the approach rate to quasi-equilibrium
    damp = 0.1_rkx      ! Controls the approach rate to quasi-equilibrium
    epmax_ocn = 0.999_rkx ! Maximum precipitation efficiency over land
    epmax_lnd = 0.999_rkx ! Maximum precipitation efficiency over ocean
    !
    ! tiedtkeparam ;
    ! Taken from MPI Echam settings
    !
    entrpen_lnd  = 0.5e-3_rkx   ! Entrainment rate for penetrative convection
    entrpen_ocn  = 0.5e-3_rkx   ! Entrainment rate for penetrative convection
    detrpen_lnd = 0.75e-4_rkx   ! Detrainment rate for penetrative convection
    detrpen_ocn = 0.75e-4_rkx   ! Detrainment rate for penetrative convection
    entrdd  = 3.0e-4_rkx   ! Entrainment rate for cumulus downdrafts
    entshalp = 2.0_rkx      ! shallow entrainment factor for entrpen
    rcuc_lnd = 0.05_rkx     ! Convective cloud cover for rain evporation
    rcuc_ocn = 0.05_rkx     ! Convective cloud cover for rain evporation
    rcpec_lnd = 5.55e-5_rkx ! Coefficient for rain evaporation below cloud
    rcpec_ocn = 5.55e-5_rkx ! Coefficient for rain evaporation below cloud
    rhebc_lnd = 0.8_rkx     ! Critical relative humidity below
                            ! cloud at which evaporation starts for land
    rhebc_ocn = 0.8_rkx     ! Critical relative humidity below
                            ! cloud at which evaporation starts for ocean
    rprc_lnd = 1.4e-3_rkx   ! coefficient for conversion from cloud water
    rprc_ocn = 1.4e-3_rkx   ! coefficient for conversion from cloud water
    lmfpen    = .true.  ! penetrative conv is switched on
    lmfmid    = .true.  ! midlevel conv is switched on
    lmfdd     = .true.  ! cumulus downdraft is switched on
    lepcld    = .true.  ! prognostic cloud scheme is on
    lmfdudv   = .true.  ! cumulus friction is switched on
    lmfscv    = .true.  ! shallow convection is switched on
    lmfuvdis  = .true.  ! use kinetic energy dissipation
    lmftrac   = .true.  ! chemical tracer transport is on
    lmfsmooth = .false. ! smoot of mass fluxes for tracers
    lmfwstar  = .false. ! Grant w* closure for shallow conv
    lmfcapebl = .true.  ! Boundary layer CAPE in deep closure
    rtaufac = 4.0_rkx      ! Factor on the deep CAPE closure time scale
    rcapqadv = 0.8_rkx     ! Moisture convergence weight in deep closure
    !
    ! kfparam ;
    ! Taken from WRF KFeta parametrization
    !
    kf_entrate = 0.03_rkx    ! Kain Fritsch entrainment rate
    kf_convrate = 0.03_rkx   ! Kain Fritsch condensate to rain conversion rate
    kf_dpp = 150.0_rkx    ! Starting height of downdraft above updraft (mb)
                          ! scheme, or value for PBL schemes without TKE
    kf_max_dtcape = 3600.0_rkx ! Consumption time of CAPE high limit
    kf_trigger = 3        ! 1 Kain (2004), 3 plus RH perturbation
    kf_rhtrig = 0.75_rkx  ! LCL relative humidity of the trigger perturbation
    kf_rad_min = 1000.0_rkx ! Updraft radius (m), lower limit
    kf_rad_max = 4000.0_rkx ! Updraft radius (m), upper limit
    kf_radlcl = .true.      ! Updraft radius from the LCL height
    kf_cldrad = .true.      ! Multiscale KF convective cloud for radiation
    ! Fraction of updraft condensate in the cloud: not tuned, 1 gives
    ! IWP several times MODIS, smaller values weaken SW CRE
    kf_cldwfac = 1.0_rkx
    rad_sigma = 0.0_rkx ! Deterministic
    !
    ! uwparam ;
    ! Original settings from Travis O'Brian
    !
    atwo  = 10.0_rkx
    rstbl = 1.5_rkx
    czero = 5.869_rkx
    nuk   = 5.0_rkx
    !
    ! holtslagparam ;
    ! Settings from C. Torma
    !
    ricr_ocn = 0.275_rkx
    ricr_lnd = 0.250_rkx
    zhnew_fac = 0.25_rkx
    lmoistn2 = .true.
    lsctop = .false.
    !
    ! slabocparam ;
    !
    sst_restore_timescale = 5.0_rkx !days
    do_restore_sst = .true.
    do_qflux_adj = .false.
    !
    ! tweakparam ;
    !
    itweak = 0
    itweak_sst = 0
    itweak_temperature = 0
    itweak_solar_irradiance = 0
    itweak_greenhouse_gases = 0
    sst_tweak = 0.0_rkx
    temperature_tweak = 0.0_rkx
    solar_tweak = 0.0_rkx
    gas_tweak_factors(:) = 1.0_rkx
    !
    ! chemparam ; ( 0 = none, 1 = activated)
    !
    ichsolver = 1     ! enable chem solver
    ismoke = 0        ! consider emissions from fires (smoke tracer)
    ichremlsc = 1     ! tracer removal by large scale clouds
    ichremcvc = 1     ! tracer removal by convective clouds
    ichdrdepo = 1     ! tracer dry deposition
    ichcumtra = 1     ! tracer convective transport
    ichdustemd = 1    ! dust emission distribution (1 = alfaro, 2 =kok)
    ichdustparam = 1  ! read dust emission scheme surface parameters
    ichjphcld = 1     ! impact of cloud aod on photolysis coef
    ichecold = 0      ! chemistry cold start (restart without chem data in SAV)
    idirect = 0       ! tracer direct effect
#ifdef CLM45
    isnowdark = 1     ! Snow darkening by CARB/DUST
#else
    isnowdark = 0     ! Snow darkening by CARB/DUST
#endif
    iindirect = 0
    ichdiag = 0       ! chem tend outputs
    ichsursrc = 1
    ichebdy = 1
    ichlinox = 1
    rdstemfac = d_one
    ichbion = 0
    rocemfac = 1.33_rkx
    carb_aging_control = .false.

    ntr = 0
    nbin = 0
    igaschem = 0
    iaerosol = 0
    iisoropia = 0
    ioxclim = 0

    !
    ! cplparam ;
    !
    cpldt = 21600.0_rkx  ! coupling time step in seconds (seconds)
    zomax = 0.02_rkx     ! maximum allowed surface roughness from wave comp.
    ustarmax = 2.0_rkx   ! maximum allowed friction velocity from wave comp.

#ifdef OASIS
    !
    ! oasisparam ;
    !
    write_restart_option = 0
    l_write_grids = .false.
    oasis_sync_lag = 0
    l_cpl_im_sst  = .false.
!    l_cpl_im_sit  = .false.
    l_cpl_im_wz0  = .false.
    l_cpl_im_wust = .false.
    l_cpl_ex_u10m = .false.
    l_cpl_ex_v10m = .false.
    l_cpl_ex_wspd = .false.
    l_cpl_ex_wdir = .false.
    l_cpl_ex_t2m  = .false.
!    l_cpl_ex_t10m = .false.
    l_cpl_ex_q2m  = .false.
!    l_cpl_ex_q10m = .false.
    l_cpl_ex_slp  = .false.
    l_cpl_ex_taux = .false.
    l_cpl_ex_tauy = .false.
    l_cpl_ex_z0   = .false.
    l_cpl_ex_ustr = .false.
    l_cpl_ex_evap = .false.
    l_cpl_ex_prec = .false.
    l_cpl_ex_nuwa = .false.
    l_cpl_ex_ulhf = .false.
    l_cpl_ex_ushf = .false.
    l_cpl_ex_uwlw = .false.
    l_cpl_ex_dwlw = .false.
    l_cpl_ex_nulw = .false.
    l_cpl_ex_uwsw = .false.
    l_cpl_ex_dwsw = .false.
    l_cpl_ex_ndsw = .false.
    l_cpl_ex_rhoa = .false.
#ifdef ECLM
    l_cpl_im_tgrd = .false.
    l_cpl_ex_tatm = .false.
    l_cpl_ex_uatm = .false.
    l_cpl_ex_vatm = .false.
    l_cpl_ex_qatm = .false.
    l_cpl_ex_hgt = .false.
    l_cpl_ex_swdir = .false.
    l_cpl_ex_swdif = .false.
    l_cpl_ex_dwrlwf = .false.
    l_cpl_ex_patm = .false.
    l_cpl_ex_snow = .false.
    l_cpl_ex_rainf = .false.
    l_cpl_im_tgbb = .false.
    l_cpl_im_t2m = .false.
    l_cpl_im_q2m = .false.
    l_cpl_im_u10m = .false.
    l_cpl_im_sent = .false.
    l_cpl_im_evpr = .false.
    l_cpl_im_ram1 = .false.
    l_cpl_im_rah1 = .false.
    l_cpl_im_taux = .false.
    l_cpl_im_tauy = .false.
    l_cpl_im_wt = .false.
    l_cpl_im_sncv = .false.
    l_cpl_im_zo = .false.
    l_cpl_im_tlef = .false.
    l_cpl_im_albei = .false.
    l_cpl_im_albei_2 = .false.
    l_cpl_im_albed = .false.
    l_cpl_im_albed_2 = .false.
    l_cpl_im_flxvoc = .false.
    l_cpl_im_flxdst = .false.
    l_cpl_im_fluxch4 = .false.
    l_cpl_im_ddvel = .false.
    l_cpl_im_tlai = .false.
    l_cpl_im_roff = .false.
    l_cpl_im_srfroff = .false.
    l_cpl_im_snwmelt =  .false.
    l_cpl_im_tsoi = .false.
    l_cpl_im_h2o10cm = .false.
    l_cpl_im_h2ovol = .false.
    l_cpl_im_h2oliq = .false.
    l_cpl_im_h2oice = .false.
    l_cpl_im_ustar = .false.
    l_cpl_im_br = .false.
    l_cpl_im_hfso = .false.
    ! Sizes of the eCLM bundles: CLM5 default soil (20 layers) and the
    ! MEGAN compounds of the eCLM configuration
    oasis_nlevsoi = 20
    oasis_nddvel = 0
    oasis_megan_cmp = ' '
    oasis_megan_cmp(1:9) = [ character(len=8) :: 'ISOP', 'LIMO', 'APIN', &
                             'BPIN', '3CAR', 'OCIM', 'MYRC', 'SABI', 'OMTP' ]
#endif
    ! OASIS field +++
#endif


    if ( myid == iocpu ) then
      open(newunit=ipunit, file=namelistfile, status='old', &
                   action='read', iostat=iretval)
      if ( iretval /= 0 ) then
        write(stderr,*) 'Error opening input namelist file ',trim(namelistfile)
        call fatal(__FILE__,__LINE__, &
                   'INPUT NAMELIST OPEN ERROR')
#ifdef DEBUG
      else
        write(stdout,*) 'Open ',trim(namelistfile),' OK'
#endif
      end if

      write(stdout,*) 'Reading model namelist file'

      if ( kz < 3 ) then
        write(stderr,*) 'kz = ', kz, ' : the model needs at least 3 levels.'
        write(stderr,*) 'Two levels are only for the CLM stand-alone driver.'
        call fatal(__FILE__,__LINE__, &
                   'TOO FEW VERTICAL LEVELS')
      end if

      rewind(ipunit)
      read (ipunit, nml=restartparam, iostat=iretval, err=100)
      if ( iretval /= 0 ) then
        write(stderr,*) 'Error reading restartparam namelist'
        call fatal(__FILE__,__LINE__, &
                   'INPUT NAMELIST READ ERROR')
#ifdef DEBUG
      else
        write(stdout,*) 'Read restartparam OK'
#endif
      end if

      idate0 = i8wcal(mdate0,ical)
      idate1 = i8wcal(mdate1,ical)
      idate2 = i8wcal(mdate2,ical)
      bdif = idate2 - idate1
      hspan = nint(tohours(bdif))
      if ( mod(hspan,24) /= 0 ) then
        call fatal(__FILE__,__LINE__,  &
                   'Runtime increments must be modulus 24 hours')
      end if

      rewind(ipunit)
      read (ipunit, nml=timeparam, iostat=iretval, err=101)
      if ( iretval /= 0 ) then
        write(stderr,*) 'Error reading timeparam namelist'
        call fatal(__FILE__,__LINE__, &
                   'INPUT NAMELIST READ ERROR')
#ifdef DEBUG
      else
        write(stdout,*) 'Read timeparam OK'
#endif
      end if

      rewind(ipunit)
      read (ipunit, nml=outparam, iostat=iretval, err=102)
      if ( iretval /= 0 ) then
        write(stderr,*) 'Error reading outparam namelist'
        call fatal(__FILE__,__LINE__, &
                   'INPUT NAMELIST READ ERROR')
#ifdef DEBUG
      else
        write(stdout,*) 'Read outparam OK'
#endif
      end if

      len_path = len(trim(dirout))
      if ( dirout(len_path:len_path) /= '/' ) dirout = trim(dirout)//'/'
      rewind(ipunit)
      read (ipunit, nml=physicsparam, iostat=iretval)
      if ( iretval /= 0 ) then
        write(stderr,*) 'Error reading physicsparam namelist'
        write(stderr,*) 'Note: the schemes are selected by name: '// &
          'pbl_scheme, cumulus_land, cumulus_ocean, microphysics, '// &
          'cloud_fraction, radiation_scheme replace ibltyp, icup_lnd, '// &
          'icup_ocn, ipptls, icldfrac, irrtm; icumcloud and '// &
          'icldmstrat are removed.'
        call fatal(__FILE__,__LINE__, &
                   'INPUT NAMELIST READ ERROR')
#ifdef DEBUG
      else
        write(stdout,*) 'Read physicsparam OK'
#endif
      end if
      ibltyp = physics_code('pbl',pbl_scheme)
      icup_lnd = physics_code('cumulus',cumulus_land)
      icup_ocn = physics_code('cumulus',cumulus_ocean)
      ipptls = physics_code('microphysics',microphysics)
      icldfrac = physics_code('cloud_fraction',cloud_fraction)
      irrtm = physics_code('radiation',radiation_scheme)
      if ( ibltyp == 2 .and. ipptls == 0 ) then
        write(stderr,*) 'ERROR in physicsparam: the UW boundary layer '// &
          'needs a microphysics scheme (its subgrid condensation is '// &
          'the one of the cloud water of the microphysics)'
        call fatal(__FILE__,__LINE__,'INPUT NAMELIST SCHEME NAME')
      end if
      if ( icldfrac == 8 ) then
        ! The prognostic cloud fraction is advected by MOLOCH and its
        ! sources and sinks are the NoTo processes
        if ( idynamic /= 3 .or. ipptls /= 2 ) then
          write(stderr,*) 'ERROR in physicsparam: the prognostic '// &
            'cloud fraction needs the MOLOCH core (idynamic = 3) '// &
            'and the NoTo microphysics'
          call fatal(__FILE__,__LINE__,'INPUT NAMELIST SCHEME NAME')
        end if
      end if

      if ( idynamic < 3 ) then
        upstream_mode = .true.
        stability_enhance = .true.
        if ( idynamic == 2 ) then
          gnu1 = 0.1000_rkx
          gnu2 = 0.1000_rkx
          diffu_hgtf = 0
        else if ( idynamic == 1 ) then
          gnu1 = 0.0625_rkx
          gnu2 = 0.0625_rkx
          diffu_hgtf = 1
        end if
        ckh = 1.0_rkx
        adyndif = 1.0_rkx
        uoffc = 0.250_rkx
        t_extrema = 5.0_rkx
        q_rel_extrema = 0.20_rkx
        rewind(ipunit)
        read (ipunit, nml=dynparam, iostat=iretval, err=104)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default dynamical parameters.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read dynparam OK'
#endif
        end if

        if ( idynamic == 2 ) then
          rewind(ipunit)
          read (ipunit, nml=nonhydroparam, iostat=iretval, err=105)
          if ( iretval /= 0 ) then
            write(stdout,*) 'Using default non-hydrostatc parameters.'
#ifdef DEBUG
          else
            write(stdout,*) 'Read nonhydroparam OK'
#endif
          end if
        else if ( idynamic == 1 ) then
          rewind(ipunit)
          read (ipunit, nml=hydroparam, iostat=iretval, err=106)
          if ( iretval /= 0 ) then
            write(stdout,*) 'Using default hydrostatc parameters.'
#ifdef DEBUG
          else
            write(stdout,*) 'Read hydroparam OK'
#endif
          end if
        end if
      else
        rewind(ipunit)
        read (ipunit, nml=nonhydroparam, iostat=iretval, err=105)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default non-hydrostatc parameters.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read nonhydroparam OK'
#endif
        end if
      end if

      icup(1) = icup_lnd
      icup(2) = icup_ocn
      ! Only Tiedtke and Grell with the MOLOCH core use the forcing
      ! tendencies
      if ( idynamic /= 3 .or. &
           .not. (any(icup == 5) .or. any(icup == 2)) ) then
        lcuforcing = .false.
      end if

      rewind(ipunit)
      read (ipunit, nml=cldparam, iostat=iretval, err=107)
      if ( iretval /= 0 ) then
        write(stdout,*) 'Using default cloud parameter.'
#ifdef DEBUG
      else
        write(stdout,*) 'Read cldparam OK'
#endif
      end if
      ! Defaults by radiation scheme: the RRTMG with the Fu (1996, 1998)
      ! ice optics sees the full ice water with the ice radius of WRF,
      ! the CCM the ice water times cldinhom with the Sun (2001) radius.
      if ( cldinhom_ice < d_zero ) then
        if ( irrtm == 1 ) then
          cldinhom_ice = d_one
        else
          cldinhom_ice = cldinhom
        end if
      end if
      if ( icldrei < 0 ) then
        if ( irrtm == 1 ) then
          icldrei = 1
        else
          icldrei = 0
        end if
      end if
      if ( ipptls == 2 ) then
        rewind(ipunit)
        read (ipunit, nml=microparam, iostat=iretval, err=109)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default microphysical parameter.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read microparam OK'
#endif
        end if
        if ( budget_compute ) then
          write(stdout,*) 'Will check the total enthalpy and moisture'
        end if
        if ( iautoconv /= 1 .and. iautoconv /= 2 ) then
          write(stderr,*) 'iautoconv must be 1 (Kessler) or 2 (Sundqvist): ', &
            iautoconv
          call fatal(__FILE__,__LINE__,'PARAMETER ERROR')
        end if
      end if

      if ( any(icup == 2) ) then
        rewind(ipunit)
        read (ipunit, nml=grellparam, iostat=iretval, err=110)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default Grell parameter.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read grellparam OK'
#endif
        end if
      end if
      if ( any(icup == 4) ) then
        rewind(ipunit)
        read (ipunit, nml=emanparam, iostat=iretval, err=111)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default MIT parameter.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read emanparam OK'
#endif
        end if
        if ( istochastic == 1 ) then
          rewind(ipunit)
          read (ipunit, nml=emanstochastic, iostat=iretval, err=111)
          if ( iretval /= 0 ) then
            write(stdout,*) 'No emanstochastic namelist.'
            write(stdout,*) 'Setting Emanuel to deterministic.'
            istochastic = 0
#ifdef DEBUG
          else
            write(stdout,*) 'Activate Emanuel Stochastic parameterization.'
#endif
          end if
        end if
      end if
      if ( any(icup == 5) ) then
        rewind(ipunit)
        read (ipunit, nml=tiedtkeparam, iostat=iretval, err=112)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default Tiedtke parameter.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read tiedtkeparam OK'
#endif
        end if
      end if
      if ( any(icup == 6) ) then
        rewind(ipunit)
        read (ipunit, nml=kfparam, iostat=iretval, err=113)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default Kain Fritsch parameter.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read kfparam OK'
#endif
        end if
        if ( kf_max_dtcape < 600.0_rkx ) then
          write(stdout,*) 'Resetting kf_max_dtcape to 600 s'
          kf_max_dtcape = 600.0_rkx
        end if
        if ( kf_max_dtcape > 7200.0_rkx ) then
          write(stdout,*) 'Resetting kf_max_dtcape to 7200 s'
          kf_max_dtcape = 7200.0_rkx
        end if
        if ( kf_trigger /= 1 .and. kf_trigger /= 3 ) then
          write(stderr,*) 'kf_trigger must be 1 or 3: ', kf_trigger
          call fatal(__FILE__,__LINE__,'PARAMETER ERROR')
        end if
        if ( kf_rhtrig < 0.5_rkx .or. kf_rhtrig > 0.9_rkx ) then
          write(stderr,*) 'kf_rhtrig out of range 0.5-0.9: ', kf_rhtrig
          call fatal(__FILE__,__LINE__,'PARAMETER ERROR')
        end if
        if ( kf_cldwfac <= 0.0_rkx .or. kf_cldwfac > 1.0_rkx ) then
          write(stderr,*) 'kf_cldwfac out of range (0,1]: ', kf_cldwfac
          call fatal(__FILE__,__LINE__,'PARAMETER ERROR')
        end if
        if ( kf_rad_min <= 0.0_rkx .or. kf_rad_max < kf_rad_min ) then
          write(stderr,*) 'kf_rad_min, kf_rad_max not valid: ', &
            kf_rad_min, kf_rad_max
          call fatal(__FILE__,__LINE__,'PARAMETER ERROR')
        end if

        if ( istochastic == 1 ) then
          rewind(ipunit)
          read (ipunit, nml=kfstochastic, iostat=iretval, err=113)
          if ( iretval /= 0 ) then
            write(stdout, *) 'No kfstochastic namelist'
            write(stdout, *) 'Setting KF radius to deterministic'
            istochastic = 0
          end if
        end if
      end if
      if ( iocnflux < 0 .or. iocnflux > 2 ) then
        call fatal(__FILE__,__LINE__, &
                   'UNSUPPORTED OCEAN FLUX SCHEME.')
      end if
      if ( izengrough < 1 .or. izengrough > 3 ) then
        call fatal(__FILE__,__LINE__, &
                   'UNSUPPORTED ZENG OCEAN ROUGHNESS (izengrough).')
      end if
      if ( any(icup < -1) .or. any(icup > 6) ) then
        call fatal(__FILE__,__LINE__, &
                   'UNSUPPORTED CUMULUS SCHEME')
      end if
      if ( ibltyp < 0 .or. ibltyp > 5 ) then
        call fatal(__FILE__,__LINE__, &
                   'UNSUPPORTED PBL SCHEME.')
      end if
      if ( ibltyp == 1 ) then
        rewind(ipunit)
        read (ipunit, nml=holtslagparam, iostat=iretval, err=114)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default Holtslag parameter.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read holtslagparam OK'
#endif
        end if
      end if
      if ( ibltyp == 2 ) then
        rewind(ipunit)
        read (ipunit, nml=uwparam, iostat=iretval, err=115)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default UW PBL parameter.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read uwparam OK'
#endif
        end if
      end if
      if ( irrtm == 1 ) then
        rewind(ipunit)
        read (ipunit, nml=rrtmparam, iostat=iretval, err=116)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default RRTM parameter.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read rrtmparam OK'
#endif
        end if
      end if

      if ( islab_ocean == 1 ) then
        rewind(ipunit)
        read (ipunit, nml=slabocparam, iostat=iretval, err=117)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default SLAB Ocean parameter.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read slabocparam OK'
#endif
        end if
        if ( do_qflux_adj .eqv. do_restore_sst ) then
          write (stderr,*) 'do_qflux_adj   = ', do_qflux_adj
          write (stderr,*) 'do_restore_sst = ', do_restore_sst
          write (stderr,*) 'THESE OPTION CANNOT BE EQUAL !!'
          write (stderr,*) 'FIRST DO A RESTORE SST RUN AND THEN AN ADJUST RUN!'
          call fatal(__FILE__,__LINE__, &
                     'SLABOCEAN INPUT INCONSISTENCY')
        end if
        if ( idcsst == 1 ) then
          write(stderr,*) 'The SLAB Ocean model disables the diurnal SST'
          idcsst = 0
        end if
        if ( iseaice == 1 ) then
          write(stderr,*) 'The SLAB Ocean model disables the SeaIce model'
          iseaice = 0
        end if
      end if

      if ( ichem == 1 ) then
        if ( iclimaaer > 0 ) then
          write(stderr,*) 'Cannot define both ichem and iclimaaer'
          call fatal(__FILE__,__LINE__, &
                     'INPUT NAMELIST INCONSISTENT AEROSOLS')
        end if
        rewind(ipunit)
        read (ipunit, chemparam, iostat=iretval, err=118)
        if ( iretval /= 0 ) then
          write(stderr,*) 'Error reading chemparam namelist'
          call fatal(__FILE__,__LINE__, &
                     'INPUT NAMELIST READ ERROR')
#ifdef DEBUG
        else
          write(stdout,*) 'Read chemparam OK'
#endif
        end if
        ! The chemistry model computes the aerosol: no prescribed one
        iclimaaer = -1
      else
        ! A prescribed aerosol is always used without chemistry. The
        ! simple plumes alone (anthropogenic only) are not allowed.
        if ( iclimaaer == 3 ) then
          write(stderr,*) 'iclimaaer = 3 (simple plumes only) removed: '// &
            'using iclimaaer = 4 (plumes and natural background)'
          iclimaaer = 4
        end if
        if ( dattyp == 'CMIP6' .or. dattyp == 'CMIP7' ) then
          if ( iclimaaer /= 4 ) then
            write(stderr,*) 'Forcing iclimaaer = 4 for '//dattyp// &
              ' boundary conditions'
            iclimaaer = 4
          end if
        end if
        if ( iclimaaer < 0 .or. iclimaaer > 4 ) then
          write(stderr,*) 'Unknown iclimaaer = ', iclimaaer
          call fatal(__FILE__,__LINE__, &
                     'INPUT NAMELIST INCONSISTENT AEROSOLS')
        end if
      end if
#ifndef CLM45
      if ( isnowdark > 0 ) then
        write(stderr,*) 'Snow Darkening effect active only with CLM45'
        write(stderr,*) 'Reset it to zero.'
        isnowdark = 0
      end if
#endif
      if ( iocncpl == 1 .or. iwavcpl == 1 .or. icopcpl == 1 ) then
        rewind(ipunit)
        read (ipunit, cplparam, iostat=iretval, err=120)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Using default Coupling parameter.'
#ifdef DEBUG
        else
          write(stdout,*) 'Read cplparam OK'
#endif
        end if
      end if

      if ( itweak == 1 ) then
        rewind(ipunit)
        read (ipunit, tweakparam, iostat=iretval, err=121)
        if ( iretval /= 0 ) then
          write(stdout,*) 'Tweak parameters absent.'
          write(stdout,*) 'Disable tweaking.'
          itweak = 0
#ifdef DEBUG
        else
          write(stdout,*) 'Read tweakparam OK'
#endif
        end if
        if ( itweak_sst == 0 .and.              &
             itweak_temperature == 0 .and.      &
             itweak_solar_irradiance == 0 .and. &
             itweak_greenhouse_gases == 0 ) then
          write(stdout,*) 'Tweak parameters not enabled.'
          write(stdout,*) 'Disable tweaking.'
          itweak = 0
        end if
      end if

#ifdef OASIS
      if ( ioasiscpl == 1 ) then
        rewind(ipunit)
        read(ipunit, oasisparam, iostat=iretval, err=122)
        if ( iretval /= 0 ) then
          write(stderr,*) 'OASIS parameters absent.'
          call fatal(__FILE__,__LINE__, &
                     'OASIS PARAM READ ERROR')
#ifdef DEBUG
        else
          write(stdout,*) 'Read oasisparam OK'
#endif
        end if
      end if
#else
      if ( ioasiscpl == 1 ) then
        write(stdout,*) 'ioasiscpl set to 1 while OASIS has'
        write(stdout,*) 'not been enabled during compilation.'
        call fatal(__FILE__,__LINE__, &
                   'OASIS PARAM READ ERROR')
      end if
#endif

      close(ipunit)

      if ( dt < mindt ) then
        write(stderr,*) 'Minimum dt allowed is ',mindt,' seconds.'
        call fatal(__FILE__,__LINE__, &
                   'DT TOO SMALL')
      end if

      dt = check_against_outparams(dt,mindt)

      minfrq = 86400.0_rkx

      if ( ifcordex ) then
        ! Save file setup and file granularity left to user.
        ifatm = .true.
        ifrad = .true.
        ifsrf = .true.
        ifsts = .true.
        ifshf = .false.
        iflak = .false.
        ifsub = .false.
        ifopt = .false.
        ifchem = .false.
        if ( atmfrq <= 0.0_rkx ) atmfrq = 6.0_rkx
        radfrq = 1.0_rkx
        srffrq = 1.0_rkx
        idiag = 0
        icosp = 0
        ! Variable selection in mod_ncout where list is
      end if

      ! Check user input
      if ( icosp < 0 .or. icosp > 2 ) then
        write(stderr,*) 'icosp must be 0 (no COSP), 1 (MODIS) or 2 (ISCCP)'
        call fatal(__FILE__,__LINE__,'INPUT NAMELIST ERROR')
      end if
      if ( srffrq <= 0.0_rkx ) srffrq = 3.0_rkx
      if ( atmfrq <= 0.0_rkx ) atmfrq = 6.0_rkx
      if ( radfrq <= 0.0_rkx ) radfrq = 6.0_rkx
      if ( optfrq <= 0.0_rkx ) optfrq = 6.0_rkx
      if ( lakfrq <= 0.0_rkx ) lakfrq = 6.0_rkx
      if ( subfrq <= 0.0_rkx ) subfrq = 3.0_rkx
      if ( chemfrq <= 0.0_rkx ) chemfrq = 6.0_rkx

      if ( ifsrf ) minfrq = min(minfrq,max(srffrq*3600.0_rkx,dt))
      if ( ifatm ) minfrq = min(minfrq,max(atmfrq*3600.0_rkx,dt))
      if ( ifrad ) minfrq = min(minfrq,max(radfrq*3600.0_rkx,dt))
      if ( ifopt ) minfrq = min(minfrq,max(optfrq*3600.0_rkx,dt))
      if ( ifshf ) minfrq = min(minfrq,3600.0_rkx)
      if ( ichem == 1 ) then
        if ( ifchem ) minfrq = min(minfrq,max(chemfrq*3600.0_rkx,dt))
      end if
      if ( lakemod == 1 ) then
        if ( iflak ) minfrq = min(minfrq,max(lakfrq*3600.0_rkx,dt))
      end if
      if ( nsg > 1 ) then
        if ( ifsub ) minfrq = min(minfrq,max(subfrq*3600.0_rkx,dt))
      end if

      if ( dtsrf <= 0.0_rkx ) dtsrf = 600.0_rkx
      if ( dtcum <= 0.0_rkx ) dtcum = 300.0_rkx
      if ( dtche <= 0.0_rkx ) dtche = 900.0_rkx
      if ( dtrad <= 0.0_rkx ) then
        dtrad = 1800.0_rkx
      else
        dtrad = dtrad * 60.0_rkx
      end if
      if ( dtabem <= 0.0_rkx ) then
        dtabem = 64800.0_rkx
      else
        dtabem = dtabem * 3600.0_rkx
      end if

      if ( dtcum < dt ) dtcum = dt
      if ( dtsrf < dt ) dtsrf = dt
      if ( dtche < dt ) dtche = dt
      if ( dtrad < dt ) dtrad = dt
      if ( dtabem < dt ) dtabem = dt

      ! All the physics intervals are multiples of the model time step and
      ! divide the day, so that every package is called at the restart
      ! time (restarts are at 00 UTC). The surface interval also divides
      ! the output intervals. The radiation interval is a multiple of the
      ! surface interval, so that the land models update the albedo at the
      ! surface call ending at the radiation time. The absorptivity and
      ! emissivity interval is a multiple of the radiation interval which
      ! may not divide the day (18 hours by default, so that the update
      ! is not always at the same time of the day): the tables are then
      ! in the restart file.
      dtsrf = fit_interval(dtsrf,dt,real(gcd_rec(int(minfrq), &
                                                 int(secpd)),rkx))
      dtcum = fit_interval(dtcum,dt,secpd)
      dtche = fit_interval(dtche,dt,secpd)
      dtrad = fit_interval(dtrad,dtsrf,secpd)
      dtabem = max(ceiling(dtabem/dtrad),1) * dtrad

      if ( iseaice == 1 ) then
        select case (ssttyp)
          case ('EIN15','EIN75','EIXXX')
            icetriggert = 271.465_rkx
          case ('ERA5 ','ERA5D')
            icetriggert = 272.0_rkx
          case default
            icetriggert = 271.355_rkx
        end select
      end if
    end if
    !
    ! communicate to all processors
    !
    call bcast(ifrest)
    call bcast(hspan)
    call bcast(idate0)
    call bcast(idate1)
    call bcast(idate2)
    call bcast(globidate1)
    call bcast(globidate2)

    call bcast(dt)
    call bcast(dtrad)
    call bcast(dtsrf)
    call bcast(dtcum)
    call bcast(dtche)
    call bcast(dtabem)

    call bcast(prestr,64)
    call bcast(ifcordex)
    !
    ! Force to grant same output
    !
    call bcast(ifsave)
    call bcast(ifatm)
    call bcast(ifrad)
    call bcast(ifshf)
    call bcast(ifsrf)
    call bcast(ifsub)
    call bcast(iflak)
    call bcast(ifsts)
    call bcast(ifopt)
    call bcast(ifchem)
    call bcast(outnwf)
    call bcast(savfrq)
    call bcast(atmfrq)
    call bcast(radfrq)
    call bcast(srffrq)
    call bcast(lakfrq)
    call bcast(subfrq)
    call bcast(chemfrq)
    call bcast(optfrq)
    call bcast(enable_atm_vars)
    call bcast(enable_rad_vars)
    call bcast(enable_srf_vars)
    call bcast(enable_shf_vars)
    call bcast(enable_sub_vars)
    call bcast(enable_sts_vars)
    call bcast(enable_lak_vars)
    call bcast(enable_opt_vars)
    call bcast(enable_che_vars)
    call bcast(atm_vars_off,varname_len)
    call bcast(atm_vars_only,varname_len)
    call bcast(shf_vars_off,varname_len)
    call bcast(shf_vars_only,varname_len)
    call bcast(srf_vars_off,varname_len)
    call bcast(srf_vars_only,varname_len)
    call bcast(sts_vars_off,varname_len)
    call bcast(sts_vars_only,varname_len)
    call bcast(sub_vars_off,varname_len)
    call bcast(sub_vars_only,varname_len)
    call bcast(lak_vars_off,varname_len)
    call bcast(lak_vars_only,varname_len)
    call bcast(rad_vars_off,varname_len)
    call bcast(rad_vars_only,varname_len)
    call bcast(opt_vars_off,varname_len)
    call bcast(opt_vars_only,varname_len)
    call bcast(che_vars_off,varname_len)
    call bcast(che_vars_only,varname_len)
    call bcast(lsync)
    call bcast(uvrotate)
    call bcast(idiag)
    call bcast(diaghfs)
    call bcast(diaghf)
    call bcast(icosp)
    call bcast(do_parallel_netcdf_in)
    call bcast(do_parallel_netcdf_out)
    call bcast(chechgact)
#ifdef NETCDF4_HDF5
    call bcast(ncfilter)
    call bcast(ncfilter_params)
#endif

    do_parallel_save = (do_parallel_netcdf_in .and. do_parallel_netcdf_out)

    ! Reset the NEEDED 2D vars.
    enable_atm_vars(1:6) = .true.
    enable_rad_vars(1:6) = .true.
    enable_opt_vars(1:6) = .true.
    enable_che_vars(1:6) = .true.
    ! These do not have p0, no vertical field.
    enable_srf_vars(1:5) = .true.
    enable_shf_vars(1:5) = .true.
    enable_sub_vars(1:5) = .true.
    enable_sts_vars(1:5) = .true.
    enable_lak_vars(1:5) = .true.

    call bcast(gnu1)
    call bcast(gnu2)
    call bcast(diffu_hgtf)
    call bcast(ckh)
    call bcast(adyndif)
    call bcast(upstream_mode)
    call bcast(uoffc)
    call bcast(stability_enhance)
    call bcast(t_extrema)
    call bcast(q_rel_extrema)

    call bcast(iboudy)
    call bcast(isladvec)
    call bcast(iqmsl)
    call bcast(ibltyp)
    call bcast(icup_lnd)
    call bcast(icup_ocn)
    call bcast(lcuforcing)
    call bcast(icup)
    call bcast(ipptls)
    call bcast(idiffu)
    call bcast(iocnflux)
    call bcast(iocncpl)
    call bcast(iwavcpl)
    call bcast(icopcpl)
    call bcast(izengrough)
    call bcast(ipgf)
    call bcast(iemiss)
    call bcast(lakemod)
    call bcast(ichem)
    call bcast(iclimaaer)
    call bcast(radclimpath,256)

    if ( idynamic == 3 ) then
      if ( isladvec == 1 ) then
        write(stderr,*) 'Moloch core does not work SL advection code'
        isladvec = 0
      end if
      if ( any(icup ==  1) ) then
        write(stderr,*) 'Moloch core does not work with Kuo convection scheme'
        call fatal(__FILE__,__LINE__, &
                   'MOLOCH DOES NOT WORK WITH KUO')
      end if
      ! Moloch paramters here
      call bcast(ifrayd)
      call bcast(rayndamp)
      call bcast(rayalpha0)
      call bcast(rayhd)
    else if ( idynamic == 2 ) then
      call bcast(base_state_pressure)
      call bcast(logp_lrate)
      call bcast(ifupr)
      call bcast(nhbet)
      call bcast(nhxkd)
      call bcast(ifrayd)
      call bcast(rayndamp)
      call bcast(rayalpha0)
      call bcast(rayhd)
    else
      call bcast(nsplit)
      call bcast(lstand)
    end if

    ! Check if really do output

#ifdef CLM45
    if ( iemiss /= 0 ) then
      if ( myid == italk ) then
        write(stderr,*) 'Using CLM Radiant Temperature'
      end if
      iemiss = 0
    end if
#endif
    if ( lakemod /= 1 ) then
      iflak = .false.
    end if
    if ( nsg < 2 ) then
      ifsub = .false.
    end if

    if ( ichem /= 1 ) then
      ifchem = .false.
    end if

    !
    ! Force the correct scenario from dattyp in CMIP5
    !
    if ( myid == iocpu ) then
      if ( scenario(1:3) == 'RCP' ) then
        ! Aliases of the same RCP are replaced by the standard name
        if ( dattyp(4:5) == '26' ) then
          if ( scenario /= 'RCP3PD' .and. &
               scenario /= 'RCP2.6' .and. &
               scenario /= 'RCP26' ) then
            write(stderr,*) 'Forcing scenario from dattyp to RCP2.6'
          end if
          scenario = 'RCP2.6'
        else if ( dattyp(4:5) == '45' ) then
          if ( scenario /= 'RCP4.5' .and. scenario /= 'RCP45' ) then
            write(stderr,*) 'Forcing scenario from dattyp to RCP4.5'
          end if
          scenario = 'RCP4.5'
        else if ( dattyp(4:5) == '60' ) then
          if ( scenario /= 'RCP6' .and.  &
               scenario /= 'RCP60' .and. &
               scenario /= 'RCP6.0' ) then
            write(stderr,*) 'Forcing scenario from dattyp to RCP6.0'
          end if
          scenario = 'RCP6.0'
        else if ( dattyp(4:5) == '85' ) then
          if ( scenario /= 'RCP8.5' .and. scenario /= 'RCP85' ) then
            write(stderr,*) 'Forcing scenario from dattyp to RCP8.5'
          end if
          scenario = 'RCP8.5'
        end if
      else if ( dattyp == 'CMIP6' ) then
        if ( cmip6_experiment == 'ssp119' ) then
          if ( scenario /= 'SSP119' ) then
            write(stderr,*) 'Forcing scenario from dattyp to SSP119'
            scenario = 'SSP119'
          end if
        end if
        if ( cmip6_experiment == 'ssp126' ) then
          if ( scenario /= 'SSP126' ) then
            write(stderr,*) 'Forcing scenario from dattyp to SSP126'
            scenario = 'SSP126'
          end if
        end if
        if ( cmip6_experiment == 'ssp245' ) then
          if ( scenario /= 'SSP245' ) then
            write(stderr,*) 'Forcing scenario from dattyp to SSP245'
            scenario = 'SSP245'
          end if
        end if
        if ( cmip6_experiment == 'ssp370' ) then
          if ( scenario /= 'SSP370' ) then
            write(stderr,*) 'Forcing scenario from dattyp to SSP370'
            scenario = 'SSP370'
          end if
        end if
        if ( cmip6_experiment == 'ssp460' ) then
          if ( scenario /= 'SSP460' ) then
            write(stderr,*) 'Forcing scenario from dattyp to SSP460'
            scenario = 'SSP460'
          end if
        end if
        if ( cmip6_experiment == 'ssp434' ) then
          if ( scenario /= 'SSP434' ) then
            write(stderr,*) 'Forcing scenario from dattyp to SSP434'
            scenario = 'SSP434'
          end if
        end if
        if ( cmip6_experiment == 'ssp585' ) then
          if ( scenario /= 'SSP585' ) then
            write(stderr,*) 'Forcing scenario from dattyp to SSP585'
            scenario = 'SSP585'
          end if
        end if
        if ( cmip6_experiment == 'ssp534' ) then
          if ( scenario /= 'SSP534' ) then
            write(stderr,*) 'Forcing scenario from dattyp to SSP534'
            scenario = 'SSP534'
          end if
        end if
      end if
      ! The ozone datasets exist only for the RCP (and CONST), SSP and
      ! CMIP7 scenarios: the built in climatology for the others
      if ( iclimao3 == 1 ) then
        if ( scenario(1:3) /= 'RCP' .and. scenario(1:3) /= 'rcp' .and. &
             scenario(1:5) /= 'CONST' .and. &
             scenario(1:3) /= 'SSP' .and. scenario(1:3) /= 'ssp' .and. &
             scenario(1:6) /= 'SCEN7-' .and. scenario(1:6) /= 'scen7-' ) then
          write(stderr,*) 'No ozone dataset for scenario '// &
            trim(scenario)//': using iclimao3 = 0'
          iclimao3 = 0
        end if
      end if
    end if

    if ( iocncpl == 1 .or. iwavcpl == 1 .or. icopcpl == 1 ) then
      call bcast(cpldt)
      call bcast(zomax)
      call bcast(ustarmax)
    end if

#ifdef OASIS
    if ( ioasiscpl == 1 ) then
      call bcast(write_restart_option)
      call bcast(l_write_grids)
      call bcast(oasis_sync_lag)
      call bcast(l_cpl_im_sst)
!      call bcast(l_cpl_im_sit)
      call bcast(l_cpl_im_wz0)
      call bcast(l_cpl_im_wust)
      call bcast(l_cpl_ex_u10m)
      call bcast(l_cpl_ex_v10m)
      call bcast(l_cpl_ex_wspd)
      call bcast(l_cpl_ex_wdir)
      call bcast(l_cpl_ex_t2m)
!      call bcast(l_cpl_ex_t10m)
      call bcast(l_cpl_ex_q2m)
!      call bcast(l_cpl_ex_q10m)
      call bcast(l_cpl_ex_slp)
      call bcast(l_cpl_ex_taux)
      call bcast(l_cpl_ex_tauy)
      call bcast(l_cpl_ex_z0)
      call bcast(l_cpl_ex_ustr)
      call bcast(l_cpl_ex_evap)
      call bcast(l_cpl_ex_prec)
      call bcast(l_cpl_ex_nuwa)
      call bcast(l_cpl_ex_ulhf)
      call bcast(l_cpl_ex_ushf)
      call bcast(l_cpl_ex_uwlw)
      call bcast(l_cpl_ex_dwlw)
      call bcast(l_cpl_ex_nulw)
      call bcast(l_cpl_ex_uwsw)
      call bcast(l_cpl_ex_dwsw)
      call bcast(l_cpl_ex_ndsw)
      call bcast(l_cpl_ex_rhoa)
#ifdef ECLM
      call bcast(l_cpl_im_tgbb)
      call bcast(l_cpl_im_t2m)
      call bcast(l_cpl_im_q2m)
      call bcast(l_cpl_im_u10m)
      call bcast(l_cpl_im_sent)
      call bcast(l_cpl_im_evpr)
      call bcast(l_cpl_im_ram1)
      call bcast(l_cpl_im_rah1)
      call bcast(l_cpl_im_taux)
      call bcast(l_cpl_im_tauy)
      call bcast(l_cpl_im_wt)
      call bcast(l_cpl_im_sncv)
      call bcast(l_cpl_im_zo)
      call bcast(l_cpl_im_tlef)
      call bcast(l_cpl_im_albei)
      call bcast(l_cpl_im_albed)
      call bcast(l_cpl_im_albei_2)
      call bcast(l_cpl_im_albed_2)
      call bcast(l_cpl_im_flxvoc)
      call bcast(l_cpl_im_flxdst)
      call bcast(l_cpl_im_fluxch4)
      call bcast(l_cpl_im_ddvel)
      call bcast(l_cpl_im_tlai)
      call bcast(l_cpl_im_roff)
      call bcast(l_cpl_im_srfroff)
      call bcast(l_cpl_im_snwmelt)
      call bcast(l_cpl_im_tsoi)
      call bcast(l_cpl_im_h2o10cm)
      call bcast(l_cpl_im_h2ovol)
      call bcast(l_cpl_im_h2oliq)
      call bcast(l_cpl_im_h2oice)
      call bcast(l_cpl_im_tgrd)
      call bcast(l_cpl_im_ustar)
      call bcast(l_cpl_im_br)
      call bcast(l_cpl_im_hfso)
      call bcast(l_cpl_ex_tatm)
      call bcast(l_cpl_ex_uatm)
      call bcast(l_cpl_ex_vatm)
      call bcast(l_cpl_ex_qatm)
      call bcast(l_cpl_ex_hgt)
      call bcast(l_cpl_ex_swdir)
      call bcast(l_cpl_ex_swdif)
      call bcast(l_cpl_ex_dwrlwf)
      call bcast(l_cpl_ex_patm)
      call bcast(l_cpl_ex_snow)
      call bcast(l_cpl_ex_rainf)
      call bcast(oasis_nlevsoi)
      call bcast(oasis_nddvel)
      do n = 1, oasis_max_megan
        call bcast(oasis_megan_cmp(n),8)
      end do
#endif
      ! OASIS field +++
    end if
#endif

    call bcast(scenario,8)
    call bcast(ghg_year_const)
    call bcast(lconst2050)
    call bcast(idcsst)
    call bcast(iwhitecap)
    call bcast(iseaice)
    call bcast(icetriggert)
    call bcast(icldfrac)
    call bcast(irrtm)
    call bcast(ccm_h2otab)
    call bcast(iclimao3)
    call bcast(isolconst)
    call bcast(ifixsolar)
    call bcast(fixedsolarval)
    call bcast(irceideal)
    if ( irceideal == 1 ) then
      if ( i_band /= 1 ) then
        call fatal(__FILE__,__LINE__, &
          'irceideal can run only if i_band has been set to 1')
      end if
      if ( i_crm /= 1 ) then
        call fatal(__FILE__,__LINE__, &
          'irceideal can run only if i_crm has been set to 1')
      end if
    end if
    call bcast(year_offset)
    call bcast(islab_ocean)
    call bcast(itweak)
    if ( idcsst == 1 .and. iocnflux /= 1 ) then
      if ( myid == italk ) then
        write(stderr,*) &
          'Cannot enable diurnal cycle sst without Zheng ocean flux'
        write(stderr,*) 'Disabling idcsst.'
      end if
      idcsst = 0
    else if ( idcsst == 1 .and. iocncpl == 1 ) then
      if ( myid == italk ) then
        write(stderr,*) &
          'Cannot enable diurnal cycle sst with coupled ocean'
        write(stderr,*) 'Disabling idcsst.'
      end if
      idcsst = 0
    end if


    !
    ! Cloud parameters
    !
    call bcast(rh0oce)
    call bcast(rh0land)
    call bcast(cldinhom)
    call bcast(cldinhom_ice)
    call bcast(icldrei)
    call bcast(iccmswcld)
    call bcast(rcrit)
    call bcast(coef_ccn)
    call bcast(larcticcorr)
    call bcast(k2_const)
    call bcast(iconvcf)
    call bcast(kfac_shal)
    call bcast(kfac_deep)

    if ( ipptls == 2 ) then
      call bcast(stats)
      call bcast(budget_compute)
      call bcast(iautoconv)
      call bcast(auto_rate_kessl)
      call bcast(rcovpmin)
      call bcast(rpecons)
      call bcast(rkconv)
      call bcast(skconv)
      call bcast(rcldiff)
      call bcast(rcldiffp)
      call bcast(rdeptoff)
      call bcast(rovlliqice)
    end if

    ! Water vapour, cloud water, ice, rain and snow are always present,
    ! also without microphysics; graupel and hail with WSM7 and WDM7, and
    ! the number concentrations with WDM7.
    iqfrst = iqc
    if ( ipptls == 4 ) then
      nqx = 7
      iqlst = iqh
    else if ( ipptls == 5 ) then
      nqx = 10
      iqlst = iqh
    else
      nqx = 5
      iqlst = iqs
    end if

    if ( irrtm == 1 ) then
      call bcast(inflgsw)
      call bcast(iceflgsw)
      call bcast(liqflgsw)
      call bcast(inflglw)
      call bcast(iceflglw)
      call bcast(liqflglw)
      call bcast(icld)
      call bcast(irng)
      call bcast(imcica)
      call bcast(nradfo)
      call bcast(rrtm_extend)
      if ( imcica == 0 .and. inflgsw == 2 ) then
        if ( myid == italk ) then
          write(stderr,*) &
            'Cannot use inflgsw RRTM cloud optical properties options '// &
            'when mcICA is not enabled imcica = 0'
          write(stderr,*) 'Running setting back inflgsw to zero.'
        end if
        inflgsw = 0
      end if
    end if

    if ( any(icup == 2) ) then
      call bcast(grell_closure)
      call bcast(grell_shallow)
      call bcast(grell_clwdet)
      call bcast(grell_c0_ocn)
      call bcast(grell_c0_lnd)
      call bcast(grell_entr)
      call bcast(grell_edtmin)
      call bcast(grell_edtmax)
      call bcast(grell_capmax)
      call bcast(grell_evfact)
      call bcast(grell_tcrit)
      call bcast(grell_c0_shal)
      call bcast(grell_clwdet_shal)
      call bcast(grell_entr_shal)
    end if

    if ( any(icup == 4) ) then
      call bcast(minorig)
      call bcast(elcrit_ocn)
      call bcast(elcrit_lnd)
      call bcast(tlcrit)
      call bcast(entp)
      call bcast(sigd)
      call bcast(sigs)
      call bcast(coeffr)
      call bcast(coeffs)
      call bcast(cu)
      call bcast(betae)
      call bcast(dtmax)
      call bcast(alphae)
      call bcast(damp)
      call bcast(epmax_ocn)
      call bcast(epmax_ocn)
      call bcast(istochastic)
      if ( istochastic == 1 ) then
        call bcast(sigs_min)
        call bcast(sigs_max)
        call bcast(sigd_min)
        call bcast(sigd_max)
        call bcast(epmax_lnd_min)
        call bcast(epmax_lnd_max)
        call bcast(elcrit_lnd_min)
        call bcast(elcrit_lnd_max)
      end if
    end if

    if ( any(icup == 5) ) then
      call bcast(entrdd)
      call bcast(entshalp)
      call bcast(entrpen_lnd)
      call bcast(entrpen_ocn)
      call bcast(detrpen_lnd)
      call bcast(detrpen_ocn)
      call bcast(rcuc_lnd)
      call bcast(rcuc_ocn)
      call bcast(rcpec_lnd)
      call bcast(rcpec_ocn)
      call bcast(rhebc_lnd)
      call bcast(rhebc_ocn)
      call bcast(rprc_lnd)
      call bcast(rprc_ocn)
      call bcast(lmfpen)
      call bcast(lmfmid)
      call bcast(lmfdd)
      call bcast(lepcld)
      call bcast(lmfdudv)
      call bcast(lmfscv)
      call bcast(lmfuvdis)
      call bcast(lmftrac)
      call bcast(lmfsmooth)
      call bcast(lmfwstar)
      call bcast(lmfcapebl)
      call bcast(rtaufac)
      call bcast(rcapqadv)
    end if

    if ( any(icup == 6) ) then
      call bcast(kf_entrate)
      call bcast(kf_convrate)
      call bcast(kf_dpp)
      call bcast(kf_max_dtcape)
      call bcast(kf_trigger)
      call bcast(kf_rhtrig)
      call bcast(kf_rad_min)
      call bcast(kf_rad_max)
      call bcast(kf_radlcl)
      call bcast(kf_cldrad)
      call bcast(kf_cldwfac)
      call bcast(istochastic)
      if ( istochastic == 1 ) then
        call bcast(rad_sigma)
      end if
    end if

    if ( ibltyp == 1 ) then
      call bcast(ricr_ocn)
      call bcast(ricr_lnd)
      call bcast(zhnew_fac)
      call bcast(lmoistn2)
      call bcast(lsctop)
    end if
    if ( ibltyp == 2 ) then
      call bcast(atwo)
      call bcast(rstbl)
      call bcast(czero)
      call bcast(nuk)
    end if

    if ( islab_ocean == 1 ) then
      call bcast(do_qflux_adj)
      call bcast(do_restore_sst)
      call bcast(sst_restore_timescale)
      ! Save the input restore flux file for the adjust run
      if ( do_restore_sst ) ifslaboc = .true.
    end if

    if ( itweak == 1 ) then
      call bcast(itweak_sst)
      call bcast(itweak_temperature)
      call bcast(itweak_solar_irradiance)
      call bcast(itweak_greenhouse_gases)
      call bcast(sst_tweak)
      call bcast(temperature_tweak)
      call bcast(solar_tweak)
      call bcast(gas_tweak_factors)
    end if

    if ( ichem == 1 ) then
      call bcast(chemsimtype,8)
      call bcast(ichremlsc)
      call bcast(ichremcvc)
      call bcast(ichdrdepo)
      call bcast(ichcumtra)
      call bcast(idirect)
      call bcast(ichecold)
      call bcast(isnowdark)
      call bcast(iindirect)
      call bcast(ichsolver)
      call bcast(ichjphcld)
      call bcast(ichdustemd)
      call bcast(ichdustparam)
      call bcast(rdstemfac)
      call bcast(rocemfac)
      call bcast(ichdiag)
      call bcast(ichsursrc)
      call bcast(ichebdy)
      call bcast(ichlinox)
      call bcast(ichbion)
      call bcast(ismoke)
      call bcast(carb_aging_control)

      ! Set chemistry dimensions and tracer names
      call chem_config

    end if

    rcmtimer => rcm_timer(idate0,idate1,idate2,dt)

    if ( iclimaaer == 1 ) then
      ntr = aerclima_ntr
      nbin = aerclima_nbin
    end if
    !
    ! ALLOCATE NEEDED SPACE
    !
    call allocate_mod_runparams

    call allocate_mod_atm_interface

    call allocate_mod_tend

    call allocate_mod_bdycon

    call allocate_pblscheme

    call allocate_micro

    call allocate_mod_split

    call allocate_mod_savefile

    call allocate_cumulus

    call allocate_surface_model

    call allocate_radiation

    call allocate_mod_che_common
    call allocate_mod_che_mppio
    call allocate_mod_che_dust
    call allocate_mod_che_bdyco
    call allocate_mod_che_bionit

    if ( isladvec == 1 ) then
      call allocate_mod_sldepparam
    end if

    if ( idynamic == 2 ) then
      call allocate_mod_sound
    else if ( idynamic == 3 ) then
      call allocate_moloch
    end if

    call allocate_mod_diffusion

    if ( myid == italk ) then
      if ( ifsrf ) then
        if ( ifsts .and. srffrq > 24.0_rkx ) then
          call fatal(__FILE__,__LINE__, &
                     'NEED SRF FREQUENCY LESS THAN 24H FOR STS OUTPUT')
        end if
      else
        if ( ifsts ) then
          call fatal(__FILE__,__LINE__, &
                     'TO ENABLE STS, ENABLE SRF OUTPUT IS REQUIRED')
        end if
      end if
      if ( ichem == 1 ) then
        if ( chemfrq <= d_zero ) then
          write (stderr,*) 'CHEMFRQ=', chemfrq
          call fatal(__FILE__,__LINE__, &
                     'CHEMFRQ CANNOT BE ZERO')
        end if
      end if
      if ( isladvec == 1 ) then
        if ( jxp < 5 .or. iyp < 5 ) then
          write (stderr,*) 'To use Semi-Lagrangian Advection Scheme reduce'
          write (stderr,*) 'the number of processors !!!!'
          write (stderr,*) 'Minimum number of points is 25 (5x5) per processor'
          call fatal(__FILE__,__LINE__, &
                     'ISLADVEC WITH PPROC < 5x5')
        end if
      end if
    end if

    if ( ifrest ) then
      doing_restart = .true.
    end if
    !
    ! Calculate the time step in minutes.
    !
    dtsec = dt
    if ( idynamic == 3 ) then
      dtbat = dtsrf
    else
      dtbat = dt
    end if
    rdt   = d_one/dt
    dtbdys = real(ibdyfrq,rkx)*secph
    !
    ! Reset the options/calculate variables using namelist info
    !
    bdydate1 = idate1

    alarm_hour => rcm_alarm(rcmtimer,3600.0_rkx)
    alarm_day => rcm_alarm(rcmtimer,86400.0_rkx)
    alarm_in_bdy => rcm_alarm(rcmtimer,dtbdys)

    if ( abs(outnwf) > d_zero ) then
      alarm_out_nwf => rcm_alarm(rcmtimer,secpd*abs(outnwf))
    else
      alarm_out_nwf => null( )
    end if
    if ( abs(savfrq) > d_zero ) then
      alarm_out_sav => rcm_alarm(rcmtimer,secpd*abs(savfrq))
    else
      alarm_out_sav => null( )
    end if
    alarm_out_atm => rcm_alarm(rcmtimer,secph*atmfrq)
    alarm_out_rad => rcm_alarm(rcmtimer,secph*radfrq)
    alarm_out_srf => rcm_alarm(rcmtimer,secph*srffrq)
    alarm_out_shf => alarm_hour
    alarm_out_sts => alarm_day
    if ( lakemod == 1 ) then
      alarm_out_lak => rcm_alarm(rcmtimer,secph*lakfrq)
    end if
    if ( ichem == 1 ) then
      alarm_out_che => rcm_alarm(rcmtimer,secph*chemfrq)
    end if
    alarm_out_opt => rcm_alarm(rcmtimer,secph*optfrq)
    if ( nsg > 1 ) then
      alarm_out_sub => rcm_alarm(rcmtimer,secph*subfrq)
    end if

    syncro_rep => rcm_syncro(rcmtimer,3.0_rkx*3600.0_rkx)
    syncro_srf => rcm_syncro(rcmtimer,dtsrf)
    syncro_cum => rcm_syncro(rcmtimer,dtcum)
    syncro_rad => rcm_syncro(rcmtimer,dtrad)
    syncro_emi => rcm_syncro(rcmtimer,dtabem)
    syncro_che => rcm_syncro(rcmtimer,dtche)
    if ( debug_level > 0 ) then
      syncro_dbg => rcm_syncro(rcmtimer,secph*dbgfrq)
    end if
    if ( irrtm == 1 ) then
      syncro_radfor => rcm_syncro(rcmtimer,dtrad*nradfo)
    end if
    if ( iocncpl == 1 .or. iwavcpl == 1 .or. icopcpl == 1 ) then
      syncro_cpl => rcm_syncro(rcmtimer,cpldt)
    end if

    if ( idynamic == 1 ) then
      do ns = 1, nsplit
        dtsplit(ns) = dt*(d_half/real(nsplit-ns+1,rkx))
        dtau(ns) = dtsplit(ns)
      end do
    end if
    dtsq = dt*dt
    dtcb = dt*dt*dt
    if ( idynamic < 3 ) then
      dt2 = d_two*dt
    else
      dt2 = dt
    end if

    intbdy = rcm_time_interval(ibdyfrq,uhrs)
    intsom = rcm_time_interval(1,umnt)

    if ( myid == italk ) then
      appdat = tochar(idate0)
      write(stdout,*) 'Initial date of the global simulation: ', appdat
      appdat = tochar(idate1)
      write(stdout,*) 'Initial date of this run             : ', appdat
      appdat = tochar(idate2)
      write(stdout,*) 'Final date of this run               : ', appdat
      write(stdout,*) 'Total simulation length              : ', hspan, ' hours'
      write(stdout,'(a,f11.6)') ' Timestep in seconds = ', dtsec
      if ( idynamic == 1 ) then
        write(stdout,'(a,2f11.6)') ' Split explicit dtau = ', dtau
      end if
    end if

    call bcast(dirter,256)
    call bcast(dirglob,256)
    call bcast(dirout,256)
    call bcast(domname,64)
    call bcast(ds)
    if ( irceideal == 1 ) then
      mddom%ht = 0.0_rkx
      mddom%lndcat = 15.0_rkx
      mddom%lndtex = 14.0_rkx
      mddom%mask = 0.0_rkx
      mddom%msfx = 1.0_rkx
      mddom%area = (ds*d_1000)**2
      dl = raddeg * (ds*d_1000)/earthrad
      do concurrent ( j = jde1:jde2, i = ide1:ide2 )
        mddom%xlat(j,i) = clat - dl * (real(iy,rkx)*d_half - i + 0.5_rkx)
        mddom%xlon(j,i) = clon - dl * (real(jx,rkx)*d_half - j + 0.5_rkx)
#ifdef RCEMIP
        mddom%coriol(j,i) = 0.0_rkx
#else
        mddom%coriol(j,i) = eomeg2*sin(mddom%xlat(j,i)*degrad)
#endif
      end do
      if ( idynamic == 3 ) then
        do concurrent ( j = jde1:jde2, i = ide1:ide2 )
          mddom%ulat(j,i) = mddom%xlat(j,i)
          mddom%ulon(j,i) = clon - dl * (real(jx,rkx)*d_half - j + 1.0_rkx)
          mddom%vlat(j,i) = clat - dl * (real(iy,rkx)*d_half - i + 1.0_rkx)
          mddom%vlon(j,i) = mddom%xlon(j,i)
        end do
        mddom%msfu = 1.0_rkx
        mddom%msfv = 1.0_rkx
      else
        do concurrent ( j = jde1:jde2, i = ide1:ide2 )
          mddom%dlat(j,i) = clat - dl * (real(iy,rkx)*d_half - i + 1.0_rkx)
          mddom%dlon(j,i) = clon - dl * (real(jx,rkx)*d_half - j + 1.0_rkx)
        end do
        mddom%msfd = 1.0_rkx
      end if
      if ( idynamic == 2 ) then
        base_state_ts0 = 288.15_rkx
      end if
    else
      call read_domain_info(mddom%ht,mddom%lndcat,mddom%lndtex,            &
                            mddom%mask,mddom%area,                         &
                            mddom%xlat,mddom%xlon,mddom%dlat,mddom%dlon,   &
                            mddom%ulat,mddom%ulon,mddom%vlat,mddom%vlon,   &
                            mddom%msfx,mddom%msfd,mddom%msfu,mddom%msfv,   &
                            mddom%coriol,mddom%dhlake,                     &
                            base_state_ts0,mddom%htu,mddom%htv,mddom%rlat, &
                            mddom%rlon,mddom%xlat_bnds,mddom%xlon_bnds)
    end if
    if ( moloch_do_test_1 ) then
      ifrayd = 0
      mddom%ht = 0.0_rkx
      mddom%htu = 0.0_rkx
      mddom%htv = 0.0_rkx
      mddom%lndcat = 15.0_rkx
      mddom%lndtex = 14.0_rkx
      mddom%mask = 0.0_rkx
    end if
    if ( moloch_do_test_2 ) then
      !mddom%ht(jde1:jde2,ide1:ide2) = 100.0_rkx * &
      !              abs(sin(mddom%xlat(jde1:jde2,ide1:ide2)*degrad))
      mddom%ht = 0.0_rkx
      mddom%htu = 0.0_rkx
      mddom%htv = 0.0_rkx
      mddom%lndcat = 15.0_rkx
      mddom%lndtex = 14.0_rkx
      mddom%mask = 0.0_rkx
      mddom%msfu = d_one
      mddom%msfv = d_one
      mddom%msfx = d_one
      mddom%coriol = d_zero
    end if

    if ( idynamic == 3 ) then
      ptop = 0.1_rkx ! assume 1 mbar (.1 cbar)
    end if
    call bcast(ptop)
    call bcast(xcone)

    dx = ds * d_1000
    dx2 = d_two*dx
    dx4 = d_four*dx
    dx8 = 8.0_rkx*dx
    dx16 = 16.0_rkx*dx
    dxsq = dx*dx
    rdx = 1.0_rkx/dx
    rdxsq = 1.0_rkx/dxsq

    if ( idynamic == 3 ) then
      mo_c1 = sqrt(d_two)*150.0_rkx*dtsec/dx/real(mo_nadv,rkx)
      mo_c2 = sqrt(d_two)*sqrt(cpd/cvd*rgas*313.16_rkx)* &
              dtsec/dx/real(mo_nadv,rkx)/real(mo_nsound,rkx)
      if ( myid == italk ) then
        write(stdout,'(a, f9.3, a, i2, a)') &
           ' Advection timestep = ', dtsec/real(mo_nadv,rkx), &
           ' (factor ', mo_nadv, ')'
        write(stdout,'(a, f9.4)') &
           ' Max. Courant number for horizontal advection = ', mo_c1
        write(stdout,'(a, f9.3, a, i2, a)') ' Sound waves timestep = ', &
           dtsec/real(mo_nadv,rkx)/real(mo_nsound,rkx), &
           ' (factor ', mo_nsound, ')'
        write(stdout,'(a, f9.4)') &
           ' Courant number of horizontal sound waves = ', mo_c2
      end if
    end if
    !
    ! Calculate boundary areas per processor
    !
    if ( idynamic == 3 ) then
      if ( myid == italk ) then
        write(stdout,'(a,i2,a)') ' Using nspgx = ',nspgx,' in MOLOCH code'
        write(stdout,'(a,i2,a)') ' Boundary effect on ',nspgx-2, &
          ' point in the output files.'
        if ( bdy_use_lehmann ) then
          write(stdout,'(a)') ' Using Lehmann boundary optimal coefficients.'
        end if
      end if
    end if

    call setup_boundaries(cross,cross,ba_cr)
    if ( idynamic /= 3 ) then
      call setup_boundaries(dot,dot,ba_dt)
    else
      call setup_boundaries(dot,cross,ba_ud)
      call setup_boundaries(cross,dot,ba_vd)
    end if

    call allocate_v2dbound(xpsb,cross)
    call allocate_v2dbound(xtsb,cross)
    call allocate_v3dbound(xtb,kz,cross)
    call allocate_v3dbound(xqb,kz,cross)
    call allocate_v3dbound(dub,kz,dot)
    call allocate_v3dbound(dvb,kz,dot)
    if ( idynamic == 2 ) then
      call allocate_v3dbound(xppb,kz,cross)
      call allocate_v3dbound(xwwb,kzp1,cross)
    else if ( idynamic == 3 ) then
      call allocate_v3dbound(xpaib,kz,cross)
      call allocate_v3dbound(xwwb,kzp1,cross)
    end if

    if ( myid == italk ) then
      write(stdout,*) 'Setting IPCC scenario to ', scenario
      if ( scenario == 'CONST' ) then
        write(stdout,*) 'Selected value at year ', ghg_year_const
      end if
      if ( lconst2050 ) then
        write(stdout,*) 'Selected value at year 2050'
      end if
    end if

    call set_scenario(scenario,rcmtimer%year,rcmtimer%month)

    if ( myid == italk ) then
      if ( ifrest .and. idate0 == idate1 ) then
        write(stderr,*) 'Error in parameter set.'
        write(stderr,*) 'Cannot set idate0 == idate1 on restart run'
        write(stderr,*) 'Correct idate0.'
        call fatal(__FILE__,__LINE__, &
                   'IDATE0==IDATE1 ON RESTART')
      else if ( .not. ifrest .and. idate0 /= idate1 ) then
        write(stderr,*) 'Error in parameter set.'
        write(stderr,*) 'Cannot set idate0 /= idate1 on non restart run'
        write(stderr,*) 'Correct idate1.'
        call fatal(__FILE__,__LINE__, &
                   'IDATE0/=IDATE1 ON NON RESTART')
      end if
    end if

    if ( myid == italk ) then
      if ( ifcordex ) write(stdout,*) &
        'Model will output required CORDEX variables.'
      write(stdout,*) 'Create SAV files : ', ifsave
      write(stdout,*) 'Create ATM files : ', ifatm
      write(stdout,*) 'Create RAD files : ', ifrad
      write(stdout,*) 'Create SRF files : ', ifsrf
      write(stdout,*) 'Create STS files : ', ifsts
      write(stdout,*) 'Create SHF files : ', ifshf
      write(stdout,*) 'Create OPT files : ', ifopt
      if ( nsg > 1 ) write(stdout,*) 'Create SUB files : ', ifsub
      if ( lakemod == 1 ) write(stdout,*) 'Create LAK files : ', iflak
      if ( ichem == 1 ) then
        write(stdout,*) 'Create CHE files : ', ifchem
      end if
      if ( .not. associated(alarm_out_nwf) ) then
        write(stdout,'(a,f6.1)') ' Monthly new files are created'
      else
        write(stdout,'(a,f6.1)') ' Frequency in days for new files: ', outnwf
      end if
      if ( int(savfrq) == 0 ) then
        write(stdout,'(a,f6.1)') ' Monthly SAV files are written'
      else if ( savfrq > d_zero ) then
        write(stdout,'(a,f6.1)') ' Frequency in days to create SAV : ', savfrq
      else
        write(stdout,'(a,f6.1)') ' Monthly SAV files are written'
        write(stdout,'(a,f6.1)') ' Frequency in days to create SAV : ', -savfrq
      end if
      write(stdout,'(a,f6.1)') ' Frequency in hours to create ATM : ', atmfrq
      write(stdout,'(a,f6.1)') ' Frequency in hours to create RAD : ', radfrq
      write(stdout,'(a,f6.1)') ' Frequency in hours to create SRF : ', srffrq
      if ( nsg > 1 ) &
        write(stdout,'(a,f6.1)') ' Frequency in hours to create SUB : ', subfrq
      if ( lakemod == 1 ) &
        write(stdout,'(a,f6.1)') ' Frequency in hours to create LAK : ', lakfrq
      if ( ichem == 1 ) then
        write(stdout,'(a,f6.1)') &
          ' Frequency in hours to create CHE : ', chemfrq
        write(stdout,'(a,f6.1)') &
          ' Frequency in hours to create OPT : ', optfrq
      end if

      write(stdout,*) 'Physical Parameterizations'
      if ( idynamic /= 3 ) then
        write(stdout,'(a,i2)') '  Lateral Boundary conditions : ', iboudy
        write(stdout,'(a,i2)') '  Semi-Lagrangian Advection   : ', isladvec
        if ( isladvec == 1 ) then
          write(stdout,'(a,i2)') '  QMSL algorithm used         : ', iqmsl
        end if
      end if
      if ( any(icup == -1) ) then
        icup(:) = -1
        write(stdout,'(a)') '  Shallow cumulus scheme '
      else
        write(stdout,'(a,a)') '  Land cumulus conv. scheme   : ', &
          trim(scheme_name('cumulus',icup_lnd))
        write(stdout,'(a,a)') '  Ocean cumulus conv. scheme  : ', &
          trim(scheme_name('cumulus',icup_ocn))
        write(stdout,'(a,l2)') '  Cumulus forcing tendencies  : ', &
          lcuforcing
      end if
      write(stdout,'(a,a)') '  Microphysics scheme         : ', &
        trim(scheme_name('microphysics',ipptls))
      write(stdout,'(a,i2)') '  Ocean Flux scheme           : ', iocnflux
      if ( iocnflux == 1 ) then
        write(stdout,'(a,i2)') '  Zeng roughness formula      : ', izengrough
      end if
      write(stdout,'(a,i2)') '  Coupling with ocean         : ', iocncpl
      write(stdout,'(a,i2)') '  Coupling with wave          : ', iwavcpl
      write(stdout,'(a,i2)') '  Coupling with COP           : ', icopcpl
      write(stdout,'(a,i2)') '  Pressure gradient force     : ', ipgf
      write(stdout,'(a,i2)') '  Prescribed LW emissivity    : ', iemiss
      write(stdout,'(a,i2)') '  Lake model in BATS          : ', lakemod
      write(stdout,'(a,i2)') '  Simulate diurnal sst cycle  : ', idcsst
      write(stdout,'(a,i2)') '  Simulate sea ice cover      : ', iseaice
      write(stdout,'(a,i2)') '  Enable chem/aerosol model   : ', ichem
      write(stdout,'(a,a)') '  Cloud fraction scheme       : ', &
        trim(scheme_name('cloud_fraction',icldfrac))
      write(stdout,'(a,i2)') '  Climate O3 dataset          : ', iclimao3
      write(stdout,'(a,i2)') '  Climate Aerosol dataset     : ', iclimaaer
      if ( iclimaaer == 2 ) then
        write(stdout,'(a,a)') '  MERRA2 aerosol data path    : ', &
          trim(radclimpath)
      else if ( iclimaaer == 0 ) then
        write(stdout,'(a)') '  Aerosol                     : '// &
          'MACv2 natural background'
      else if ( iclimaaer == 4 ) then
        write(stdout,'(a)') '  Aerosol                     : '// &
          'simple plumes and MACv2 natural background'
      end if
      write(stdout,'(a,a)') '  PBL scheme                  : ', &
        trim(scheme_name('pbl',ibltyp))
      if ( idynamic /= 3 ) then
        write(stdout,'(a,i2)') '  Diffusion scheme            : ', idiffu
      end if
      write(stdout,'(a,i2)') '  Whitecap effect on albedo   : ', iwhitecap
      write(stdout,'(a,i2)') '  RRTM radiation scheme       : ', irrtm
      if ( irrtm == 0 ) then
        write(stdout,'(a,l2)') '  CCM H2O long wave CAM tables: ', ccm_h2otab
      end if
      write(stdout,'(a,i2)') '  Constant solar constant     : ', isolconst
      write(stdout,'(a,i2)') '  Fixed solar value           : ', ifixsolar
      if ( ifixsolar == 1 ) then
        write(stdout,'(a,f11.4)') '  Fixed solar value (W m-2)   : ', &
          fixedsolarval
      end if
      write(stdout,'(a,i2)') '  Slab ocean model            : ', islab_ocean
      write(stdout,'(a,i2)') '  Data tweaking               : ', itweak
      write(stdout,'(a,i2)') '  Idealized RCE case          : ', irceideal
      write(stdout,'(a,f11.4)') '  Scenario year offset        : ', &
        year_offset
      write(stdout,'(a,l2)') '  GHG fixed at 2050 values    : ', lconst2050
#ifdef DEBUG
      if ( idynamic < 3 ) then
        write(stdout,'(a,f11.4)') '  Max T tendency check value  : ', &
          temp_tend_maxval
        write(stdout,'(a,f11.4)') '  Max wind tendency check     : ', &
          wind_tend_maxval
      end if
#endif
#ifndef RCEMIP
      write(stdout,*) 'Boundary Pameterizations'
      write(stdout,'(a,i3)') '  Num. of bndy points cross  : ', nspgx
      write(stdout,'(a,i3)') '  Num. of bndy points dot    : ', nspgd
      if ( idynamic /= 3 ) then
        write(stdout,'(a,f9.6)') '  Nudge value high range     : ', high_nudge
        write(stdout,'(a,f9.6)') '  Nudge value medium range   : ', medium_nudge
        write(stdout,'(a,f9.6)') '  Nudge value low range      : ', low_nudge
        write(stdout,'(a,f9.6)') '  Nm paramter                : ', bdy_nm
        write(stdout,'(a,f9.6)') '  Dm paramter                : ', bdy_dm
      end if
#endif
      write(stdout,*) 'Model Timestep Pameterizations'
      write(stdout,'(a,f18.6)') '  time step for dynamical '// &
            'model in seconds : ', dt
      write(stdout,'(a,f18.6)') '  time step for surface   '// &
            'model in seconds : ', dtsrf
      write(stdout,'(a,f18.6)') '  time step for cumulus   '// &
            'model in seconds : ', dtcum
      write(stdout,'(a,f18.6)') '  time step for radiation '// &
            'model in seconds : ', dtrad
      write(stdout,'(a,f18.6)') '  time step for emission  '// &
            'model in seconds : ', dtabem
      if ( ichem == 1 ) then
        write(stdout,'(a,f18.6)') '  time step for chemistry '// &
              'model in seconds : ', dtche
      end if
      write(stdout,*) 'Restart and output parameters'
      write(stdout,'(a,l11)') '  Restart run                       : ', ifrest
      write(stdout,'(a,i11)') '  Global start date (mdate0)        : ', mdate0
      write(stdout,'(a,i11)') '  Run start date (mdate1)           : ', mdate1
      write(stdout,'(a,i11)') '  Run end date (mdate2)             : ', mdate2
      write(stdout,'(a,a)') '  Output directory                  : ', &
        trim(dirout)
      write(stdout,'(a,a)') '  Output file name prefix           : ', &
        trim(prestr)
      write(stdout,'(a,l11)') '  Winds rotated to true north       : ', uvrotate
      write(stdout,'(a,l11)') '  Sync files after each write       : ', lsync
      write(stdout,'(a,i11)') '  Tendency diagnostics (idiag)      : ', idiag
      write(stdout,'(a,i11)') '  COSP simulator (icosp)            : ', icosp
      write(stdout,'(a,l11)') &
        '  Parallel NetCDF input             : ', do_parallel_netcdf_in
      write(stdout,'(a,l11)') &
        '  Parallel NetCDF output            : ', do_parallel_netcdf_out
      if ( diaghfs > 0 .and. diaghf > 0.0_rkx ) then
        write(stdout,'(a,i11)') '  High frequency ATM output from    : ', &
          diaghfs
        write(stdout,'(a,f11.4)') '  High frequency ATM output (hours) : ', &
          diaghf
      end if
      if ( idynamic < 3 ) then
        write(stdout,*) 'Dynamical core parameters'
        write(stdout,'(a,f11.6)') '  Time filter coefficient gnu1      : ', gnu1
        write(stdout,'(a,f11.6)') '  Time filter coefficient gnu2      : ', gnu2
        write(stdout,'(a,i11)') &
          '  Topography in diffusion           : ', diffu_hgtf
        write(stdout,'(a,f11.6)') '  Diffusion coefficient factor      : ', ckh
        write(stdout,'(a,f11.6)') &
          '  Dynamical diffusion factor        : ', adyndif
        write(stdout,'(a,l11)') &
          '  Off centering in advection        : ', upstream_mode
        write(stdout,'(a,f11.6)') &
          '  Off centering coefficient         : ', uoffc
        write(stdout,'(a,l11)') &
          '  Advection stability check         : ', stability_enhance
        write(stdout,'(a,f11.6)') &
          '  Max T gradient in advection (K)   : ', t_extrema
        write(stdout,'(a,f11.6)') &
          '  Max rel. QV gradient in advection : ', q_rel_extrema
        if ( idynamic == 1 ) then
          write(stdout,'(a,i11)') '  Number of split explicit modes    : ', &
            nsplit
          write(stdout,'(a,l11)') '  Standard atmosphere for modes     : ', &
            lstand
        else
          write(stdout,'(a,i11)') &
            '  Upper radiative boundary (ifupr)  : ', ifupr
          write(stdout,'(a,f11.6)') &
            '  Sound wave implicit factor nhbet  : ', nhbet
          write(stdout,'(a,f11.6)') &
            '  Sound wave divergence damp nhxkd  : ', nhxkd
          write(stdout,'(a,i11)') &
            '  Rayleigh damping (ifrayd)         : ', ifrayd
          if ( ifrayd == 1 ) then
            write(stdout,'(a,i11)') &
              '  Rayleigh damping top levels       : ', rayndamp
            write(stdout,'(a,f11.6)') &
              '  Rayleigh damping coefficient      : ', rayalpha0
            write(stdout,'(a,f11.4)') &
              '  Rayleigh damping depth (m)        : ', rayhd
          end if
        end if
      end if
      if ( irrtm == 1 ) then
        write(stdout,*) 'RRTM radiation parameters'
        write(stdout,'(a,i11)') &
          '  SW cloud optical properties (inflg: ', inflgsw
        write(stdout,'(a,i11)') &
          '  SW ice optical properties         : ', iceflgsw
        write(stdout,'(a,i11)') &
          '  SW liquid optical properties      : ', liqflgsw
        write(stdout,'(a,i11)') &
          '  LW cloud optical properties (inflg: ', inflglw
        write(stdout,'(a,i11)') &
          '  LW ice optical properties         : ', iceflglw
        write(stdout,'(a,i11)') &
          '  LW liquid optical properties      : ', liqflglw
        write(stdout,'(a,i11)') '  Cloud overlap (icld)              : ', icld
        write(stdout,'(a,i11)') '  Random number generator (irng)    : ', irng
        write(stdout,'(a,i11)') '  McICA (imcica)                    : ', imcica
        write(stdout,'(a,i11)') '  Radiation levels above top (nradfo: ', nradfo
        write(stdout,'(a,l11)') &
          '  Extend RRTM above model top       : ', rrtm_extend
      end if
      if ( iocncpl == 1 .or. iwavcpl == 1 .or. icopcpl == 1 ) then
        write(stdout,*) 'Coupling parameters'
        write(stdout,'(a,f11.4)') &
          '  Coupling time step (s)            : ', cpldt
        write(stdout,'(a,f11.4)') &
          '  Maximum roughness length (m)      : ', zomax
        write(stdout,'(a,f11.4)') &
          '  Maximum friction velocity (m/s)   : ', ustarmax
      end if
      if ( islab_ocean == 1 ) then
        write(stdout,*) 'Slab ocean parameters'
        write(stdout,'(a,l11)') &
          '  Q flux adjustment                 : ', do_qflux_adj
        write(stdout,'(a,l11)') &
          '  Restore SST                       : ', do_restore_sst
        write(stdout,'(a,f11.4)') &
          '  SST restore timescale (days)      : ', sst_restore_timescale
      end if
      if ( ichem == 1 ) then
        write(stdout,*) 'Chemistry parameters'
        write(stdout,'(a,a)') '  Chemistry simulation type         : ', &
          trim(chemsimtype)
        write(stdout,'(a,i11)') &
          '  Large scale wet removal           : ', ichremlsc
        write(stdout,'(a,i11)') &
          '  Convective wet removal            : ', ichremcvc
        write(stdout,'(a,i11)') &
          '  Dry deposition                    : ', ichdrdepo
        write(stdout,'(a,i11)') &
          '  Convective transport              : ', ichcumtra
        write(stdout,'(a,i11)') &
          '  Gas phase solver                  : ', ichsolver
        write(stdout,'(a,i11)') &
          '  Aerosol direct effect             : ', idirect
        write(stdout,'(a,i11)') &
          '  Aerosol indirect effect           : ', iindirect
        write(stdout,'(a,i11)') &
          '  Dust emission distribution        : ', ichdustemd
        write(stdout,'(a,i11)') &
          '  Dust parameters (ichdustparam)    : ', ichdustparam
        write(stdout,'(a,f11.6)') &
          '  Dust emission tuning factor       : ', rdstemfac
        write(stdout,'(a,i11)') &
          '  Diagnostic output                 : ', ichdiag
        write(stdout,'(a,i11)') &
          '  Surface source diagnostic         : ', ichsursrc
        write(stdout,'(a,i11)') &
          '  Chemical boundary conditions      : ', ichebdy
        write(stdout,'(a,i11)') &
          '  Photolysis cloud effect           : ', ichjphcld
        write(stdout,'(a,i11)') &
          '  Biogenic NOx emission             : ', ichbion
        write(stdout,'(a,i11)') '  Smoke emission (ismoke)           : ', ismoke
        write(stdout,'(a,f11.6)') &
          '  Organic carbon emission factor    : ', rocemfac
        write(stdout,'(a,i11)') &
          '  Lightning NOx                     : ', ichlinox
        write(stdout,'(a,i11)') &
          '  Snow darkening                    : ', isnowdark
        write(stdout,'(a,i11)') &
          '  Chemistry cold start              : ', ichecold
        write(stdout,'(a,l11)') &
          '  Carbon aging control              : ', carb_aging_control
        write(stdout,'(a,l11)') &
          '  Carbon aging check (chechgact)    : ', chechgact
      end if
    end if

    if ( nsg > 1 ) then
      if ( irceideal == 1 ) then
        call fatal(__FILE__,__LINE__, &
          'The idealized cases can run only with nsg == 1')
      end if
      call read_subdomain_info(mdsub%ht,mdsub%lndcat,mdsub%lndtex,mdsub%mask, &
               mdsub%area,mdsub%xlat,mdsub%xlon,mdsub%dhlake,mdsub%xlat_bnds, &
               mdsub%xlon_bnds)
      mdsub%ht = mdsub%ht*egrav
    else
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        mdsub%ht(1,j,i) = mddom%ht(j,i)*egrav
        mdsub%lndcat(1,j,i) = mddom%lndcat(j,i)
        mdsub%lndtex(1,j,i) = mddom%lndtex(j,i)
        mdsub%xlat(1,j,i) = mddom%xlat(j,i)
        mdsub%xlon(1,j,i) = mddom%xlon(j,i)
        mdsub%mask(1,j,i) = mddom%mask(j,i)
        mdsub%area(1,j,i) = mddom%area(j,i)
      end do
      if ( lakemod == 1 ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2 )
          mdsub%dhlake(1,j,i) = mddom%dhlake(j,i)
        end do
      end if
    end if
    !
    ! Compute diffusion halo for idynamic /= 3
    !
    if ( idynamic /= 3 ) then
      if ( idiffu == 1 ) then
        idif = 2
      else if ( idiffu == 2 ) then
        idif = 1
      else if ( idiffu == 3 ) then
        idif = 3
      else
        call fatal(__FILE__,__LINE__, &
          'INCORRECT DIFFUSION SCHEME! CHECK IDIFFU IN NAMELIST')
      end if
    end if
    !
    !------invert mapscale factors and convert hgt to geopotential
    !
    do concurrent ( j = jde1:jde2, i = ide1:ide2 )
      mddom%ht(j,i)   = mddom%ht(j,i)*egrav
    end do
    if ( idynamic == 3 ) then
      do concurrent ( j = jde1:jde2, i = ide1:ide2 )
        mddom%htu(j,i) = mddom%htu(j,i)*egrav
        mddom%htv(j,i) = mddom%htv(j,i)*egrav
      end do
    else
      do concurrent ( j = jde1:jde2, i = ide1:ide2 )
        mddom%msfd(j,i) = d_one/mddom%msfd(j,i)
        mddom%msfx(j,i) = d_one/mddom%msfx(j,i)
      end do
      do concurrent ( j = jdi1:jdi2, i = idi1:idi2 )
        mddom%dmsf(j,i) = d_one/(mddom%msfd(j,i)*mddom%msfd(j,i)*dx16)
        mddom%xmsf(j,i) = d_one/(mddom%msfx(j,i)*mddom%msfx(j,i)*dx4)
      end do
      call exchange(mddom%msfx,idif,jde1,jde2,ide1,ide2)
      call exchange(mddom%msfd,idif,jde1,jde2,ide1,ide2)
    end if
    !
    !-----compute half sigma levels.
    !
    if ( idynamic == 3 ) then
      call model_zitaf(zita,mo_ztop,mo_h)
      call model_zitah(zitah,mo_ztop,mo_h)
      mo_dzita = zita(kz)
      sigma = sigmazita(zita,mo_ztop)
      hsigma = sigmazita(zitah,mo_ztop)
      ak = md_ak(zitah,mo_ztop,mo_h)
      bk = md_bk(zitah,mo_ztop,mo_a0)
      do k = 1, kz
        dsigma(k) = (sigma(k+1) - sigma(k))
      end do
    else
      do k = 1, kz
        hsigma(k) = (sigma(k+1) + sigma(k))*d_half
        dsigma(k) = (sigma(k+1) - sigma(k))
      end do
    end if

    call exchange(mddom%xlat,1,jde1,jde2,ide1,ide2)
    call exchange(mddom%xlon,1,jde1,jde2,ide1,ide2)
    call exchange(mddom%ht,2,jde1,jde2,ide1,ide2)
    !
    !-----compute land/water mask
    !
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      if ( mddom%mask(j,i) > 0.1_rkx ) then
        mddom%ldmsk(j,i) = 1
      else
        mddom%ldmsk(j,i) = 0
      end if
    end do
    !
    !-----compute land/water mask on subgrid space
    !
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( mdsub%mask(n,j,i) > 0.1_rkx ) then
        mdsub%ldmsk(n,j,i) = 1
      else
        mdsub%ldmsk(n,j,i) = 0
      end if
    end do
    !
    ! Initializations
    !
    if ( idynamic /= 3 ) then
      call init_advection
      if ( isladvec == 1 ) then
        call init_sladvection
      end if
    end if
    call init_slice
    call init_micro
    if ( ichem == 1 ) then
      call init_chem
      do n = 1, ntr
        call bcast(chtrname(n),6)
      end do
    end if
    call init_surface_model
    call init_cumulus
    call init_radiation
    if ( islab_ocean == 1 ) then
      call allocate_mod_slabocean
      call init_slabocean(sfs,mddom%lndcat,fsw,flw,mddom%xlon,mddom%xlat)
    end if

    if ( idynamic == 2 ) then
      call make_reference_atmosphere
      call compute_full_coriolis_coefficients
    else if ( idynamic == 3 ) then
      call compute_moloch_static
    end if
    !
    ! Setup Boundary condition routines.
    !
    call setup_bdycon
    if ( ichem == 1 ) call setup_che_bdycon

    if ( idynamic /= 3 ) then
      if ( iboudy < 0 .or. iboudy > 6 ) then
        call fatal(__FILE__,__LINE__, &
                   'UNSUPPORTED BDY SCHEME.')
      end if
    end if

    if ( myid == italk ) then
      write(stdout,*) 'Domain grid parameters:'
      write(stdout,'(a,a)') '  Map Projection        : ',iproj
      write(stdout,'(a,i4,a,i4,a,i3)') &
        '  Dot Grid Full Extent  : ',jx,'x',iy,'x',kz
      if ( idynamic /= 3 ) then
        write(stdout,'(a,f11.6,a)') '  Model Top Pressure    : ',ptop,' cb'
      end if
      write(stdout,'(a,f11.6,a)') '  Model Grid Spacing    : ',ds,' km'
      write(stdout,'(a,f11.6,a)') '  Proj Center Latitude  : ',clat,' deg'
      write(stdout,'(a,f11.6,a)') '  Proj Center longitude : ',clon,' deg'
      if ( iproj == 'ROTMER' .or. iproj == 'ROTLLR' ) then
        write(stdout,'(a,f11.6,a)') '  Pole Latitude         : ',plat,' deg'
        write(stdout,'(a,f11.6,a)') '  Pole longitude        : ',plon,' deg'
      else if ( iproj == 'LAMCON' ) then
        write(stdout,'(a,f11.6,a)') '  True Latitude 1       : ',truelatl,' deg'
        write(stdout,'(a,f11.6,a)') '  True Latitude 2       : ',truelath,' deg'
      end if
    end if

    if ( myid == italk ) then
      if ( idynamic /= 3 ) then
        if ( idiffu == 1 ) then
          write(stdout,*) 'Fourth order / second order boundary diffusion'
        else if ( idiffu == 2 ) then
          write(stdout,*) 'Fourth order diffusion LeVeque Laplacian'
        else if ( idiffu == 3 ) then
          write(stdout,*) 'Sixth order diffusion with flux limiter'
        end if
      end if
      if ( ibltyp == 1 ) then
        write(stdout,*) 'Holtslag PBL Scheme'
        write(stdout,'(a,f11.6)') '  ricr_ocn     = ', ricr_ocn
        write(stdout,'(a,f11.6)') '  ricr_lnd     = ', ricr_lnd
        write(stdout,'(a,f11.6)') '  zhnew_fac    = ', zhnew_fac
        write(stdout,'(a,l11)') '  lmoistn2     = ', lmoistn2
        write(stdout,'(a,l11)') '  lsctop       = ', lsctop
      else if ( ibltyp == 2 ) then
        write(stdout,*) 'UW TCM Parameters'
        write(stdout,'(a,f11.6)') '  rstbl     = ', rstbl
        write(stdout,'(a,f11.6)') '  atwo      = ', atwo
        write(stdout,'(a,f11.6)') '  czero     = ', czero
        write(stdout,'(a,f11.6)') '  nuk       = ', nuk
      else if ( ibltyp == 3 ) then
        write(stdout,*) 'GFS PBL Scheme'
      else if ( ibltyp == 4 ) then
        write(stdout,*) 'MYJ PBL Scheme'
      else if ( ibltyp == 5 ) then
        write(stdout,*) 'Shin and Hong PBL Scheme'
      else
        write(stdout,*) &
          'Model frictionless and insulated for the lower boundary.'
      end if
      write(stdout,*) 'Cloud fraction schemes parameters'
      if ( icldfrac == 0 ) then
        write(stdout,'(a,f11.6,a,f11.6)')                      &
            '  Relative humidity thresholds: Land = ',rh0land, &
            ' Ocean = ',rh0oce
      end if
      write(stdout,'(a,f11.6)') &
          '  Conv. CF UMF factor deep cumulus  : ', kfac_deep
      write(stdout,'(a,f11.6)') &
          '  Conv. CF UMF factor shallow cumul.: ', kfac_shal
      write(stdout,'(a,f11.6)') &
          '  In-cloud water factor (radiation) : ', cldinhom
      write(stdout,'(a,f11.6)') &
          '  In-cloud ice factor (radiation)   : ', cldinhom_ice
      write(stdout,'(a,i2)') &
          '  Ice effective radius formulation  : ', icldrei
      write(stdout,'(a,i2)') &
          '  CCM SW partial cloud formulation  : ', iccmswcld
      write(stdout,'(a,f11.6)') &
          '  CCN mean critical radius          : ', rcrit
      write(stdout,'(a,es11.4)') &
          '  CCN coefficient                   : ', coef_ccn
      write(stdout,'(a,f11.6)') &
          '  Conv. CF UMF factor k2            : ', k2_const
      write(stdout,'(a,i11)') &
          '  Conv. CF formula                  : ', iconvcf
      write(stdout,'(a,l11)') &
          '  Vavrus-Waliser Arctic cloud fix   : ', larcticcorr
      if ( ipptls == 2 ) then
        write(stdout,*) 'NoTo microphysics parameters'
        write(stdout,'(a,l11)') '  Statistics output                 : ', stats
        write(stdout,'(a,l11)') &
          '  Budget check                      : ', budget_compute
        write(stdout,'(a,i11)') &
          '  Autoconversion scheme             : ', iautoconv
        write(stdout,'(a,es11.4)') &
          '  Autoconversion rate Kessler       : ', auto_rate_kessl
        write(stdout,'(a,es11.4)') &
          '  Liquid autoconversion (rkconv)    : ', rkconv
        write(stdout,'(a,es11.4)') &
          '  Ice autoconversion (skconv)       : ', skconv
        write(stdout,'(a,f11.6)') &
          '  Min precipitation coverage        : ', rcovpmin
        write(stdout,'(a,es11.4)') &
          '  Rain evaporation (rpecons)        : ', rpecons
        write(stdout,'(a,es11.4)') &
          '  Cloud diffusion (rcldiff)         : ', rcldiff
        if ( icldfrac == 8 ) then
          write(stdout,'(a,es11.4)') &
            '  Ice cloud erosion (rcldiffp)      : ', rcldiffp
        end if
      end if
    end if
    !
    !-----compute the vertical interpolation coefficients for t and qv.
    !
    twt(1,1) = d_zero
    twt(1,2) = d_zero
    qcon(1) = d_zero
    do k = 2, kz
      twt(k,1) = (sigma(k)-hsigma(k-1))/(hsigma(k)-hsigma(k-1))
      twt(k,2) = d_one - twt(k,1)
      qcon(k) = (sigma(k)-hsigma(k))/(hsigma(k-1)-hsigma(k))
    end do

    if ( any(icup == 2) ) then
      if ( myid == italk ) then
        write(stdout,*) 'Grell-Freitas-Li Convection Scheme used.'
        write(stdout,'(a,i11)') '  Deep closure (grell_closure)  : ', &
          grell_closure
        write(stdout,'(a,l11)') '  Shallow (grell_shallow)       : ', &
          grell_shallow
        write(stdout,'(a,f11.4)') '  Detrainment (grell_clwdet)    : ', &
          grell_clwdet
        write(stdout,'(a,2es11.3)') '  Autoconversion ocean, land    : ', &
          grell_c0_ocn, grell_c0_lnd
        write(stdout,'(a,es11.3)') '  Entrainment (grell_entr)      : ', &
          grell_entr
        write(stdout,'(a,2f11.4)') '  Downdraft edtmin, edtmax      : ', &
          grell_edtmin, grell_edtmax
        write(stdout,'(a,f11.4)') '  Max cap depth (grell_capmax)  : ', &
          grell_capmax
        write(stdout,'(a,f11.4)') '  Rain evaporation (evfact)     : ', &
          grell_evfact
        write(stdout,'(a,f11.4)') '  Ice temperature (grell_tcrit) : ', &
          grell_tcrit
        if ( grell_shallow ) then
          write(stdout,'(a,3es11.3)') '  Shallow c0, clwdet, entr      : ', &
            grell_c0_shal, grell_clwdet_shal, grell_entr_shal
        end if
      end if
      if ( grell_closure < 0 .or. grell_closure > 16 ) then
        write(stderr,*) 'Unknown closure for Grell: ', grell_closure
        call fatal(__FILE__,__LINE__,'PARAMETER ERROR')
      end if
      if ( grell_clwdet < 0.0_rkx .or. grell_clwdet_shal < 0.0_rkx ) then
        write(stderr,*) 'Negative Grell detrainment: ', &
          grell_clwdet, grell_clwdet_shal
        call fatal(__FILE__,__LINE__,'PARAMETER ERROR')
      end if
      if ( grell_c0_ocn < 0.0_rkx .or. grell_c0_lnd < 0.0_rkx .or. &
           grell_c0_shal < 0.0_rkx ) then
        write(stderr,*) 'Negative Grell autoconversion rate'
        call fatal(__FILE__,__LINE__,'PARAMETER ERROR')
      end if
      if ( grell_entr <= 0.0_rkx .or. grell_entr_shal <= 0.0_rkx ) then
        write(stderr,*) 'Grell entrainment rate must be positive'
        call fatal(__FILE__,__LINE__,'PARAMETER ERROR')
      end if
      if ( grell_edtmin < 0.0_rkx .or. grell_edtmax < grell_edtmin ) then
        write(stderr,*) 'Grell edtmin, edtmax not valid: ', &
          grell_edtmin, grell_edtmax
        call fatal(__FILE__,__LINE__,'PARAMETER ERROR')
      end if
    end if
    if ( any(icup == 4) ) then
      if ( myid == italk ) then
        write(stdout,*) 'Emanuel (1991) Convection Scheme V4.3C used.'
        write(stdout,'(a,i3)')    '  Min Convection origin             : ', &
          minorig
        write(stdout,'(a,f11.6)') '  Autoconversion Threshold (ocean)  : ', &
          elcrit_ocn
        write(stdout,'(a,f11.6)') '  Autoconversion Threshold (land)   : ', &
          elcrit_lnd
        write(stdout,'(a,f11.6)') &
          '  Autoconversion Threshold to zero  : ',tlcrit
        write(stdout,'(a,f11.6)') '  Entrainment Coefficient           : ',entp
        write(stdout,'(a,f11.6)') '  Fractional area of uns. downdraft : ',sigd
        write(stdout,'(a,f11.6)') '  Fraction of precip. outside cloud : ',sigs
        write(stdout,'(a,f11.6)') &
          '  Rain evaporation coefficient      : ',coeffr
        write(stdout,'(a,f11.6)') &
          '  Snow evaporation coefficient      : ',coeffs
        write(stdout,'(a,f11.6)') '  Convective momentum transport coef: ',cu
        write(stdout,'(a,f11.6)') '  Downdraft velocity scale          : ',betae
        write(stdout,'(a,f11.6)') '  Max negative perturbation blw LFC : ',dtmax
        write(stdout,'(a,f11.6)') &
          '  Quasi-equilibrium approach rate 1 : ',alphae
        write(stdout,'(a,f11.6)') '  Quasi-equilibrium approach rate 2 : ',damp
        write(stdout,'(a,f11.6)') '  Precipitation efficienct (land)   : ', &
          epmax_lnd
        write(stdout,'(a,f11.6)') '  Precipitation efficienct (ocean)  : ', &
          epmax_ocn
        write(stdout,'(a,i11)') &
          '  Stochastic parameterization       : ', istochastic
        if ( istochastic == 1 ) then
          write(stdout,'(a,f11.6)') &
            '  Prec. efficiency land min         : ', epmax_lnd_min
          write(stdout,'(a,f11.6)') &
            '  Prec. efficiency land max         : ', epmax_lnd_max
          write(stdout,'(a,f11.6)') &
            '  Autoconv. threshold land min      : ', elcrit_lnd_min
          write(stdout,'(a,f11.6)') &
            '  Autoconv. threshold land max      : ', elcrit_lnd_max
          write(stdout,'(a,f11.6)') &
            '  Precip. outside cloud min         : ', sigs_min
          write(stdout,'(a,f11.6)') &
            '  Precip. outside cloud max         : ', sigs_max
          write(stdout,'(a,f11.6)') &
            '  Unsaturated downdraft min         : ', sigd_min
          write(stdout,'(a,f11.6)') &
            '  Unsaturated downdraft max         : ', sigd_max
        end if
      end if
    end if
    if ( any(icup == 5)  ) then
      if ( myid == italk ) then
        write(stdout,*) 'Tiedtke (1986) Convection Scheme used.'
        write(stdout,'(a,f11.6)') &
          '  Entrainment rate pen. conv. land  : ',entrpen_lnd
        write(stdout,'(a,f11.6)') &
          '  Entrainment rate pen. conv. ocean : ',entrpen_ocn
        write(stdout,'(a,es11.4)') &
          '  Detrainment rate pen. conv. land  : ', detrpen_lnd
        write(stdout,'(a,es11.4)') &
          '  Detrainment rate pen. conv. ocean : ', detrpen_ocn
        write(stdout,'(a,es11.4)') &
          '  Entrainment rate downdrafts       : ', entrdd
        write(stdout,'(a,f11.6)') &
          '  Shallow entrainment factor        : ', entshalp
        write(stdout,'(a,f11.6)') &
          '  Conv. cover rain evap. land       : ', rcuc_lnd
        write(stdout,'(a,f11.6)') &
          '  Conv. cover rain evap. ocean      : ', rcuc_ocn
        write(stdout,'(a,es11.4)') &
          '  Rain evap. below cloud land       : ', rcpec_lnd
        write(stdout,'(a,es11.4)') &
          '  Rain evap. below cloud ocean      : ', rcpec_ocn
        write(stdout,'(a,f11.6)') &
          '  Critical RH rain evap. land       : ', rhebc_lnd
        write(stdout,'(a,f11.6)') &
          '  Critical RH rain evap. ocean      : ', rhebc_ocn
        write(stdout,'(a,es11.4)') &
          '  Cloud water to rain land          : ', rprc_lnd
        write(stdout,'(a,es11.4)') &
          '  Cloud water to rain ocean         : ', rprc_ocn
        write(stdout,'(a,l11)') '  Penetrative convection            : ', lmfpen
        write(stdout,'(a,l11)') '  Midlevel convection               : ', lmfmid
        write(stdout,'(a,l11)') '  Shallow convection                : ', lmfscv
        write(stdout,'(a,l11)') '  Downdrafts                        : ', lmfdd
        write(stdout,'(a,l11)') '  Prognostic cloud scheme           : ', lepcld
        write(stdout,'(a,l11)') &
          '  Cumulus friction                  : ', lmfdudv
        write(stdout,'(a,l11)') &
          '  Kinetic energy dissipation        : ', lmfuvdis
        write(stdout,'(a,l11)') &
          '  Tracer transport                  : ', lmftrac
        write(stdout,'(a,l11)') &
          '  Smoothed tracer mass fluxes       : ', lmfsmooth
        write(stdout,'(a,l11)') &
          '  Grant w* shallow closure          : ', lmfwstar
        write(stdout,'(a,l11)') &
          '  PBL CAPE in deep closure          : ', lmfcapebl
        write(stdout,'(a,f11.2)') &
          '  CAPE closure time scale factor    : ', rtaufac
        write(stdout,'(a,f11.2)') &
          '  Moisture convergence closure      : ', rcapqadv
      end if
    end if
    if ( any(icup == 6)  ) then
      if ( myid == italk ) then
        write(stdout,*) 'Kain Fritsch scheme used.'
        write(stdout,'(a,f11.6)') &
          '  Entrainment rate            : ', kf_entrate
        write(stdout,'(a,f11.6)') &
          '  Conversion rate             : ', kf_convrate
        write(stdout,'(a,f11.6)') &
          '  Updraft start elevation     : ', kf_dpp
        write(stdout,'(a,f11.6)') &
          '  CAPE removal time max.      : ', kf_max_dtcape
        write(stdout,'(a,i11)') &
          '  Trigger function            : ', kf_trigger
        write(stdout,'(a,f11.6)') &
          '  Trigger RH threshold        : ', kf_rhtrig
        write(stdout,'(a,2f11.3)') &
          '  Updraft radius min, max     : ', kf_rad_min, kf_rad_max
        write(stdout,'(a,l11)') &
          '  Updraft radius from LCL     : ', kf_radlcl
        write(stdout,'(a,l11)') &
          '  Multiscale KF cloud         : ', kf_cldrad
        write(stdout,'(a,f11.6)') &
          '  KF cloud water fraction     : ', kf_cldwfac
        write(stdout,'(a,i11)') &
          '  Stochastic parameterization       : ', istochastic
        if ( istochastic == 1 ) then
          write(stdout,'(a,f11.6)') &
            '  Stochastic radius sigma           : ', rad_sigma
        end if
      end if
    end if

    call init_pblscheme
    !
    ! Convective Cloud Cover
    !
    clfrcv = cu_cfmax(ds)
    if ( myid == italk ) then
      write(stdout,*) &
        'Convective Cloud Cover parameters after resolution scaling'
      write(stdout,'(a,f11.6)') '  Maximum Convective Cloud Cover : ',clfrcv
    end if

    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      if ( isocean(mddom%lndcat(j,i)) ) then
        rh0(j,i)   = rh0oce
      else
        rh0(j,i)   = rh0land
      end if
    end do

    !
    ! Setup Holtslag PBL Critical Richardson Number
    !
    if ( ibltyp == 1 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        if ( isocean(mddom%lndcat(j,i)) ) then
          ricr(j,i) = ricr_ocn
        else
          ricr(j,i) = ricr_lnd
        end if
      end do
    end if
    if ( myid == italk ) then
      write(stdout,*) &
        'The surface energy budget is used to calculate the ground temperature.'
      write(stdout,'(a,f5.0,a)') &
        ' The radiation is computed every ',dtrad/60.0_rkx,' minutes.'

      if ( idynamic /= 3 ) then
        if ( iboudy == 0 ) then
          write(stdout,*) 'The lateral boundary conditions are fixed.'
        else if ( iboudy == 1 ) then
          write(stdout,*) 'Relaxation boundary conditions (linear method)'
        else if ( iboudy == 2 ) then
          write(stdout,*) 'Time dependent boundary conditions are used.'
        else if ( iboudy == 3 ) then
          write(stdout,*) 'Inflow/outflow boundary conditions are used.'
        else if ( iboudy == 4 ) then
          write(stdout,*) 'Sponge boundary conditions are used.'
        else if ( iboudy == 5 ) then
          write(stdout,*) 'Relaxation boundary conditions (exponential method)'
        else if ( iboudy == 6 ) then
          write(stdout,*) 'Relaxation boundary conditions (sinusoidal method)'
        end if

        write(stdout,'(a,7x,a,11x,a,6x,a,7x,a,7x,a,9x,a)') '# k','sigma','a',&
          'dsigma','twt(1)','twt(2)','qcon'

        do k = 1, kz
          write(stdout, &
            '(1x,i2,5x,f7.4,5x,f7.4,5x,f7.4,5x,f8.4,5x,f8.4,5x,f8.4)') &
            k, sigma(k), hsigma(k), dsigma(k), twt(k,1), twt(k,2), qcon(k)
        end do
        write(stdout,'(1x,i2,5x,f7.4)') kzp1, sigma(kzp1)
      end if
    end if

    if ( itweak == 1 ) then
      if ( myid == italk ) then
        write(stdout,*) 'TWEAKING OF DATA ENABLED!'
        write(stdout,*) 'THIS RUN IS TO BE CONSIDERED A NON STANDARD SCENARIO!'
        if ( itweak_temperature == 1 ) then
          write(stdout,'(a,f11.6,a)') ' Value added to temperature      : ', &
                  temperature_tweak, ' K'
        end if
        if ( itweak_sst == 1 ) then
          write(stdout,'(a,f11.6,a)') ' Value added to SST              : ', &
                  sst_tweak, ' K'
        end if
        if ( itweak_solar_irradiance == 1 ) then
          write(stdout,'(a,f11.6,a)') ' Value added to solar irradiance : ', &
                  solar_tweak, ' W m-2'
        end if
        if ( itweak_greenhouse_gases == 1 ) then
          write(stdout,'(a,f11.6)') ' CO2 concentration factor        : ', &
                  gas_tweak_factors(1)
          write(stdout,'(a,f11.6)') ' CH4 concentration factor        : ', &
                  gas_tweak_factors(2)
          write(stdout,'(a,f11.6)') ' N2O concentration factor        : ', &
                  gas_tweak_factors(3)
          write(stdout,'(a,f11.6)') ' CFC11 concentration factor      : ', &
                  gas_tweak_factors(4)
          write(stdout,'(a,f11.6)') ' CFC12 concentration factor      : ', &
                  gas_tweak_factors(5)
        end if
      end if
    end if

#ifdef OASIS
   l_cpl_im_sst  = ( ioasiscpl == 1 ) .and. ( l_cpl_im_sst )
   l_cpl_im_wz0  = ( ioasiscpl == 1 ) .and. ( l_cpl_im_wz0 )
   l_cpl_im_wust = ( ioasiscpl == 1 ) .and. ( l_cpl_im_wust )
   l_cpl_ex_u10m = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_u10m )
   l_cpl_ex_v10m = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_v10m )
   l_cpl_ex_wspd = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_wspd )
   l_cpl_ex_wdir = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_wdir )
   l_cpl_ex_t2m  = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_t2m )
   l_cpl_ex_q2m  = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_q2m )
   l_cpl_ex_slp  = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_slp )
   l_cpl_ex_taux = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_taux )
   l_cpl_ex_tauy = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_tauy )
   l_cpl_ex_z0   = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_z0 )
   l_cpl_ex_ustr = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_ustr )
   l_cpl_ex_evap = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_evap )
   l_cpl_ex_prec = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_prec )
   l_cpl_ex_nuwa = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_nuwa )
   l_cpl_ex_ulhf = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_ulhf )
   l_cpl_ex_ushf = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_ushf )
   l_cpl_ex_uwlw = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_uwlw )
   l_cpl_ex_dwlw = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_dwlw )
   l_cpl_ex_nulw = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_nulw )
   l_cpl_ex_uwsw = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_uwsw )
   l_cpl_ex_dwsw = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_dwsw )
   l_cpl_ex_ndsw = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_ndsw )
   l_cpl_ex_rhoa = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_rhoa )
!  l_cpl_im_sit  = ( ioasiscpl == 1 ) .and. ( l_cpl_im_sit )
!  l_cpl_ex_t10m = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_t10m )
!  l_cpl_ex_q10m = ( ioasiscpl == 1 ) .and. ( l_cpl_ex_q10m )
   ! OASIS field +++
   if ( ioasiscpl == 1 ) then
     if ( myid == italk ) then
       write(stdout,*) 'OASIS COUPLING ENABLED!'
       write(stdout,*) 'Component name is: ', comp_name
       write(stdout,"(A,I2)") '   Component id is: ', comp_id
       write(stdout,*) '      Sync lag is: ', oasis_sync_lag
       write(stdout,'(a,l2)') '   Write grids: ', l_write_grids
       write(stdout,'(a,i2)') '   Restart option: ', write_restart_option
       write(stdout,*) 'OASIS coupling fields:'
       if ( l_cpl_im_sst ) write(stdout,*) '  import RCM_SST'
       if ( l_cpl_im_wz0 ) write(stdout,*) '  import RCM_WZ0'
       if ( l_cpl_im_wust ) write(stdout,*) '  import RCM_WUST'
       if ( l_cpl_ex_u10m ) write(stdout,*) '  export RCM_U10M'
       if ( l_cpl_ex_v10m ) write(stdout,*) '  export RCM_V10M'
       if ( l_cpl_ex_wspd ) write(stdout,*) '  export RCM_WSPD'
       if ( l_cpl_ex_wdir ) write(stdout,*) '  export RCM_WDIR'
       if ( l_cpl_ex_t2m ) write(stdout,*) '  export RCM_T2M'
       if ( l_cpl_ex_q2m ) write(stdout,*) '  export RCM_Q2M'
       if ( l_cpl_ex_slp ) write(stdout,*) '  export RCM_SLP'
       if ( l_cpl_ex_taux ) write(stdout,*) '  export RCM_TAUX'
       if ( l_cpl_ex_tauy ) write(stdout,*) '  export RCM_TAUY'
       if ( l_cpl_ex_z0 ) write(stdout,*) '  export RCM_Z0'
       if ( l_cpl_ex_ustr ) write(stdout,*) '  export RCM_USTR'
       if ( l_cpl_ex_evap ) write(stdout,*) '  export RCM_EVAP'
       if ( l_cpl_ex_prec ) write(stdout,*) '  export RCM_PREC'
       if ( l_cpl_ex_nuwa ) write(stdout,*) '  export RCM_NUWA'
       if ( l_cpl_ex_ulhf ) write(stdout,*) '  export RCM_ULHF'
       if ( l_cpl_ex_ushf ) write(stdout,*) '  export RCM_USHF'
       if ( l_cpl_ex_uwlw ) write(stdout,*) '  export RCM_UWLW'
       if ( l_cpl_ex_dwlw ) write(stdout,*) '  export RCM_DWLW'
       if ( l_cpl_ex_nulw ) write(stdout,*) '  export RCM_NULW'
       if ( l_cpl_ex_uwsw ) write(stdout,*) '  export RCM_UWSW'
       if ( l_cpl_ex_dwsw ) write(stdout,*) '  export RCM_DWSW'
       if ( l_cpl_ex_ndsw ) write(stdout,*) '  export RCM_NDSW'
       if ( l_cpl_ex_rhoa ) write(stdout,*) '  export RCM_RHOA'
       ! OASIS field +++
#ifdef ECLM
       if ( l_cpl_ex_tatm ) write(stdout,*) '  export RCM_TATM'
       if ( l_cpl_ex_uatm ) write(stdout,*) '  export RCM_UATM'
       if ( l_cpl_ex_vatm ) write(stdout,*) '  export RCM_VATM'
       if ( l_cpl_ex_qatm ) write(stdout,*) '  export RCM_QATM'
       if ( l_cpl_ex_hgt ) write(stdout,*) '  export RCM_HGT'
       if ( l_cpl_ex_patm ) write(stdout,*) '  export RCM_PATM'
       if ( l_cpl_ex_dwrlwf ) write(stdout,*) '  export RCM_DWRLWF'
       if ( l_cpl_ex_swdir ) write(stdout,*) '  export RCM_SWDIR'
       if ( l_cpl_ex_swdif ) write(stdout,*) '  export RCM_SWDIF'
       if ( l_cpl_ex_rainf ) write(stdout,*) '  export RCM_RAINF'
       if ( l_cpl_ex_snow ) write(stdout,*) '  export RCM_SNOW'
       if ( l_cpl_im_t2m ) write(stdout,*) '  import RCM_T2M_In'
       if ( l_cpl_im_q2m ) write(stdout,*) '  import RCM_Q2M_In'
       if ( l_cpl_im_u10m ) write(stdout,*) '  import RCM_U10M_In'
       if ( l_cpl_im_sent ) write(stdout,*) '  import RCM_SENT'
       if ( l_cpl_im_evpr ) write(stdout,*) '  import RCM_EVPR'
       if ( l_cpl_im_ram1 ) write(stdout,*) '  import RCM_RAM1'
       if ( l_cpl_im_rah1 ) write(stdout,*) '  import RCM_RAH1'
       if ( l_cpl_im_taux ) write(stdout,*) '  import RCM_TAUX_In'
       if ( l_cpl_im_tauy ) write(stdout,*) '  import RCM_TAUY_In'
       if ( l_cpl_im_sncv ) write(stdout,*) '  import RCM_SNCV'
       if ( l_cpl_im_wt ) write(stdout,*) '  import RCM_WT'
       if ( l_cpl_im_zo ) write(stdout,*) '  import RCM_ZO'
       if ( l_cpl_im_tlef ) write(stdout,*) '  import RCM_TLEF'
       if ( l_cpl_im_albei ) write(stdout,*) '  import RCM_ALBEI'
       if ( l_cpl_im_albed ) write(stdout,*) '  import RCM_ALBED'
       if ( l_cpl_im_albei_2 ) write(stdout,*) '  import RCM_ALBEI_2'
       if ( l_cpl_im_albed_2 ) write(stdout,*) '  import RCM_ALBED_2'
       if ( l_cpl_im_fluxch4 ) write(stdout,*) '  import RCM_FLUXCH4'
       if ( l_cpl_im_tlai ) write(stdout,*) '  import RCM_TLAI'
       if ( l_cpl_im_roff ) write(stdout,*) '  import RCM_ROFF'
       if ( l_cpl_im_srfroff ) write(stdout,*) '  import RCM_SRFROFF'
       if ( l_cpl_im_snwmelt ) write(stdout,*) '  import RCM_SNWMELT'
       if ( l_cpl_im_tgrd ) write(stdout,*) '  import RCM_TGRD'
       if ( l_cpl_im_tgbb ) write(stdout,*) '  import RCM_TGBB'
       if ( l_cpl_im_h2o10cm ) write(stdout,*) '  import RCM_H2O10CM'
       if ( l_cpl_im_flxvoc ) write(stdout,*) '  import RCM_FLXVOC'
       if ( l_cpl_im_flxdst ) write(stdout,*) '  import RCM_FLXDST'
       if ( l_cpl_im_ddvel ) write(stdout,*) '  import RCM_DDVEL'
       if ( l_cpl_im_tsoi ) write(stdout,*) '  import RCM_TSOI'
       if ( l_cpl_im_h2ovol ) write(stdout,*) '  import RCM_H2OVOL'
       if ( l_cpl_im_h2oliq ) write(stdout,*) '  import RCM_H2OLIQ'
       if ( l_cpl_im_h2oice ) write(stdout,*) '  import RCM_H2OICE'
       if ( l_cpl_im_ustar ) write(stdout,*) '  import RCM_USTAR'
       if ( l_cpl_im_br ) write(stdout,*) '  import RCM_BR'
       if ( l_cpl_im_hfso ) write(stdout,*) '  import RCM_HFSO'
       write(stdout,'(a,i4)') '   eCLM soil layers   : ', oasis_nlevsoi
       write(stdout,'(a,i4)') '   eCLM dry dep. spec.: ', oasis_nddvel
       write(stdout,*) '   eCLM MEGAN compounds: ', &
         ( trim(oasis_megan_cmp(k))//' ', k = 1, &
           count(oasis_megan_cmp /= ' ') )
#endif
     end if
     if ( .not. l_cpl_im_sst  .and. &
          .not. l_cpl_im_wz0  .and. &
          .not. l_cpl_im_wust .and. &
          .not. l_cpl_ex_u10m .and. &
          .not. l_cpl_ex_v10m .and. &
          .not. l_cpl_ex_wspd .and. &
          .not. l_cpl_ex_wdir .and. &
          .not. l_cpl_ex_t2m  .and. &
          .not. l_cpl_ex_q2m  .and. &
          .not. l_cpl_ex_slp  .and. &
          .not. l_cpl_ex_taux .and. &
          .not. l_cpl_ex_tauy .and. &
          .not. l_cpl_ex_z0   .and. &
          .not. l_cpl_ex_ustr .and. &
          .not. l_cpl_ex_evap .and. &
          .not. l_cpl_ex_prec .and. &
          .not. l_cpl_ex_nuwa .and. &
          .not. l_cpl_ex_ulhf .and. &
          .not. l_cpl_ex_ushf .and. &
          .not. l_cpl_ex_uwlw .and. &
          .not. l_cpl_ex_dwlw .and. &
          .not. l_cpl_ex_nulw .and. &
          .not. l_cpl_ex_uwsw .and. &
          .not. l_cpl_ex_dwsw .and. &
          .not. l_cpl_ex_ndsw .and. &
#ifndef ECLM
          .not. l_cpl_ex_rhoa &
!         .not. l_cpl_im_sit  .and. &
!         .not. l_cpl_ex_t10m .and. &
!         .not. l_cpl_ex_q10m .and. &
#else
          .not. l_cpl_ex_rhoa .and. &
          .not. l_cpl_im_tgrd  .and. &
          .not. l_cpl_ex_tatm  .and. &
          .not. l_cpl_ex_uatm  .and. &
          .not. l_cpl_ex_vatm  .and. &
          .not. l_cpl_ex_qatm  .and. &
          .not. l_cpl_ex_hgt  .and. &
          .not. l_cpl_ex_swdir  .and. &
          .not. l_cpl_ex_swdif  .and. &
          .not. l_cpl_ex_dwrlwf  .and. &
          .not. l_cpl_ex_patm  .and. &
          .not. l_cpl_ex_snow  .and. &
          .not. l_cpl_ex_rainf  .and. &
          .not. l_cpl_im_tgbb  .and. &
          .not. l_cpl_im_t2m  .and. &
          .not. l_cpl_im_q2m  .and. &
          .not. l_cpl_im_u10m  .and. &
          .not. l_cpl_im_sent  .and. &
          .not. l_cpl_im_evpr  .and. &
          .not. l_cpl_im_ram1  .and. &
          .not. l_cpl_im_rah1  .and. &
          .not. l_cpl_im_taux  .and. &
          .not. l_cpl_im_tauy  .and. &
          .not. l_cpl_im_wt  .and. &
          .not. l_cpl_im_sncv  .and. &
          .not. l_cpl_im_zo  .and. &
          .not. l_cpl_im_tlef  .and. &
          .not. l_cpl_im_albei  .and. &
          .not. l_cpl_im_albei_2  .and. &
          .not. l_cpl_im_albed  .and. &
          .not. l_cpl_im_albed_2  .and. &
          .not. l_cpl_im_flxvoc  .and. &
          .not. l_cpl_im_flxdst  .and. &
          .not. l_cpl_im_fluxch4  .and. &
          .not. l_cpl_im_ddvel  .and. &
          .not. l_cpl_im_tlai  .and. &
          .not. l_cpl_im_roff  .and. &
          .not. l_cpl_im_srfroff  .and. &
          .not. l_cpl_im_snwmelt  .and. &
          .not. l_cpl_im_tsoi  .and. &
          .not. l_cpl_im_h2o10cm  .and. &
          .not. l_cpl_im_h2ovol  .and. &
          .not. l_cpl_im_h2oliq  .and. &
          .not. l_cpl_im_h2oice  .and. &
          .not. l_cpl_im_ustar  .and. &
          .not. l_cpl_im_br  .and. &
          .not. l_cpl_im_hfso &
#endif
          ) then
          ! OASIS field +++
       if ( myid == italk ) then
         write(stdout,*) 'Warning: no enabled coupling field found.'
         write(stdout,*) 'Disable OASIS coupling.'
       end if
       ioasiscpl = 0
     end if
#ifdef ECLM
     if ( ioasiscpl == 1 ) then
       if ( ( l_cpl_im_tsoi .or. l_cpl_im_h2ovol .or. &
              l_cpl_im_h2oliq .or. l_cpl_im_h2oice ) .and. &
            oasis_nlevsoi < 1 ) then
         call fatal(__FILE__,__LINE__,'OASIS: oasis_nlevsoi < 1')
       end if
       if ( ( l_cpl_im_ram1 .or. l_cpl_im_rah1 ) .and. &
            .not. l_cpl_im_ustar ) then
         call fatal(__FILE__,__LINE__, &
           'OASIS: RCM_RAM1 and RCM_RAH1 need RCM_USTAR')
       end if
       if ( l_cpl_im_ddvel .and. oasis_nddvel < 1 ) then
         call fatal(__FILE__,__LINE__,'OASIS: oasis_nddvel < 1')
       end if
       if ( l_cpl_im_flxvoc .and. all(oasis_megan_cmp == ' ') ) then
         call fatal(__FILE__,__LINE__,'OASIS: no oasis_megan_cmp names')
       end if
       if ( l_cpl_im_taux .neqv. l_cpl_im_tauy ) then
         call fatal(__FILE__,__LINE__, &
                 'OASIS: l_cpl_im_taux and l_cpl_im_tauy go together')
       end if
       ! The chemistry takes the land model fields from eCLM
       if ( ichem == 1 ) then
         if ( ichdustemd == 3 .and. .not. l_cpl_im_flxdst ) then
           call fatal(__FILE__,__LINE__, &
                   'OASIS: ichdustemd = 3 needs l_cpl_im_flxdst')
         end if
         if ( ichbion == 1 ) then
           if ( .not. ( l_cpl_im_tsoi .and. l_cpl_im_h2ovol ) ) then
             call fatal(__FILE__,__LINE__, &
               'OASIS: ichbion = 1 needs l_cpl_im_tsoi and l_cpl_im_h2ovol')
           end if
           if ( oasis_nlevsoi < 3 ) then
             call fatal(__FILE__,__LINE__, &
                     'OASIS: ichbion = 1 needs oasis_nlevsoi >= 3')
           end if
         end if
         if ( .not. l_cpl_im_wt .and. myid == italk ) then
           write(stdout,*) 'Warning: l_cpl_im_wt is off: the chemistry'
           write(stdout,*) 'sees no ground emitting dust.'
         end if
       end if
     end if
     ! Isoprene from the eCLM MEGAN emissions replaces the inventory
     rcm_megan_enabled = ( ioasiscpl == 1 .and. l_cpl_im_flxvoc .and. &
                           any(oasis_megan_cmp == 'ISOP') )
#endif
     if ( ioasiscpl == 1 ) then
       if ( write_restart_option < 0 .or. write_restart_option > 3 ) then
         if ( myid == italk ) then
           write(stdout,*) 'Warning: write_restart_option is out of bounds.'
           write(stdout,*) 'It is now set to 0.'
         end if
         write_restart_option = 0
       end if
     end if
   end if
#endif

#ifdef DEBUG
    call time_end(subroutine_name,idindx)
#endif

    return

100 call fatal(__FILE__,__LINE__, 'Error reading RESTARTPARAM')
101 call fatal(__FILE__,__LINE__, 'Error reading TIMEPARAM')
102 call fatal(__FILE__,__LINE__, 'Error reading OUTPARAM')
104 call fatal(__FILE__,__LINE__, 'Error reading DYNPARAM')
105 call fatal(__FILE__,__LINE__, 'Error reading NONHYDROPARAM')
106 call fatal(__FILE__,__LINE__, 'Error reading HYDROPARAM')
107 call fatal(__FILE__,__LINE__, 'Error reading CLDPARAM')
109 call fatal(__FILE__,__LINE__, 'Error reading MICROPARAM')
110 call fatal(__FILE__,__LINE__, 'Error reading GRELLPARAM')
111 call fatal(__FILE__,__LINE__, 'Error reading EMANPARAM')
112 call fatal(__FILE__,__LINE__, 'Error reading TIEDTKEPARAM')
113 call fatal(__FILE__,__LINE__, 'Error reading KFPARAM')
114 call fatal(__FILE__,__LINE__, 'Error reading HOLTSLAGPARAM')
115 call fatal(__FILE__,__LINE__, 'Error reading UWPARAM')
116 call fatal(__FILE__,__LINE__, 'Error reading RRTMPARAM')
117 call fatal(__FILE__,__LINE__, 'Error reading SLABOCPARAM')
118 call fatal(__FILE__,__LINE__, 'Error reading CHEMPARAM')
120 call fatal(__FILE__,__LINE__, 'Error reading CPLPARAM')
121 call fatal(__FILE__,__LINE__, 'Error reading TWEAKPARAM')
#ifdef OASIS
122 call fatal(__FILE__,__LINE__, 'Error reading OASISPARAM')
#endif

    contains

      subroutine make_reference_atmosphere
        use mod_nhinterp, only : nhbase, nhsetup
        implicit none
        integer(ik4) :: i, j, k
        real(rkx) :: ztop
        call nhsetup(ptop,base_state_pressure,logp_lrate,base_state_ts0)
        mddom%ht = mddom%ht * regrav
        call nhbase(ice1,ice2,jce1,jce2,kz,hsigma,mddom%ht, &
                    atm0%ps,atm0%pr,atm0%t,atm0%rho,atm0%z)
        call nhbase(ice1,ice2,jce1,jce2,kzp1,sigma,mddom%ht, &
                    atm0%ps,atm0%pf,atm0%tf,atm0%rhof,atm0%zf)
        mddom%ht = mddom%ht * egrav
        call exchange(atm0%ps,1,jce1,jce2,ice1,ice2)
        call exchange(atm0%pr,1,jce1,jce2,ice1,ice2,1,kz)
        call exchange(atm0%t,1,jce1,jce2,ice1,ice2,1,kz)
        call exchange(atm0%z,1,jce1,jce2,ice1,ice2,1,kz)
        call exchange(atm0%zf,1,jce1,jce2,ice1,ice2,1,kzp1)
        call exchange(atm0%rho,1,jce1,jce2,ice1,ice2,1,kz)
        call psc2psd(atm0%ps,atm0%psdot)
        call exchange(atm0%psdot,1,jde1,jde2,ide1,ide2)
        do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
          atm0%dzf(j,i,k) = atm0%zf(j,i,k) - atm0%zf(j,i,k+1)
        end do
        do concurrent ( j = jdi1:jdi2, i = idi1:idi2, k = 1:kz )
          atm0%zd(j,i,k) = d_rfour * &
                   (atm0%z(j,i,k) + atm0%z(j-1,i,k) + &
                    atm0%z(j,i-1,k) + atm0%z(j-1,i-1,k))
        end do
        do concurrent ( j = jci1:jci2, i = ice1:ice2 )
          dpsdxm(j,i) = (atm0%ps(j+1,i) - atm0%ps(j-1,i)) / &
                        (atm0%ps(j,i)*dx8*mddom%msfx(j,i))
        end do
        if ( ma%has_bdyleft ) then
          do i = ice1, ice2
            dpsdxm(jce1,i) = (atm0%ps(jci1,i) - atm0%ps(jce1,i)) / &
                        (atm0%ps(jce1,i)*dx8*mddom%msfx(jce1,i))
          end do
        end if
        if ( ma%has_bdyright ) then
          do i = ice1, ice2
            dpsdxm(jce2,i) = (atm0%ps(jce2,i) - atm0%ps(jci2,i)) / &
                        (atm0%ps(jce2,i)*dx8*mddom%msfx(jce2,i))
          end do
        end if
        do concurrent ( j = jce1:jce2, i = ici1:ici2 )
          dpsdym(j,i) = (atm0%ps(j,i+1) - atm0%ps(j,i-1)) / &
                        (atm0%ps(j,i)*dx8*mddom%msfx(j,i))
        end do
        if ( ma%has_bdybottom ) then
          do j = jce1, jce2
            dpsdym(j,ice1) = (atm0%ps(j,ici1) - atm0%ps(j,ice1)) / &
                        (atm0%ps(j,ice1)*dx8*mddom%msfx(j,ice1))
          end do
        end if
        if ( ma%has_bdytop ) then
          do j = jce1, jce2
            dpsdym(j,ice2) = (atm0%ps(j,ice2) - atm0%ps(j,ici2)) / &
                        (atm0%ps(j,ice2)*dx8*mddom%msfx(j,ice2))
          end do
        end if
        do concurrent ( j = jdi1:jdi2, i = idi1:idi2, k = 1:kz )
          atm0%dprddx(j,i,k) = atm0%pr(j,i,k)   - atm0%pr(j-1,i,k) + &
                               atm0%pr(j,i-1,k) - atm0%pr(j-1,i-1,k)
          atm0%dprddy(j,i,k) = atm0%pr(j,i,k)   - atm0%pr(j,i-1,k) + &
                               atm0%pr(j-1,i,k) - atm0%pr(j-1,i-1,k)
        end do
        if ( myid == italk ) then
          write(stdout,*) 'Reference atmosphere calculated.'
        end if
        ztop = maxval(atm0%zf)
        call maxall(ztop,rayzd)
        if ( myid == italk ) then
          write(stdout,*) 'Model top at ',rayzd,' m'
        end if
      end subroutine make_reference_atmosphere

      subroutine compute_full_coriolis_coefficients
        implicit none
        integer(ik4) :: i, j
        real(rkx) :: rotang, dlat, dlatdy, dlondy
        do i = idi1, idi2
          do j = jdi1, jdi2
            dlat = mddom%dlat(j,i)
            dlatdy = d_half * (mddom%xlat(j-1,i)   + mddom%xlat(j,i) - &
                               mddom%xlat(j-1,i-1) - mddom%xlat(j,i-1))
            if ( abs(dlatdy) < 1.0e-8_rkx ) dlatdy = sign(1.0e-8_rkx,dlatdy)
            dlondy = d_half * (mddom%xlon(j-1,i)   + mddom%xlon(j,i) - &
                               mddom%xlon(j-1,i-1) - mddom%xlon(j,i-1))
            if ( dlondy >  180.0_rkx ) dlondy = dlondy - 360.0_rkx
            if ( dlondy < -180.0_rkx ) dlondy = dlondy + 360.0_rkx
            rotang = -atan(dlondy/dlatdy*cos(degrad*dlat))
            if ( dlatdy < 0.0 ) rotang = rotang + mathpi
            mddom%ef(j,i) = eomeg2*cos(degrad*dlat)
            mddom%ddx(j,i) = cos(rotang)
            mddom%ddy(j,i) = sin(rotang)
          end do
        end do
        do concurrent ( j = jdi1:jdi2, i = idi1:idi2, k = 1:kz )
          mddom%dmdx(j,i) = -d_half * &
              (mddom%msfx(j,i) + mddom%msfx(j,i-1) - &
               mddom%msfx(j-1,i) - mddom%msfx(j-1,i-1)) / &
               (dx*mddom%msfd(j,i)*mddom%msfd(j,i))
          mddom%dmdy(j,i) = -d_half * &
              (mddom%msfx(j,i) + mddom%msfx(j-1,i) - &
               mddom%msfx(j,i-1) - mddom%msfx(j-1,i-1)) / &
               (dx*mddom%msfd(j,i)*mddom%msfd(j,i))
        end do
        call exchange(mddom%ef,1,jdi1,jdi2,idi1,idi2)
        call exchange(mddom%ddx,1,jdi1,jdi2,idi1,idi2)
        call exchange(mddom%ddy,1,jdi1,jdi2,idi1,idi2)
        do concurrent ( j = jci1:jci2, i = ici1:ici2 )
          mddom%ex(j,i) = d_rfour*(mddom%ef(j,i)   + mddom%ef(j,i+1) + &
                                   mddom%ef(j+1,i) + mddom%ef(j+1,i+1))
          mddom%crx(j,i) = d_rfour*(mddom%ddx(j,i)   + mddom%ddx(j,i+1) + &
                                    mddom%ddx(j+1,i) + mddom%ddx(j+1,i+1))
          mddom%cry(j,i) = d_rfour*(mddom%ddy(j,i)   + mddom%ddy(j,i+1) + &
                                    mddom%ddy(j+1,i) + mddom%ddy(j+1,i+1))
        end do
        if ( myid == italk ) then
          write(stdout,*) 'Full Coriolis coefficients computed.'
        end if
      end subroutine compute_full_coriolis_coefficients

      subroutine compute_moloch_static
        implicit none
        integer(ik4) :: i, j
        call exchange_lrbt(mddom%msfx,1,jde1,jde2,ide1,ide2)
        call exchange_lrbt(mddom%msfu,1,jde1,jde2,ide1,ide2)
        call exchange_lrbt(mddom%msfv,1,jde1,jde2,ide1,ide2)
        call exchange(mddom%htu,2,jde1,jde2,ide1,ide2)
        call exchange(mddom%htv,2,jde1,jde2,ide1,ide2)
        do concurrent ( j = jde1:jde2, i = ice1:ice2 )
          if ( j == 1 ) then
            mddom%hx(j,i) = 2.0_rkx * rdx * regrav * mddom%msfu(j,i) * &
                 (mddom%ht(j,i) - mddom%htu(j,i))
          else
            mddom%hx(j,i) = rdx * regrav * mddom%msfu(j,i) * &
                 (mddom%ht(j,i) - mddom%ht(j-1,i))
          end if
        end do
        if ( iproj == 'ROTLLR' ) then
          do concurrent ( j = jce1:jce2, i = ide1:ide2 )
            if ( i == 1 ) then
              mddom%hy(j,i) = 2.0_rkx * rdx * regrav * &
                   (mddom%ht(j,i) - mddom%htv(j,i))
            else
              mddom%hy(j,i) = rdx * regrav * &
                   (mddom%ht(j,i) - mddom%ht(j,i-1))
            end if
          end do
        else
          do concurrent ( j = jce1:jce2, i = ide1:ide2 )
            if ( i == 1 ) then
              mddom%hy(j,i) = 2.0_rkx * rdx * regrav * mddom%msfv(j,i) * &
                   (mddom%ht(j,i) - mddom%htv(j,i))
            else
              mddom%hy(j,i) = rdx * regrav * mddom%msfv(j,i) * &
                   (mddom%ht(j,i) - mddom%ht(j,i-1))
            end if
          end do
        end if
        call exchange_lr(mddom%hx,1,jde1,jde2,ice1,ice2)
        call exchange_bt(mddom%hy,1,jce1,jce2,ide1,ide2)
        do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
          mo_atm%zeta(j,i,k) = md_zeta(zitah(k), &
                    mddom%ht(j,i),mo_ztop,mo_h,mo_a0)
          mo_atm%fmz(j,i,k) = md_fmz(zitah(k), &
                    mddom%ht(j,i),mo_ztop,mo_h,mo_a0)
        end do
        call exchange(mo_atm%zeta,2,jce1,jce2,ice1,ice2,1,kz)
        call exchange_lrbt(mo_atm%fmz,1,jce1,jce2,ice1,ice2,1,kz)
        do concurrent ( j = jde1:jde2, i = ice1:ice2, k = 1:kz )
          mo_atm%rfmzu(j,i,k) = d_one / md_fmz(zitah(k), &
                    mddom%htu(j,i),mo_ztop,mo_h,mo_a0)
        end do
        do concurrent ( j = jce1:jce2, i = ide1:ide2, k = 1:kz )
          mo_atm%rfmzv(j,i,k) = d_one / md_fmz(zitah(k), &
                    mddom%htv(j,i),mo_ztop,mo_h,mo_a0)
        end do
        call exchange_lrbt(mo_atm%rfmzu,1,jde1,jde2,ice1,ice2,1,kz)
        call exchange_lrbt(mo_atm%rfmzv,1,jce1,jce2,ide1,ide2,1,kz)
        do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
          mo_atm%fmzf(j,i,k) = md_fmz(zita(k), &
                   mddom%ht(j,i),mo_ztop,mo_h,mo_a0)
          mo_atm%zetaf(j,i,k) = md_zeta(zita(k), &
                   mddom%ht(j,i),mo_ztop,mo_h,mo_a0)
        end do
        if ( .not. mo_lcap ) then
          ! Uncapped coordinate: the top interface is at infinite height.
          ! The physics gets a finite one, mirroring the top half layer
          ! (fmzf stays zero there for the dynamics).
          do concurrent ( j = jce1:jce2, i = ice1:ice2 )
            mo_atm%zetaf(j,i,1) = d_two*mo_atm%zeta(j,i,1) - &
                                  mo_atm%zetaf(j,i,2)
          end do
        end if
        do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
          mo_atm%dz(j,i,k) = mo_atm%zetaf(j,i,k) - mo_atm%zetaf(j,i,k+1)
        end do
        if ( mo_lcap ) then
          rayzd = mo_ztop
        else
          call maxall(maxval(mo_atm%zetaf(jci1:jci2,ici1:ici2,1)),rayzd)
        end if
        if ( myid == italk ) then
#ifdef RCEMIP
          write(stdout,'(a)') 'Vertical level height profile: '
          do k = kz, 1, -1
            write(stdout,'(i3,f9.2)') kzp1-k, mo_atm%zeta(jci1,ici1,k)
          end do
#endif
          write(stdout,*) 'Model top at ',rayzd,' m'
        end if
      end subroutine compute_moloch_static

      recursive integer(ik4) function gcd_rec(u,v) result(gcd)
        implicit none
        integer(ik4), intent(in) :: u, v
        if ( mod(u,v) /= 0 ) then
          gcd = gcd_rec(v,mod(u,v))
        else
          gcd = v
        end if
      end function gcd_rec

      !
      ! The multiple of base nearest to req from above that divides period,
      ! or the largest one below req if none. When base does not divide
      ! period, the day is used as period.
      !
      real(rkx) function fit_interval(req,base,period) result(v)
        implicit none
        real(rkx), intent(in) :: req, base, period
        integer(ik8) :: ib, ip, n, n0
        ib = nint(base,ik8)
        ip = nint(period,ik8)
        if ( mod(ip,ib) /= 0 ) then
          write(stderr,*) 'WARNING: interval ', ib, ' does not divide ', &
            ip, ' s: using the day.'
          ip = nint(secpd,ik8)
        end if
        n0 = max(ceiling(req/base,ik8),1_ik8)
        n = n0
        do while ( n <= ip/ib )
          if ( mod(ip,n*ib) == 0 ) exit
          n = n + 1
        end do
        if ( n > ip/ib ) then
          n = n0
          do while ( mod(ip,n*ib) /= 0 )
            n = n - 1
          end do
        end if
        v = real(n*ib,rkx)
      end function fit_interval

      real(rkx) function check_against_outparams(dt,dec) result(newdt)
        implicit none
        real(rkx), intent(in) :: dt, dec
        newdt = int(dt/dec)*dec
        if ( ifshf ) then
          do while ( newdt > gcd_rec(int(newdt), int(secph)) )
            newdt = newdt + dec
          end do
        else
          do while ( newdt > gcd_rec(int(newdt), int(secpd)) )
            newdt = newdt + dec
          end do
        end if
      end function check_against_outparams
      !
      ! Integer code of a scheme name of the namelist, stop if unknown
      !
      integer(ik4) function physics_code(kind,name) result(code)
        implicit none
        character(len=*), intent(in) :: kind, name
        character(len=256) :: msg
        code = scheme_code(kind,name,msg)
        if ( code == unknown_scheme ) then
          write(stderr,*) 'ERROR in physicsparam: ', trim(msg)
          call fatal(__FILE__,__LINE__,'INPUT NAMELIST SCHEME NAME')
        end if
      end function physics_code

  end subroutine param

end module mod_params

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
