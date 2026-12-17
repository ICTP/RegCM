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

! Single column test of the boundary layer (pbl_scheme: holtslag, default,
! uw, myj, shin-hong), the cumulus (cumulus: tiedtke, default,
! kain-fritsch, emanuel, grell), the microphysics (microphysics: noto,
! default, wsm5, wsm7, wdm7) and the radiation (radiation_scheme: ccm,
! default, rrtmg) schemes, named as in the physicsparam namelist of the
! model (Share/mod_scheme_names.F90),
! integrated together in time.
!
! Usage: scm_coupled [namelist file]       (default: scm_coupled.in)
!
! The columns of the profile file are laid out as a 1 x ncol grid. Every
! time step the schemes are called through their model entry points,
! tiedtkedrv or kfdrv, sundqvist_cldfrac (cloud_fraction = 'sundqvist',
! xuran_cldfrac with cloud_fraction = 'xu-randall', on the cloud water and
! ice, or the column cover updated by NoTo with cloud_fraction =
! 'prognostic') and nogtom, colmod3
! (every dtrad), the boundary layer scheme, on the same state, as the
! MOLOCH core does (idynamic
! = 3, no chemistry), and the state is advanced with the sum of their
! tendencies and of the large scale forcing:
!   - the input tendencies of the profile file (tten, qten: radiative
!     heating and horizontal advection), held fixed; with the model
!     radiation (irad = 1, default) tten is replaced by its heating,
!     or, with ladvt = .true., tten is a large scale advection added to
!     the model radiation (FIRE);
!   - the vertical advection by the omega of the profile file, computed
!     on the current state, which is also the omega seen by the cumulus
!     scheme;
!   - a relaxation of temperature and humidity with time scale taurelax
!     (default one day), above zrelax (linear ramp from zrelax/2; zero,
!     the default, relaxes all levels; negative: below -zrelax, linear
!     ramp to zero at -1.5 zrelax), to the initial profile or, if
!     tgtfile is given (default scm_amazon_target.txt), to the
!     profiles of that file (same format, for each column four profiles
!     at 0, 6, 12 and 18 UTC, linearly interpolated in time, repeated
!     every day).
! With tauwtg > 0 the weak temperature gradient approximation replaces
! the omega of the profile file: above zwtg and below 100 hPa the
! large scale omega is the one whose vertical advection brings the
! temperature back to the target in tauwtg, omega = (Ttarget - T) /
! (tauwtg S), with S = R T / (cp p) - dT/dp the static stability of the
! target profile (at least 1e-4 K/Pa),
! linear in height from zero at the ground to its value at zwtg; there
! the temperature is not relaxed. The convergence of the large scale
! flow (d omega / dp > 0) brings in air with the target humidity.
! The omega of the profile file is multiplied by omfac (default 1; 0
! for radiative convective equilibrium, with taurelax very large).
! The winds relax to the target winds (or the initial ones), times
! windfac, with time scale tauwind; with tauwind = 0 (default) the
! Coriolis force turns them around the initial winds times windfac, or
! with lgeos = .true. around the target winds times windfac, which are
! then the geostrophic wind (BOMEX, RICO).
! Land columns (and ocean columns with ocean_flux = 'none'): the surface fluxes
! follow a half sine diurnal cycle in local solar time (daylight from 6
! to 18), with the daily means of the profile file: at night the
! sensible heat flux is -0.25 and the latent heat flux 0.1 times the
! daily mean, the daytime half sine keeps the mean; ocean columns with
! ocean_flux = 'none' keep the fluxes of the profile file constant. With
! ustarfix > 0 the friction velocity of the surface drag of the land
! columns and of the ocean columns with ocean_flux = 'none' is ustarfix
! (BOMEX)
! instead of the neutral log law one. Ocean columns with
! ocean_flux = 'zeng' (with izengrough) or 'coare' (COARE 3.5): the
! fluxes,
! the drag and the friction velocity come from the ocean scheme of the
! model on the SST of the profile file, every step, with a net
! shortwave radiation at the surface of daily mean ocnsw in a half sine
! and a net longwave ocnlw (used by the COARE cool skin).
! Emanuel (cumulus = 'emanuel', &emanparam) and Grell (cumulus = 'grell',
! &grellparam, Grell-Freitas-Li, ensemble closure by default) get the
! state, the large scale omega and, as in the model, no input
! tendencies; their output columns of the Tiedtke mass flux and cloud
! type are zero (ktype: 1 when it rains).
! Kain-Fritsch (cumulus = 'kain-fritsch', with &kfparam): the vertical
! velocity of
! its trigger is the one of the large scale omega (-omega/(rho g)); with
! NoTo its detrained condensate goes to the microphysics as qdetr (and
! its detrained mass is the cover source of the prognostic cloud
! fraction), its rain and snow tendencies with the other cumulus
! tendencies, as in the model; the grid spacing is dxkm. The output
! columns of the Tiedtke
! mass flux and cloud type are zero (ktype: 1 when it rains).
! Microphysics (lnoto = .true., default): microphysics selects the scheme:
! noto (default), wsm5, wsm7 (with graupel and hail), wdm7 (double
! moment); the description below is for NoTo, the
! WSM/WDM schemes get the state and the cumulus tendencies, including
! the detrained condensate of Tiedtke (no qdetr), as in the model.
! NoTo gets the cumulus
! tendencies, the condensate detrained by the cumulus scheme (qdetr),
! the large scale omega and the input temperature tendency as radiative
! heating; it carries cloud water, ice, rain and snow (not advected by
! the large scale flow) and gives the large scale rain. With lnoto =
! .false. the detrained condensate evaporates in the layer where it is
! detrained and supersaturation is removed by a saturation adjustment
! that rains out. The cloud water and ice of NoTo are also seen by the
! cumulus and boundary layer schemes, and diffused by the latter.
! Radiation (irad = 1): the CCM scheme of the model through colmod3,
! every dtrad (1800 s), with absorptivities and emissivities every
! dtabem (64800 s); sun position of the time of the step for the orbit
! of the year of the case; GHG of the built in table of scenario
! (RCP4.5); built in ozone profile; no aerosol; clouds as cucloud and
! cldfrac of the model (convective cloud at most cu_cfmax(dxkm) overlapped
! with the NoTo cloud, in cloud water times cldinhom, default 0.4, the
! ice part times cldinhom_ice; ice radius icldrei and CCM short wave
! partial cloud iccmswcld as in &cldparam, with the same defaults by
! radiation scheme);
! surface albedo of the model ocean (iwhitecap =
! 0) or albland on land, emissivity 0.98 (ocean) or 0.96 (land), ground
! temperature the SST or the one of the boundary layer input. Its net
! surface radiation replaces ocnsw and ocnlw for the ocean scheme, and
! its heating is the radiative heating of NoTo.
! The pressure of the levels is held fixed.
! Boundary layer schemes other than Holtslag: the turbulent kinetic energy
! of UW (prognostic, on the half levels, &uwparam) and of MYJ and
! Shin-Hong (kept by the schemes) starts at the minimum of the scheme;
! the 10 m wind and the 2 m humidity of the surface are the ones of the
! ocean scheme on the ocean columns, elsewhere the neutral log law wind
! at 10 m and the humidity of the lowest level.
! Splitting (isplit): 0 (default) parallel, as the model: every scheme
! starts from the state at the beginning of the step and the tendencies
! are summed (the cumulus tendencies are input to NoTo). 1 sequential:
! the large scale forcing is applied first (the dynamics of the column),
! then radiation, boundary layer, cumulus and microphysics in the order
! of csplit (default 'rad pbl cu mic'), each on the state left by the
! ones before it; Tiedtke gets the state after the forcing with the
! tendencies of the physics called before it (IFS).
! With lcuforc = .true. (default; parallel split only) Tiedtke and Grell
! get the forcing tendencies of the model (lcuforcing): the large scale
! forcing (advection and relaxation, standing for the dynamics) and the
! boundary layer tendencies averaged over the steps since the last
! cumulus call, and the radiative heating; .false.: zero input
! tendencies. The cumulus scheme is called every dtcum (480 s), the
! other processes every dtstep (240 s), dxkm (55 km) is the grid spacing
! of the South America test.
! With frcfile (one column, e.g. scm_toga_forcing.txt) the forcing is a
! time series instead: omega, horizontal advection of T and q, SST,
! prescribed surface fluxes (ocean_flux = 'none') and the observed T, q, u, v
! as relaxation and wind targets, linear in time between its records;
! tgtfile is then not read. On a land column the fluxes of the forcing
! are used as they are (no half sine) and its SST, when positive, is the
! ground temperature (skin temperature).
!
! The namelist has a &scmparam group and the model groups &tiedtkeparam,
! &kfparam,
! &cldparam (kfac_deep, kfac_shal, k2_const, iconvcf, rh0oce, rh0land,
! larcticcorr), &holtslagparam, &uwparam and
! &microparam, with
! the RegCM defaults. The output file is plain text, read by
! scm_coupled.py: a header with the settings used, then every nout
! steps per column a STEP line with the scalars and one line per level,
! top to bottom.

program scm_coupled
  use mod_intkinds, only : ik4, ik8
  use mod_realkinds, only : rk8, rkx
  use mod_constants, only : cpd, d_half, d_one, d_two, d_zero, degrad, egrav, &
    eomeg, ep1, ep2, lowcld, mathpi, p00, rcpd, regrav, rgas, rk8, rkx, &
    rovcp, rtice, rtwat, rtwat_rtice_r, rwat, tzero, vonkar, wlhs, wlhv
  use mod_dynparam, only : dayspy, dpd, half_dayspy, ice1, ice1ga, ice1gb, &
    ice2, ice2ga, ice2gb, ici1, ici1ga, ici2, ici2ga, idi1, idi2, idynamic, &
    ifopt, ifrad, jce1, jce1ga, jce1gb, jce2, jce2ga, jce2gb, jci1, jci1ga, &
    jci2, jci2ga, jdi1, jdi2, kz, kzm1, kzm2, kzp1, kzp2, kzp3, kzp4, ntr, &
    sixteenth_dayspy, vernal_equinox
  use mod_runparams, only : &
    budget_compute, cldinhom, cldinhom_ice, icldrei, iccmswcld, clfrcv, &
    cu_cfmax, declin, &
    detrpen_lnd, &
    detrpen_ocn, dt, dtabem, dtcum, dtrad, dtsec, dx, dxsq, eccen, eccf, &
    lcuforcing, &
    entrdd, entrpen_lnd, entrpen_ocn, iaerosol, &
    atwo, czero, ibltyp, ichem, iclimaaer, iclimao3, icldfrac, &
    iconvcf, nuk, rstbl, alphae, betae, coeffr, coeffs, cu, damp, dtmax, &
    elcrit_lnd, elcrit_ocn, entp, epmax_lnd, epmax_ocn, minorig, &
    sigd, sigs, tlcrit, grell_closure, grell_shallow, &
    grell_clwdet, grell_entr, grell_edtmin, &
    grell_edtmax, grell_tcrit, grell_c0_shal, &
    grell_clwdet_shal, grell_entr_shal, icup, &
    icup_lnd, icup_ocn, idirect, iindirect, iocnflux, &
    ipptls, iqc, iqi, iqr, iqs, iqv, irrtm, istochastic, itweak, iwavcpl, &
    iceflglw, iceflgsw, icld, imcica, inflglw, inflgsw, irng, liqflglw, &
    liqflgsw, rrtm_extend, syncro_radfor, &
    izengrough, k2_const, kf_convrate, kf_dpp, kf_entrate, kf_max_dtcape, &
    kf_rad_max, kf_rad_min, kf_rhtrig, kf_trigger, kf_radlcl, kf_cldrad, &
    kf_cldwfac, &
    kfac_deep, kfac_shal, lambm0, larcticcorr, lepcld, lmfcapebl, &
    lmfdd, lmfdudv, lmfmid, lmfpen, lmfscv, lmfsmooth, lmftrac, &
    lmfuvdis, lmfwstar, lmoistn2, lsctop, &
    mvelp, &
    mvelpp, nqx, obliq, obliqr, qxcheckval, qxzeroval, rcldiff, rcldiffp, &
    rdeptoff, rovlliqice, &
    rcmtimer, rcovpmin, rcpec_lnd, rcpec_ocn, rcuc_lnd, rcuc_ocn, rdt, &
    rh0land, rh0oce, rhebc_lnd, rhebc_ocn, ricr_lnd, ricr_ocn, &
    rkconv, rpecons, rprc_lnd, rprc_ocn, rcapqadv, scenario, &
    scon, solcon, zhnew_fac
  use mod_memutil, only : getmem, memory_init
  use mod_regcm_types, only : ik4, ik8, micro_2_mod, mod_2_cum, mod_2_micro, &
    mod_2_pbl, mod_2_rad, pbl_2_mod, rad_2_mod, rk8, rkx
  use mod_cu_common, only : avg_ww, cu_cldfrc, cu_cldlwc, cu_kbot, cu_ktop, &
    cu_prate, cu_qdetr, cu_qten, cu_raincc, cu_rrate, cu_srate, cu_tten, &
    cu_uten, cu_vten, cuscheme, init_mod_cumulus, total_precip_points, &
    cu_adetr, cu_mfcon, cu_cfero, cu_qdetrl
  use mod_cu_tiedtke, only : allocate_mod_cu_tiedtke, tiedtkedrv, &
                             pmean, ktype, pmfu
  use mod_cu_kf, only : allocate_mod_cu_kf, kfdrv, kf_lutab
  use mod_cu_em, only : allocate_mod_cu_em, cupemandrv
  use mod_cu_grell, only : allocate_mod_cu_grell, cuparan
  use mod_pbl_common, only : ricr, kmxpbl, uwstate
  use mod_pbl_holtbl, only : allocate_mod_pbl_holtbl, holtbl
  use mod_pbl_uwtcm, only : allocate_tcm_state, init_mod_pbl_uwtcm, uwtcm, &
    uwtkemin
  use mod_pbl_myj, only : init_myjpbl, myjpbl, myjtkemin
  use mod_pbl_shinhong, only : init_shinhong_pbl, shinhong_pbl
  use mod_ocn_internal, only : nocnp, iocnbeg, iocnend, dtocn, llake, &
    ldcsst, lseaice, mask, icpl, ht, usw, vsw, tatm, qv, patm, sfps,  &
    sfta, tgb, tgrd, tgbrd, hpbl, rswf, rlwf, rhox, um10, sent, evpr, &
    drag, ustr, zoo, taux, tauy, u10m, v10m, t2m, q2m, rhoa, ram1,    &
    rah1, br, sfice
  use mod_ocn_zeng, only : zengocndrv
  use mod_ocn_coare, only : coare3_drv
  use mod_micro_nogtom, only : allocate_mod_nogtom, init_nogtom, nogtom
  use mod_micro_wsm5, only : allocate_mod_wsm5, init_wsm5, wsm5
  use mod_micro_wsm7, only : allocate_mod_wsm7, init_wsm7, wsm7
  use mod_micro_wdm7, only : allocate_mod_wdm7, init_wdm7, wdm7
  use mod_cloud_sundqvist, only : sundqvist_rhcrit, sundqvist_cldfrac
  use mod_cloud_xuran, only : xuran_cldfrac
  use mod_rad_common, only : o3prof, gasabsnxt, gasabstot, gasemstot, &
    absemin, kth, ktf
  use mod_rad_aerosol, only : allocate_mod_rad_aerosol
  use mod_rad_o3blk, only : allocate_mod_rad_o3blk, o3data
  use mod_rad_outrad, only : allocate_mod_rad_outrad, curflx
  use mod_rad_colmod3, only : allocate_mod_rad_colmod3, colmod3
  use mod_rrtmg_driver, only : allocate_mod_rad_rrtmg, rrtmg_driver
  use rrtmg_sw_init, only : rrtmg_sw_ini
  use rrtmg_lw_init, only : rrtmg_lw_ini
  use mod_timer, only : rcm_syncro
  use mod_ipcc_scenario, only : set_scenario
  use mod_sunorbit, only : orb_params, orb_decl, orb_cosz
  use mod_scheme_names, only : scheme_code, scheme_name, unknown_scheme
  implicit none

  character(len=256) :: nmlfile, infile, outfile, tgtfile, rrtmdir
  character(len=256) :: frcfile
  ! Time series forcing (frcfile): times, interval (s) and per time the
  ! SST, surface fluxes, omega, horizontal advection and observed state
  integer(ik4) :: nfrc
  real(rkx) :: dtfrc
  real(rkx), allocatable, dimension(:) :: fsst, fshf, flhf
  real(rkx), allocatable, dimension(:,:) :: fomg, ftad, fqad, ftob, &
    fqob, fuob, fvob
  real(rkx) :: dxkm, dtstep, ndays, taurelax, zrelax, tauwtg, zwtg, &
    tauwind, windfac, ocnsw, ocnlw, omfac, ustarfix
  logical :: lgeos, ladvt, lcuforc
  ! Large scale forcing of the previous step (lcuforc)
  real(rkx), allocatable, dimension(:,:) :: lsft, lsfq
  ! Splitting of the physics: 0 parallel (as the model), 1 sequential in
  ! the order of csplit
  integer(ik4) :: isplit, nproc
  character(len=64) :: csplit
  integer(ik4), dimension(4) :: iorder
  ! Sequential split: state after the forcing, accumulated tendencies of
  ! the physics (T, qv, cloud water and ice)
  real(rkx), allocatable, dimension(:,:) :: tf, qf, acct, accq
  real(rkx), allocatable, dimension(:,:,:) :: qcf, accqc
  integer(ik4) :: nout, ncum
  integer(ik4) :: ncol, nk, j, k, n, iu, io, iph, ios, istep, nsteps
  character(len=32), allocatable, dimension(:) :: col_name
  character(len=10), allocatable, dimension(:) :: col_date
  real(rkx), allocatable, dimension(:) :: col_lat, col_lon, col_ps, &
    col_shf, col_lhf, col_zpbl, col_cape, col_crr, col_topo, col_z0,  &
    col_hour, rainc, rainl, rainc_acc, rainl_acc, ustar, col_sst
  integer(ik4), allocatable, dimension(:) :: col_land
  logical, allocatable, dimension(:) :: col_ocn
  real(rkx), allocatable, dimension(:,:) :: t0, q0, u0, v0, omega, &
    ften, fqen, za, zf, pa, pf, t, q, u, v, mfu, ctt, cqt, ptt, pqt, &
    wrelax, omls, ttg, qtg
  real(rkx), allocatable, dimension(:,:,:) :: ttgt, qtgt, utgt, vtgt
  real(rkx), allocatable, dimension(:,:) :: tadv
  real(rkx), allocatable, dimension(:,:) :: mtt, mqt, cfr, hrad, &
    cfrad, lwcrad
  integer(ik4) :: irad, iyear, imonth, nrad, nabs, icumulus, kty, ipbl, &
    imicro, iday0
  ! Scheme names of the namelist (codes icumulus, ipbl, imicro, icldfrac,
  ! irrtm, iocnflux of the model)
  character(len=16) :: cumulus, cloud_fraction, pbl_scheme, microphysics, &
    radiation_scheme, ocean_flux
  character(len=256) :: msg
  real(rkx), allocatable, dimension(:) :: ocnsw_now, ocnlw_now
  ! TOA reflected short wave, outgoing long wave, all sky and clear sky
  ! (W/m2) of the last radiation call
  real(rkx), allocatable, dimension(:) :: rsut, rlut, rsutcs, rlutcs
  real(rkx), allocatable, dimension(:) :: rlds, rsds
  real(rkx) :: albland
  real(rk8) :: cday0
  type(mod_2_rad) :: m2r
  type(rad_2_mod) :: r2m
  real(rkx), allocatable, dimension(:,:,:) :: qcnd
  real(rkx), pointer, contiguous, dimension(:,:,:) :: qvp, totcp
  ! prognostic cloud fraction of the columns (cloud_fraction = 'prognostic')
  real(rkx), allocatable, dimension(:,:) :: cfpc
  real(rkx), pointer, contiguous, dimension(:,:) :: rh0p
  logical :: lnoto
  ! Radiation comparison (lradcmp): CCM and RRTMG on idealised cloud
  ! layers in the atmosphere of the case, written to radcmpfile
  logical :: lradcmp
  character(len=256) :: radcmpfile
  ! Surface radiation test (lradsfc): CCM and RRTMG clear sky on the
  ! columns as read, with the ground temperature, albedo and emissivity
  ! of sfcfile, surface and top of atmosphere fluxes to radsfcfile
  logical :: lradsfc
  character(len=256) :: sfcfile, radsfcfile
  ! when not empty, T, cloud liquid and ice of every column and level are
  ! written to this file at every output step (phase partition studies)
  character(len=256) :: phasefile
  ! lcfsupsat: below -38 C (homogeneous freezing) the relative humidity
  ! of the diagnostic cloud fraction is the one to the vapour that the
  ! NoTo clear air can hold, the ice saturation times the Koop
  ! homogeneous nucleation factor min(2.583-T/207.8,esliq/esice)
  logical :: lcfsupsat
  real(rkx), pointer, contiguous, dimension(:,:,:) :: rhcf
  type(mod_2_micro) :: mo2mc
  type(micro_2_mod) :: mc2mo
  type(mod_2_cum) :: m2c
  type(mod_2_pbl) :: m2p
  type(pbl_2_mod) :: p2m
  real(rkx) :: dp, hour, utc, wt, tg, qg, sfac, rho, kbfs, hqfac, &
    zpblj, qs, dqs, cond, ws, zl, dtdp, dqdp, time, ug, vg, stab, &
    dwdp, wspd, wr
  integer(ik4) :: kw
  character(len=512) :: line

  namelist /scmparam/ infile, outfile, dtstep, dtcum, ndays, nout, dxkm, &
    taurelax, zrelax, tgtfile, tauwtg, zwtg, tauwind, windfac,    &
    omfac, lgeos, ustarfix, ladvt, lcuforc, isplit, csplit, frcfile, &
    ocean_flux, izengrough, ocnsw, ocnlw, lnoto, irad, dtrad, dtabem, &
    albland, scenario, cumulus, cloud_fraction, pbl_scheme, microphysics, &
    radiation_scheme, rrtmdir, lradcmp, radcmpfile, cldinhom, cldinhom_ice, &
    icldrei, iccmswcld, phasefile, lradsfc, sfcfile, radsfcfile, lcfsupsat
  namelist /rrtmparam/ inflgsw, iceflgsw, liqflgsw, inflglw, iceflglw, &
    liqflglw, icld, irng, imcica
  namelist /emanparam/ minorig, elcrit_ocn, elcrit_lnd, tlcrit, &
    entp, sigd, sigs, coeffr, coeffs, cu,                       &
    betae, dtmax, alphae, damp, epmax_ocn, epmax_lnd
  namelist /grellparam/ grell_closure, grell_shallow, grell_clwdet, &
    grell_entr, grell_edtmin, grell_edtmax, grell_tcrit, grell_c0_shal, &
    grell_clwdet_shal, grell_entr_shal
  namelist /tiedtkeparam/ entrdd, entrpen_lnd, entrpen_ocn, &
    detrpen_lnd, detrpen_ocn, rcuc_lnd, rcuc_ocn, &
    rcpec_lnd, rcpec_ocn, rhebc_lnd, rhebc_ocn, rprc_ocn, rprc_lnd, &
    lmfpen, lmfmid, lmfdd, lepcld, lmfdudv, &
    lmfscv, lmfuvdis, lmftrac, lmfsmooth, lmfwstar, lmfcapebl, &
    rcapqadv
  namelist /kfparam/ kf_entrate, kf_dpp, kf_max_dtcape, &
    kf_convrate, kf_trigger, kf_rhtrig, kf_rad_min, kf_rad_max, &
    kf_radlcl, kf_cldrad, kf_cldwfac
  namelist /cldparam/ kfac_deep, kfac_shal, k2_const, iconvcf, &
    rh0oce, rh0land, larcticcorr
  namelist /microparam/ rkconv, rcovpmin,   &
    rpecons, rcldiff, rcldiffp, rdeptoff, rovlliqice, budget_compute
  namelist /holtslagparam/ ricr_ocn, ricr_lnd, zhnew_fac, &
    lmoistn2, lsctop
  namelist /uwparam/ atwo, rstbl, czero, nuk

  ! Defaults: as in Main/mod_params.F90
  infile = 'scm_amazon.txt'
  outfile = 'scm_coupled.out'
  tgtfile = 'scm_amazon_target.txt'
  frcfile = ''
  nfrc = 0
  ! time steps and grid spacing of the South America test (MOLOCH,
  ! 0.5 degrees): cumulus every second step
  dtstep = 240.0_rkx
  dtcum = 480.0_rkx
  ndays = 5.0_rkx
  nout = 0
  dxkm = 55.0_rkx
  taurelax = 86400.0_rkx
  zrelax = 0.0_rkx
  tauwtg = 0.0_rkx
  zwtg = 2000.0_rkx
  tauwind = 0.0_rkx
  omfac = 1.0_rkx
  windfac = 1.0_rkx
  lgeos = .false.
  ladvt = .false.
  lcuforc = .true.
  isplit = 0
  csplit = 'rad pbl cu mic'
  ustarfix = 0.0_rkx
  ocean_flux = 'zeng'
  izengrough = 1
  ocnsw = 200.0_rkx
  ocnlw = 50.0_rkx
  entrpen_lnd = 0.5e-3_rkx
  entrpen_ocn = 0.5e-3_rkx
  detrpen_lnd = 0.75e-4_rkx
  detrpen_ocn = 0.75e-4_rkx
  entrdd = 3.0e-4_rkx
  rcuc_lnd = 0.05_rkx
  rcuc_ocn = 0.05_rkx
  rcpec_lnd = 5.55e-5_rkx
  rcpec_ocn = 5.55e-5_rkx
  rhebc_lnd = 0.8_rkx
  rhebc_ocn = 0.8_rkx
  rprc_lnd = 1.4e-3_rkx
  rprc_ocn = 1.4e-3_rkx
  lmfpen = .true.
  lmfmid = .true.
  lmfdd = .true.
  lepcld = .true.
  lmfdudv = .true.
  lmfscv = .true.
  lmfuvdis = .true.
  lmftrac = .true.
  lmfsmooth = .false.
  lmfwstar = .false.
  lmfcapebl = .true.
  rcapqadv = 0.8_rkx
  k2_const = 500.0_rkx
  kfac_shal = 0.035_rkx
  kfac_deep = 0.07_rkx
  iconvcf = 0
  lnoto = .true.
  microphysics = 'noto'
  radiation_scheme = 'ccm'
  rrtmdir = 'RRTM'
  inflgsw = 2
  iceflgsw = 3
  liqflgsw = 1
  inflglw = 2
  iceflglw = 3
  liqflglw = 1
  icld = 1
  imcica = 1
  irng = 0
  irad = 1
  cldinhom = 0.4_rkx
  cldinhom_ice = -1.0_rkx
  icldrei = -1
  iccmswcld = 0
  lradcmp = .false.
  radcmpfile = 'scm_radcmp.txt'
  lradsfc = .false.
  sfcfile = 'scm_sfc.txt'
  radsfcfile = 'scm_radsfc.txt'
  phasefile = ''
  lcfsupsat = .false.
  dtrad = 1800.0_rkx
  dtabem = 64800.0_rkx
  albland = 0.13_rkx
  scenario = 'RCP4.5'
  rh0land = 0.85_rkx
  rh0oce = 0.80_rkx
  larcticcorr = .true.
  rkconv = 0.5e-4_rkx
  rcldiff = 1.0e-6_rkx
  rcldiffp = 6.0e-5_rkx
  rdeptoff = 5.0_rkx
  rovlliqice = 0.65_rkx
  rcovpmin = 0.1_rkx
  rpecons = 5.547e-5_rkx
  budget_compute = .false.
  ricr_ocn = 0.275_rkx
  ricr_lnd = 0.250_rkx
  zhnew_fac = 0.25_rkx
  lmoistn2 = .true.
  lsctop = .false.
  cumulus = 'tiedtke'
  cloud_fraction = 'sundqvist'
  minorig = 1
  elcrit_ocn = 0.0011_rkx
  elcrit_lnd = 0.0011_rkx
  tlcrit = -55.0_rkx
  entp = 0.50_rkx
  sigd = 0.05_rkx
  sigs = 0.12_rkx
  coeffr = 1.0_rkx
  coeffs = 0.8_rkx
  cu = 0.7_rkx
  betae = 10.0_rkx
  dtmax = 0.90_rkx
  alphae = 0.01_rkx
  damp = 0.1_rkx
  epmax_ocn = 0.999_rkx
  epmax_lnd = 0.999_rkx
  grell_closure = 0
  grell_shallow = .true.
  grell_clwdet = 0.02_rkx
  grell_entr = 7.0e-5_rkx
  grell_edtmin = 0.1_rkx
  grell_edtmax = 1.0_rkx
  grell_tcrit = 258.0_rkx
  grell_c0_shal = 0.001_rkx
  grell_clwdet_shal = 0.001_rkx
  grell_entr_shal = 1.0e-3_rkx
  pbl_scheme = 'holtslag'
  atwo = 10.0_rkx
  rstbl = 1.5_rkx
  czero = 5.869_rkx
  nuk = 5.0_rkx
  kf_entrate = 0.03_rkx
  kf_convrate = 0.03_rkx
  kf_dpp = 150.0_rkx
  kf_trigger = 3
  kf_rhtrig = 0.75_rkx
  kf_rad_min = 1000.0_rkx
  kf_rad_max = 4000.0_rkx
  kf_radlcl = .true.
  kf_cldrad = .true.
  kf_cldwfac = 1.0_rkx
  kf_max_dtcape = 3600.0_rkx
  istochastic = 0

  nmlfile = 'scm_coupled.in'
  if ( command_argument_count( ) > 0 ) call get_command_argument(1,nmlfile)
  open(newunit=iu,file=nmlfile,status='old',action='read',iostat=ios)
  if ( ios == 0 ) then
    read(iu,nml=scmparam,iostat=ios)
    if ( ios > 0 ) call scm_error('reading scmparam in '//trim(nmlfile))
    rewind(iu)
    read(iu,nml=tiedtkeparam,iostat=ios)
    if ( ios > 0 ) call scm_error('reading tiedtkeparam in '//trim(nmlfile))
    rewind(iu)
    read(iu,nml=cldparam,iostat=ios)
    if ( ios > 0 ) call scm_error('reading cldparam in '//trim(nmlfile))
    rewind(iu)
    read(iu,nml=holtslagparam,iostat=ios)
    if ( ios > 0 ) call scm_error('reading holtslagparam in '//trim(nmlfile))
    rewind(iu)
    read(iu,nml=microparam,iostat=ios)
    if ( ios > 0 ) call scm_error('reading microparam in '//trim(nmlfile))
    rewind(iu)
    read(iu,nml=kfparam,iostat=ios)
    if ( ios > 0 ) call scm_error('reading kfparam in '//trim(nmlfile))
    rewind(iu)
    read(iu,nml=uwparam,iostat=ios)
    if ( ios > 0 ) call scm_error('reading uwparam in '//trim(nmlfile))
    rewind(iu)
    read(iu,nml=emanparam,iostat=ios)
    if ( ios > 0 ) call scm_error('reading emanparam in '//trim(nmlfile))
    rewind(iu)
    read(iu,nml=grellparam,iostat=ios)
    if ( ios > 0 ) call scm_error('reading grellparam in '//trim(nmlfile))
    rewind(iu)
    read(iu,nml=rrtmparam,iostat=ios)
    if ( ios > 0 ) call scm_error('reading rrtmparam in '//trim(nmlfile))
    close(iu)
  else if ( command_argument_count( ) > 0 ) then
    call scm_error('cannot open '//trim(nmlfile))
  end if
  ! default output every hour
  if ( nout <= 0 ) nout = max(nint(3600.0_rkx/dtstep),1)
  icumulus = scheme_code('cumulus',cumulus,msg)
  if ( icumulus == unknown_scheme ) call scm_error(trim(msg))
  ipbl = scheme_code('pbl',pbl_scheme,msg)
  if ( ipbl == unknown_scheme ) call scm_error(trim(msg))
  imicro = scheme_code('microphysics',microphysics,msg)
  if ( imicro == unknown_scheme ) call scm_error(trim(msg))
  icldfrac = scheme_code('cloud_fraction',cloud_fraction,msg)
  if ( icldfrac == unknown_scheme ) call scm_error(trim(msg))
  if ( icldfrac == 8 .and. (imicro /= 2 .or. .not. lnoto) ) then
    call scm_error('the prognostic cloud fraction needs NoTo')
  end if
  irrtm = scheme_code('radiation',radiation_scheme,msg)
  if ( irrtm == unknown_scheme ) call scm_error(trim(msg))
  iocnflux = scheme_code('ocean_flux',ocean_flux,msg)
  if ( iocnflux == unknown_scheme ) call scm_error(trim(msg))
  ! Defaults by radiation scheme, as the model (mod_params)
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
  if ( icumulus /= 2 .and. icumulus /= 4 .and. icumulus /= 5 .and. &
       icumulus /= 6 ) &
    call scm_error('cumulus must be grell, emanuel, tiedtke or '// &
                   'kain-fritsch')

  ! Model configuration seen by the schemes
  idynamic = 3
  icup_lnd = icumulus
  icup_ocn = icumulus
  icup(:) = icumulus
  if ( ipbl /= 1 .and. ipbl /= 2 .and. ipbl /= 4 .and. ipbl /= 5 ) &
    call scm_error('pbl_scheme must be holtslag, uw, myj or shin-hong')
  ibltyp = ipbl
  if ( imicro < 2 .or. imicro > 5 ) &
    call scm_error('microphysics must be noto, wsm5, wsm7 or wdm7')
  ipptls = imicro
  select case ( imicro )
    case ( 4 )
      nqx = 7
    case ( 5 )
      nqx = 10
    case default
      nqx = 5
  end select
  ichem = 0
  iaerosol = 0
  iindirect = 0
  ntr = 0
  dx = dxkm * 1000.0_rkx
  dxsq = dx * dx
  clfrcv = cu_cfmax(dxkm)
  dt = dtstep
  rdt = d_one/dt
  ! cumulus every ncum steps, as syncro_cum of the model
  ncum = max(nint(dtcum/dtstep),1)
  dtcum = real(ncum,rkx)*dtstep
  ! forcing tendencies of the model (lcuforcing): Tiedtke and Grell,
  ! parallel split
  lcuforcing = lcuforc .and. isplit == 0 .and. &
    (icumulus == 5 .or. icumulus == 2)
  nsteps = nint(ndays*86400.0_rkx/dtstep)

  ! Read the column profiles
  open(newunit=iu,file=infile,status='old',action='read',iostat=ios)
  if ( ios /= 0 ) call scm_error('cannot open '//trim(infile))
  do
    read(iu,'(a)') line
    if ( line(1:1) /= '#' ) exit
  end do
  read(line,*) ncol, nk
  kz = nk
  kzp1 = nk + 1
  kzm1 = nk - 1
  kzm2 = nk - 2
  kzp2 = nk + 2
  kzp3 = nk + 3
  kzp4 = nk + 4
  call set_grid(ncol)
  call memory_init
  allocate(col_name(ncol), col_date(ncol), col_lat(ncol), col_lon(ncol), &
    col_ps(ncol), col_shf(ncol), col_lhf(ncol), col_zpbl(ncol),           &
    col_cape(ncol), col_crr(ncol), col_topo(ncol), col_land(ncol),        &
    col_z0(ncol), col_hour(ncol), rainc(ncol), rainl(ncol),               &
    rainc_acc(ncol), rainl_acc(ncol), ustar(ncol), col_sst(ncol),         &
    col_ocn(ncol))
  allocate(t0(ncol,nk), q0(ncol,nk), u0(ncol,nk), v0(ncol,nk),       &
    omega(ncol,nk), ften(ncol,nk), fqen(ncol,nk), za(ncol,nk),       &
    zf(ncol,nk+1), pa(ncol,nk), pf(ncol,nk+1), t(ncol,nk),           &
    q(ncol,nk), u(ncol,nk), v(ncol,nk), mfu(ncol,nk), ctt(ncol,nk),  &
    cqt(ncol,nk), ptt(ncol,nk), pqt(ncol,nk), wrelax(ncol,nk),       &
    omls(ncol,nk), ttg(ncol,nk), qtg(ncol,nk))
  call getmem(cuscheme,jci1,jci2,ici1,ici2,'scm:cuscheme')
  cuscheme(:,:) = icumulus
  call init_mod_cumulus
  select case ( icumulus )
    case ( 2 )
      call allocate_mod_cu_grell
    case ( 4 )
      call allocate_mod_cu_em
    case ( 5 )
      call allocate_mod_cu_tiedtke
    case ( 6 )
      call allocate_mod_cu_kf
      call kf_lutab
  end select
  ! arrays of Tiedtke the column code uses: they stay zero for the others
  if ( .not. associated(cu_uten) ) then
    call getmem(cu_uten,jce1gb,jce2gb,ice1gb,ice2gb,1,kz,'scm:uten')
    call getmem(cu_vten,jce1gb,jce2gb,ice1gb,ice2gb,1,kz,'scm:vten')
  end if
  if ( .not. associated(cu_qdetr) ) then
    call getmem(cu_qdetr,jdi1,jdi2,idi1,idi2,1,kz,'scm:qdetr')
  end if
  if ( .not. associated(cu_qdetrl) ) then
    call getmem(cu_qdetrl,jdi1,jdi2,idi1,idi2,1,kz,'scm:qdetrl')
  end if
  if ( .not. associated(cu_raincc) ) then
    call getmem(cu_raincc,jdi1,jdi2,idi1,idi2,1,kz,'scm:raincc')
  end if
  call getmem(ricr,jci1,jci2,ici1,ici2,'scm:ricr')
  call getmem(kmxpbl,jci1,jci2,ici1,ici2,'scm:kmxpbl')
  select case ( ipbl )
    case ( 1 )
      call allocate_mod_pbl_holtbl
    case ( 2 )
      call allocate_tcm_state(uwstate)
      call init_mod_pbl_uwtcm
    case ( 4 )
      call init_myjpbl
    case ( 5 )
      call init_shinhong_pbl
  end select
  call allocate_fields
  do j = 1, ncol
    read(iu,*) col_name(j), col_lat(j), col_lon(j), col_land(j), &
      col_date(j), col_ps(j), col_shf(j), col_lhf(j), col_zpbl(j), &
      col_cape(j), col_crr(j), col_topo(j), col_sst(j)
    col_ocn(j) = col_land(j) /= 1 .and. col_sst(j) > d_zero .and. &
      iocnflux > 0
    do k = 1, nk
      read(iu,*) za(j,k), pa(j,k), t(j,k), q(j,k), u(j,k), v(j,k), &
        omega(j,k), ften(j,k), fqen(j,k)
      omega(j,k) = omfac*omega(j,k)
    end do
    do k = 1, nk + 1
      read(iu,*) zf(j,k), pf(j,k)
    end do
    ! specific humidity to mixing ratio, as in the model
    do k = 1, nk
      fqen(j,k) = fqen(j,k)/(d_one-q(j,k))**2
      q(j,k) = q(j,k)/(d_one-q(j,k))
    end do
    read(col_date(j)(9:10),*) k
    ! local solar time of the start
    col_hour(j) = modulo(real(k,rkx) + col_lon(j)/15.0_rkx,24.0_rkx)
    col_z0(j) = merge(0.1_rkx,1.0e-3_rkx,col_land(j) == 1)
    ricr(j,1) = merge(ricr_lnd,ricr_ocn,col_land(j) == 1)
    kmxpbl(j,1) = kz
    do k = kzm1, 2, -1
      if ( za(j,k) >= 5500.0_rkx ) exit
      kmxpbl(j,1) = k
    end do
    do k = 1, nk
      if ( zrelax > d_zero ) then
        wrelax(j,k) = min(max((za(j,k)-d_half*zrelax)/(d_half*zrelax), &
          d_zero),d_one)/taurelax
      else if ( zrelax < d_zero ) then
        wrelax(j,k) = min(max((za(j,k)+1.5_rkx*zrelax)/(d_half*zrelax), &
          d_zero),d_one)/taurelax
      else
        wrelax(j,k) = d_one/taurelax
      end if
    end do
    m2p%ldmsk(j,1) = col_land(j)
    m2c%ldmsk(j,1) = col_land(j)
    m2p%coriol(j,1) = d_two*eomeg*sin(col_lat(j)*degrad)
    m2c%psb(j,1) = col_ps(j)
  end do
  close(iu)
  t0 = t
  q0 = q
  u = windfac*u
  v = windfac*v
  u0 = u
  v0 = v
  allocate(ttgt(ncol,nk,0:4), qtgt(ncol,nk,0:4), utgt(ncol,nk,0:4), &
    vtgt(ncol,nk,0:4))
  do n = 0, 4
    ttgt(:,:,n) = t0
    qtgt(:,:,n) = q0
    utgt(:,:,n) = u0
    vtgt(:,:,n) = v0
  end do
  if ( len_trim(frcfile) > 0 ) then
    call read_forcing
  else if ( len_trim(tgtfile) > 0 ) then
    call read_targets
  end if
  if ( any(col_ocn) ) call init_ocean
  allocate(mtt(ncol,nk), mqt(ncol,nk), cfr(ncol,nk), qcnd(ncol,nk,iqc:nqx))
  allocate(hrad(ncol,nk), cfrad(ncol,nk), lwcrad(ncol,nk))
  allocate(ocnsw_now(ncol), ocnlw_now(ncol))
  allocate(rsut(ncol), rlut(ncol), rsutcs(ncol), rlutcs(ncol))
  allocate(rlds(ncol), rsds(ncol))
  rlds = d_zero
  rsds = d_zero
  rsut = d_zero
  rlut = d_zero
  rsutcs = d_zero
  rlutcs = d_zero
  ocnsw_now = -d_one
  ocnlw_now = ocnlw
  cfr = d_zero
  cfrad = d_zero
  lwcrad = d_zero
  hrad = ften
  ! input temperature tendency kept as advection with the model radiation
  allocate(tadv(ncol,nk))
  tadv = d_zero
  allocate(lsft(ncol,nk),lsfq(ncol,nk))
  lsft = d_zero
  lsfq = d_zero
  if ( irad == 1 .and. ladvt ) tadv = ften
  if ( isplit == 1 ) call parse_split
  allocate(rcmtimer)
  rcmtimer%lcount = 0
  ! the internal time is not advanced: 1 s keeps the start test and the
  ! alarms of RRTMG (radiative forcing of the aerosol) off
  rcmtimer%model_internal_time = 1
  rcmtimer%model_timestep = int(dtstep,ik8)
  if ( irad == 1 ) call init_rad
  if ( lradsfc ) then
    if ( irad /= 1 ) call scm_error('lradsfc needs irad = 1')
    call rad_surface
    stop
  end if
  mtt = d_zero
  mqt = d_zero
  qcnd = d_zero
  if ( lnoto ) call init_micro
  if ( icumulus == 5 ) then
    do k = 1, nk
      pmean(k) = sum(pa(:,k))/real(ncol,rkx)
    end do
  end if
  do j = 1, ncol
    m2c%zas(j,1,:) = za(j,:)
    m2c%zfs(j,1,:) = zf(j,:)
    do k = 1, nk
      m2c%dzq(j,1,k) = zf(j,k) - zf(j,k+1)
    end do
    m2c%pas(j,1,:) = pa(j,:)
    m2c%pasf(j,1,:) = pf(j,:)
    m2p%za(j,1,:) = za(j,:)
    m2p%patm(j,1,:) = pa(j,:)
    m2p%patmf(j,1,:) = pf(j,:)
    m2p%zq(j,1,:) = zf(j,:)
    m2p%dzq(j,1,:) = m2c%dzq(j,1,:)
    m2p%ht(j,1) = col_topo(j)
    m2p%zo(j,1) = col_z0(j)
    ! surface pressure (Pa) and geopotential (m2/s2) of the cumulus
    m2c%psf(j,1) = pf(j,nk+1)
    m2c%ht(j,1) = col_topo(j)*egrav
  end do
  p2m%zpbl(:,:) = 500.0_rkx
  p2m%kpbl(:,:) = kz
  ! turbulent kinetic energy at the minimum of the scheme
  select case ( ipbl )
    case ( 2 )
      m2p%tkests(:,:,:) = uwtkemin
    case ( 4 )
      p2m%tkepbl(:,:,:) = myjtkemin
    case ( 5 )
      p2m%tkepbl(:,:,:) = 0.005_rkx
  end select
  rainc_acc = d_zero
  rainl_acc = d_zero

  open(newunit=io,file=outfile,status='replace',action='write')
  write(io,'(a)') '# RegCM '//trim(scheme_name('pbl',ipbl))//' + '// &
    trim(scheme_name('cumulus',icumulus))//' coupled single column test'
  write(io,'(a,a)') '# profiles: ', trim(infile)
  if ( len_trim(frcfile) > 0 ) then
    write(io,'(a,a)') '# forcing: ', trim(frcfile)
  else
    write(io,'(a,a)') '# targets: ', trim(tgtfile)
  end if
  write(io,'(a,f8.2,a,f8.3,a,f10.1,a,f8.1,a,f8.3)') '# dt (s) ', dt, &
    '  ndays ', ndays, '  taurelax (s) ', taurelax, '  zrelax (m) ', &
    zrelax, '  dx (km) ', dxkm
  write(io,'(a,f10.1,a,f8.1,a,f10.1,a,f6.3)') '# tauwtg (s) ', tauwtg, &
    '  zwtg (m) ', zwtg, '  tauwind (s) ', tauwind, '  windfac ', windfac
  write(io,'(a,2i3,a,2f8.1)') '# iocnflux izengrough ', iocnflux, &
    izengrough, '  ocnsw ocnlw (W/m2) ', ocnsw, ocnlw
  if ( isplit == 1 ) then
    write(io,'(a,a)') '# sequential split, forcing then ', trim(csplit)
  else
    write(io,'(a)') '# parallel split (as the model)'
  end if
  if ( lgeos .or. ustarfix > d_zero .or. ladvt ) &
    write(io,'(a,l2,a,f8.3,a,l2)') '# lgeos ', lgeos, &
      '  ustarfix (m/s) ', ustarfix, '  ladvt ', ladvt
  select case ( icumulus )
    case ( 2 )
      write(io,nml=grellparam)
    case ( 4 )
      write(io,nml=emanparam)
    case ( 5 )
      write(io,nml=tiedtkeparam)
    case ( 6 )
      write(io,nml=kfparam)
  end select
  write(io,nml=cldparam)
  if ( ipbl == 1 ) write(io,nml=holtslagparam)
  if ( ipbl == 2 ) write(io,nml=uwparam)
  write(io,'(a,l2,a,a)') '# lnoto ', lnoto, '  microphysics ', &
    trim(scheme_name('microphysics',imicro))
  if ( irad == 1 .and. irrtm == 1 ) write(io,nml=rrtmparam)
  write(io,'(a,i2,a,2f10.1,a,f6.3,a,a)') '# irad ', irad, &
    '  dtrad dtabem (s) ', dtrad, dtabem, '  albland ', albland, &
    '  scenario ', scenario
  if ( lnoto .and. imicro == 2 ) write(io,nml=microparam)
  write(io,'(a)') '# STEP name time(h) local_hour shf lhf(W/m2) '// &
    'zpbl(m) kpbl hqfac ktype kctop kcbot rainc rainl(mm/day) '// &
    'rainc_acc rainl_acc(mm) wspd(m/s, lowest level) '// &
    'rsut rlut rsutcs rlutcs(W/m2, TOA, last radiation call) '// &
    'rlds rsds(W/m2, surface downward, last radiation call)'
  write(io,'(a)') '# z(m) p(hPa) T(K) q(g/kg) mfu(kg/m2/s) '// &
    'dTcu dTpbl(K/day) dqcu dqpbl(g/kg/day) omega(Pa/s) '// &
    'dTmic(K/day) dqmic(g/kg/day) qc+qi(g/kg) cldfrac(radiation) '// &
    'dTrad(K/day) lwc(g/m3, in cloud, seen by radiation) '// &
    'cfls(large scale cloud fraction of the cloud scheme) u v(m/s)'
  write(io,'(a,3i6)') 'NCOL ', ncol, nk, nsteps/nout
  if ( len_trim(phasefile) > 0 ) then
    open(newunit=iph,file=phasefile,status='replace',action='write')
    write(iph,'(a)') '# column time(h) p(hPa) T(K) ql qi(g/kg)'
  end if

  do istep = 1, nsteps
    time = real(istep-1,rkx)*dt
    rcmtimer%lcount = int(istep,ik8)
    if ( isplit == 1 ) then
      call seq_step
    else
      call surface_fluxes
      call set_targets
      if ( mod(istep-1,ncum) == 0 ) call cu_call(.false.)

      ! Cloud fraction and microphysics, on the same state, with the
      ! cumulus tendencies as input (detrained condensate in qdetr)
      if ( lnoto ) call micro_step(.false.)
      call rad_clouds

      ! Radiation, every dtrad, on the same state; the heating rate is
      ! held between calls
      if ( irad == 1 .and. mod(istep-1,nrad) == 0 ) call rad_step

      ! Boundary layer, on the same state
      call pbl_call

      ! Advance the state
      do j = 1, ncol
        utc = modulo(col_hour(j) - col_lon(j)/15.0_rkx + &
          time/3600.0_rkx,24.0_rkx)
        n = min(int(utc/6.0_rkx),3)
        wt = (utc - 6.0_rkx*real(n,rkx))/6.0_rkx
        do k = 1, nk
          if ( lnoto ) then
            ctt(j,k) = cu_tten(j,1,k)
            cqt(j,k) = cu_qten(j,1,k,iqv)
          else
            ! detrained condensate evaporates in the layer
            ctt(j,k) = cu_tten(j,1,k) - &
              (wlhv*(cu_qten(j,1,k,iqc) + cu_qten(j,1,k,iqr)) + &
               wlhs*(cu_qten(j,1,k,iqi) + cu_qten(j,1,k,iqs)))*rcpd
            cqt(j,k) = cu_qten(j,1,k,iqv) + cu_qten(j,1,k,iqc) + &
              cu_qten(j,1,k,iqi) + cu_qten(j,1,k,iqr) + cu_qten(j,1,k,iqs)
          end if
          ptt(j,k) = p2m%tten(j,1,k)
          pqt(j,k) = p2m%qxten(j,1,k,iqv)
          if ( icumulus == 5 ) then
            mfu(j,k) = pmfu(j,k)
          else
            mfu(j,k) = d_zero
          end if
        end do
        do k = 1, nk
          ! vertical advection by omega, centred differences
          if ( k == 1 ) then
            dtdp = (t(j,2)-t(j,1))/(pa(j,2)-pa(j,1))
            dqdp = (q(j,2)-q(j,1))/(pa(j,2)-pa(j,1))
          else if ( k == nk ) then
            dtdp = (t(j,nk)-t(j,nk-1))/(pa(j,nk)-pa(j,nk-1))
            dqdp = (q(j,nk)-q(j,nk-1))/(pa(j,nk)-pa(j,nk-1))
          else
            dtdp = (t(j,k+1)-t(j,k-1))/(pa(j,k+1)-pa(j,k-1))
            dqdp = (q(j,k+1)-q(j,k-1))/(pa(j,k+1)-pa(j,k-1))
          end if
          tg = ttg(j,k)
          qg = qtg(j,k)
          ! temperature relaxation, not where the WTG omega acts
          wr = wrelax(j,k)
          if ( tauwtg > d_zero .and. za(j,k) >= zwtg .and. &
               pa(j,k) > 1.0e4_rkx ) wr = d_zero
          ! inflow of target air where the large scale flow converges
          dwdp = d_zero
          if ( tauwtg > d_zero ) then
            if ( k == nk ) then
              dwdp = (d_zero-omls(j,k))/(pf(j,nk+1)-pa(j,k))
            else
              dwdp = (omls(j,k+1)-omls(j,k))/(pa(j,k+1)-pa(j,k))
            end if
            dwdp = max(dwdp,d_zero)
          end if
          lsft(j,k) = tadv(j,k) - &
            omls(j,k)*(dtdp - rovcp*t(j,k)/pa(j,k)) - wr*(t(j,k)-tg)
          lsfq(j,k) = fqen(j,k) - omls(j,k)*dqdp - &
            wrelax(j,k)*(q(j,k)-qg) + dwdp*(qg-q(j,k))
          if ( lcuforcing ) then
            ! forcing of the step summed for the next cumulus call, as
            ! the dynamics and PBL sums of the MOLOCH core
            m2c%tdyn(j,1,k) = m2c%tdyn(j,1,k) + lsft(j,k)
            m2c%qdyn(j,1,k) = m2c%qdyn(j,1,k) + lsfq(j,k)
            m2c%tpbl(j,1,k) = m2c%tpbl(j,1,k) + ptt(j,k)
            m2c%qpbl(j,1,k) = m2c%qpbl(j,1,k) + pqt(j,k)
          end if
          t(j,k) = t(j,k) + dt*(ctt(j,k) + mtt(j,k) + ptt(j,k) + &
            hrad(j,k) + tadv(j,k) - &
            omls(j,k)*(dtdp - rovcp*t(j,k)/pa(j,k)) - &
            wr*(t(j,k)-tg))
          q(j,k) = max(q(j,k) + dt*(cqt(j,k) + mqt(j,k) + pqt(j,k) + &
            fqen(j,k) - &
            omls(j,k)*dqdp - wrelax(j,k)*(q(j,k)-qg) + &
            dwdp*(qg-q(j,k))),1.0e-8_rkx)
          if ( tauwind > d_zero ) then
            ug = windfac*((d_one-wt)*utgt(j,k,n) + wt*utgt(j,k,n+1))
            vg = windfac*((d_one-wt)*vtgt(j,k,n) + wt*vtgt(j,k,n+1))
            u(j,k) = u(j,k) + dt*(cu_uten(j,1,k) + p2m%uten(j,1,k) - &
              (u(j,k)-ug)/tauwind)
            v(j,k) = v(j,k) + dt*(cu_vten(j,1,k) + p2m%vten(j,1,k) - &
              (v(j,k)-vg)/tauwind)
          else if ( lgeos ) then
            ug = windfac*((d_one-wt)*utgt(j,k,n) + wt*utgt(j,k,n+1))
            vg = windfac*((d_one-wt)*vtgt(j,k,n) + wt*vtgt(j,k,n+1))
            u(j,k) = u(j,k) + dt*(cu_uten(j,1,k) + p2m%uten(j,1,k) + &
              m2p%coriol(j,1)*(v(j,k)-vg))
            v(j,k) = v(j,k) + dt*(cu_vten(j,1,k) + p2m%vten(j,1,k) - &
              m2p%coriol(j,1)*(u(j,k)-ug))
          else
            u(j,k) = u(j,k) + dt*(cu_uten(j,1,k) + p2m%uten(j,1,k) + &
              m2p%coriol(j,1)*(v(j,k)-v0(j,k)))
            v(j,k) = v(j,k) + dt*(cu_vten(j,1,k) + p2m%vten(j,1,k) - &
              m2p%coriol(j,1)*(u(j,k)-u0(j,k)))
          end if
        end do
        if ( lnoto ) then
          ! condensate of the microphysics, no large scale advection
          do n = iqc, nqx
            do k = 1, nk
              ! as status_update of the MOLOCH core, with the vertical
              ! diffusion of cloud water and ice of the boundary layer
              qcnd(j,k,n) = qcnd(j,k,n) + dt*(mc2mo%qxten(j,1,k,n) + &
                p2m%qxten(j,1,k,n))
              if ( qcnd(j,k,n) < qxcheckval(n) ) qcnd(j,k,n) = qxzeroval(n)
            end do
          end do
          rainl(j) = mc2mo%trrate(j,1)
        else
          ! saturation adjustment, the condensate rains out
          rainl(j) = d_zero
          do k = 1, nk
            qs = pfwsat(t(j,k),pa(j,k))
            if ( q(j,k) > qs ) then
              dqs = pfqsdt(t(j,k),pa(j,k))
              cond = (q(j,k)-qs)/(d_one + wlhv*rcpd*dqs)
              q(j,k) = q(j,k) - cond
              t(j,k) = t(j,k) + wlhv*rcpd*cond
              rainl(j) = rainl(j) + cond*(pf(j,k+1)-pf(j,k))*regrav
            end if
          end do
          rainl(j) = rainl(j)/dt
        end if
        rainc(j) = cu_prate(j,1)
        rainc_acc(j) = rainc_acc(j) + rainc(j)*dt
        rainl_acc(j) = rainl_acc(j) + rainl(j)*dt
      end do

    end if

    if ( mod(istep,nout) == 0 ) then
      time = real(istep,rkx)*dt
      do j = 1, ncol
        hour = modulo(col_hour(j) + time/3600.0_rkx,24.0_rkx)
        rho = pf(j,nk+1)/(rgas*t(j,nk))
        kbfs = m2p%hfx(j,1)/(rho*cpd) + ep1*t(j,nk)*m2p%qfx(j,1)/rho
        zpblj = p2m%zpbl(j,1)
        if ( kbfs > d_zero ) then
          hqfac = max(0.8_rkx - 8.5_rkx*zhnew_fac*kbfs,0.25_rkx)
        else
          hqfac = 0.8_rkx
        end if
        wspd = sqrt(u(j,nk)**2+v(j,nk)**2)
        if ( icumulus == 5 ) then
          kty = ktype(j)
        else
          kty = merge(1,0,cu_ktop(j,1) > 0)
        end if
        write(io, &
          '(a,1x,a,2f9.3,2f9.2,f9.1,i4,f7.3,3i4,4es14.5e3,f8.3,6f8.2)') &
          'STEP', trim(col_name(j)), time/3600.0_rkx, hour, &
          m2p%hfx(j,1), m2p%qfx(j,1)*wlhv, zpblj, p2m%kpbl(j,1), hqfac, &
          kty, cu_ktop(j,1), cu_kbot(j,1), rainc(j)*86400.0_rkx, &
          rainl(j)*86400.0_rkx, rainc_acc(j), rainl_acc(j), wspd, &
          rsut(j), rlut(j), rsutcs(j), rlutcs(j), rlds(j), rsds(j)
        do k = 1, nk
          write(io,'(f10.2,f10.3,f9.3,14es14.5e3,2f9.3)') za(j,k), &
            pa(j,k)*0.01_rkx, t(j,k), q(j,k)/(d_one+q(j,k))*1.0e3_rkx, &
            mfu(j,k), ctt(j,k)*86400.0_rkx, ptt(j,k)*86400.0_rkx, &
            cqt(j,k)*8.64e7_rkx, pqt(j,k)*8.64e7_rkx, omls(j,k), &
            mtt(j,k)*86400.0_rkx, mqt(j,k)*8.64e7_rkx, &
            (qcnd(j,k,iqc)+qcnd(j,k,iqi))*1.0e3_rkx, cfrad(j,k), &
            hrad(j,k)*86400.0_rkx, lwcrad(j,k), cfr(j,k), u(j,k), v(j,k)
        end do
        if ( len_trim(phasefile) > 0 ) then
          do k = 1, nk
            write(iph,'(a,1x,f9.3,f10.3,f9.3,2es14.5e3)') &
              trim(col_name(j)), time/3600.0_rkx, pa(j,k)*0.01_rkx, &
              t(j,k), qcnd(j,k,iqc)*1.0e3_rkx, qcnd(j,k,iqi)*1.0e3_rkx
          end do
        end if
      end do
    end if
  end do
  close(io)
  if ( len_trim(phasefile) > 0 ) close(iph)
  write(*,'(a,i4,a,i8,a,a)') ' scm_coupled: ', ncol, ' columns, ', &
    nsteps, ' steps, columns written to ', trim(outfile)

  contains

  ! Boundary layer scheme on the current state (m2p), tendencies in p2m.
  ! The turbulent kinetic energy of UW is advanced here with its tendency;
  ! MYJ and Shin-Hong update theirs in place.
  subroutine pbl_call
    implicit none
    p2m%tten(:,:,:) = d_zero
    p2m%uten(:,:,:) = d_zero
    p2m%vten(:,:,:) = d_zero
    p2m%qxten(:,:,:,:) = d_zero
    select case ( ipbl )
      case ( 1 )
        call holtbl(m2p,p2m)
      case ( 2 )
        p2m%tketen(:,:,:) = d_zero
        call uwtcm(m2p,p2m)
        m2p%tkests(:,:,:) = max(m2p%tkests(:,:,:) + &
          dt*p2m%tketen(:,:,:),uwtkemin)
      case ( 4 )
        call myjpbl(m2p,p2m)
      case ( 5 )
        call shinhong_pbl(m2p,p2m)
    end select
  end subroutine pbl_call

  ! Surface fluxes: land half sine, ocean scheme; boundary layer input
  subroutine surface_fluxes
    implicit none
    do j = 1, ncol
      hour = modulo(col_hour(j) + time/3600.0_rkx,24.0_rkx)
      sfac = sin(mathpi*(hour-6.0_rkx)/12.0_rkx)
      if ( col_land(j) /= 1 .or. nfrc > 0 ) then
        m2p%hfx(j,1) = col_shf(j)
        m2p%qfx(j,1) = col_lhf(j)/wlhv
      else if ( sfac > d_zero ) then
        m2p%hfx(j,1) = col_shf(j)*mathpi*1.125_rkx*sfac
        m2p%qfx(j,1) = col_lhf(j)*mathpi*0.95_rkx*sfac/wlhv
      else
        m2p%hfx(j,1) = -0.25_rkx*col_shf(j)
        m2p%qfx(j,1) = 0.1_rkx*col_lhf(j)/wlhv
      end if
    end do
    call update_derived
    if ( any(col_ocn) ) call ocean_fluxes

  end subroutine surface_fluxes

  ! Relaxation targets and large scale omega at this time
  subroutine set_targets
    implicit none
    if ( nfrc > 0 ) call set_forcing
    do j = 1, ncol
      utc = modulo(col_hour(j) - col_lon(j)/15.0_rkx + &
        time/3600.0_rkx,24.0_rkx)
      n = min(int(utc/6.0_rkx),3)
      wt = (utc - 6.0_rkx*real(n,rkx))/6.0_rkx
      ttg(j,:) = (d_one-wt)*ttgt(j,:,n) + wt*ttgt(j,:,n+1)
      qtg(j,:) = (d_one-wt)*qtgt(j,:,n) + wt*qtgt(j,:,n+1)
    end do
    if ( tauwtg > d_zero ) then
      call wtg_omega
    else
      omls = omega
    end if

  end subroutine set_targets

  ! Cumulus scheme on the current state or, with lseq and Tiedtke, on
  ! the state after the forcing plus the accumulated physics tendencies
  subroutine cu_call(lseq)
    implicit none
    logical, intent(in) :: lseq
    do j = 1, ncol
      m2c%tas(j,1,:) = t(j,:)
      m2c%qxas(j,1,:,iqv) = q(j,:)
      m2c%qxas(j,1,:,iqc) = qcnd(j,:,iqc)
      m2c%qxas(j,1,:,iqi) = qcnd(j,:,iqi)
      m2c%qxas(j,1,:,iqr) = qcnd(j,:,iqr)
      m2c%qxas(j,1,:,iqs) = qcnd(j,:,iqs)
      do k = 1, nk
        m2c%rhoas(j,1,k) = pa(j,k)/(rgas*t(j,k)* &
          (d_one+ep1*q(j,k)/(d_one+q(j,k))))
      end do
      m2c%uas(j,1,:) = u(j,:)
      m2c%vas(j,1,:) = v(j,:)
      m2c%hfx(j,1) = m2p%hfx(j,1)
      m2c%qfx(j,1) = m2p%qfx(j,1)
      m2c%zpbl(j,1) = p2m%zpbl(j,1)
      m2c%ustar(j,1) = ustar(j)
    end do
    m2c%tten(:,:,:) = d_zero
    m2c%qxten(:,:,:,:) = d_zero
    if ( lseq .and. icumulus == 5 ) then
      ! Tiedtke, sequential split: the state after the large scale
      ! forcing and the tendencies of the physics called before it (its
      ! first guess is the state plus the tendencies times dt, its
      ! closure uses the moisture tendency)
      do j = 1, ncol
        m2c%tas(j,1,:) = tf(j,:)
        m2c%qxas(j,1,:,iqv) = qf(j,:)
        m2c%qxas(j,1,:,iqc) = qcf(j,:,1)
        m2c%qxas(j,1,:,iqi) = qcf(j,:,2)
        do k = 1, nk
          m2c%rhoas(j,1,k) = pa(j,k)/(rgas*tf(j,k)* &
            (d_one+ep1*qf(j,k)/(d_one+qf(j,k))))
        end do
        m2c%tten(j,1,:) = acct(j,:)
        m2c%qxten(j,1,:,iqv) = accq(j,:)
        m2c%qxten(j,1,:,iqc) = accqc(j,:,1)
        m2c%qxten(j,1,:,iqi) = accqc(j,:,2)
      end do
    else if ( lcuforcing ) then
      ! Tiedtke or Grell, parallel split: the forcing tendencies of the
      ! model (mod_cu_interface), the large scale forcing and the PBL
      ! tendencies summed over the steps since the last call (averaged by
      ! the scheme) and the radiative heating
      m2c%heatrt(:,1,:) = hrad
    end if
    if ( icumulus == 5 ) then
      ! Tiedtke: the large scale omega (Pa/s)
      avg_ww(:,1,:) = omls
    else if ( icumulus == 2 ) then
      ! Grell: the large scale omega (Pa/s)
      m2c%wpas(:,1,:) = omls
    else if ( icumulus == 6 ) then
      ! Kain-Fritsch: the large scale vertical velocity (m/s)
      avg_ww(:,1,:) = -omls/(m2c%rhoas(:,1,:)*egrav)
    end if
    cu_prate(:,:) = d_zero
    cu_rrate(:,:) = d_zero
    cu_srate(:,:) = d_zero
    cu_ktop(:,:) = 0
    cu_kbot(:,:) = 0
    cu_tten(:,:,:) = d_zero
    cu_qten(:,:,:,:) = d_zero
    cu_uten(:,:,:) = d_zero
    cu_vten(:,:,:) = d_zero
    cu_cldfrc(:,:,:) = d_zero
    cu_cldlwc(:,:,:) = d_zero
    cu_qdetr(:,:,:) = d_zero
    cu_raincc(:,:,:) = d_zero
    if ( associated(cu_qdetrl) ) cu_qdetrl(:,:,:) = d_zero
    if ( associated(cu_adetr) ) then
      cu_adetr(:,:,:) = d_zero
      cu_mfcon(:,:,:) = d_zero
      cu_cfero(:,:) = d_one
    end if
    total_precip_points = 0
    select case ( icumulus )
      case ( 2 )
        call cuparan(m2c)
      case ( 4 )
        call cupemandrv(m2c)
      case ( 5 )
        call tiedtkedrv(m2c)
      case ( 6 )
        call kfdrv(m2c)
    end select
    if ( lcuforcing ) then
      m2c%tdyn(:,:,:) = d_zero
      m2c%qdyn(:,:,:) = d_zero
      m2c%tpbl(:,:,:) = d_zero
      m2c%qpbl(:,:,:) = d_zero
    end if

  end subroutine cu_call

  ! Order of the processes of the sequential split: the four words rad,
  ! pbl, cu, mic, each once, separated by blanks
  subroutine parse_split
    implicit none
    character(len=8), dimension(4) :: words
    integer(ik4) :: ip, iw
    words = ''
    read(csplit,*,iostat=ios) words
    nproc = 0
    do ip = 1, 4
      select case ( trim(words(ip)) )
        case ('rad')
          iw = 1
        case ('pbl')
          iw = 2
        case ('cu')
          iw = 3
        case ('mic')
          iw = 4
        case default
          call scm_error('csplit: give rad, pbl, cu, mic in some order')
      end select
      if ( any(iorder(1:nproc) == iw) ) &
        call scm_error('csplit: a process is given twice')
      nproc = nproc + 1
      iorder(nproc) = iw
    end do
    allocate(tf(ncol,nk), qf(ncol,nk), acct(ncol,nk), accq(ncol,nk), &
      qcf(ncol,nk,2), accqc(ncol,nk,2))
  end subroutine parse_split

  ! Sequential split (isplit = 1): the large scale forcing (the
  ! dynamics of the column) is applied first, then the processes in the
  ! order of csplit (rad, pbl, cu, mic), each on the state left by the
  ! ones before it. Tiedtke gets the state after the forcing and the
  ! tendencies of the physics called before it, as in the IFS. The
  ! surface fluxes are computed after the forcing (as the surface model
  ! before the boundary layer in RegCM). When the microphysics comes
  ! before the cumulus, it gets the cumulus condensate of the previous
  ! step.
  subroutine seq_step
    implicit none
    integer(ik4) :: ip
    real(rkx) :: ft, fq
    call set_targets
    ! Large scale forcing
    do j = 1, ncol
      utc = modulo(col_hour(j) - col_lon(j)/15.0_rkx + &
        time/3600.0_rkx,24.0_rkx)
      n = min(int(utc/6.0_rkx),3)
      wt = (utc - 6.0_rkx*real(n,rkx))/6.0_rkx
      do k = 1, nk
        if ( k == 1 ) then
          dtdp = (t(j,2)-t(j,1))/(pa(j,2)-pa(j,1))
          dqdp = (q(j,2)-q(j,1))/(pa(j,2)-pa(j,1))
        else if ( k == nk ) then
          dtdp = (t(j,nk)-t(j,nk-1))/(pa(j,nk)-pa(j,nk-1))
          dqdp = (q(j,nk)-q(j,nk-1))/(pa(j,nk)-pa(j,nk-1))
        else
          dtdp = (t(j,k+1)-t(j,k-1))/(pa(j,k+1)-pa(j,k-1))
          dqdp = (q(j,k+1)-q(j,k-1))/(pa(j,k+1)-pa(j,k-1))
        end if
        tg = ttg(j,k)
        qg = qtg(j,k)
        wr = wrelax(j,k)
        if ( tauwtg > d_zero .and. za(j,k) >= zwtg .and. &
             pa(j,k) > 1.0e4_rkx ) wr = d_zero
        dwdp = d_zero
        if ( tauwtg > d_zero ) then
          if ( k == nk ) then
            dwdp = (d_zero-omls(j,k))/(pf(j,nk+1)-pa(j,k))
          else
            dwdp = (omls(j,k+1)-omls(j,k))/(pa(j,k+1)-pa(j,k))
          end if
          dwdp = max(dwdp,d_zero)
        end if
        ft = tadv(j,k) - omls(j,k)*(dtdp - rovcp*t(j,k)/pa(j,k)) - &
          wr*(t(j,k)-tg)
        fq = fqen(j,k) - omls(j,k)*dqdp - wrelax(j,k)*(q(j,k)-qg) + &
          dwdp*(qg-q(j,k))
        t(j,k) = t(j,k) + dt*ft
        q(j,k) = max(q(j,k) + dt*fq,1.0e-8_rkx)
        if ( tauwind > d_zero ) then
          ug = windfac*((d_one-wt)*utgt(j,k,n) + wt*utgt(j,k,n+1))
          vg = windfac*((d_one-wt)*vtgt(j,k,n) + wt*vtgt(j,k,n+1))
          u(j,k) = u(j,k) - dt*(u(j,k)-ug)/tauwind
          v(j,k) = v(j,k) - dt*(v(j,k)-vg)/tauwind
        else if ( lgeos ) then
          ug = windfac*((d_one-wt)*utgt(j,k,n) + wt*utgt(j,k,n+1))
          vg = windfac*((d_one-wt)*vtgt(j,k,n) + wt*vtgt(j,k,n+1))
          u(j,k) = u(j,k) + dt*m2p%coriol(j,1)*(v(j,k)-vg)
          v(j,k) = v(j,k) - dt*m2p%coriol(j,1)*(u(j,k)-ug)
        else
          u(j,k) = u(j,k) + dt*m2p%coriol(j,1)*(v(j,k)-v0(j,k))
          v(j,k) = v(j,k) - dt*m2p%coriol(j,1)*(u(j,k)-u0(j,k))
        end if
      end do
    end do
    tf = t
    qf = q
    qcf(:,:,1) = qcnd(:,:,iqc)
    qcf(:,:,2) = qcnd(:,:,iqi)
    acct = d_zero
    accq = d_zero
    accqc = d_zero
    ctt = d_zero
    cqt = d_zero
    ptt = d_zero
    pqt = d_zero
    mtt = d_zero
    mqt = d_zero
    mfu = d_zero
    rainl = d_zero
    call surface_fluxes
    do ip = 1, nproc
      select case ( iorder(ip) )
        case (1)
          ! Radiation, every dtrad; the heating rate is held between calls
          if ( irad == 1 .and. mod(istep-1,nrad) == 0 ) call rad_step
          t = t + dt*hrad
          acct = acct + hrad
        case (2)
          ! Boundary layer on the current state, surface fluxes of the
          ! step
          call update_derived
          do j = 1, ncol
            if ( .not. col_ocn(j) ) cycle
            m2p%uvdrag(j,1) = drag(j)
            m2p%tg(j,1) = tgb(j)
            ustar(j) = ustr(j)
            m2p%u10m(j,1) = u10m(j)
            m2p%v10m(j,1) = v10m(j)
            m2p%q2m(j,1) = q2m(j)
          end do
          call pbl_call
          do j = 1, ncol
            do k = 1, nk
              ptt(j,k) = p2m%tten(j,1,k)
              pqt(j,k) = p2m%qxten(j,1,k,iqv)
              t(j,k) = t(j,k) + dt*ptt(j,k)
              q(j,k) = max(q(j,k) + dt*pqt(j,k),1.0e-8_rkx)
              qcnd(j,k,iqc) = qcnd(j,k,iqc) + dt*p2m%qxten(j,1,k,iqc)
              qcnd(j,k,iqi) = qcnd(j,k,iqi) + dt*p2m%qxten(j,1,k,iqi)
              u(j,k) = u(j,k) + dt*p2m%uten(j,1,k)
              v(j,k) = v(j,k) + dt*p2m%vten(j,1,k)
              acct(j,k) = acct(j,k) + ptt(j,k)
              accq(j,k) = accq(j,k) + pqt(j,k)
              accqc(j,k,1) = accqc(j,k,1) + p2m%qxten(j,1,k,iqc)
              accqc(j,k,2) = accqc(j,k,2) + p2m%qxten(j,1,k,iqi)
            end do
          end do
        case (3)
          ! Cumulus
          if ( mod(istep-1,ncum) == 0 ) call cu_call(.true.)
          do j = 1, ncol
            do k = 1, nk
              if ( lnoto ) then
                ctt(j,k) = cu_tten(j,1,k)
                cqt(j,k) = cu_qten(j,1,k,iqv)
              else
                ctt(j,k) = cu_tten(j,1,k) - &
                  (wlhv*(cu_qten(j,1,k,iqc) + cu_qten(j,1,k,iqr)) + &
                   wlhs*(cu_qten(j,1,k,iqi) + cu_qten(j,1,k,iqs)))*rcpd
                cqt(j,k) = cu_qten(j,1,k,iqv) + cu_qten(j,1,k,iqc) + &
                  cu_qten(j,1,k,iqi) + cu_qten(j,1,k,iqr) + &
                  cu_qten(j,1,k,iqs)
              end if
              if ( icumulus == 5 ) mfu(j,k) = pmfu(j,k)
              t(j,k) = t(j,k) + dt*ctt(j,k)
              q(j,k) = max(q(j,k) + dt*cqt(j,k),1.0e-8_rkx)
              u(j,k) = u(j,k) + dt*cu_uten(j,1,k)
              v(j,k) = v(j,k) + dt*cu_vten(j,1,k)
              acct(j,k) = acct(j,k) + ctt(j,k)
              accq(j,k) = accq(j,k) + cqt(j,k)
            end do
          end do
        case (4)
          ! Cloud fraction and microphysics
          if ( lnoto ) then
            call micro_step(.true.)
            do j = 1, ncol
              do k = 1, nk
                t(j,k) = t(j,k) + dt*mtt(j,k)
                q(j,k) = max(q(j,k) + dt*mqt(j,k),1.0e-8_rkx)
                do n = iqc, nqx
                  qcnd(j,k,n) = qcnd(j,k,n) + dt*mc2mo%qxten(j,1,k,n)
                end do
                acct(j,k) = acct(j,k) + mtt(j,k)
                accq(j,k) = accq(j,k) + mqt(j,k)
              end do
              rainl(j) = mc2mo%trrate(j,1)
            end do
          else
            do j = 1, ncol
              do k = 1, nk
                qs = pfwsat(t(j,k),pa(j,k))
                if ( q(j,k) > qs ) then
                  dqs = pfqsdt(t(j,k),pa(j,k))
                  cond = (q(j,k)-qs)/(d_one + wlhv*rcpd*dqs)
                  q(j,k) = q(j,k) - cond
                  t(j,k) = t(j,k) + wlhv*rcpd*cond
                  rainl(j) = rainl(j) + cond*(pf(j,k+1)-pf(j,k))*regrav
                end if
              end do
              rainl(j) = rainl(j)/dt
            end do
          end if
          call rad_clouds
      end select
    end do
    do j = 1, ncol
      do n = iqc, nqx
        do k = 1, nk
          if ( qcnd(j,k,n) < qxcheckval(n) ) qcnd(j,k,n) = qxzeroval(n)
        end do
      end do
      rainc(j) = cu_prate(j,1)
      rainc_acc(j) = rainc_acc(j) + rainc(j)*dt
      rainl_acc(j) = rainl_acc(j) + rainl(j)*dt
    end do
  end subroutine seq_step

  subroutine scm_error(msg)
    implicit none
    character(len=*), intent(in) :: msg
    write(*,'(a,a)') ' scm_coupled error: ', msg
    stop 1
  end subroutine scm_error

  ! Relaxation targets: per column the profiles at 0, 6, 12, 18 UTC
  subroutine read_targets
    implicit none
    integer(ik4) :: iut, nc, nkt, m, kk
    real(rkx) :: x1, x2
    character(len=32) :: cname
    open(newunit=iut,file=tgtfile,status='old',action='read',iostat=ios)
    if ( ios /= 0 ) call scm_error('cannot open '//trim(tgtfile))
    do
      read(iut,'(a)') line
      if ( line(1:1) /= '#' ) exit
    end do
    read(line,*) nc, nkt
    if ( nc /= 4*ncol .or. nkt /= nk ) &
      call scm_error('target file does not match the profiles')
    do j = 1, ncol
      do m = 0, 3
        read(iut,*) cname
        do kk = 1, nk
          read(iut,*) x1, x2, ttgt(j,kk,m), qtgt(j,kk,m), &
            utgt(j,kk,m), vtgt(j,kk,m)
          qtgt(j,kk,m) = qtgt(j,kk,m)/(d_one-qtgt(j,kk,m))
        end do
        do kk = 1, nk + 1
          read(iut,*) x1, x2
        end do
      end do
      ttgt(j,:,4) = ttgt(j,:,0)
      qtgt(j,:,4) = qtgt(j,:,0)
      utgt(j,:,4) = utgt(j,:,0)
      vtgt(j,:,4) = vtgt(j,:,0)
    end do
    close(iut)
  end subroutine read_targets

  ! Time series forcing: one column, nfrc times every dtfrc seconds from
  ! the start. Per time a line with the SST (K), the surface sensible and
  ! latent heat fluxes (W/m2), then nk lines top to bottom with omega
  ! (Pa/s), the horizontal advection tendencies of T (K/s) and of the
  ! specific humidity (kg/kg/s), and the observed T (K), specific
  ! humidity (kg/kg), u and v (m/s), the relaxation and wind targets.
  subroutine read_forcing
    implicit none
    integer(ik4) :: iuf, nkf, m, kk
    open(newunit=iuf,file=frcfile,status='old',action='read',iostat=ios)
    if ( ios /= 0 ) call scm_error('cannot open '//trim(frcfile))
    do
      read(iuf,'(a)') line
      if ( line(1:1) /= '#' ) exit
    end do
    read(line,*) nfrc, nkf, dtfrc
    if ( ncol /= 1 .or. nkf /= nk ) &
      call scm_error('forcing file does not match the profiles')
    allocate(fsst(nfrc), fshf(nfrc), flhf(nfrc))
    allocate(fomg(nfrc,nk), ftad(nfrc,nk), fqad(nfrc,nk), &
      ftob(nfrc,nk), fqob(nfrc,nk), fuob(nfrc,nk), fvob(nfrc,nk))
    do m = 1, nfrc
      read(iuf,*) fsst(m), fshf(m), flhf(m)
      do kk = 1, nk
        read(iuf,*) fomg(m,kk), ftad(m,kk), fqad(m,kk), ftob(m,kk), &
          fqob(m,kk), fuob(m,kk), fvob(m,kk)
        ! specific humidity to mixing ratio, as in the model
        fqad(m,kk) = fqad(m,kk)/(d_one-fqob(m,kk))**2
        fqob(m,kk) = fqob(m,kk)/(d_one-fqob(m,kk))
        fomg(m,kk) = omfac*fomg(m,kk)
      end do
    end do
    close(iuf)
    if ( real(nfrc-1,rkx)*dtfrc < ndays*86400.0_rkx ) &
      call scm_error('forcing file shorter than the run')
  end subroutine read_forcing

  ! Forcing of the time series at this time, linear in time: omega,
  ! advection, SST and prescribed fluxes, and the targets (all the
  ! target times hold the current value)
  subroutine set_forcing
    implicit none
    integer(ik4) :: m
    real(rkx) :: w
    m = min(int(time/dtfrc)+1,nfrc-1)
    w = (time - real(m-1,rkx)*dtfrc)/dtfrc
    omega(1,:) = (d_one-w)*fomg(m,:) + w*fomg(m+1,:)
    tadv(1,:) = (d_one-w)*ftad(m,:) + w*ftad(m+1,:)
    fqen(1,:) = (d_one-w)*fqad(m,:) + w*fqad(m+1,:)
    col_sst(1) = (d_one-w)*fsst(m) + w*fsst(m+1)
    col_shf(1) = (d_one-w)*fshf(m) + w*fshf(m+1)
    col_lhf(1) = (d_one-w)*flhf(m) + w*flhf(m+1)
    do n = 0, 4
      ttgt(1,:,n) = (d_one-w)*ftob(m,:) + w*ftob(m+1,:)
      qtgt(1,:,n) = (d_one-w)*fqob(m,:) + w*fqob(m+1,:)
      utgt(1,:,n) = (d_one-w)*fuob(m,:) + w*fuob(m+1,:)
      vtgt(1,:,n) = (d_one-w)*fvob(m,:) + w*fvob(m+1,:)
    end do
  end subroutine set_forcing

  ! Weak temperature gradient omega: above zwtg (ramped to zero between
  ! 150 and 100 hPa) the omega whose vertical advection relaxes the
  ! temperature to the target in tauwtg, with the static stability of
  ! the target; below zwtg linear in height.
  subroutine wtg_omega
    implicit none
    real(rkx) :: ramp
    do j = 1, ncol
      omls(j,:) = d_zero
      kw = 0
      do k = 1, nk
        if ( za(j,k) < zwtg .or. pa(j,k) <= 1.0e4_rkx ) cycle
        if ( k == 1 ) then
          dtdp = (ttg(j,2)-ttg(j,1))/(pa(j,2)-pa(j,1))
        else if ( k == nk ) then
          dtdp = (ttg(j,nk)-ttg(j,nk-1))/(pa(j,nk)-pa(j,nk-1))
        else
          dtdp = (ttg(j,k+1)-ttg(j,k-1))/(pa(j,k+1)-pa(j,k-1))
        end if
        stab = max(rovcp*ttg(j,k)/pa(j,k) - dtdp,1.0e-4_rkx)
        ramp = min((pa(j,k)-1.0e4_rkx)/5.0e3_rkx,d_one)
        omls(j,k) = ramp*(ttg(j,k)-t(j,k))/(tauwtg*stab)
        kw = k
      end do
      if ( kw > 0 ) then
        do k = kw + 1, nk
          omls(j,k) = omls(j,kw)*za(j,k)/za(j,kw)
        end do
      end if
    end do
  end subroutine wtg_omega

  ! Ocean scheme of the model, on the lowest level and the SST
  subroutine ocean_fluxes
    implicit none
    real(rkx) :: shour
    do j = 1, ncol
      ht(j) = za(j,nk)
      usw(j) = sign(d_one,u(j,nk))*max(abs(u(j,nk)),0.001_rkx)
      vsw(j) = sign(d_one,v(j,nk))*max(abs(v(j,nk)),0.001_rkx)
      tatm(j) = t(j,nk)
      qv(j) = q(j,nk)
      patm(j) = pa(j,nk)
      sfps(j) = pf(j,nk+1)
      sfta(j) = tatm(j)*(sfps(j)/patm(j))**rovcp
      rhox(j) = m2p%rhox2d(j,1)
      tgb(j) = merge(col_sst(j),sfta(j),col_ocn(j) .or. &
        (nfrc > 0 .and. col_sst(j) > d_zero))
      tgrd(j) = tgb(j)
      tgbrd(j) = tgb(j)
      hpbl(j) = p2m%zpbl(j,1)
      shour = modulo(col_hour(j) + time/3600.0_rkx,24.0_rkx)
      if ( ocnsw_now(j) >= d_zero ) then
        ! net radiation of the last call of the radiation
        rswf(j) = ocnsw_now(j)
        rlwf(j) = ocnlw_now(j)
      else
        rswf(j) = ocnsw*mathpi* &
          max(sin(mathpi*(shour-6.0_rkx)/12.0_rkx),d_zero)
        rlwf(j) = ocnlw
      end if
      um10(j) = sqrt(usw(j)**2+vsw(j)**2)
    end do
    select case ( iocnflux )
      case (1)
        call zengocndrv
      case (2)
        call coare3_drv
      case default
        call scm_error('iocnflux must be 0, 1 or 2')
    end select
    do j = 1, ncol
      if ( .not. col_ocn(j) ) cycle
      m2p%hfx(j,1) = sent(j)
      m2p%qfx(j,1) = evpr(j)
      m2p%uvdrag(j,1) = drag(j)
      m2p%tg(j,1) = tgb(j)
      ustar(j) = ustr(j)
      m2p%u10m(j,1) = u10m(j)
      m2p%v10m(j,1) = v10m(j)
      m2p%q2m(j,1) = q2m(j)
    end do
  end subroutine ocean_fluxes

  subroutine init_ocean
    implicit none
    nocnp = ncol
    iocnbeg = 1
    iocnend = ncol
    iwavcpl = 0
    dtocn = dt
    ldcsst = .false.
    llake = .false.
    lseaice = .false.
    call getmem(mask,1,ncol,'scm:mask')
    call getmem(icpl,1,ncol,'scm:icpl')
    call getmem(ht,1,ncol,'scm:ht')
    call getmem(usw,1,ncol,'scm:usw')
    call getmem(vsw,1,ncol,'scm:vsw')
    call getmem(tatm,1,ncol,'scm:tatm')
    call getmem(qv,1,ncol,'scm:qv')
    call getmem(patm,1,ncol,'scm:patm')
    call getmem(sfps,1,ncol,'scm:sfps')
    call getmem(sfta,1,ncol,'scm:sfta')
    call getmem(tgb,1,ncol,'scm:tgb')
    call getmem(tgrd,1,ncol,'scm:tgrd')
    call getmem(tgbrd,1,ncol,'scm:tgbrd')
    call getmem(hpbl,1,ncol,'scm:hpbl')
    call getmem(rswf,1,ncol,'scm:rswf')
    call getmem(rlwf,1,ncol,'scm:rlwf')
    call getmem(rhox,1,ncol,'scm:rhox')
    call getmem(um10,1,ncol,'scm:um10')
    call getmem(sent,1,ncol,'scm:sent')
    call getmem(evpr,1,ncol,'scm:evpr')
    call getmem(drag,1,ncol,'scm:drag')
    call getmem(ustr,1,ncol,'scm:ustr')
    call getmem(zoo,1,ncol,'scm:zoo')
    call getmem(taux,1,ncol,'scm:taux')
    call getmem(tauy,1,ncol,'scm:tauy')
    call getmem(u10m,1,ncol,'scm:u10m')
    call getmem(v10m,1,ncol,'scm:v10m')
    call getmem(t2m,1,ncol,'scm:t2m')
    call getmem(q2m,1,ncol,'scm:q2m')
    call getmem(rhoa,1,ncol,'scm:rhoa')
    call getmem(ram1,1,ncol,'scm:ram1')
    call getmem(rah1,1,ncol,'scm:rah1')
    call getmem(br,1,ncol,'scm:br')
    call getmem(sfice,1,ncol,'scm:sfice')
    mask(:) = 1
    icpl(:) = 0
    sfice(:) = d_zero
  end subroutine init_ocean

  ! NoTo (ipptls = 2) with the Sundqvist cloud fraction (icldfrac = 0), as
  ! the MOLOCH core calls them after the cumulus scheme
  subroutine init_micro
    implicit none
    dtsec = dt
    select case ( imicro )
      case ( 2 )
        call allocate_mod_nogtom
      case ( 3 )
        call allocate_mod_wsm5
      case ( 4 )
        call allocate_mod_wsm7
      case ( 5 )
        call allocate_mod_wdm7
    end select
    call getmem(mo2mc%xlat,1,ncol,1,1,'scm:mxlat')
    call getmem(mo2mc%psb,1,ncol,1,1,'scm:mpsb')
    call getmem(mo2mc%ldmsk,1,ncol,1,1,'scm:mldmsk')
    call getmem(mo2mc%phs,1,ncol,1,1,1,nk,'scm:mphs')
    call getmem(mo2mc%pfs,1,ncol,1,1,1,nk+1,'scm:mpfs')
    call getmem(mo2mc%delz,1,ncol,1,1,1,nk,'scm:mdelz')
    call getmem(mo2mc%t,1,ncol,1,1,1,nk,'scm:mt')
    call getmem(mo2mc%rho,1,ncol,1,1,1,nk,'scm:mrho')
    call getmem(mo2mc%pverv,1,ncol,1,1,1,nk,'scm:mpverv')
    call getmem(mo2mc%heatrt,1,ncol,1,1,1,nk,'scm:mheatrt')
    call getmem(mo2mc%qdetr,1,ncol,1,1,1,nk,'scm:mqdetr')
    call getmem(mo2mc%qdetrl,1,ncol,1,1,1,nk,'scm:mqdetrl')
    call getmem(mo2mc%qs,1,ncol,1,1,1,nk,'scm:mqs')
    call getmem(mo2mc%rh,1,ncol,1,1,1,nk,'scm:mrh')
    call getmem(mo2mc%cldf,1,ncol,1,1,1,nk,'scm:mcldf')
    call getmem(mo2mc%qxx,1,ncol,1,1,1,nk,1,nqx,'scm:mqxx')
    call getmem(qvp,1,ncol,1,1,1,nk,'scm:qvp')
    call getmem(mo2mc%rhcrit,1,ncol,1,1,1,nk,'scm:mrhcrit')
    call getmem(totcp,1,ncol,1,1,1,nk,'scm:totcp')
    call getmem(rhcf,1,ncol,1,1,1,nk,'scm:rhcf')
    call getmem(rh0p,1,ncol,1,1,'scm:rh0p')
    call getmem(mc2mo%tten,1,ncol,1,1,1,nk,'scm:ctten')
    call getmem(mc2mo%qxten,1,ncol,1,1,1,nk,1,nqx,'scm:cqxten')
    call getmem(mc2mo%rainnc,1,ncol,1,1,'scm:crainnc')
    call getmem(mc2mo%lsrain,1,ncol,1,1,'scm:clsrain')
    call getmem(mc2mo%snownc,1,ncol,1,1,'scm:csnownc')
    call getmem(mc2mo%grplnc,1,ncol,1,1,'scm:cgrplnc')
    call getmem(mc2mo%hailnc,1,ncol,1,1,'scm:chailnc')
    call getmem(mc2mo%trrate,1,ncol,1,1,'scm:ctrrate')
    call getmem(mc2mo%rainls,1,ncol,1,1,1,nk,'scm:crainls')
    call getmem(mc2mo%remrat,1,ncol,1,1,1,nk,'scm:cremrat')
    call getmem(mc2mo%rembc,1,ncol,1,1,1,nk,'scm:crembc')
    if ( icldfrac == 8 ) then
      ! prognostic cloud fraction: no cloud at the start, no large scale
      ! advection (as the condensate)
      call getmem(mo2mc%adetr,1,ncol,1,1,1,nk,'scm:madetr')
      call getmem(mo2mc%mfcon,1,ncol,1,1,1,nk,'scm:mmfcon')
      call getmem(mo2mc%cfero,1,ncol,1,1,'scm:mcfero')
      call getmem(mo2mc%cfp,1,ncol,1,1,1,nk,'scm:mcfp')
      call getmem(mc2mo%cfpten,1,ncol,1,1,1,nk,'scm:ccfpten')
      allocate(cfpc(ncol,nk))
      cfpc(:,:) = d_zero
    end if
    do j = 1, ncol
      mo2mc%xlat(j,1) = col_lat(j)
      mo2mc%psb(j,1) = col_ps(j)
      mo2mc%ldmsk(j,1) = col_land(j)
      rh0p(j,1) = merge(rh0land,rh0oce,col_land(j) == 1)
      do k = 1, nk
        mo2mc%phs(j,1,k) = pa(j,k)
        mo2mc%delz(j,1,k) = zf(j,k) - zf(j,k+1)
      end do
      do k = 1, nk + 1
        mo2mc%pfs(j,1,k) = pf(j,k)
      end do
    end do
    select case ( imicro )
      case ( 2 )
        call init_nogtom(mo2mc%ldmsk)
      case ( 3 )
        call init_wsm5
      case ( 4 )
        call init_wsm7
      case ( 5 )
        call init_wdm7
    end select
  end subroutine init_micro

  ! Cloud fraction and NoTo on the current state. Parallel split: the
  ! cumulus tendencies are its input tendencies (as in the model);
  ! sequential split (lseq): they are already in the state, only the
  ! cumulus condensate (qdetr) is
  ! passed.
  subroutine micro_step(lseq)
    implicit none
    logical, intent(in) :: lseq
    real(rkx) :: fsup
    do j = 1, ncol
      do k = 1, nk
        mo2mc%t(j,1,k) = t(j,k)
        mo2mc%rho(j,1,k) = pa(j,k)/(rgas*t(j,k))
        mo2mc%pverv(j,1,k) = omls(j,k)
        mo2mc%heatrt(j,1,k) = hrad(j,k)
        mo2mc%qdetr(j,1,k) = cu_qdetr(j,1,k)*dt
        ! liquid part from the updraft of Tiedtke, Kain-Fritsch and
        ! Grell, as mod_cu_interface
        if ( icumulus == 5 .or. icumulus == 6 .or. icumulus == 2 ) then
          mo2mc%qdetrl(j,1,k) = cu_qdetrl(j,1,k)*dt
        else
          mo2mc%qdetrl(j,1,k) = -d_one
        end if
        if ( icldfrac == 8 ) then
          ! cover detrained over the step and net convective mass flux,
          ! as mod_cu_interface
          mo2mc%adetr(j,1,k) = d_zero
          mo2mc%mfcon(j,1,k) = d_zero
          mo2mc%cfero(j,1) = d_one
          if ( icumulus == 5 ) then
            mo2mc%adetr(j,1,k) = cu_adetr(j,1,k)*dt
            mo2mc%mfcon(j,1,k) = cu_mfcon(j,1,k)
            mo2mc%cfero(j,1) = cu_cfero(j,1)
          else if ( icumulus == 6 ) then
            mo2mc%adetr(j,1,k) = cu_adetr(j,1,k)*dt
          else if ( icumulus == 4 .or. icumulus == 2 ) then
            mo2mc%adetr(j,1,k) = cu_qdetr(j,1,k)*dt/1.0e-3_rkx
          end if
          mo2mc%cfp(j,1,k) = cfpc(j,k)
        end if
        mo2mc%qxx(j,1,k,iqv) = q(j,k)
        do n = iqc, nqx
          mo2mc%qxx(j,1,k,n) = qcnd(j,k,n)
        end do
        mo2mc%qs(j,1,k) = pfwsat(t(j,k),pa(j,k))
        mo2mc%rh(j,1,k) = min(max(q(j,k)/mo2mc%qs(j,1,k),d_zero),d_one)
        if ( lcfsupsat .and. t(j,k) < tzero-38.0_rkx ) then
          fsup = min(2.583_rkx-t(j,k)/207.8_rkx, &
            pfwsatl(t(j,k),pa(j,k))/mo2mc%qs(j,1,k))
          fsup = max(fsup,d_one)
          rhcf(j,1,k) = min(max(q(j,k)/(fsup*mo2mc%qs(j,1,k)), &
            d_zero),d_one)
        else
          rhcf(j,1,k) = mo2mc%rh(j,1,k)
        end if
        qvp(j,1,k) = q(j,k)
        ! cloud water + ice, as cldfrac in mod_micro_interface
        totcp(j,1,k) = &
          merge(qcnd(j,k,iqc),d_zero,qcnd(j,k,iqc) >= 2.0e-7_rkx) + &
          merge(qcnd(j,k,iqi),d_zero,qcnd(j,k,iqi) >= 2.0e-7_rkx)
        ! Tiedtke and Grell with NoTo: the detrained condensate goes to
        ! the microphysics through qdetr; otherwise as tendencies
        ! (Kain-Fritsch zeroes its own with NoTo)
        if ( (icumulus == 5 .or. icumulus == 2) .and. imicro == 2 ) then
          cu_qten(j,1,k,iqc) = d_zero
          cu_qten(j,1,k,iqi) = d_zero
        end if
        mc2mo%tten(j,1,k) = cu_tten(j,1,k)
        do n = 1, nqx
          mc2mo%qxten(j,1,k,n) = cu_qten(j,1,k,n)
        end do
        if ( lseq ) then
          mc2mo%tten(j,1,k) = d_zero
          mc2mo%qxten(j,1,k,iqv) = d_zero
        end if
      end do
      mc2mo%rainnc(j,1) = d_zero
      mc2mo%lsrain(j,1) = d_zero
      mc2mo%snownc(j,1) = d_zero
      mc2mo%grplnc(j,1) = d_zero
      mc2mo%hailnc(j,1) = d_zero
      mc2mo%trrate(j,1) = d_zero
    end do
    ! critical relative humidity of the cloud fraction, NoTo and UW
    call sundqvist_rhcrit(mo2mc%t,rh0p,mo2mc%rhcrit)
    select case ( icldfrac )
      case (0)
        call sundqvist_cldfrac(mo2mc%phs,qvp,rhcf,mo2mc%rhcrit, &
          mo2mc%cldf)
      case (1)
        call xuran_cldfrac(totcp,mo2mc%qs,rhcf,mo2mc%cldf)
      case (8)
        mo2mc%cldf(:,1,:) = min(max(cfpc(:,:),d_zero),d_one)
      case default
        call scm_error('cloud_fraction must be sundqvist, xu-randall '// &
          'or prognostic')
    end select
    select case ( imicro )
      case ( 2 )
        call nogtom(mo2mc,mc2mo)
        if ( icldfrac == 8 ) then
          ! prognostic cover at the end of the step
          cfpc(:,:) = min(max(cfpc(:,:) + dt*mc2mo%cfpten(:,1,:), &
                      d_zero),d_one)
        end if
      case ( 3 )
        call wsm5(mo2mc,mc2mo)
      case ( 4 )
        call wsm7(mo2mc,mc2mo)
      case ( 5 )
        call wdm7(mo2mc,mc2mo)
    end select
    do j = 1, ncol
      do k = 1, nk
        cfr(j,k) = mo2mc%cldf(j,1,k)
        if ( lseq ) then
          mtt(j,k) = mc2mo%tten(j,1,k)
          mqt(j,k) = mc2mo%qxten(j,1,k,iqv)
        else
          mtt(j,k) = mc2mo%tten(j,1,k) - cu_tten(j,1,k)
          mqt(j,k) = mc2mo%qxten(j,1,k,iqv) - cu_qten(j,1,k,iqv)
        end if
        ! the condensate tendencies of the cumulus are in those of the
        ! microphysics (mc2mo%qxten), which advance qcnd
      end do
    end do
  end subroutine micro_step

  ! A 1 x n grid: every index range of the model domain is 1:n x 1:1
  subroutine set_grid(n)
    implicit none
    integer(ik4), intent(in) :: n
    jci1 = 1 ; jci2 = n ; ici1 = 1 ; ici2 = 1
    jce1 = 1 ; jce2 = n ; ice1 = 1 ; ice2 = 1
    jdi1 = 1 ; jdi2 = n ; idi1 = 1 ; idi2 = 1
    jci1ga = 1 ; jci2ga = n ; ici1ga = 1 ; ici2ga = 1
    jce1ga = 1 ; jce2ga = n ; ice1ga = 1 ; ice2ga = 1
    jce1gb = 1 ; jce2gb = n ; ice1gb = 1 ; ice2gb = 1
  end subroutine set_grid

  ! Boundary layer input derived from the state: potential temperature,
  ! surface air density, ground temperature (same potential temperature
  ! as the lowest level) and the surface drag from a neutral log law
  ! friction velocity (or ustarfix).
  subroutine update_derived
    implicit none
    real(rkx) :: ps, tv, wspd
    do j = 1, ncol
      m2p%tatm(j,1,:) = t(j,:)
      m2p%heatrt(j,1,:) = hrad(j,:)
      if ( lnoto ) m2p%fcc(j,1,:) = mo2mc%cldf(j,1,:)
      if ( lnoto ) m2p%rhcrit(j,1,:) = mo2mc%rhcrit(j,1,:)
      m2p%qxatm(j,1,:,iqv) = q(j,:)
      m2p%qxatm(j,1,:,iqc) = qcnd(j,:,iqc)
      m2p%qxatm(j,1,:,iqi) = qcnd(j,:,iqi)
      m2p%uxatm(j,1,:) = u(j,:)
      m2p%vxatm(j,1,:) = v(j,:)
      do k = 1, nk
        m2p%thatm(j,1,k) = t(j,k)*(p00/pa(j,k))**rovcp
      end do
      ps = pf(j,nk+1)
      tv = t(j,nk)*(d_one+ep1*q(j,nk)/(d_one+q(j,nk)))
      m2p%rhox2d(j,1) = ps/(rgas*tv)
      m2p%tg(j,1) = m2p%thatm(j,1,nk)*(ps/p00)**rovcp
      wspd = max(sqrt(u(j,nk)**2+v(j,nk)**2),0.1_rkx)
      zl = max(za(j,nk),d_two*col_z0(j))
      ws = vonkar*wspd/log(zl/col_z0(j))
      if ( ustarfix > d_zero ) ws = ustarfix
      ustar(j) = ws
      m2p%uvdrag(j,1) = m2p%rhox2d(j,1)*ws*ws/wspd
      ! neutral log law 10 m wind and lowest level humidity (the ocean
      ! scheme replaces them on the ocean columns)
      zl = log(10.0_rkx/col_z0(j))/log(max(za(j,nk),d_two*col_z0(j)) / &
               col_z0(j))
      m2p%u10m(j,1) = u(j,nk)*zl
      m2p%v10m(j,1) = v(j,nk)*zl
      m2p%q2m(j,1) = q(j,nk)
    end do
  end subroutine update_derived

  subroutine allocate_fields
    implicit none
    call getmem(m2c%pas,1,ncol,1,1,1,nk,'scm:pas')
    call getmem(m2c%pasf,1,ncol,1,1,1,nk+1,'scm:pasf')
    call getmem(m2c%zas,1,ncol,1,1,1,nk,'scm:zas')
    call getmem(m2c%zfs,1,ncol,1,1,1,nk+1,'scm:zfs')
    call getmem(m2c%dzq,1,ncol,1,1,1,nk,'scm:dzq')
    call getmem(m2c%rhoas,1,ncol,1,1,1,nk,'scm:rhoas')
    call getmem(m2c%wpas,1,ncol,1,1,1,nk,'scm:wpas')
    call getmem(m2c%tas,1,ncol,1,1,1,nk,'scm:tas')
    call getmem(m2c%uas,1,ncol,1,1,1,nk,'scm:uas')
    call getmem(m2c%vas,1,ncol,1,1,1,nk,'scm:vas')
    call getmem(m2c%qxas,1,ncol,1,1,1,nk,1,nqx,'scm:qxas')
    call getmem(m2c%tten,1,ncol,1,1,1,nk,'scm:ctten')
    call getmem(m2c%heatrt,1,ncol,1,1,1,nk,'scm:cheatrt')
    call getmem(m2c%tdyn,1,ncol,1,1,1,nk,'scm:ctdyn')
    call getmem(m2c%qdyn,1,ncol,1,1,1,nk,'scm:cqdyn')
    call getmem(m2c%tpbl,1,ncol,1,1,1,nk,'scm:ctpbl')
    call getmem(m2c%qpbl,1,ncol,1,1,1,nk,'scm:cqpbl')
    call getmem(m2c%uten,1,ncol,1,1,1,nk,'scm:cuten')
    call getmem(m2c%vten,1,ncol,1,1,1,nk,'scm:cvten')
    call getmem(m2c%qxten,1,ncol,1,1,1,nk,1,nqx,'scm:cqxten')
    call getmem(m2c%qfx,1,ncol,1,1,'scm:cqfx')
    call getmem(m2c%hfx,1,ncol,1,1,'scm:chfx')
    call getmem(m2c%zpbl,1,ncol,1,1,'scm:czpbl')
    call getmem(m2c%ustar,1,ncol,1,1,'scm:ustar')
    call getmem(m2c%psb,1,ncol,1,1,'scm:psb')
    call getmem(m2c%ldmsk,1,ncol,1,1,'scm:cldmsk')
    call getmem(m2c%psf,1,ncol,1,1,'scm:psf')
    call getmem(m2c%ht,1,ncol,1,1,'scm:cht')
    m2c%qxas(:,:,:,:) = d_zero
    m2c%uten(:,:,:) = d_zero
    m2c%vten(:,:,:) = d_zero
    call getmem(m2p%za,1,ncol,1,1,1,nk,'scm:za')
    call getmem(m2p%heatrt,1,ncol,1,1,1,nk,'scm:pheatrt')
    m2p%heatrt(:,:,:) = d_zero
    ! large scale cloud fraction of the model (cldfrac)
    call getmem(m2p%fcc,1,ncol,1,1,1,nk,'scm:pfcc')
    m2p%fcc(:,:,:) = d_zero
    ! critical relative humidity of the model (cldfrac)
    call getmem(m2p%rhcrit,1,ncol,1,1,1,nk,'scm:prhcrit')
    m2p%rhcrit(:,:,:) = d_one
    call getmem(m2p%patm,1,ncol,1,1,1,nk,'scm:patm')
    call getmem(m2p%patmf,1,ncol,1,1,1,nk+1,'scm:patmf')
    call getmem(m2p%tatm,1,ncol,1,1,1,nk,'scm:tatm')
    call getmem(m2p%thatm,1,ncol,1,1,1,nk,'scm:thatm')
    call getmem(m2p%uxatm,1,ncol,1,1,1,nk,'scm:uxatm')
    call getmem(m2p%vxatm,1,ncol,1,1,1,nk,'scm:vxatm')
    call getmem(m2p%qxatm,1,ncol,1,1,1,nk,1,nqx,'scm:qxatm')
    call getmem(m2p%hfx,1,ncol,1,1,'scm:hfx')
    call getmem(m2p%qfx,1,ncol,1,1,'scm:qfx')
    call getmem(m2p%uvdrag,1,ncol,1,1,'scm:uvdrag')
    call getmem(m2p%rhox2d,1,ncol,1,1,'scm:rhox2d')
    call getmem(m2p%tg,1,ncol,1,1,'scm:tg')
    call getmem(m2p%coriol,1,ncol,1,1,'scm:coriol')
    call getmem(m2p%ldmsk,1,ncol,1,1,'scm:ldmsk')
    call getmem(p2m%tten,1,ncol,1,1,1,nk,'scm:tten')
    call getmem(p2m%uten,1,ncol,1,1,1,nk,'scm:uten')
    call getmem(p2m%vten,1,ncol,1,1,1,nk,'scm:vten')
    call getmem(p2m%qxten,1,ncol,1,1,1,nk,1,nqx,'scm:qxten')
    call getmem(p2m%zpbl,1,ncol,1,1,'scm:zpbl')
    call getmem(p2m%kpbl,1,ncol,1,1,'scm:kpbl')
    m2p%qxatm(:,:,:,:) = d_zero
    call getmem(m2p%zq,1,ncol,1,1,1,nk+1,'scm:zq')
    call getmem(m2p%dzq,1,ncol,1,1,1,nk,'scm:pdzq')
    call getmem(m2p%ht,1,ncol,1,1,'scm:ht')
    call getmem(m2p%zo,1,ncol,1,1,'scm:zo')
    call getmem(m2p%u10m,1,ncol,1,1,'scm:u10m')
    call getmem(m2p%v10m,1,ncol,1,1,'scm:v10m')
    call getmem(m2p%q2m,1,ncol,1,1,'scm:q2m')
    call getmem(m2p%psb,1,ncol,1,1,'scm:ppsb')
    m2p%psb(:,:) = d_one
    if ( ipbl == 2 ) then
      call getmem(m2p%tkests,1,ncol,1,1,1,nk+1,'scm:tkests')
      call getmem(p2m%tketen,1,ncol,1,1,1,nk+1,'scm:tketen')
    else if ( ipbl == 4 .or. ipbl == 5 ) then
      ! the scheme keeps its turbulent kinetic energy (atms%tkepbl)
      call getmem(p2m%tkepbl,1,ncol,1,1,1,nk,'scm:tkepbl')
      m2p%tkests => p2m%tkepbl
    end if
  end subroutine allocate_fields

  ! Radiation of the model (radiation_scheme = 'ccm', colmod3, or
  ! 'rrtmg', RRTMG with the tables rrtmg_sw.nc and rrtmg_lw.nc of
  ! rrtmdir, without the standard atmosphere above the top of the column)
  ! on the columns: allocations as allocate_radiation of mod_rad_interface, no
  ! aerosol, the built in ozone profile (iclimao3 = 0), the GHG of the
  ! scenario table for the year of the case, the orbit of that year.
  subroutine init_rad
    implicit none
    integer(ik4) :: iday, ihour
    integer(ik4), dimension(12), parameter :: mlen = &
      [31,28,31,30,31,30,31,31,30,31,30,31]
    ! RRTMG on the levels of the column, without the standard atmosphere
    ! above its top
    rrtm_extend = .false.
    kth = kz
    ktf = kzp1
    iclimao3 = 0
    iclimaaer = -1
    idirect = 0
    itweak = 0
    ifrad = .true.
    ifopt = .false.
    ! Gregorian calendar constants of the orbit (set by the model from
    ! the namelist calendar)
    dayspy = 365.2422_rkx
    vernal_equinox = real((80.50_rk8/dayspy)*365.0_rk8,rkx)
    dpd = 360.0_rkx/dayspy
    half_dayspy = dayspy/2.0_rkx
    sixteenth_dayspy = dayspy/16.0_rkx
    solcon = 1.36822e+03_rk8
    scon = solcon*1000.0_rk8
    nrad = max(nint(dtrad/dt),1)
    nabs = max(nint(dtabem/dt),1)
    read(col_date(1),'(i4,3i2)') iyear, imonth, iday, ihour
    iday0 = iday
    cday0 = real(sum(mlen(1:imonth-1)) + iday,rk8)
    if ( imonth > 2 .and. mod(iyear,4) == 0 .and. &
         (mod(iyear,100) /= 0 .or. mod(iyear,400) == 0) ) then
      cday0 = cday0 + 1.0_rk8
    end if
    cday0 = cday0 + real(ihour,rk8)/24.0_rk8
    call orb_params(iyear,eccen,obliq,mvelp,obliqr,lambm0,mvelpp)
    call set_scenario(scenario,iyear,imonth)
    call getmem(o3prof,jci1,jci2,ici1,ici2,1,kzp1,'scm:o3prof')
    call allocate_mod_rad_aerosol
    call allocate_mod_rad_o3blk
    call allocate_mod_rad_outrad
    if ( irrtm == 1 .or. lradcmp .or. lradsfc ) then
      call allocate_mod_rad_rrtmg
      call rrtmg_sw_ini(real(cpd,rk8),trim(rrtmdir)//'/rrtmg_sw.nc')
      call rrtmg_lw_ini(real(cpd,rk8),trim(rrtmdir)//'/rrtmg_lw.nc')
      syncro_radfor => rcm_syncro(rcmtimer,1.0e9_rkx)
    end if
    if ( irrtm /= 1 .or. lradcmp .or. lradsfc ) then
      call allocate_mod_rad_colmod3
      call getmem(gasabsnxt,jci1,jci2,ici1,ici2,1,kz,1,4,'scm:gasabsnxt')
      call getmem(gasabstot,jci1,jci2,ici1,ici2,1,kzp1,1,kzp1, &
                  'scm:gasabstot')
      call getmem(gasemstot,jci1,jci2,ici1,ici2,1,kzp1,'scm:gasemstot')
      call getmem(absemin,jci1,jci2,ici1,ici2,1,10*kz+3,'scm:absemin')
    end if
    call getmem(m2r%tatms,1,ncol,1,1,1,nk,'scm:rt')
    call getmem(m2r%qxatms,1,ncol,1,1,1,nk,1,nqx,'scm:rqx')
    call getmem(m2r%rhatms,1,ncol,1,1,1,nk,'scm:rrh')
    call getmem(m2r%rhoatms,1,ncol,1,1,1,nk,'scm:rrho')
    call getmem(m2r%phatms,1,ncol,1,1,1,nk,'scm:rph')
    call getmem(m2r%pfatms,1,ncol,1,1,1,nk+1,'scm:rpf')
    call getmem(m2r%deltaz,1,ncol,1,1,1,nk,'scm:rdz')
    call getmem(m2r%cldfrc,1,ncol,1,1,1,nk,'scm:rcld')
    call getmem(m2r%cldlwc,1,ncol,1,1,1,nk,'scm:rlwc')
    call getmem(m2r%psatms,1,ncol,1,1,'scm:rps')
    call getmem(m2r%tg,1,ncol,1,1,'scm:rtg')
    call getmem(m2r%xlat,1,ncol,1,1,'scm:rlat')
    call getmem(m2r%xlon,1,ncol,1,1,'scm:rlon')
    call getmem(m2r%ptrop,1,ncol,1,1,'scm:rptrop')
    call getmem(m2r%coszrs,1,ncol,1,1,'scm:rcosz')
    call getmem(m2r%albvs,1,ncol,1,1,'scm:ralbvs')
    call getmem(m2r%albvl,1,ncol,1,1,'scm:ralbvl')
    call getmem(m2r%aldirs,1,ncol,1,1,'scm:raldirs')
    call getmem(m2r%aldifs,1,ncol,1,1,'scm:raldifs')
    call getmem(m2r%aldirl,1,ncol,1,1,'scm:raldirl')
    call getmem(m2r%aldifl,1,ncol,1,1,'scm:raldifl')
    call getmem(m2r%emiss,1,ncol,1,1,'scm:remiss')
    call getmem(m2r%ldmsk,1,ncol,1,1,'scm:rldmsk')
    call getmem(r2m%heatrt,1,ncol,1,1,1,nk,'scm:rheat')
    call getmem(r2m%totcf,1,ncol,1,1,'scm:rtotcf')
    call getmem(r2m%solis,1,ncol,1,1,'scm:rsolis')
    call getmem(r2m%fsw,1,ncol,1,1,'scm:rfsw')
    call getmem(r2m%flw,1,ncol,1,1,'scm:rflw')
    call getmem(r2m%flwd,1,ncol,1,1,'scm:rflwd')
    call getmem(r2m%sabveg,1,ncol,1,1,'scm:rsabveg')
    call getmem(r2m%solvs,1,ncol,1,1,'scm:rsolvs')
    call getmem(r2m%solvsd,1,ncol,1,1,'scm:rsolvsd')
    call getmem(r2m%solvl,1,ncol,1,1,'scm:rsolvl')
    call getmem(r2m%solvld,1,ncol,1,1,'scm:rsolvld')
    call getmem(r2m%sinc,1,ncol,1,1,'scm:rsinc')
    do j = 1, ncol
      m2r%xlat(j,1) = col_lat(j)
      m2r%xlon(j,1) = col_lon(j)
      m2r%ldmsk(j,1) = col_land(j)
      m2r%ptrop(j,1) = 10000.0_rkx
      m2r%psatms(j,1) = pf(j,nk+1)
      do k = 1, nk
        m2r%phatms(j,1,k) = pa(j,k)
        m2r%deltaz(j,1,k) = zf(j,k) - zf(j,k+1)
      end do
      do k = 1, nk + 1
        m2r%pfatms(j,1,k) = pf(j,k)
      end do
    end do
    m2r%qxatms(:,:,:,:) = d_zero
    call o3data(m2r)
  end subroutine init_rad

  ! Cloud fraction and in cloud water for the radiation, as cucloud and
  ! cldfrac of the model (icup > 1): the convective cloud
  ! of the cumulus scheme (at most clfrcv) overlapped with the large
  ! scale cloud of the microphysics, the in-cloud water times cldinhom.
  ! With the single moment schemes (imicro > 2) the in-cloud water of the
  ! large scale cover is at least clwfromt times the liquid fraction of
! the mixed phase ramp, as cldfrac of the model.
  subroutine rad_clouds
    implicit none
    real(rkx) :: cuf, cwc, fls, totc, w2, wl
    do j = 1, ncol
      do k = 1, nk
        cuf = min(cu_cldfrc(j,1,k),clfrcv)
        cwc = cu_cldlwc(j,1,k)
        if ( cwc <= d_zero ) cwc = clwfromt(t(j,k))
        fls = d_zero
        totc = d_zero
        if ( lnoto ) then
          fls = min(max(mo2mc%cldf(j,1,k),d_zero),d_one)
          totc = merge(qcnd(j,k,iqc),d_zero,qcnd(j,k,iqc) >= 2.0e-7_rkx) + &
                 merge(qcnd(j,k,iqi),d_zero,qcnd(j,k,iqi) >= 2.0e-7_rkx)
          totc = totc*1000.0_rkx*pa(j,k)/(rgas*t(j,k))
          if ( imicro > 2 .and. fls > lowcld ) then
            wl = ((max(rtice,min(rtwat,t(j,k)))-rtice)*rtwat_rtice_r)**2
            totc = max(totc,fls*wl*clwfromt(t(j,k)))
          end if
        end if
        if ( cuf > lowcld ) then
          if ( fls > lowcld ) then
            cfrad(j,k) = max(fls,cuf)
            w2 = fls/cfrad(j,k)
            lwcrad(j,k) = w2*totc/fls + (d_one-w2)*cwc
          else
            cfrad(j,k) = cuf
            lwcrad(j,k) = cwc
          end if
        else if ( fls > lowcld ) then
          cfrad(j,k) = fls
          lwcrad(j,k) = totc/fls
        else
          cfrad(j,k) = d_zero
          lwcrad(j,k) = d_zero
        end if
        lwcrad(j,k) = lwcrad(j,k) * cldinhom
      end do
    end do
  end subroutine rad_clouds

  ! One call of the radiation on the current state: sun position for
  ! the time of the step, surface albedo (ocean: the model formula with
  ! iwhitecap = 0; land: albland) and emissivity, ground temperature of
  ! the surface (SST over the ocean).
  subroutine rad_step
    implicit none
    real(rk8) :: cday
    real(rkx) :: cz, alb
    logical :: labsem
    cday = cday0 + real(time,rk8)/86400.0_rk8
    call orb_decl(real(int(cday),rk8),eccen,mvelpp,lambm0,obliqr, &
      declin,eccf)
    do j = 1, ncol
      cz = real(orb_cosz(cday,real(col_lat(j),rk8),real(col_lon(j),rk8), &
        declin),rkx)
      cz = min(max(cz,d_zero),d_one)
      m2r%coszrs(j,1) = cz
      if ( col_land(j) == 1 ) then
        m2r%aldirs(j,1) = albland
        m2r%aldifs(j,1) = albland
        m2r%emiss(j,1) = 0.96_rkx
      else
        alb = 0.05_rkx/(cz+0.15_rkx)
        m2r%aldirs(j,1) = alb
        m2r%aldifs(j,1) = 0.08_rkx
        m2r%emiss(j,1) = 0.98_rkx
      end if
      m2r%aldirl(j,1) = m2r%aldirs(j,1)
      m2r%aldifl(j,1) = m2r%aldifs(j,1)
      m2r%albvs(j,1) = m2r%aldirs(j,1)
      m2r%albvl(j,1) = m2r%aldirl(j,1)
      m2r%tg(j,1) = m2p%tg(j,1)
      do k = 1, nk
        m2r%tatms(j,1,k) = t(j,k)
        m2r%qxatms(j,1,k,iqv) = q(j,k)
        m2r%qxatms(j,1,k,iqc) = qcnd(j,k,iqc)
        m2r%qxatms(j,1,k,iqi) = qcnd(j,k,iqi)
        m2r%rhatms(j,1,k) = min(max(q(j,k)/pfwsat(t(j,k),pa(j,k)), &
          d_zero),d_one)
        m2r%rhoatms(j,1,k) = pa(j,k)/(rgas*t(j,k))
        m2r%cldfrc(j,1,k) = cfrad(j,k)
        m2r%cldlwc(j,1,k) = lwcrad(j,k)
      end do
    end do
    labsem = mod(istep-1,nabs) == 0
    if ( irrtm == 1 ) then
      call rrtmg_driver(iyear,imonth,iday0,.false.,m2r,r2m)
    else
      call colmod3(iyear,imonth,.false.,labsem,m2r,r2m)
    end if
    do j = 1, ncol
      do k = 1, nk
        hrad(j,k) = r2m%heatrt(j,1,k)
      end do
      if ( col_ocn(j) ) then
        ocnsw_now(j) = r2m%fsw(j,1)
        ocnlw_now(j) = r2m%flw(j,1)
      end if
      ! TOA fluxes: incoming minus net (clear sky) short wave, long wave
      rsut(j) = real(curflx(j,8),rkx)
      rlut(j) = real(curflx(j,9),rkx)
      rsutcs(j) = real(curflx(j,7)-curflx(j,3),rkx)
      rlutcs(j) = real(curflx(j,5),rkx)
      ! surface downward long wave and short wave
      rlds(j) = r2m%flwd(j,1)
      rsds(j) = r2m%sinc(j,1)
    end do
    if ( lradcmp ) then
      call rad_compare
      stop
    end if
  end subroutine rad_step

  ! Top of atmosphere cloud radiative effects of CCM and RRTMG for single
  ! cloud layers in the atmosphere of the columns at the first radiation
  ! step (sun at cos(zenith) 0.5): a liquid layer near 900 hPa and an ice
  ! layer near 250 hPa, cloud fraction 1 and 0.3, in cloud water paths
  ! from 0 (no cloud) to 200 g/m2, through the common cloud input of the
  ! schemes.
  subroutine rad_compare
    implicit none
    real(rkx), dimension(8), parameter :: wps = [0.0_rkx, 2.0_rkx, &
      5.0_rkx, 10.0_rkx, 20.0_rkx, 50.0_rkx, 100.0_rkx, 200.0_rkx]
    real(rkx), dimension(2), parameter :: pcl = [90000.0_rkx, 25000.0_rkx]
    real(rkx), dimension(2), parameter :: fcl = [1.0_rkx, 0.3_rkx]
    character(len=6), dimension(2), parameter :: phase = &
      ['liquid', 'ice   ']
    real(rkx), dimension(2,2,ncol) :: cre
    integer(ik4) :: iu2, iph, ifr, iw, kl, isch
    logical :: first
    first = .true.
    open(newunit=iu2,file=radcmpfile,status='replace',action='write')
    write(iu2,'(a)') '# TOA cloud radiative effects (W/m2) of one cloud '// &
      'layer, CCM and RRTMG, cos(zenith) 0.5'
    write(iu2,'(a)') '# column phase p(hPa) T(K) cf wp(g/m2) '// &
      'LW_ccm LW_rrtmg SW_ccm SW_rrtmg'
    do iph = 1, 2
      do ifr = 1, 2
        do iw = 1, size(wps)
          do j = 1, ncol
            m2r%coszrs(j,1) = 0.5_rkx
            do k = 1, nk
              m2r%cldfrc(j,1,k) = d_zero
              m2r%cldlwc(j,1,k) = d_zero
              m2r%qxatms(j,1,k,iqc) = d_zero
              m2r%qxatms(j,1,k,iqi) = d_zero
            end do
            kl = minloc(abs(pa(j,:)-pcl(iph)),1)
            m2r%cldfrc(j,1,kl) = fcl(ifr)
            m2r%cldlwc(j,1,kl) = wps(iw)/m2r%deltaz(j,1,kl)
            ! the phase of the cloud from the grid mean condensate ratio
            if ( iph == 1 ) then
              m2r%qxatms(j,1,kl,iqc) = 1.0e-4_rkx
            else
              m2r%qxatms(j,1,kl,iqi) = 1.0e-4_rkx
            end if
          end do
          do isch = 1, 2
            if ( isch == 1 ) then
              call colmod3(iyear,imonth,.false.,first,m2r,r2m)
              first = .false.
            else
              call rrtmg_driver(iyear,imonth,iday0,.false.,m2r,r2m)
            end if
            do j = 1, ncol
              ! clear minus all sky outgoing long wave and short wave
              cre(isch,1,j) = real(curflx(j,5)-curflx(j,9),rkx)
              cre(isch,2,j) = real(curflx(j,7)-curflx(j,3)-curflx(j,8),rkx)
            end do
          end do
          do j = 1, ncol
            kl = minloc(abs(pa(j,:)-pcl(iph)),1)
            write(iu2,'(a12,1x,a6,f8.1,f7.1,f5.2,f7.1,4f9.2)') &
              trim(col_name(j)), phase(iph), pa(j,kl)*0.01_rkx, &
              t(j,kl), fcl(ifr), wps(iw), cre(1,1,j), cre(2,1,j), &
              cre(1,2,j), cre(2,2,j)
          end do
        end do
      end do
    end do
    close(iu2)
    print *, 'radiation comparison written to ', trim(radcmpfile)
  end subroutine rad_compare

  ! Clear sky surface radiation of CCM and RRTMG on the columns as read
  ! (no cloud, no aerosol). Each column has its own date: the schemes run
  ! once per column, with the sun position and the earth sun distance of
  ! its date and hour, and the output of that column is kept. Ground
  ! temperature, albedo (all bands) and emissivity per column from
  ! sfcfile (name tg(K) albedo emissivity, one line per column, in the
  ! order of infile). Output per column: cos(zenith), then for CCM and
  ! RRTMG the surface downward and upward long wave and short wave and
  ! the top of atmosphere outgoing long wave (W/m2).
  subroutine rad_surface
    implicit none
    integer(ik4), dimension(12), parameter :: mlen = &
      [31,28,31,30,31,30,31,31,30,31,30,31]
    real(rkx), dimension(ncol) :: sfc_tg, sfc_alb, sfc_emis, cosz
    real(rkx), dimension(5,2,ncol) :: flx
    character(len=64) :: sname
    real(rk8) :: cday
    integer(ik4) :: iu2, jc, isch, iy, im, id, ih
    logical :: first
    open(newunit=iu2,file=sfcfile,status='old',action='read',iostat=ios)
    if ( ios /= 0 ) call scm_error('cannot open '//trim(sfcfile))
    do jc = 1, ncol
      do
        read(iu2,'(a)') line
        if ( line(1:1) /= '#' ) exit
      end do
      read(line,*) sname, sfc_tg(jc), sfc_alb(jc), sfc_emis(jc)
      if ( trim(sname) /= trim(col_name(jc)) ) then
        call scm_error('sfcfile column '//trim(sname)//' is not '// &
          trim(col_name(jc)))
      end if
    end do
    close(iu2)
    do j = 1, ncol
      m2r%tg(j,1) = sfc_tg(j)
      m2r%aldirs(j,1) = sfc_alb(j)
      m2r%aldifs(j,1) = sfc_alb(j)
      m2r%aldirl(j,1) = sfc_alb(j)
      m2r%aldifl(j,1) = sfc_alb(j)
      m2r%albvs(j,1) = sfc_alb(j)
      m2r%albvl(j,1) = sfc_alb(j)
      m2r%emiss(j,1) = sfc_emis(j)
      do k = 1, nk
        m2r%tatms(j,1,k) = t(j,k)
        m2r%qxatms(j,1,k,iqv) = q(j,k)
        m2r%qxatms(j,1,k,iqc) = d_zero
        m2r%qxatms(j,1,k,iqi) = d_zero
        m2r%rhatms(j,1,k) = min(max(q(j,k)/pfwsat(t(j,k),pa(j,k)), &
          d_zero),d_one)
        m2r%rhoatms(j,1,k) = pa(j,k)/(rgas*t(j,k))
        m2r%cldfrc(j,1,k) = d_zero
        m2r%cldlwc(j,1,k) = d_zero
      end do
    end do
    first = .true.
    do jc = 1, ncol
      read(col_date(jc),'(i4,3i2)') iy, im, id, ih
      cday = real(sum(mlen(1:im-1)) + id,rk8)
      if ( im > 2 .and. mod(iy,4) == 0 .and. &
           (mod(iy,100) /= 0 .or. mod(iy,400) == 0) ) then
        cday = cday + 1.0_rk8
      end if
      cday = cday + real(ih,rk8)/24.0_rk8
      call orb_decl(real(int(cday),rk8),eccen,mvelpp,lambm0,obliqr, &
        declin,eccf)
      do j = 1, ncol
        m2r%coszrs(j,1) = min(max(real(orb_cosz(cday, &
          real(col_lat(j),rk8),real(col_lon(j),rk8),declin),rkx), &
          d_zero),d_one)
      end do
      cosz(jc) = m2r%coszrs(jc,1)
      do isch = 1, 2
        if ( isch == 1 ) then
          call colmod3(iy,im,.false.,first,m2r,r2m)
          first = .false.
        else
          call rrtmg_driver(iy,im,id,.false.,m2r,r2m)
        end if
        flx(1,isch,jc) = r2m%flwd(jc,1)
        flx(2,isch,jc) = r2m%flwd(jc,1) + r2m%flw(jc,1)
        flx(3,isch,jc) = r2m%sinc(jc,1)
        flx(4,isch,jc) = r2m%sinc(jc,1) - r2m%fsw(jc,1)
        flx(5,isch,jc) = real(curflx(jc,9),rkx)
      end do
    end do
    open(newunit=iu2,file=radsfcfile,status='replace',action='write')
    write(iu2,'(a)') '# clear sky surface radiation (W/m2) of CCM and '// &
      'RRTMG on the columns of '//trim(infile)
    write(iu2,'(a)') '# column date cosz tg alb emis  CCM: lwdn lwup '// &
      'swdn swup olr  RRTMG: lwdn lwup swdn swup olr'
    do j = 1, ncol
      write(iu2,'(a,1x,a10,f7.4,f8.2,2f6.3,10f9.2)') trim(col_name(j)), &
        col_date(j), cosz(j), sfc_tg(j), sfc_alb(j), sfc_emis(j), &
        flx(:,1,j), flx(:,2,j)
    end do
    close(iu2)
    print *, 'surface radiation written to ', trim(radsfcfile)
  end subroutine rad_surface

#include <clwfromt.inc>

#include <saturation.inc>

end program scm_coupled

! The library calls myabort (Main/abort.F90) on fatal errors.
subroutine myabort
  implicit none
  stop 2
end subroutine myabort
