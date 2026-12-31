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

module mod_lm_interface
!
! Link surface and atmospheric models
!
  use mod_dynparam, only : ice1, ice1ga, ice2, ice2ga, ici1, ici2, ifatm, &
    iflak, ifshf, ifsrf, ifsts, ifsub, jce1, jce1ga, jce2, jce2ga, jci1, &
    jci2, kz, myid, ndpmax, nnsg, ntr, num_soil_layers
  use mod_runparams, only : alarm_out_atm, alarm_out_srf, dtsrf, ichem, &
    idcsst, iocncpl, ipptls, iqv, irceideal, iseaice, islab_ocean, iwavcpl, &
    lakemod, rcmtimer, rhmax, rhmin, rnsrf_for_day, rnsrf_for_lakfrq, &
    rnsrf_for_srffrq, rnsrf_for_subfrq, syncro_cpl, syncro_srf, xslabtime
  use mod_memutil, only : assignpnt, getmem
  use mod_regcm_types, only : exp_data, ik4, imp_data, lm_exchange, lm_state, &
    rk8, rkx
  use mod_outvars, only : atm_mrso_out, atm_smw_out, atm_snw_out, &
    atm_tgb_out, atm_tsoil_out, lak_aldifs_out, lak_aldirs_out, lak_evp_out, &
    lak_fld_out, lak_flw_out, lak_fsw_out, lak_ice_out, lak_scv_out, &
    lak_sena_out, lak_sina_out, lak_tg_out, lak_tlake_out, lak_tpr_out, &
    shf_pcpavg_out, shf_pcpmax_out, shf_pcprcv_out, shf_t2m_out, &
    shf_twetb_out, srf_aldifs_out, srf_aldirs_out, srf_evp_out, &
    srf_evpot_out, srf_fld_out, srf_flw_out, srf_fsw_out, srf_grau_out, &
    srf_hail_out, srf_hfso_out, srf_htindx_out, srf_lena_out, srf_mrsos_out, &
    srf_snd_out, srf_snc_out, srf_mrso_out, srf_mrfso_out, srf_mrfsos_out, &
    srf_mrsfl_out, &
    srf_mslp_out, srf_pcpmax_out, srf_prcv_out, srf_q2m_out, srf_rh2m_out, &
    srf_rhoa_out, srf_scv_out, srf_seaice_out, srf_sena_out, srf_sina_out, &
    srf_smw_out, srf_snow_out, srf_snowmelt_out, srf_srunoff_out, &
    srf_sund_out, srf_t2m_out, srf_taux_out, srf_tauy_out, srf_tg_out, &
    srf_tlef_out, srf_totcf_out, srf_tpr_out, srf_trunoff_out, srf_tsoil_out, &
    srf_twetb_out, srf_u10m_out, srf_ustar_out, srf_uvdrag_out, srf_v10m_out, &
    srf_zo_out, srf_zpbl_out, sts_pcpavg_out, sts_pcpmax_out, sts_psavg_out, &
    sts_psmin_out, sts_srunoff_out, sts_sund_out, sts_t2avg_out, &
    sts_t2max_out, sts_t2min_out, sts_tgmax_out, sts_tgmin_out, &
    sts_trunoff_out, sts_w10max_out, sts_wsgsmax_out, sub_evp_out, &
    sub_ps_out, sub_q2m_out, sub_scv_out, sub_sena_out, sub_smw_out, &
    sub_srunoff_out, sub_t2m_out, sub_tg_out, sub_tlef_out, sub_trunoff_out, &
    sub_u10m_out, sub_uvdrag_out, sub_v10m_out
  use mod_constants, only : d_100, d_half, d_one, d_r10, d_rfour, d_zero, &
    dmissval, egrav, ep2, iceminh, lrate, regrav, rgas, rsecpd, rsqrt2, &
    rtice, rtwat, rtwat_rtice_r, rwat, twopi, tzero, vonkar, wlhs, wlhv
  use mod_mppparam, only : cl_setup, exchange, lndcomm, ma, maxall, minall, &
    ocncomm, reorder_add_subgrid, reorder_subgrid
  use mod_mpmessage, only : fatal
#ifdef DEBUG
  use mod_service, only : ndebug
#endif
  use mod_bats_common, only : albedobats, allocate_mod_bats_internal, dtbat, &
    initbats, rdnnsg, vecbats
  use mod_ocn_common, only : albedoocn, allocate_mod_ocn_internal, initocn, &
    lcoup, ldcsst, llake, lseaice, vecocn
  use mod_stdio, only : stderr
  use mod_slabocean, only : update_slabocean
  use mod_heatindex, only : heatindex
  use mod_rad_outrad, only : accumulate_rad_fluxes
#ifdef ECLM
  use mod_oasis_params, only : oasis_nlevsoi, oasis_ndust
#endif

#ifdef CLM45
  use mod_clm_regcm, only : albedoclm45, initclm45, runclm45
#endif

  implicit none

  private

  ! Coupling variables
  public :: lm, lms

  public :: dtbat

  public :: ocncomm, lndcomm

  public :: import_data_into_surface
  public :: export_data_from_surface

  public :: allocate_surface_model
  public :: surface_albedo
  public :: surface_model
  public :: init_surface_model
  public :: initialize_surface_model

  real(rkx), pointer, contiguous, dimension(:,:) :: slp => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: slp1 => null( )

  type(lm_exchange) :: lm
  type(lm_state) :: lms

  contains

  subroutine allocate_surface_model
    implicit none

    rdnnsg = d_one/real(nnsg,rkx)

    call getmem(lms%sent,1,nnsg,jci1,jci2,ici1,ici2,'lm:sent')
    call getmem(lms%evpr,1,nnsg,jci1,jci2,ici1,ici2,'lm:evpr')
    call getmem(lms%deltat,1,nnsg,jci1,jci2,ici1,ici2,'lm:deltat')
    call getmem(lms%deltaq,1,nnsg,jci1,jci2,ici1,ici2,'lm:deltaq')
    call getmem(lms%drag,1,nnsg,jci1,jci2,ici1,ici2,'lm:drag')
    call getmem(lms%ustar,1,nnsg,jci1,jci2,ici1,ici2,'lm:ustar')
    call getmem(lms%w10m,1,nnsg,jci1,jci2,ici1,ici2,'lm:w10m')
    call getmem(lms%zo,1,nnsg,jci1,jci2,ici1,ici2,'lm:zo')
    call getmem(lms%rhoa,1,nnsg,jci1,jci2,ici1,ici2,'lm:rho')
    call getmem(lms%lncl,1,nnsg,jci1,jci2,ici1,ici2,'lm:lncl')
    call getmem(lms%prcp,1,nnsg,jci1,jci2,ici1,ici2,'lm:prcp')
    call getmem(lm%prliq,jci1,jci2,ici1,ici2,'lm:prliq')
    call getmem(lm%prsol,jci1,jci2,ici1,ici2,'lm:prsol')
    call getmem(lms%snwm,1,nnsg,jci1,jci2,ici1,ici2,'lm:snwm')
    call getmem(lms%trnof,1,nnsg,jci1,jci2,ici1,ici2,'lm:trnof')
    call getmem(lms%srnof,1,nnsg,jci1,jci2,ici1,ici2,'lm:srnof')
    call getmem(lms%xlai,1,nnsg,jci1,jci2,ici1,ici2,'lm:xlai')
    call getmem(lms%sfcp,1,nnsg,jci1,jci2,ici1,ici2,'lm:sfcp')
    call getmem(lms%q2m,1,nnsg,jci1,jci2,ici1,ici2,'lm:q2m')
    call getmem(lms%t2m,1,nnsg,jci1,jci2,ici1,ici2,'lm:t2m')
    call getmem(lms%u10m,1,nnsg,jci1,jci2,ici1,ici2,'lm:u10m')
    call getmem(lms%v10m,1,nnsg,jci1,jci2,ici1,ici2,'lm:v10m')
    call getmem(lms%ram1,1,nnsg,jci1,jci2,ici1,ici2,'lm:ram1')
    call getmem(lms%rah1,1,nnsg,jci1,jci2,ici1,ici2,'lm:rah1')
    call getmem(lms%br,1,nnsg,jci1,jci2,ici1,ici2,'lm:br')
    call getmem(lms%taux,1,nnsg,jci1,jci2,ici1,ici2,'lm:taux')
    call getmem(lms%tauy,1,nnsg,jci1,jci2,ici1,ici2,'lm:tauy')
    call getmem(lms%wt,1,nnsg,jci1,jci2,ici1,ici2,'lm:wt')
    call getmem(lms%swalb,1,nnsg,jci1,jci2,ici1,ici2,'lm:swalb')
    call getmem(lms%lwalb,1,nnsg,jci1,jci2,ici1,ici2,'lm:lwalb')
    call getmem(lms%swdiralb,1,nnsg,jci1,jci2,ici1,ici2,'lm:swdiralb')
    call getmem(lms%lwdiralb,1,nnsg,jci1,jci2,ici1,ici2,'lm:lwdiralb')
    call getmem(lms%swdifalb,1,nnsg,jci1,jci2,ici1,ici2,'lm:swdifalb')
    call getmem(lms%lwdifalb,1,nnsg,jci1,jci2,ici1,ici2,'lm:lwdifalb')

    call getmem(lms%gwet,1,nnsg,jci1,jci2,ici1,ici2,'lm:gwet')
    call getmem(lms%sw,1,nnsg,jci1,jci2,ici1,ici2,1,num_soil_layers,'lm:sw')

#ifndef CLM45
    call assignpnt(lms%sw,lms%ssw,1)
    call assignpnt(lms%sw,lms%rsw,2)
    call assignpnt(lms%sw,lms%tsw,3)
#else
    call assignpnt(lms%sw,lms%ssw,1)
    call assignpnt(lms%sw,lms%rsw,2)
    call getmem(lms%tsw,1,nnsg,jci1,jci2,ici1,ici2,'lm:tsw')
#endif
    call getmem(lms%tgbb,1,nnsg,jci1,jci2,ici1,ici2,'lm:tgbb')
    call getmem(lms%tgrd,1,nnsg,jci1,jci2,ici1,ici2,'lm:tgrd')
    call getmem(lms%tgbrd,1,nnsg,jci1,jci2,ici1,ici2,'lm:tgbrd')
    call getmem(lms%tlef,1,nnsg,jci1,jci2,ici1,ici2,'lm:tlef')
    call getmem(lms%taf,1,nnsg,jci1,jci2,ici1,ici2,'lm:taf')
    call getmem(lms%sigf,1,nnsg,jci1,jci2,ici1,ici2,'lm:sigf')
    call getmem(lms%sfice,1,nnsg,jci1,jci2,ici1,ici2,'lm:sfice')
    call getmem(lms%snag,1,nnsg,jci1,jci2,ici1,ici2,'lm:snag')
    call getmem(lms%ldew,1,nnsg,jci1,jci2,ici1,ici2,'lm:ldew')
    call getmem(lms%sncv,1,nnsg,jci1,jci2,ici1,ici2,'lm:sncv')
    call getmem(lms%scvk,1,nnsg,jci1,jci2,ici1,ici2,'lm:scvk')
    call getmem(lms%um10,1,nnsg,jci1,jci2,ici1,ici2,'lm:um10')
    call getmem(lms%emisv,1,nnsg,jci1,jci2,ici1,ici2,'lm:emisv')
#ifdef CLM45
    call getmem(lms%hfso,1,nnsg,jci1,jci2,ici1,ici2,'lm:hfso')
    call getmem(lms%vocemiss,1,nnsg,jci1,jci2,ici1,ici2,1,ntr,'lm:vocemiss')
    call getmem(lms%dustemiss,1,nnsg,jci1,jci2,ici1,ici2,1,4,'lm:dustemiss')
    call getmem(lms%ddepv,1,nnsg,jci1,jci2,ici1,ici2,1,ntr,'lm:ddepv')
    call getmem(lms%sw_vol,1,nnsg,jci1,jci2, &
                                    ici1,ici2,1,num_soil_layers,'lm:sw_vol')
    call getmem(lms%tsoi,1,nnsg,jci1,jci2, &
                                  ici1,ici2,1,num_soil_layers,'lm:tsoi')
    call getmem(lms%snd,1,nnsg,jci1,jci2,ici1,ici2,'lm:snd')
    call getmem(lms%snc,1,nnsg,jci1,jci2,ici1,ici2,'lm:snc')
    call getmem(lms%sice10,1,nnsg,jci1,jci2,ici1,ici2,'lm:sice10')
    call getmem(lms%sice,1,nnsg,jci1,jci2, &
                                  ici1,ici2,1,num_soil_layers,'lm:sice')
#endif
#ifdef ECLM
    ! Fields received from eCLM; the soil profiles have the eCLM layers
    call getmem(lms%vocemiss,1,nnsg,jci1,jci2,ici1,ici2,1,ntr,'lm:vocemiss')
    call getmem(lms%dustemiss,1,nnsg,jci1,jci2, &
                              ici1,ici2,1,oasis_ndust,'lm:dustemiss')
    call getmem(lms%ddepv,1,nnsg,jci1,jci2,ici1,ici2,1,ntr,'lm:ddepv')
    call getmem(lms%sw_vol,1,nnsg,jci1,jci2, &
                           ici1,ici2,1,oasis_nlevsoi,'lm:sw_vol')
    call getmem(lms%tsoi,1,nnsg,jci1,jci2, &
                         ici1,ici2,1,oasis_nlevsoi,'lm:tsoi')
    call getmem(lms%h2osoi,1,nnsg,jci1,jci2, &
                           ici1,ici2,1,oasis_nlevsoi,'lm:h2osoi')
#endif

    if ( lakemod == 1 ) then
      call getmem(lms%eta,1,nnsg,jci1,jci2,ici1,ici2,'lake:eta')
      call getmem(lms%hi,1,nnsg,jci1,jci2,ici1,ici2,'lake:hi')
      call getmem(lms%lakmsk,1,nnsg,jci1,jci2,ici1,ici2,'lake:lakmsk')
      call getmem(lms%tlake,1,nnsg,jci1,jci2,ici1,ici2,1,ndpmax,'lake:tlake')
    end if
    if ( idcsst == 1 ) then
      call getmem(lms%deltas,1,nnsg,jci1,jci2,ici1,ici2,'sst:deltas')
      call getmem(lms%tdeltas,1,nnsg,jci1,jci2,ici1,ici2,'sst:tdeltas')
      call getmem(lms%tskin,1,nnsg,jci1,jci2,ici1,ici2,'sst:tskin')
      call getmem(lms%sst,1,nnsg,jci1,jci2,ici1,ici2,'sst:sst')
    end if
    call getmem(slp,jce1ga,jce2ga,ice1ga,ice2ga,'lm:slp')
    call getmem(slp1,jce1,jce2,ice1,ice2,'lm:slp1')
  end subroutine allocate_surface_model

  subroutine init_surface_model
    use mod_atm_interface, only : albvl, albvs, aldifl, aldifs, aldirl, &
      aldirs, atms, coszrs, cplmsk, cvrain, cvsnow, drydepflx, emiss, flw, &
      flwd, fsw, lsrain, mddom, mdsub, sabveg, sdelq, sdelt, sfracb2d, &
      sfracs2d, sfracv2d, sfs, sinc, solis, solvl, solvld, solvs, solvsd, &
      ssw2da, svegfrac2d, sxlai2d, totcf, wetdepflx, zpbl
#if defined(CLM45) || defined(ECLM)
    use mod_atm_interface, only : sw_vol, tsoi
#endif
    use mod_che_interface, only : cra, idust
    implicit none

#ifndef ECLM
    call cl_setup(lndcomm,mddom%mask,mdsub%mask)
    call cl_setup(ocncomm,mddom%mask,mdsub%mask,.true.)
#else
    call cl_setup(ocncomm,mddom%mask,mdsub%mask,.true.)
#endif

#ifdef DEBUG
#ifndef ECLM
    write(ndebug,*) 'TOTAL POINTS FOR LAND  IN LNDCOMM : ', &
      lndcomm%linear_npoint_sg(myid+1)
    write(ndebug,*) 'Cartesian p ', lndcomm%cartesian_npoint_g
    write(ndebug,*) 'Cartesian d ', lndcomm%cartesian_displ_g
    write(ndebug,*) 'Linear    p ', lndcomm%linear_npoint_g
    write(ndebug,*) 'Linear    d ', lndcomm%linear_displ_g
    write(ndebug,*) 'Subgrid Cartesian p ', lndcomm%cartesian_npoint_sg
    write(ndebug,*) 'Subgrid Cartesian d ', lndcomm%cartesian_displ_sg
    write(ndebug,*) 'Subgrid Linear    p ', lndcomm%linear_npoint_sg
    write(ndebug,*) 'Subgrid Linear    d ', lndcomm%linear_displ_sg
#endif
    write(ndebug,*) 'TOTAL POINTS FOR OCEAN IN OCNCOMM : ', &
      ocncomm%linear_npoint_sg(myid+1)
    write(ndebug,*) 'Cartesian p ', ocncomm%cartesian_npoint_g
    write(ndebug,*) 'Cartesian d ', ocncomm%cartesian_displ_g
    write(ndebug,*) 'Linear    p ', ocncomm%linear_npoint_g
    write(ndebug,*) 'Linear    d ', ocncomm%linear_displ_g
    write(ndebug,*) 'Subgrid Cartesian p ', ocncomm%cartesian_npoint_sg
    write(ndebug,*) 'Subgrid Cartesian d ', ocncomm%cartesian_displ_sg
    write(ndebug,*) 'Subgrid Linear    p ', ocncomm%linear_npoint_sg
    write(ndebug,*) 'Subgrid Linear    d ', ocncomm%linear_displ_sg
#endif

#ifndef ECLM
    call allocate_mod_bats_internal(lndcomm)
#endif
    call allocate_mod_ocn_internal(ocncomm)

    if ( idcsst   == 1 ) ldcsst   = .true.
    if ( lakemod  == 1 ) llake    = .true.
    if ( iseaice  == 1 ) lseaice  = .true.
    if ( iocncpl  == 1 ) lcoup    = .true.
    call assignpnt(mddom%xlat,lm%xlat)
    call assignpnt(mddom%xlon,lm%xlon)
    call assignpnt(mddom%lndcat,lm%lndcat)
    call assignpnt(mddom%ldmsk,lm%ldmsk)
    call assignpnt(mddom%iveg,lm%iveg)
    call assignpnt(mddom%itex,lm%itex)
    call assignpnt(mddom%ht,lm%ht)
    call assignpnt(mdsub%area,lm%area1)
    call assignpnt(mdsub%xlat,lm%xlat1)
    call assignpnt(mdsub%xlon,lm%xlon1)
    call assignpnt(mdsub%lndcat,lm%lndcat1)
    call assignpnt(mdsub%ldmsk,lm%ldmsk1)
    call assignpnt(mdsub%ht,lm%ht1)
    call assignpnt(mdsub%iveg,lm%iveg1)
    call assignpnt(mdsub%itex,lm%itex1)
    call assignpnt(mdsub%dhlake,lm%dhlake1)
    call assignpnt(cplmsk,lm%icplmsk)
    call assignpnt(atms%ubx3d,lm%uatm,kz)
    call assignpnt(atms%vbx3d,lm%vatm,kz)
    call assignpnt(atms%th3d,lm%thatm,kz)
    call assignpnt(atms%tb3d,lm%tatm,kz)
    call assignpnt(atms%pb3d,lm%patm,kz)
    call assignpnt(atms%qxb3d,lm%qvatm,kz,iqv)
    call assignpnt(atms%za,lm%hgt,kz)
    call assignpnt(atms%rhox2d,lm%rhox)
    call assignpnt(atms%ps2d,lm%sfps)
    call assignpnt(atms%tp2d,lm%sfta)
    call assignpnt(sfs%hfx,lm%hfx)
    call assignpnt(sfs%qfx,lm%qfx)
    call assignpnt(sfs%uvdrag,lm%uvdrag)
    call assignpnt(sfs%ustar,lm%ustar)
    call assignpnt(sfs%w10m,lm%w10m)
    call assignpnt(sfs%zo,lm%zo)
    call assignpnt(sfs%tg,lm%tg)
    call assignpnt(sfs%tgbb,lm%tgbb)
    call assignpnt(sfs%u10m,lm%u10m)
    call assignpnt(sfs%v10m,lm%v10m)
    call assignpnt(sfs%ram1,lm%ram1)
    call assignpnt(sfs%rah1,lm%rah1)
    call assignpnt(sfs%br,lm%br)
    call assignpnt(sfs%q2m,lm%q2m)
    call assignpnt(sfs%t2m,lm%t2m)
    call assignpnt(sfs%dtrnof,lm%dtrnof)
    call assignpnt(zpbl,lm%hpbl)
    call assignpnt(cvrain,lm%cvrain)
    call assignpnt(cvsnow,lm%csrate)
    call assignpnt(lsrain,lm%lsrain)
    call assignpnt(sfs%snownc,lm%snwrat)
    call assignpnt(sfs%grplnc,lm%grprat)
    call assignpnt(sfs%hailnc,lm%hairat)
    call assignpnt(coszrs,lm%zencos)
    call assignpnt(fsw,lm%rswf)
    call assignpnt(flw,lm%rlwf)
    call assignpnt(flwd,lm%dwrlwf)
    call assignpnt(sabveg,lm%vegswab)
    call assignpnt(albvl,lm%lwalb)
    call assignpnt(albvs,lm%swalb)
    call assignpnt(aldirs,lm%swdiralb)
    call assignpnt(aldifs,lm%swdifalb)
    call assignpnt(aldirl,lm%lwdiralb)
    call assignpnt(aldifl,lm%lwdifalb)
    call assignpnt(solis,lm%solar)
    call assignpnt(emiss,lm%emissivity)
    call assignpnt(sinc,lm%solinc)
    call assignpnt(solvs,lm%swdir)
    call assignpnt(solvsd,lm%swdif)
    call assignpnt(solvl,lm%lwdir)
    call assignpnt(solvld,lm%lwdif)
    call assignpnt(sdelq,lm%deltaq)
    call assignpnt(sdelt,lm%deltat)
    call assignpnt(totcf,lm%totcf)
    if ( ichem == 1 ) then
      call assignpnt(cra,lm%cram)
      call assignpnt(sdelt,lm%deltat)
      call assignpnt(sdelq,lm%deltaq)
      call assignpnt(ssw2da,lm%ssw2da)
      call assignpnt(sfracv2d,lm%sfracv2d)
      call assignpnt(sfracb2d,lm%sfracb2d)
      call assignpnt(sfracs2d,lm%sfracs2d)
      call assignpnt(svegfrac2d,lm%svegfrac2d)
      call assignpnt(sxlai2d,lm%sxlai2d)
      call assignpnt(wetdepflx,lm%wetdepflx)
      call assignpnt(drydepflx,lm%drydepflx)
#if defined(CLM45) || defined(ECLM)
      call assignpnt(sw_vol,lm%sw_vol)
      call assignpnt(tsoi,lm%tsoi)
#endif
#ifdef CLM45
      call assignpnt(idust,lm%idust)
#endif
    end if
    !$acc enter data copyin(lm,lms)
  end subroutine init_surface_model

  subroutine initialize_surface_model
    implicit none
#ifdef ECLM
    integer(ik4) :: i, j, n
#endif
    if ( irceideal == 0 ) then
#ifndef CLM45
#ifdef ECLM
      do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
        if ( lm%ldmsk1(n,j,i) == 1 ) then
          lms%swdiralb(n,j,i) = 0.16_rkx
          lms%swdifalb(n,j,i) = 0.16_rkx
          lms%lwdiralb(n,j,i) = 0.32_rkx
          lms%lwdifalb(n,j,i) = 0.32_rkx
          lms%swalb(n,j,i) = (lms%swdiralb(n,j,i) + lms%swdifalb(n,j,i))
          lms%lwalb(n,j,i) = (lms%lwdiralb(n,j,i) + lms%lwdifalb(n,j,i))
          lms%tgbrd(n,j,i) = lm%tg(j,i)
          lms%tgrd(n,j,i) = lm%tg(j,i)
          lms%tgbb(n,j,i) = lm%tg(j,i)
          lms%emisv(n,j,i) = 1.0_rkx
        end if
      end do
#else
      call initbats(lm,lms)
#endif
#else
      call initclm45(lm,lms)
#endif
    end if
    call initocn(lm,lms)
    lm%emissivity = sum(lms%emisv,1) * rdnnsg
  end subroutine initialize_surface_model

  subroutine surface_model
#if defined(CLM45) || defined(ECLM)
    use mod_atm_interface, only : voc_em_clm, dustflx_clm, ddepv_clm
#endif
    !@acc use nvtx
    implicit none
    integer(ik4) :: i, j, n
#ifdef DEBUG
    integer(ik4) :: nn, ierr
#endif
#ifndef CLM45
    real(rkx) :: wspd
#endif
    ! Liquid and solid precipitation reaching the ground over the surface
    ! step, each as the precipitating schemes give it: the solid one is
    ! the sum of all the frozen hydrometeors.
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      lm%prliq(j,i) = (lm%lsrain(j,i) + lm%cvrain(j,i)) * syncro_srf%rw
      lm%prsol(j,i) = (lm%snwrat(j,i) + lm%grprat(j,i) + &
                       lm%hairat(j,i) + lm%csrate(j,i)) * syncro_srf%rw
    end do
#ifdef CLM45
    if ( irceideal == 0 ) call runclm45(lm,lms)
#else
#ifdef ECLM
    ! The land fluxes come from eCLM through OASIS. Keep the tile values
    ! of the atmospheric forcing that BATS would set.
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( lm%ldmsk1(n,j,i) == 1 ) then
        lms%prcp(n,j,i) = lm%prliq(j,i) + lm%prsol(j,i)
        lms%sfcp(n,j,i) = lm%sfps(j,i)
      end if
    end do
#else
    if ( irceideal == 0 ) call vecbats(lm,lms)
#endif
#endif
#if defined(CLM45) || defined(ECLM)
    ! Biogenic VOC, dust and deposition velocities of the land model
    ! to the chemistry
    if ( ichem == 1 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, n = 1:ntr )
        voc_em_clm(j,i,n) = sum(lms%vocemiss(:,j,i,n),1) * rdnnsg
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2, n = 1:4 )
        dustflx_clm(j,i,n) = sum(lms%dustemiss(:,j,i,n),1) * rdnnsg
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2, n = 1:ntr )
        ddepv_clm(j,i,n) = sum(lms%ddepv(:,j,i,n),1) * rdnnsg
      end do
    end if
#endif
    if ( islab_ocean == 1 ) then
      !@acc call nvtxStartRange("update_slabocean")
      call update_slabocean(xslabtime,lms)
      !@acc call nvtxEndRange
    end if

    !@acc call nvtxStartRange("vecocn")
    call vecocn(lm,lms)
    !@acc call nvtxEndRange

    ! Fill land part of this output vars
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      lms%w10m(n,j,i)  = sqrt(lms%u10m(n,j,i)**2 + lms%v10m(n,j,i)**2)
      if ( lm%ldmsk1(n,j,i) == 1 ) then
        lms%rhoa(n,j,i) = lms%sfcp(n,j,i)/(rgas*lms%t2m(n,j,i))
      end if
    end do

#ifndef CLM45
    ! Land friction velocity, with the air density of this call
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( lm%ldmsk1(n,j,i) == 1 ) then
        wspd = max(sqrt(lm%uatm(j,i)**2+lm%vatm(j,i)**2),0.01_rkx)
        lms%taux(n,j,i) = lms%drag(n,j,i) * lm%uatm(j,i)
        lms%tauy(n,j,i) = lms%drag(n,j,i) * lm%vatm(j,i)
        lms%ustar(n,j,i) = sqrt(lms%drag(n,j,i)*wspd/lms%rhoa(n,j,i))
      end if
    end do
#endif
    !$acc data copyin(lm,lms)
    !$acc kernels &
    !$acc& copyin(lms%sent,lms%evpr,lms%drag,lms%ustar, &
    !$acc&        lms%u10m,lms%v10m,lms%ram1,lms%rah1, &
    !$acc&        lms%br,lms%q2m,lms%t2m,lms%w10m, &
    !$acc&        lms%zo,lms%tgbb,lms%tgrd,lms%emisv) &
    !$acc& copyout(lm%hfx,lm%qfx,lm%uvdrag,lm%ustar, &
    !$acc&        lm%u10m,lm%v10m,lm%ram1,lm%rah1, &
    !$acc&        lm%br,lm%q2m,lm%t2m,lm%w10m, &
    !$acc&        lm%zo,lm%tgbb,lm%tg,lm%emissivity)
    lm%hfx = sum(lms%sent,1)*rdnnsg
    lm%qfx = sum(lms%evpr,1)*rdnnsg
    lm%uvdrag = sum(lms%drag,1)*rdnnsg
    lm%ustar = sum(lms%ustar,1)*rdnnsg
    lm%u10m = sum(lms%u10m,1)*rdnnsg
    lm%v10m = sum(lms%v10m,1)*rdnnsg
    lm%ram1 = sum(lms%ram1,1)*rdnnsg
    lm%rah1 = sum(lms%rah1,1)*rdnnsg
    lm%br = sum(lms%br,1)*rdnnsg
    lm%q2m = sum(lms%q2m,1)*rdnnsg
    lm%t2m = sum(lms%t2m,1)*rdnnsg
    lm%w10m = sum(lms%w10m,1)*rdnnsg
    lm%zo = sum(lms%zo,1)*rdnnsg
    lm%tgbb = sum(lms%tgbb,1)*rdnnsg
    lm%tg = sum(lms%tgrd,1)*rdnnsg
    lm%emissivity = sum(lms%emisv,1) * rdnnsg
    !$acc end kernels
    !$acc end data
    if ( ichem == 1 ) then
      !$acc kernels
      lm%deltat = sum(lms%deltat,1)*rdnnsg
      lm%deltaq = sum(lms%deltaq,1)*rdnnsg
      lm%sxlai2d = sum(lms%xlai,1)*rdnnsg
      lm%cram = lm%ram1/(vonkar*lm%ustar)   ! dimensionless -> [s/m]
#if defined(CLM45) || defined(ECLM)
      ! FAB here take humidity of first soil layer, sw should be always defined
      lm%ssw2da = sum(lms%tsw(:,:,:),1)*rdnnsg
      lm%sw_vol = sum(lms%sw_vol(:,:,:,:),1)*rdnnsg
      lm%tsoi = sum(lms%tsoi(:,:,:,:),1)*rdnnsg
      lm%sfracb2d = sum(lms%wt,1)*rdnnsg
#else
      ! FAB here take humidity of first soil layer, sw should be always defined
      lm%ssw2da = sum(lms%ssw(:,:,:),1)*rdnnsg
      lm%sfracv2d = sum(lms%sigf,1)*rdnnsg
      lm%svegfrac2d = sum(lms%lncl,1)*rdnnsg
      lm%sfracs2d = sum((lms%lncl*lms%wt+(d_one-lms%lncl)*lms%scvk),1)*rdnnsg
      lm%sfracb2d = sum(((d_one-lms%lncl)*(d_one-lms%scvk)),1)*rdnnsg
#endif
      !$acc end kernels
    end if
    if ( iocncpl == 1 .or. iwavcpl == 1) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        if ( lm%ldmsk(j,i) > 0 ) then
           lm%dtrnof(j,i) = lm%dtrnof(j,i) + &
             sum(lms%trnof(:,j,i))*rdnnsg*dtsrf*rsecpd
        end if
      end do
    end if
    !@acc call nvtxStartRange("collect_output")
    call collect_output
    !@acc call nvtxEndRange
#ifdef DEBUG
    ! Sanity check of surface temperatures
    ierr = 0
    do i = ici1, ici2
      do j = jci1, jci2
        do n = 1, nnsg
          if ( lms%tgrd(n,j,i) < 150.0_rkx ) then
            write(stderr,*) 'Likely error: Surface temperature too low'
            write(stderr,*) 'MYID = ', myid
            write(stderr,*) 'J    = ',j
            write(stderr,*) 'I    = ',i
            do nn = 1, nnsg
              write(stderr,*) 'N    = ',nn
              write(stderr,*) 'VAL  = ',lms%tgrd(nn,j,i)
              write(stderr,*) 'MASK = ',lm%ldmsk1(nn,j,i)
            end do
            write(stderr,*) 'VAL2 = ',lm%tgbb(j,i)
            ierr = ierr + 1
          end if
        end do
      end do
    end do
    if ( ierr /= 0 ) then
      call fatal(__FILE__,__LINE__,'TEMP CHECK ERROR')
    end if
#endif
  end subroutine surface_model

  subroutine surface_albedo
    !@acc use nvtx
    implicit none
#ifdef CLM45
    !@acc call nvtxStartRange("albedoclm45")
    if ( irceideal == 0 ) call albedoclm45(lm,lms)
    !@acc call nvtxEndRange
#else
#ifndef ECLM
    if ( irceideal == 0 ) call albedobats(lm,lms)
#endif
#endif
    !@acc call nvtxStartRange("albedoocn")
    call albedoocn(lm,lms)
    !@acc call nvtxEndRange
    !$acc data copyin(lm,lms)
    !$acc kernels &
    !$acc& copyin(lms%swalb,lms%lwalb,lms%swdiralb,lms%lwdiralb, &
    !$acc&        lms%swdifalb,lms%lwdifalb) &
    !$acc& copyout(lm%swalb,lm%lwalb,lm%swdiralb,lm%lwdiralb, &
    !$acc&        lm%swdifalb,lm%lwdifalb)
    lm%swalb = sum(lms%swalb,1)*rdnnsg
    lm%lwalb = sum(lms%lwalb,1)*rdnnsg
    lm%swdiralb = sum(lms%swdiralb,1)*rdnnsg
    lm%lwdiralb = sum(lms%lwdiralb,1)*rdnnsg
    lm%swdifalb = sum(lms%swdifalb,1)*rdnnsg
    lm%lwdifalb = sum(lms%lwdifalb,1)*rdnnsg
    !$acc end kernels
    !$acc end data
  end subroutine surface_albedo

  subroutine export_data_from_surface(expfie)
    implicit none
    type(exp_data), intent(inout) :: expfie
    integer(ik4) :: j, i
    real(rkx), parameter :: minwind = 0.5_rkx
    real(rkx), parameter :: minstress = 0.0075_rkx
    real(rkx), parameter :: minustar = 2.0E-3_rkx

    if ( .not. associated(expfie%psfc) ) then
      call fatal(__FILE__,__LINE__, &
        'RUNNING COUPLED WITHOUT COUPLER INITIALIZATION')
    end if
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      expfie%psfc(j,i) = lm%sfps(j,i)
      expfie%tsfc(j,i) = sum(lms%t2m(:,j,i))*rdnnsg
      expfie%qsfc(j,i) = lm%q2m(j,i)
      expfie%swrd(j,i) = lm%rswf(j,i)
      expfie%lwrd(j,i) = lm%rlwf(j,i)
      expfie%dlwr(j,i) = lm%dwrlwf(j,i)
      expfie%dswr(j,i) = lm%swdif(j,i)+lm%swdir(j,i)
      expfie%lhfx(j,i) = sum(lms%evpr(:,j,i)*wlh(lms%tgrd(:,j,i)))*rdnnsg
      expfie%shfx(j,i) = sum(lms%sent(:,j,i))*rdnnsg
      expfie%prec(j,i) = sum(lms%prcp(:,j,i))*rdnnsg
      expfie%evap(j,i) = sum(lms%evpr(:,j,i))*rdnnsg
      expfie%wndu(j,i) = lm%u10m(j,i)
      expfie%wndv(j,i) = lm%v10m(j,i)
      expfie%taux(j,i) = sum(lms%taux(:,j,i))*rdnnsg
      expfie%tauy(j,i) = sum(lms%tauy(:,j,i))*rdnnsg
      ! Ensure wind speed at least minwind and stress at least minstress
      call limit_magnitude(expfie%wndu(j,i),expfie%wndv(j,i),minwind)
      call limit_magnitude(expfie%taux(j,i),expfie%tauy(j,i),minstress)
      expfie%sflx(j,i) = (sum(lms%evpr(:,j,i))-sum(lms%prcp(:,j,i)))*rdnnsg
      expfie%snow(j,i) = sum(lms%sncv(:,j,i))*rdnnsg
      expfie%wspd(j,i) = max(sqrt(expfie%wndu(j,i)**2 + &
                                  expfie%wndv(j,i)**2), minwind)
      expfie%wdir(j,i) = atan2(expfie%wndu(j,i), expfie%wndv(j,i))
      if (expfie%wdir(j,i) < d_zero) then
        expfie%wdir(j,i) = expfie%wdir(j,i)+twopi
      end if
      expfie%ustr(j,i) = max(sum(lms%ustar(:,j,i))*rdnnsg,minustar)
      expfie%nflx(j,i) = lm%rswf(j,i) - expfie%lhfx(j,i) - &
                         expfie%shfx(j,i) - lm%rlwf(j,i)
      expfie%rnof(j,i) = lm%dtrnof(j,i)
    end do
  end subroutine export_data_from_surface

  ! Scale the vector (u,v) to have magnitude at least vmin, keeping its
  ! direction. If it has none (u = v = 0), use equal positive components.
  pure subroutine limit_magnitude(u,v,vmin)
    !$acc routine seq
    implicit none
    real(rkx), intent(inout) :: u, v
    real(rkx), intent(in) :: vmin
    real(rkx) :: vmag
    vmag = hypot(u,v)
    if ( vmag <= tiny(vmag) ) then
      u = vmin*rsqrt2
      v = vmin*rsqrt2
    else if ( vmag < vmin ) then
      u = vmin*(u/vmag)
      v = vmin*(v/vmag)
    end if
  end subroutine limit_magnitude
!
  subroutine import_data_into_surface(impfie,ldmskb,wetdry,tol)
    use mod_atm_interface, only : cplmsk
    implicit none
    type(imp_data), intent(in) :: impfie
    real(rkx), intent(in) :: tol
    integer(ik4), pointer, contiguous, dimension(:,:), intent(in) :: ldmskb
    integer(ik4), pointer, contiguous, dimension(:,:), intent(in) :: wetdry
    integer(ik4) :: i, j, n
    logical :: flag
!    character (len=*), parameter :: f99001 =                   &
!       "(' ATM land-sea mask is changed at (',I3,',',I3,') : ', &
!          &A5,' --> ',A5,' [',I2,']')"
    character (len=*), parameter :: f99002 =            &
       "(' ATM sea-ice is formed at (',I3,',',I3,') : ', &
          &A5,' --> ',A5,' [',I2,' - ',F12.4,']')"
    character (len=*), parameter :: f99003 =            &
       "(' ATM sea-ice is melted at (',I3,',',I3,') : ', &
          &A5,' --> ',A5,' [',I2,' - ',F12.4,']')"
    ! real(rkx) :: toth
    ! real(rkx), parameter :: href = d_two * iceminh
    ! real(rkx), parameter :: steepf = 1.0_rkx
    ! integer(ik4) :: ix, jy, imin, imax, jmin, jmax, srad, hveg(22)
    !
    !-----------------------------------------------------------------------
    ! Retrieve information from OCN component
    !-----------------------------------------------------------------------
    !
    flag = .false.
    do i = ici1, ici2
      do j = jci1, jci2
        if ( lm%iveg(j,i) == 14 .or. lm%iveg(j,i) == 15 ) then
          !
          !--------------------------------------
          ! Update: Sea Surface Temperature (SST)
          !--------------------------------------
          !
          if ( impfie%sst(j,i) < tol ) then
            ! create fixed coupling mask
            if ( syncro_cpl%lcount == 1 ) then
              cplmsk(j,i) = 1
            end if
            lm%tg(j,i)       = impfie%sst(j,i)
            lm%tgbb(j,i)     = impfie%sst(j,i)
            lms%tgrd(:,j,i)  = impfie%sst(j,i)
            lms%tgbrd(:,j,i) = impfie%sst(j,i)
            lms%tgbb(:,j,i)  = impfie%sst(j,i)
          end if
          !
          !----------------------------------------------------------
          ! Update: Mask and land-use type (based on dynamic wet-dry)
          !----------------------------------------------------------
          !
!         if (importFields%msk(j,i) .lt. tol .and. ldmskb(j,i) == 0) then
!           if (importFields%msk(j,i) .lt. 1.0) then
!             flag = .false.
!             if (lm%ldmsk(j,i) == 0 .or. &
!                 lm%ldmsk(j,i) == 2) flag = .true.
!             ! set land-sea mask
!             lm%ldmsk(j,i) = 1
!             do n = 1, nnsg
!               lm%ldmsk1(n,j,i) = lm%ldmsk(j,i)
!             end do
!             ! count land-use type in a specified search radius (srad)
!             srad = 10
!             jmin = j-srad
!             if (j-srad < jci1) jmin = jci1
!             jmax = j+srad
!             if (j+srad > jci2) jmax = jci2
!             imin = i-srad
!             if (i-srad < ici1) imin = ici1
!             imax = i+srad
!             if (i+srad > ici2) imax = ici2
!             hveg = 0
!             do ix = imin, imax
!               do jy = jmin, jmax
!                 do n = 1, nnsg
!                   hveg(iveg1(n,jy,ix)) = hveg(iveg1(n,jy,ix))+1
!                 end do
!               end do
!             end do
!             hveg(14) = 0
!             hveg(15) = 0
!             ! set array to store change
!             wetdry(j,i) = 1
!             ! write debug info
!             if (flag) then
!               write(*,f99001) j, i, 'water', 'land ', lm%ldmsk(j,i)
!             end if
!           else
!             if (lm%ldmsk(j,i) == 1 .and. wetdry(j,i) == 1) then
!               flag = .false.
!               if (lm%ldmskb(j,i) /= lm%ldmsk(j,i)) flag = .true.
!               ! set land-sea mask to its original value
!               lm%ldmsk(j,i) = ldmskb(j,i)
!               do n = 1, nnsg
!                 lm%ldmsk1(n,j,i) = lm%ldmsk(j,i)
!               end do
!               ! set array to store change
!               wetdry(j,i) = 0
!               ! write debug info
!               if (flag) then
!                 write(*,f99001) j, i, 'land ', 'water', lm%ldmsk(j,i)
!               end if
!             end if
!           end if
!         end if
          !
          !------------------------------------------------------------------
          ! Update: Sea-ice, mask and land-use type (based on sea-ice module)
          !------------------------------------------------------------------
          !
          if ( impfie%sit(j,i) < tol .and. lm%ldmsk(j,i) /= 1 ) then
            if ( impfie%sit(j,i) > iceminh ) then
              flag = .false.
              if ( lm%ldmsk(j,i) == 0 ) flag = .true.
              ! set land-sea mask
              lm%ldmsk(j,i) = 2
              do n = 1, nnsg
                lm%ldmsk1(n,j,i) = 2
                ! set sea ice thikness (in meter)
                lms%sfice(n,j,i) = impfie%sit(j,i)
              end do
              ! write debug info
              if ( flag ) then
                write(*,f99002) j, i, 'water', 'ice  ', &
                   lm%ldmsk(j,i), lms%sfice(1,j,i)
              end if
            else
              if ( ldmskb(j,i) == 0 .and. lm%ldmsk(j,i) == 2 ) then
                do n = 1, nnsg
                  ! reduce to one tenth surface ice: it should melt away
                  lms%sfice(n,j,i) = lms%sfice(n,j,i)*d_r10
                  ! check that sea ice is melted or not
                  if ( lms%sfice(n,j,i) <= iceminh ) then
                    if ( ldmskb(j,i) /= lm%ldmsk(j,i) ) flag = .true.
                    ! set land-sea mask to its original value
                    lm%ldmsk(j,i) = ldmskb(j,i)
                    lm%ldmsk1(n,j,i) = ldmskb(j,i)
                    ! set land-use type to its original value
                    ! set sea ice thikness (in meter)
                    lms%sfice(n,j,i) = d_zero
                  else
                    flag = .false.
                  end if
                end do
                ! write debug info
                if ( flag ) then
                  write(*,f99003) j, i, 'ice  ', 'water',  &
                    lm%ldmsk(j,i), lms%sfice(1,j,i)
                end if
              end if
            end if
          end if
        end if
      end do
    end do
    !
    !-----------------------------------------------------------------------
    ! Retrieve information from WAV component
    !-----------------------------------------------------------------------
    !
    do i = ici1, ici2
      do j = jci1, jci2
        if ( lm%iveg(j,i) == 14 .or. lm%iveg(j,i) == 15 ) then
          !
          !--------------------------------------
          ! Update: Surface roughness
          !--------------------------------------
          !
          if ( impfie%zo(j,i) < tol ) then
            lm%zo(j,i) = impfie%zo(j,i)
          else
            lm%zo(j,i) = 1.0e20
          end if
          !
          !--------------------------------------
          ! Update: Friction velocity
          !--------------------------------------
          !
          if ( impfie%ustar(j,i) < tol ) then
            lm%ustar(j,i) = impfie%ustar(j,i)
          else
            lm%ustar(j,i) = 1.0e20
          end if
        end if
      end do
    end do
  end subroutine import_data_into_surface

  subroutine collect_output
    implicit none
    integer(ik4) :: k
    integer(ik4) :: i, j, n, ns, nl, nval
    real(rkx) :: tas, ps, es, qs, qas, uas, rh, desdt
    real(rkx) :: sws, lws, xsum
    integer(ik4), pointer, contiguous :: lm_iveg(:,:) => null( )
    integer(ik4), pointer, contiguous :: lm_ldmsk(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_totcf(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_qfx(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_cvrain(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_snwrat(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_csrate(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_grprat(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_hairat(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_hpbl(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_q2m(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_t2m(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_w10m(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_u10m(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_v10m(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_rswf(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_rlwf(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_dwrlwf(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_solinc(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_sfps(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_swdiralb(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_swdifalb(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_lsrain(:,:) => null( )
    real(rkx), pointer, contiguous :: lm_wetdepflx(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lm_drydepflx(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_prcp(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_sncv(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_srnof(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_trnof(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_sent(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_evpr(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_q2m(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_t2m(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_sfcp(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_tgrd(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_snwm(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_taux(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_tauy(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_tgbb(:,:,:) => null( )
    ! surface temperature written as ts, tsmax and tsmin
    real(rkx), pointer, contiguous :: lms_tsfc(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_drag(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_ustar(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_zo(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_rhoa(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_tlef(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_sfice(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_sw(:,:,:,:) => null( )
    logical, pointer, contiguous :: lms_lakmsk(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_tlake(:,:,:,:) => null( )
#ifdef CLM45
    real(rkx), pointer, contiguous :: lms_hfso(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_tsoi(:,:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_tsw(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_snd(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_snc(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_sice10(:,:,:) => null( )
    real(rkx), pointer, contiguous :: lms_sice(:,:,:,:) => null( )
#endif

    lm_iveg => lm%iveg
    lm_ldmsk => lm%ldmsk
    lm_totcf => lm%totcf
    lm_qfx => lm%qfx
    lm_cvrain => lm%cvrain
    lm_snwrat => lm%snwrat
    lm_csrate => lm%csrate
    lm_grprat => lm%grprat
    lm_hairat => lm%hairat
    lm_hpbl => lm%hpbl
    lm_q2m => lm%q2m
    lm_t2m => lm%t2m
    lm_w10m => lm%w10m
    lm_u10m => lm%u10m
    lm_v10m => lm%v10m
    lm_rswf => lm%rswf
    lm_rlwf => lm%rlwf
    lm_dwrlwf => lm%dwrlwf
    lm_solinc => lm%solinc
    lm_sfps => lm%sfps
    lm_swdiralb => lm%swdiralb
    lm_swdifalb => lm%swdifalb
    lm_lsrain => lm%lsrain
    lms_prcp => lms%prcp
    lms_sncv => lms%sncv
    lms_srnof => lms%srnof
    lms_trnof => lms%trnof
    lms_sent => lms%sent
    lms_evpr => lms%evpr
    lms_q2m => lms%q2m
    lms_t2m => lms%t2m
    lms_sfcp => lms%sfcp
    lms_tgrd => lms%tgrd
    lms_snwm => lms%snwm
    lms_taux => lms%taux
    lms_tauy => lms%tauy
    lms_tgbb => lms%tgbb
#ifdef CLM45
    ! CLM: tgrd is the top soil layer, tgbb the radiative temperature
    lms_tsfc => lms%tgbb
#else
    lms_tsfc => lms%tgrd
#endif
    lms_drag => lms%drag
    lms_ustar => lms%ustar
    lms_zo => lms%zo
    lms_rhoa => lms%rhoa
    lms_tlef => lms%tlef
    lms_sfice => lms%sfice
    lms_sw => lms%sw
    if ( lakemod == 1 ) then
      lms_lakmsk => lms%lakmsk
      lms_tlake => lms%tlake
    end if
#ifdef CLM45
    lms_hfso => lms%hfso
    lms_tsoi => lms%tsoi
    lms_tsw => lms%tsw
    lms_snd => lms%snd
    lms_snc => lms%snc
    lms_sice10 => lms%sice10
    lms_sice => lms%sice
#endif
    if ( ichem == 1 ) then
      lm_wetdepflx => lm%wetdepflx
      lm_drydepflx => lm%drydepflx
    end if

    ! Fill accumulators

    if ( rcmtimer%integrating( ) ) then
      ! Time means of the radiative fluxes for the RAD output
      call accumulate_rad_fluxes
      if ( ifsrf ) then
        rnsrf_for_srffrq = rnsrf_for_srffrq + 1.0_rkx
        if ( associated(srf_totcf_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_totcf_out(j,i) = srf_totcf_out(j,i) + lm_totcf(j,i)
          end do
        end if
        if ( associated(srf_evp_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_evp_out(j,i) = srf_evp_out(j,i) + lm_qfx(j,i)
          end do
        end if
        if ( associated(srf_tpr_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_prcp(ns,j,i)
            end do
            srf_tpr_out(j,i) = srf_tpr_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(srf_prcv_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_prcv_out(j,i) = srf_prcv_out(j,i) + &
              (lm_cvrain(j,i)+lm_csrate(j,i))*syncro_srf%rw
          end do
        end if
        if ( associated(srf_snow_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_snow_out(j,i) = srf_snow_out(j,i) + &
              (lm_snwrat(j,i)+lm_csrate(j,i))*syncro_srf%rw
          end do
        end if
        if ( associated(srf_grau_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_grau_out(j,i) = srf_grau_out(j,i) + &
                                lm_grprat(j,i)*syncro_srf%rw
          end do
        end if
        if ( associated(srf_hail_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_hail_out(j,i) = srf_hail_out(j,i) + &
                                lm_hairat(j,i)*syncro_srf%rw
          end do
        end if
        if ( associated(srf_zpbl_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_zpbl_out(j,i) = srf_zpbl_out(j,i) + lm_hpbl(j,i)
          end do
        end if
        if ( associated(srf_scv_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_sncv(ns,j,i)
            end do
            srf_scv_out(j,i) = srf_scv_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(srf_sund_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_rswf(j,i) > 120.0_rkx ) then
              srf_sund_out(j,i) = srf_sund_out(j,i) + dtbat
            end if
          end do
        end if
        if ( associated(srf_srunoff_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_srnof(ns,j,i)
            end do
            srf_srunoff_out(j,i) = srf_srunoff_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(srf_trunoff_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_trnof(ns,j,i)
            end do
            srf_trunoff_out(j,i) = srf_trunoff_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(srf_sena_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_sent(ns,j,i)
            end do
            srf_sena_out(j,i) = srf_sena_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(srf_lena_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_evpr(ns,j,i)*wlh(lms_tgrd(ns,j,i))
            end do
            srf_lena_out(j,i) = srf_lena_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(srf_flw_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_flw_out(j,i) = srf_flw_out(j,i) + lm_rlwf(j,i)
          end do
        end if
        if ( associated(srf_fsw_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_fsw_out(j,i) = srf_fsw_out(j,i) + lm_rswf(j,i)
          end do
        end if
        if ( associated(srf_fld_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_fld_out(j,i) = srf_fld_out(j,i) + lm_dwrlwf(j,i)
          end do
        end if
        if ( associated(srf_sina_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_sina_out(j,i) = srf_sina_out(j,i) + lm_solinc(j,i)
          end do
        end if
        if ( associated(srf_snowmelt_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_snwm(ns,j,i)
            end do
            srf_snowmelt_out(j,i) = srf_snowmelt_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(srf_taux_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_taux(ns,j,i)
            end do
            srf_taux_out(j,i) = srf_taux_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(srf_tauy_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_tauy(ns,j,i)
            end do
            srf_tauy_out(j,i) = srf_tauy_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(srf_evpot_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_ldmsk(j,i) == 0 ) then
              srf_evpot_out(j,i) = 0.0_rkx
            else
              tas = d_zero
              ps = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                tas = tas + lms_t2m(ns,j,i)
                ps = ps + lms_sfcp(ns,j,i)
              end do
              tas = tas*rdnnsg
              ps = ps*rdnnsg
              es = pfesatl(tas,ps)
              qs = pfqsatl(tas,ps)
              qas = lm_q2m(j,i)
              uas = lm_w10m(j,i)
              rh = min(max((qas/qs),d_zero),d_one)
              desdt = pfesdtl(tas)
              sws = lm_rswf(j,i)
              lws = lm_rlwf(j,i)
              srf_evpot_out(j,i) = srf_evpot_out(j,i) + &
                 evpt_fao(ps,tas,uas,rh*es,es,desdt,sws,lws)
            end if
          end do
        end if
      end if
      if ( ifsub ) then
        rnsrf_for_subfrq = rnsrf_for_subfrq + 1.0_rkx
        call reorder_add_subgrid(lms%sfcp,sub_ps_out)
        if ( associated(sub_evp_out) ) &
          call reorder_add_subgrid(lms%evpr,sub_evp_out)
        if ( associated(sub_scv_out) ) &
          call reorder_add_subgrid(lms%sncv,sub_scv_out,mask=lm%ldmsk1)
        if ( associated(sub_sena_out) ) &
          call reorder_add_subgrid(lms%sent,sub_sena_out)
        if ( associated(sub_srunoff_out) ) &
          call reorder_add_subgrid(lms%srnof,sub_srunoff_out,lm%ldmsk1)
        if ( associated(sub_trunoff_out) ) &
          call reorder_add_subgrid(lms%trnof,sub_trunoff_out,lm%ldmsk1)
      end if
      if ( ifshf ) then
        if ( associated(shf_pcpmax_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_prcp(ns,j,i)
            end do
            shf_pcpmax_out(j,i) = max(shf_pcpmax_out(j,i), xsum*rdnnsg)
          end do
        end if
        if ( associated(shf_pcpavg_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_prcp(ns,j,i)
            end do
            shf_pcpavg_out(j,i) = shf_pcpavg_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(shf_pcprcv_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            shf_pcprcv_out(j,i) = shf_pcprcv_out(j,i) + &
              (lm_cvrain(j,i)+lm_csrate(j,i))*syncro_srf%rw
          end do
        end if
        if ( associated(shf_twetb_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            tas = d_zero
            ps = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              tas = tas + lms_t2m(ns,j,i)
              ps = ps + lms_sfcp(ns,j,i)
            end do
            tas = tas*rdnnsg
            ps = ps*rdnnsg
            qs = pfqsatl(tas,ps)
            qas = lm_q2m(j,i)
            rh = min(max((qas/qs),d_zero),d_one)*100.0_rkx
            ! Stull (2011) wet bulb temperature: T in Celsius
            tas = tas - tzero
            shf_twetb_out(j,i) = max(shf_twetb_out(j,i), tzero + &
              tas * atan(0.151977_rkx * sqrt(rh + 8.313659_rkx)) + &
                    atan(tas + rh) - atan(rh - 1.676331_rkx) + &
                    0.00391838_rkx * rh**(3.0_rkx/2.0_rkx) * &
                    atan(0.023101_rkx * rh) - 4.686035_rkx)
          end do
        end if
        if ( associated(shf_t2m_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_t2m(ns,j,i)
            end do
            shf_t2m_out(j,i,1) = xsum*rdnnsg
          end do
        end if
      else
        if ( ifsrf ) then
          if ( associated(srf_pcpmax_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2 )
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_prcp(ns,j,i)
              end do
              srf_pcpmax_out(j,i) = max(srf_pcpmax_out(j,i), xsum*rdnnsg)
            end do
          end if
          if ( associated(srf_twetb_out) ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2 )
              tas = d_zero
              ps = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                tas = tas + lms_t2m(ns,j,i)
                ps = ps + lms_sfcp(ns,j,i)
              end do
              tas = tas*rdnnsg
              ps = ps*rdnnsg
              qs = pfqsatl(tas,ps)
              qas = lm_q2m(j,i)
              rh = min(max((qas/qs),d_zero),d_one)*100.0_rkx
              ! Stull (2011) wet bulb temperature: T in Celsius
              tas = tas - tzero
              srf_twetb_out(j,i) = max(srf_twetb_out(j,i), tzero + &
                tas * atan(0.151977_rkx * sqrt(rh + 8.313659_rkx)) + &
                      atan(tas + rh) - atan(rh - 1.676331_rkx) + &
                      0.00391838_rkx * rh**(3.0_rkx/2.0_rkx) * &
                      atan(0.023101_rkx * rh) - 4.686035_rkx)
            end do
          end if
        end if
      end if
      if ( ifsts ) then
        rnsrf_for_day = rnsrf_for_day + 1.0_rkx
        if ( associated(sts_tgmax_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_tsfc(ns,j,i)
            end do
            sts_tgmax_out(j,i) = max(sts_tgmax_out(j,i), xsum*rdnnsg)
          end do
        end if
        if ( associated(sts_tgmin_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_tsfc(ns,j,i)
            end do
            sts_tgmin_out(j,i) = min(sts_tgmin_out(j,i), xsum*rdnnsg)
          end do
        end if
        if ( associated(sts_t2max_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_t2m(ns,j,i)
            end do
            sts_t2max_out(j,i,1) = max(sts_t2max_out(j,i,1), xsum*rdnnsg)
          end do
        end if
        if ( associated(sts_t2min_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_t2m(ns,j,i)
            end do
            sts_t2min_out(j,i,1) = min(sts_t2min_out(j,i,1), xsum*rdnnsg)
          end do
        end if
        if ( associated(sts_t2min_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_t2m(ns,j,i)
            end do
            sts_t2avg_out(j,i,1) = sts_t2avg_out(j,i,1) + xsum*rdnnsg
          end do
        end if
        if ( associated(sts_w10max_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            sts_w10max_out(j,i,1) = max(sts_w10max_out(j,i,1), &
              sqrt(lm_u10m(j,i)**2+lm_v10m(j,i)**2))
          end do
        end if
        if ( associated(sts_pcpmax_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_prcp(ns,j,i)
            end do
            sts_pcpmax_out(j,i) = max(sts_pcpmax_out(j,i), xsum*rdnnsg)
          end do
        end if
        if ( associated(sts_pcpavg_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_prcp(ns,j,i)
            end do
            sts_pcpavg_out(j,i) = sts_pcpavg_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(sts_psmin_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            sts_psmin_out(j,i) = min(sts_psmin_out(j,i),lm_sfps(j,i))
          end do
        end if
        if ( associated(sts_psavg_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            sts_psavg_out(j,i) = sts_psavg_out(j,i) + lm_sfps(j,i)
          end do
        end if
        if ( associated(sts_srunoff_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_srnof(ns,j,i)
            end do
            sts_srunoff_out(j,i) = sts_srunoff_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(sts_trunoff_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_trnof(ns,j,i)
            end do
            sts_trunoff_out(j,i) = sts_trunoff_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(sts_sund_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_rswf(j,i) > 120.0_rkx ) then
              sts_sund_out(j,i) = sts_sund_out(j,i) + dtbat
            end if
          end do
        end if
        if ( associated(sts_wsgsmax_out) ) then
          call compute_maxgust(lm%u10m,lm%v10m, &
                               lm%uatm,lm%vatm, &
                               lm%hpbl,sts_wsgsmax_out)
        end if
      end if
      if ( iflak ) then
        rnsrf_for_lakfrq = rnsrf_for_lakfrq + 1.0_rkx
        if ( associated(lak_tpr_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_prcp(ns,j,i)
            end do
            lak_tpr_out(j,i) = lak_tpr_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(lak_scv_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_sncv(ns,j,i)
            end do
            lak_scv_out(j,i) = lak_scv_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(lak_sena_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_sent(ns,j,i)
            end do
            lak_sena_out(j,i) = lak_sena_out(j,i) + xsum*rdnnsg
          end do
        end if
        if ( associated(lak_flw_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            lak_flw_out(j,i) = lak_flw_out(j,i) + lm_rlwf(j,i)
          end do
        end if
        if ( associated(lak_fsw_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            lak_fsw_out(j,i) = lak_fsw_out(j,i) + lm_rswf(j,i)
          end do
        end if
        if ( associated(lak_fld_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            lak_fld_out(j,i) = lak_fld_out(j,i) + lm_dwrlwf(j,i)
          end do
        end if
        if ( associated(lak_sina_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            lak_sina_out(j,i) = lak_sina_out(j,i) + lm_solinc(j,i)
          end do
        end if
        if ( associated(lak_evp_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_evpr(ns,j,i)
            end do
            lak_evp_out(j,i) = lak_evp_out(j,i) + xsum*rdnnsg
          end do
        end if
      end if
    end if

    ! Those are for the output, but collected only at POINT in time
    if ( alarm_out_atm%will_act(dtsrf) ) then
      if ( ifatm ) then
        if ( associated(atm_tgb_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_tgbb(ns,j,i)
            end do
            atm_tgb_out(j,i) = xsum*rdnnsg
          end do
        end if
        if ( associated(atm_smw_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, &
                          n = 1:num_soil_layers )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_sw(ns,j,i,n)
              end do
              atm_smw_out(j,i,n) = xsum*rdnnsg
            else
              atm_smw_out(j,i,n) = dmissval
            end if
          end do
        end if
#ifdef CLM45
        if ( associated(atm_tsoil_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, &
                          n = 1:num_soil_layers )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_tsoi(ns,j,i,n)
              end do
              atm_tsoil_out(j,i,n) = xsum*rdnnsg
            else
              atm_tsoil_out(j,i,n) = dmissval
            end if
          end do
        end if
#endif
        if ( associated(atm_mrso_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do nl = 1, num_soil_layers
                !$acc loop seq
                do ns = 1, nnsg
                  xsum = xsum + lms_sw(ns,j,i,nl)
                end do
              end do
              atm_mrso_out(j,i) = xsum*rdnnsg
            else
              atm_mrso_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(atm_snw_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_ldmsk(j,i) > 0 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_sncv(ns,j,i)
              end do
              atm_snw_out(j,i) = xsum*rdnnsg
            else
              atm_snw_out(j,i) = dmissval
            end if
          end do
        end if
      end if
    end if

    if ( alarm_out_srf%will_act(dtsrf) ) then

      if ( ifsrf ) then
        if ( associated(srf_uvdrag_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_drag(ns,j,i)
            end do
            srf_uvdrag_out(j,i) = xsum*rdnnsg
          end do
        end if
        if ( associated(srf_ustar_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_ustar(ns,j,i)
            end do
            srf_ustar_out(j,i) = xsum*rdnnsg
          end do
        end if
        if ( associated(srf_zo_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_zo(ns,j,i)
            end do
            srf_zo_out(j,i) = xsum*rdnnsg
          end do
        end if
        if ( associated(srf_rhoa_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_rhoa(ns,j,i)
            end do
            srf_rhoa_out(j,i) = xsum*rdnnsg
          end do
        end if
        if ( associated(srf_tg_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_tsfc(ns,j,i)
            end do
            srf_tg_out(j,i) = xsum*rdnnsg
          end do
        end if
        if ( associated(srf_tlef_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_tlef(ns,j,i)
              end do
              srf_tlef_out(j,i) = xsum*rdnnsg
            else
              srf_tlef_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(srf_aldirs_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_aldirs_out(j,i) = lm_swdiralb(j,i)
          end do
        end if
        if ( associated(srf_aldifs_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_aldifs_out(j,i) = lm_swdifalb(j,i)
          end do
        end if
        if ( associated(srf_seaice_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_sfice(ns,j,i)
            end do
            srf_seaice_out(j,i) = xsum*rdnnsg
          end do
        end if
        if ( associated(srf_t2m_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_t2m_out(j,i,1) = lm_t2m(j,i)
          end do
        end if
        if ( associated(srf_q2m_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_q2m_out(j,i,1) = lm_q2m(j,i)
          end do
        end if
        if ( associated(srf_rh2m_out) ) then
          !$acc kernels
          srf_rh2m_out = d_zero
          !$acc end kernels
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            !$acc loop seq
            do n = 1, nnsg
              qas = lms_q2m(n,j,i)
              tas = lms_t2m(n,j,i)
              ps = lms_sfcp(n,j,i)
              qs = pfqsats(tas,ps)
              srf_rh2m_out(j,i,1) = srf_rh2m_out(j,i,1) + &
                            min(max((qas/qs),rhmin),rhmax)*d_100
            end do
          end do
          !$acc kernels
          srf_rh2m_out = srf_rh2m_out * rdnnsg
          !$acc end kernels
        end if
        if ( associated(srf_u10m_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_u10m_out(j,i,1) = lm_u10m(j,i)
          end do
        end if
        if ( associated(srf_v10m_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            srf_v10m_out(j,i,1) = lm_v10m(j,i)
          end do
        end if
        if ( associated(srf_smw_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, &
                          n = 1:num_soil_layers )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_sw(ns,j,i,n)
              end do
              srf_smw_out(j,i,n) = xsum*rdnnsg
            else
              srf_smw_out(j,i,n) = dmissval
            end if
          end do
        end if
        if ( associated(srf_htindx_out) ) then
#ifdef STDPAR_FIXED
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
#else
          !$acc parallel loop collapse(2) gang vector
          do i = ici1, ici2
          do j = jci1, jci2
#endif
            tas = d_zero
            ps = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              tas = tas + lms_t2m(ns,j,i)
              ps = ps + lms_sfcp(ns,j,i)
            end do
            tas = tas*rdnnsg
            ps = ps*rdnnsg
            qs = pfqsatl(tas,ps)
            qas = lm_q2m(j,i)
            rh = min(max((qas/qs),d_zero),d_one)
            srf_htindx_out(j,i) = heatindex(tas,rh)
#ifndef STDPAR_FIXED
          end do
#endif
          end do
        end if
#ifdef CLM45
        if ( associated(srf_hfso_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_hfso(ns,j,i)
            end do
            srf_hfso_out(j,i) = xsum*rdnnsg
          end do
        end if
        ! Soil water and ice in the top 10 cm (CMOR mrsos, mrfsos)
        if ( associated(srf_mrsos_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              nval = 0
              !$acc loop seq
              do ns = 1, nnsg
                ! CLM has no soil water in all lake or urban cells
                if ( lms_tsw(ns,j,i) < 0.1_rkx*dmissval ) then
                  xsum = xsum + lms_tsw(ns,j,i)
                  nval = nval + 1
                end if
              end do
              if ( nval > 0 ) then
                srf_mrsos_out(j,i) = xsum/real(nval,rkx)
              else
                srf_mrsos_out(j,i) = dmissval
              end if
            else
              srf_mrsos_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(srf_mrfsos_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_sice10(ns,j,i)
              end do
              srf_mrfsos_out(j,i) = xsum*rdnnsg
            else
              srf_mrfsos_out(j,i) = dmissval
            end if
          end do
        end if
        ! Column totals of soil water and soil ice
        if ( associated(srf_mrso_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do nl = 1, num_soil_layers
                !$acc loop seq
                do ns = 1, nnsg
                  xsum = xsum + lms_sw(ns,j,i,nl)
                end do
              end do
              srf_mrso_out(j,i) = xsum*rdnnsg
            else
              srf_mrso_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(srf_mrfso_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do nl = 1, num_soil_layers
                !$acc loop seq
                do ns = 1, nnsg
                  xsum = xsum + lms_sice(ns,j,i,nl)
                end do
              end do
              srf_mrfso_out(j,i) = xsum*rdnnsg
            else
              srf_mrfso_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(srf_mrsfl_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, &
                          n = 1:num_soil_layers )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_sice(ns,j,i,n)
              end do
              srf_mrsfl_out(j,i,n) = xsum*rdnnsg
            else
              srf_mrsfl_out(j,i,n) = dmissval
            end if
          end do
        end if
        ! Snow depth (m) and snow area percentage
        if ( associated(srf_snd_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_snd(ns,j,i)
              end do
              srf_snd_out(j,i) = xsum*rdnnsg
            else
              srf_snd_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(srf_snc_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_snc(ns,j,i)
              end do
              srf_snc_out(j,i) = xsum*rdnnsg*d_100
            else
              srf_snc_out(j,i) = dmissval
            end if
          end do
        end if
        if ( associated(srf_tsoil_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, &
                          n = 1:num_soil_layers )
            if ( lm_ldmsk(j,i) == 1 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_tsoi(ns,j,i,n)
              end do
              srf_tsoil_out(j,i,n) = xsum*rdnnsg
            else
              srf_tsoil_out(j,i,n) = dmissval
            end if
          end do
        end if
#endif
        if ( associated(srf_mslp_out) ) then
          call mslp
          !$acc kernels
          srf_mslp_out(jci1:jci2,ici1:ici2) = slp(jci1:jci2,ici1:ici2)
          !$acc end kernels
        end if
      end if

      if ( ifsub ) then
        if ( associated(sub_uvdrag_out) ) &
          call reorder_subgrid(lms%drag,sub_uvdrag_out)
        if ( associated(sub_tg_out) ) &
          call reorder_subgrid(lms%tgbb,sub_tg_out)
        if ( associated(sub_tlef_out) ) &
          call reorder_subgrid(lms%tlef,sub_tlef_out,mask=lm%ldmsk1)
        if ( associated(sub_u10m_out) ) &
          call reorder_subgrid(lms%u10m,sub_u10m_out)
        if ( associated(sub_v10m_out) ) &
          call reorder_subgrid(lms%v10m,sub_v10m_out)
        if ( associated(sub_t2m_out) ) &
          call reorder_subgrid(lms%t2m,sub_t2m_out)
        if ( associated(sub_q2m_out) ) &
          call reorder_subgrid(lms%q2m,sub_q2m_out)
        if ( associated(sub_smw_out) ) then
          call reorder_subgrid(lms%sw,sub_smw_out,lm%ldmsk1)
        end if
      end if

      if ( iflak ) then
        if ( associated(lak_tg_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              xsum = xsum + lms_tgbb(ns,j,i)
            end do
            lak_tg_out(j,i) = xsum*rdnnsg
          end do
        end if
        if ( associated(lak_aldirs_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            lak_aldirs_out(j,i) = lm_swdiralb(j,i)
          end do
        end if
        if ( associated(lak_aldifs_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            lak_aldifs_out(j,i) = lm_swdifalb(j,i)
          end do
        end if
        if ( associated(lak_ice_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            xsum = d_zero
            !$acc loop seq
            do ns = 1, nnsg
              if ( lms_lakmsk(ns,j,i) ) then
                xsum = xsum + lms_sfice(ns,j,i)
              end if
            end do
            lak_ice_out(j,i) = xsum*rdnnsg
          end do
        end if
        if ( associated(lak_tlake_out) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:ndpmax )
            if ( lm_iveg(j,i) == 14 ) then
              xsum = d_zero
              !$acc loop seq
              do ns = 1, nnsg
                xsum = xsum + lms_tlake(ns,j,i,k)
              end do
              lak_tlake_out(j,i,k) = tzero + xsum*rdnnsg
            end if
          end do
        end if
      end if

    end if ! IF output time

    ! Reset also accumulation for deposition fluxes
    if ( ichem == 1 ) then
      !$acc kernels
      lm_wetdepflx(:,:,:) = d_zero
      lm_drydepflx(:,:,:) = d_zero
      !$acc end kernels
    end if

    ! Reset accumulation from precip and cumulus
    !$acc kernels
    lm_lsrain(:,:) = d_zero
    lm_cvrain(:,:) = d_zero
    lm_snwrat(:,:) = d_zero
    lm_csrate(:,:) = d_zero
    lm_grprat(:,:) = d_zero
    lm_hairat(:,:) = d_zero
    !$acc end kernels

  end subroutine collect_output

  subroutine mslp
    implicit none
    integer(ik4) :: i, j, n
    integer(ik4), parameter :: niter = 20
    real(rkx), dimension(jci1:jci2,ici1:ici2) :: mask
    real(rkx), parameter :: alpha = lrate*rgas/egrav
    real(rkx) :: maxv, minv, mval, themin, themax
    real(rkx) :: tstar, t0, alph, beta

    do concurrent ( j = jce1:jce2, i = ice1:ice2 )
      slp(j,i) = lm%sfps(j,i)
    end do
#ifdef OPENACC
    themin = huge(d_zero)
    themax = -huge(d_zero)
    !$acc parallel loop collapse(2) reduction(min:themin) reduction(max:themax)
    do i = ice1, ice2
      do j = jce1, jce2
        themin = min(themin,slp(j,i))
        themax = max(themax,slp(j,i))
      end do
    end do
#else
    themin = minval(slp(jce1:jce2,ice1:ice2))
    themax = maxval(slp(jce1:jce2,ice1:ice2))
#endif
    call minall(themin,minv)
    call maxall(themax,maxv)
    mval = (d_half*(maxv-minv))
    call exchange(slp,1,jce1,jce2,ice1,ice2)
    ! A constant surface pressure has no curvature: the mask is zero
    if ( mval > tiny(mval) ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        mask(j,i) = (slp(j,i-1)+slp(j,i+1) + &
                     slp(j-1,i)+slp(j+1,i) - &
                     4.0_rkx*slp(j,i))/mval
      end do
    else
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        mask(j,i) = d_zero
      end do
    end if
    !
    ! ECMWF method, section 3.1.b of Trenberth, Berry and Buja (1993),
    ! NCAR/TN-396+STR: the lowest level temperature is extrapolated to
    ! the surface (T*); if the sea level temperature T0 would be warmer
    ! than 290.5 K the lapse rate is reduced to reach 290.5 K (T* <= 290.5)
    ! or set to zero with T* averaged with 290.5 K; a cold T* (< 255 K) is
    ! averaged with 255 K. lm%ht is the surface geopotential.
    !
    do concurrent ( j = jce1:jce2, i = ice1:ice2 )
      if ( abs(lm%ht(j,i)) < 1.0e-4_rkx*egrav ) cycle
      tstar = lm%tatm(j,i) * &
              (d_one + alpha*(lm%sfps(j,i)/lm%patm(j,i) - d_one))
      t0 = tstar + lrate*lm%ht(j,i)*regrav
      if ( tstar <= 290.5_rkx .and. t0 > 290.5_rkx ) then
        alph = rgas*(290.5_rkx-tstar)/lm%ht(j,i)
      else if ( tstar > 290.5_rkx .and. t0 > 290.5_rkx ) then
        alph = d_zero
        tstar = d_half*(290.5_rkx+tstar)
      else
        alph = alpha
        if ( tstar < 255.0_rkx ) then
          tstar = d_half*(255.0_rkx+tstar)
        end if
      end if
      beta = lm%ht(j,i)/(rgas*tstar)
      slp(j,i) = slp(j,i) * &
           exp(beta*(d_one - d_half*alph*beta + ((alph*beta)**2)/3.0_rkx))
    end do
    ! Jacobi Filtering
    do n = 1, niter
      call exchange(slp,1,jce1,jce2,ice1,ice2)
      do concurrent( j =jci1:jci2, i = ici1:ici2 )
        slp1(j,i) = d_rfour*(slp(j,i-1)+slp(j,i+1) + &
                             slp(j-1,i)+slp(j+1,i)-mask(j,i))
      end do
      if ( ma%has_bdyleft ) then
        do concurrent ( i = ici1:ici2 )
          slp1(jce1,i) = slp1(jci1,i)
        end do
      end if
      if ( ma%has_bdyright ) then
        do concurrent ( i = ici1:ici2 )
          slp1(jce2,i) = slp1(jci2,i)
        end do
      end if
      if ( ma%has_bdybottom ) then
        do concurrent ( j = jce1:jce2 )
          slp1(j,ice1) = slp1(j,ici1)
        end do
      end if
      if ( ma%has_bdytop ) then
        do concurrent ( j = jce1:jce2 )
          slp1(j,ice2) = slp1(j,ici2)
        end do
      end if
      ! update
      do concurrent( j =jce1:jce2, i = ice1:ice2 )
        slp(j,i) = slp1(j,i)
      end do
    end do
  end subroutine mslp

  subroutine compute_maxgust(u10,v10,ua,va,zpbl,gust)
    implicit none
    real(rkx), dimension(:,:), pointer, contiguous, intent(in) :: u10, v10
    real(rkx), dimension(:,:), pointer, contiguous, intent(in) :: ua, va
    real(rkx), dimension(:,:), pointer, contiguous, intent(in) :: zpbl
    real(rkx), dimension(:,:), pointer, contiguous, intent(inout) :: gust
    integer(ik4) :: i, j
    real(rkx) :: delwind, spd1, spd2

    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      spd1 = sqrt(u10(j,i)**2+v10(j,i)**2)
      spd2 = sqrt(ua(j,i)**2+va(j,i)**2)
      delwind = (spd2-spd1)*(1.0_rkx-min(0.5_rkx,zpbl(j,i)/2000.0_rkx))
      gust(j,i) = max(gust(j,i),spd1+delwind)
    end do
  end subroutine compute_maxgust

#include <saturation.inc>
#include <evpt.inc>
#include <wlh.inc>

end module mod_lm_interface
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
