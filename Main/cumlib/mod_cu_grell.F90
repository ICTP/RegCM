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
!
! Grell convection: the Grell-Freitas-Li (GFL) scheme of WRF 4.8.1, from
! https://github.com/NOAA-GSL/GFL (commit 80d7b70), Apache License 2.0,
! Copyright 2026, NOAA, CU/CIRES. The deep and shallow routines are the
! GFL ones (OpenACC directives removed, lines folded), with the physical
! constants and the saturation vapour pressure of RegCM; the driver
! cuparan follows the WRF driver module_cu_gfl_wrf.F90.
!
! Grell, G.A. and Freitas, S.R.: A scale and aerosol aware stochastic
!   convective parameterization for weather and air quality modeling,
!   Atmos. Chem. Phys., 14, 5233-5250, 2014.
! Freitas, S.R., Grell, G.A., and Li, H.: The Grell-Freitas (GF)
!   convection parameterization: recent developments, extensions, and
!   applications, Geosci. Model Dev., 14, 5393-5411, 2021.
!
module mod_cu_grell

  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
#ifdef DEBUG
  use mod_service, only : dbgslen, time_begin, time_end
#endif
  use mod_dynparam, only : ici1, ici2, idynamic, jci1, jci2, kz, kzp1
  use mod_memutil, only : getmem
  use mod_cu_common, only : cu_cldfrc, cu_cldlwc, cu_cloud_fraction, &
      cu_cloud_water, cu_convpr, cu_kbot, cu_ktop, cu_prate, cu_qdetr, &
      cu_qten, cu_tten, cu_uten, cu_vten, cuscheme, total_precip_points, &
      cu_qdetrl, cu_rrate, cu_srate
  use mod_constants, only : d_zero, d_one, d_half, d_r100, dlowval, &
      regrav, egrav, cpd, wlhv, wlhf, rgas, rwat, ep1, ep2, tzero, mathpi
  use mod_runparams, only : iqv, iqc, iqi, ichem, dx, dtcum, ipptls
  use mod_runparams, only : dtsec, lcuforcing
  use mod_runparams, only : grell_closure, grell_shallow, grell_clwdet
  use mod_runparams, only : grell_entr
  use mod_runparams, only : grell_edtmin, grell_edtmax
  use mod_runparams, only : grell_tcrit, grell_c0_shal
  use mod_runparams, only : grell_clwdet_shal, grell_entr_shal
  use mod_runparams, only : kfac_deep, kfac_shal, k2_const, iconvcf
  use mod_regcm_types, only : mod_2_cum
  use mod_stdio, only : stderr

  implicit none

  private

  public :: allocate_mod_cu_grell, cuparan

  ! In-cloud water (kg/kg) of the cover of the detrained condensate for
  ! the prognostic cloud fraction
  real(rkx), public, parameter :: qcov_grell = 4.0e-3_rkx

  ! Deep autoconversion rate (1/m) over ocean and land
  real(rkx), parameter :: grell_c0_ocn = 0.004_rkx
  real(rkx), parameter :: grell_c0_lnd = 0.002_rkx
  ! Deep: max depth (hPa) of the capping inversion
  real(rkx), parameter :: grell_capmax = 75.0_rkx
  ! Deep: rain evaporation factor
  real(rkx), parameter :: grell_evfact = 0.25_rkx

  ! Driver parameters, as in the WRF driver
  real(rkx), parameter :: ccnclean = 250.0_rkx
  real(rkx), parameter :: ccn_const = 1500.0_rkx
  real(rkx), parameter :: qmin_drv = 1.0e-8_rkx

  ! GFL module parameters
  real(rkx), parameter :: qamin = 1.0e-32_rkx
  real(rkx), parameter :: kfr = 0.9_rkx
  real(rkx), parameter :: epsx = 1.0e2_rkx
  real(rkx), parameter :: alpha_dd = 45.0_rkx
  ! Parameter to turn on or off evaporation of rainwater as done in sas
  integer(ik4), parameter :: irainevap = 1
  integer(ik4), parameter :: use_fct = 1
  ! Max allowed fractional coverage (frh_thresh)
  real(rkx), parameter :: frh_thresh = 0.9_rkx
  ! Rh threshold. if fractional coverage ~ frh_thres, do not use cupa any
  ! further
  real(rkx), parameter :: rh_thresh = 0.97_rkx
  ! Tuning constant for j. brown closure (ichoice = 4,5,6)
  real(rkx), parameter :: betajb = 1.2_rkx
  ! Tuning for shallow and mid convection. ec uses 1.5
  integer(ik4), parameter :: use_excess = 0
  real(rkx), parameter :: fluxtune = 1.5_rkx
  ! Flag to turn off or modify mom transport by downdrafts
  real(rkx), parameter :: pgcd = 0.1_rkx
  !
  ! Aerosol awareness, do not use yet!
  ! autoconv: 2
  ! aeroevap: 3
  integer(ik4), parameter :: autoconv = 1
  integer(ik4), parameter :: aeroevap = 1
  real(rkx), parameter :: scav_factor = 0.5_rkx

  real(rkx), parameter :: dx_thresh = 6500.0_rkx
  ! Still 16 ensembles for clousres
  integer(ik4), parameter :: maxens3 = 16
  ! Which coldpool version to use
  ! 1 = momentum impact, 2 = sf flx impact, 3 = both, (1) and (2)
  ! 4 = full implement, not working yet...
  integer(ik4), parameter :: icoldpool = 0

  !---meltglac-------------------------------------------------
  ! <- turn on/off ice phase/melting
  ! t_ice: < k
  logical, parameter :: melt_glac = .true.
  real(rkx), parameter :: t_ice = 250.16_rkx
  !---meltglac-------------------------------------------------

  ! Points of the scheme (fixed in a run: the scheme of each point depends
  ! on the land mask only)
  integer(ik4) :: nap = 0
  integer(ik4), dimension(:), pointer, contiguous :: iac, jac

  ! Columns, level 1 at the surface (GFL convention)
  real(rkx), dimension(:,:), pointer, contiguous :: zo, t2d, q2d, tn, qo, po, us
  real(rkx), dimension(:,:), pointer, contiguous :: vs, qc2d, qi2d, rhoi, dhdt
  real(rkx), dimension(:,:), pointer, contiguous :: omeg, tshall, qshall, outt
  real(rkx), dimension(:,:), pointer, contiguous :: outq, outqc, outu, outv
  real(rkx), dimension(:,:), pointer, contiguous :: cupclw, cnvwt, zuo, zdo, zdm
  real(rkx), dimension(:,:), pointer, contiguous :: outts, outqs, outqcs, outus
  real(rkx), dimension(:,:), pointer, contiguous :: outvs, cupclws, cnvwts, zus
  real(rkx), dimension(:,:), pointer, contiguous :: subten_h, subten_q, subten_t
  real(rkx), dimension(:,:), pointer, contiguous :: subten_u, subten_v, forcing
  real(rkx), dimension(:,:), pointer, contiguous :: rand_clos
  real(rkx), dimension(:), pointer, contiguous :: ter11, psur, xlandi, hfxi
  real(rkx), dimension(:), pointer, contiguous :: qfxi, dxi, mconv, ccn, edto
  real(rkx), dimension(:), pointer, contiguous :: edtm, xmb, xmbm, xmbs, pret
  real(rkx), dimension(:), pointer, contiguous :: prets, frh_out, frh_out_far
  ! Frozen fraction of the deep precipitation pret
  real(rkx), dimension(:), pointer, contiguous :: pfrz
  real(rkx), dimension(:), pointer, contiguous :: frhs, vcpool, rand_mom
  real(rkx), dimension(:), pointer, contiguous :: rand_vmas, mc_thresh, f_thresh
  real(rkx), dimension(:), pointer, contiguous :: cap_suppress_j
  integer(ik4), dimension(:), pointer, contiguous :: kpbli, kbcon, ktop, k22
  integer(ik4), dimension(:), pointer, contiguous :: jmin, ierr, csum, kbcons
  integer(ik4), dimension(:), pointer, contiguous :: ktops, k22s, ierrs
  character(len=50), dimension(:), allocatable :: ierrc, ierrcs
  ! Tracers: not transported by the scheme here
  integer(ik4), parameter :: nchem = 1
  real(rkx), dimension(:,:,:), allocatable :: chem3d
  real(rkx), dimension(:,:), allocatable :: wetdpc
  real(rkx), dimension(nchem) :: fscav

  contains

  subroutine allocate_mod_cu_grell
    implicit none
    integer(ik4) :: i, j, ncp
    ncp = (jci2-jci1+1)*(ici2-ici1+1)
    call getmem(iac,1,ncp,'cu_grell:iac')
    call getmem(jac,1,ncp,'cu_grell:jac')
    nap = 0
    do i = ici1, ici2
      do j = jci1, jci2
        if ( cuscheme(j,i) == 2 ) then
          nap = nap + 1
          iac(nap) = i
          jac(nap) = j
        end if
      end do
    end do
    if ( nap == 0 ) return
    call getmem(zo,1,nap,1,kz,'cu_grell:zo')
    call getmem(t2d,1,nap,1,kz,'cu_grell:t2d')
    call getmem(q2d,1,nap,1,kz,'cu_grell:q2d')
    call getmem(tn,1,nap,1,kz,'cu_grell:tn')
    call getmem(qo,1,nap,1,kz,'cu_grell:qo')
    call getmem(po,1,nap,1,kz,'cu_grell:po')
    call getmem(us,1,nap,1,kz,'cu_grell:us')
    call getmem(vs,1,nap,1,kz,'cu_grell:vs')
    call getmem(qc2d,1,nap,1,kz,'cu_grell:qc2d')
    call getmem(qi2d,1,nap,1,kz,'cu_grell:qi2d')
    call getmem(rhoi,1,nap,1,kz,'cu_grell:rhoi')
    call getmem(dhdt,1,nap,1,kz,'cu_grell:dhdt')
    call getmem(omeg,1,nap,1,kz,'cu_grell:omeg')
    call getmem(tshall,1,nap,1,kz,'cu_grell:tshall')
    call getmem(qshall,1,nap,1,kz,'cu_grell:qshall')
    call getmem(outt,1,nap,1,kz,'cu_grell:outt')
    call getmem(outq,1,nap,1,kz,'cu_grell:outq')
    call getmem(outqc,1,nap,1,kz,'cu_grell:outqc')
    call getmem(outu,1,nap,1,kz,'cu_grell:outu')
    call getmem(outv,1,nap,1,kz,'cu_grell:outv')
    call getmem(cupclw,1,nap,1,kz,'cu_grell:cupclw')
    call getmem(cnvwt,1,nap,1,kz,'cu_grell:cnvwt')
    call getmem(zuo,1,nap,1,kz,'cu_grell:zuo')
    call getmem(zdo,1,nap,1,kz,'cu_grell:zdo')
    call getmem(zdm,1,nap,1,kz,'cu_grell:zdm')
    call getmem(outts,1,nap,1,kz,'cu_grell:outts')
    call getmem(outqs,1,nap,1,kz,'cu_grell:outqs')
    call getmem(outqcs,1,nap,1,kz,'cu_grell:outqcs')
    call getmem(outus,1,nap,1,kz,'cu_grell:outus')
    call getmem(outvs,1,nap,1,kz,'cu_grell:outvs')
    call getmem(cupclws,1,nap,1,kz,'cu_grell:cupclws')
    call getmem(cnvwts,1,nap,1,kz,'cu_grell:cnvwts')
    call getmem(zus,1,nap,1,kz,'cu_grell:zus')
    call getmem(subten_h,1,nap,1,kz,'cu_grell:subten_h')
    call getmem(subten_q,1,nap,1,kz,'cu_grell:subten_q')
    call getmem(subten_t,1,nap,1,kz,'cu_grell:subten_t')
    call getmem(subten_u,1,nap,1,kz,'cu_grell:subten_u')
    call getmem(subten_v,1,nap,1,kz,'cu_grell:subten_v')
    call getmem(forcing,1,nap,1,10,'cu_grell:forcing')
    call getmem(rand_clos,1,nap,1,4,'cu_grell:rand_clos')
    call getmem(ter11,1,nap,'cu_grell:ter11')
    call getmem(psur,1,nap,'cu_grell:psur')
    call getmem(xlandi,1,nap,'cu_grell:xlandi')
    call getmem(hfxi,1,nap,'cu_grell:hfxi')
    call getmem(qfxi,1,nap,'cu_grell:qfxi')
    call getmem(dxi,1,nap,'cu_grell:dxi')
    call getmem(mconv,1,nap,'cu_grell:mconv')
    call getmem(ccn,1,nap,'cu_grell:ccn')
    call getmem(edto,1,nap,'cu_grell:edto')
    call getmem(edtm,1,nap,'cu_grell:edtm')
    call getmem(xmb,1,nap,'cu_grell:xmb')
    call getmem(xmbm,1,nap,'cu_grell:xmbm')
    call getmem(xmbs,1,nap,'cu_grell:xmbs')
    call getmem(pret,1,nap,'cu_grell:pret')
    call getmem(prets,1,nap,'cu_grell:prets')
    call getmem(pfrz,1,nap,'cu_grell:pfrz')
    call getmem(frh_out,1,nap,'cu_grell:frh_out')
    call getmem(frh_out_far,1,nap,'cu_grell:frh_out_far')
    call getmem(frhs,1,nap,'cu_grell:frhs')
    call getmem(vcpool,1,nap,'cu_grell:vcpool')
    call getmem(rand_mom,1,nap,'cu_grell:rand_mom')
    call getmem(rand_vmas,1,nap,'cu_grell:rand_vmas')
    call getmem(mc_thresh,1,nap,'cu_grell:mc_thresh')
    call getmem(f_thresh,1,nap,'cu_grell:f_thresh')
    call getmem(cap_suppress_j,1,nap,'cu_grell:cap_suppress_j')
    call getmem(kpbli,1,nap,'cu_grell:kpbli')
    call getmem(kbcon,1,nap,'cu_grell:kbcon')
    call getmem(ktop,1,nap,'cu_grell:ktop')
    call getmem(k22,1,nap,'cu_grell:k22')
    call getmem(jmin,1,nap,'cu_grell:jmin')
    call getmem(ierr,1,nap,'cu_grell:ierr')
    call getmem(csum,1,nap,'cu_grell:csum')
    call getmem(kbcons,1,nap,'cu_grell:kbcons')
    call getmem(ktops,1,nap,'cu_grell:ktops')
    call getmem(k22s,1,nap,'cu_grell:k22s')
    call getmem(ierrs,1,nap,'cu_grell:ierrs')
    allocate(ierrc(nap), ierrcs(nap))
    allocate(chem3d(nap,kz,nchem), wetdpc(nap,nchem))
  end subroutine allocate_mod_cu_grell
  !
  ! Driver of the GFL scheme, after the WRF driver cu_grell_freitas_li.
  ! RegCM levels are top-down: column level k is RegCM level kzp1-k.
  !
  subroutine cuparan(m2c)
    implicit none
    type(mod_2_cum), intent(in) :: m2c
    integer(ik4) :: i, j, k, kk, n, ktf, kmax, ctype
    integer(ik4), parameter :: ipr = 0
    integer(ik4), parameter :: sub3d = 0
    integer(ik4), parameter :: dicycle = 0
    integer(ik4), parameter :: nranflag = 0
    integer(ik4), parameter :: do_capsuppress = 0
    ! Shallow closure: 2 Grant (2001), from the convective velocity of the
    ! surface fluxes. The boundary layer quasi-equilibrium closure (3, as
    ! WRF) needs the boundary layer forcing of the step, which is not
    ! there yet: the cumulus scheme runs before the boundary layer.
    integer(ik4), parameter :: ichoice_shal = 2
    real(rkx) :: dtime, dq, zh, mflx, qdet, cf, xt, xq, rnstep
    logical, parameter :: do_smoke_transport = .false.
#ifdef DEBUG
    character(len=dbgslen) :: subroutine_name = 'cuparan'
    integer(ik4), save :: idindx = 0
    call time_begin(subroutine_name,idindx)
#endif

    if ( nap == 0 ) then
#ifdef DEBUG
      call time_end(subroutine_name,idindx)
#endif
      return
    end if

    ! The forcing is applied over the cumulus time step
    dtime = dtcum
    rnstep = dtsec / dtcum
    ! The top layer is not used by the scheme
    ktf = kz - 1

    do n = 1, nap
      i = iac(n)
      j = jac(n)
      ter11(n) = max(d_zero,m2c%ht(j,i)*regrav)
      psur(n) = m2c%psf(j,i) * d_r100
      ! WRF land mask: 1 land, 2 water
      if ( m2c%ldmsk(j,i) == 1 ) then
        xlandi(n) = d_one
      else
        xlandi(n) = 2.0_rkx
      end if
      ! Surface sensible and latent heat flux (W/m2, upward positive)
      hfxi(n) = m2c%hfx(j,i)
      qfxi(n) = m2c%qfx(j,i) * wlhv
      dxi(n) = dx
      ccn(n) = ccn_const
      mconv(n) = d_zero
      edto(n) = d_zero
      edtm(n) = d_zero
      xmb(n) = d_zero
      xmbm(n) = d_zero
      xmbs(n) = d_zero
      pret(n) = d_zero
      prets(n) = d_zero
      pfrz(n) = d_zero
      frh_out(n) = d_zero
      frh_out_far(n) = d_zero
      frhs(n) = d_zero
      vcpool(n) = d_zero
      rand_mom(n) = d_zero
      rand_vmas(n) = d_zero
      mc_thresh(n) = d_zero
      f_thresh(n) = d_zero
      cap_suppress_j(n) = d_zero
      kbcon(n) = 0
      ktop(n) = 0
      k22(n) = 0
      jmin(n) = 0
      ierr(n) = 0
      csum(n) = 0
      kbcons(n) = 0
      ktops(n) = 0
      k22s(n) = 0
      ierrs(n) = 0
      ierrc(n) = ' '
      ierrcs(n) = ' '
    end do
    forcing(:,:) = d_zero
    rand_clos(:,:) = d_zero
    chem3d(:,:,:) = d_zero
    wetdpc(:,:) = d_zero
    fscav(:) = d_zero

    do k = 1, kz
      kk = kzp1 - k
      do n = 1, nap
        i = iac(n)
        j = jac(n)
        zo(n,k) = m2c%zas(j,i,kk) + ter11(n)
        t2d(n,k) = m2c%tas(j,i,kk)
        q2d(n,k) = max(m2c%qxas(j,i,kk,iqv),qmin_drv)
        po(n,k) = m2c%pas(j,i,kk) * d_r100
        us(n,k) = m2c%uas(j,i,kk)
        vs(n,k) = m2c%vas(j,i,kk)
        rhoi(n,k) = m2c%rhoas(j,i,kk)
        omeg(n,k) = m2c%wpas(j,i,kk)
        ! As in WRF, no cloud condensate in input
        qc2d(n,k) = d_zero
        qi2d(n,k) = d_zero
        ! Temperature and humidity with the forcing of the other processes
        if ( idynamic == 3 ) then
          xt = m2c%tten(j,i,kk)
          xq = m2c%qxten(j,i,kk,iqv)
          if ( lcuforcing ) then
            ! Dynamics and PBL averaged since the last cumulus call, and
            ! the radiative heating (as for Tiedtke)
            xt = xt + (m2c%tdyn(j,i,kk) + m2c%tpbl(j,i,kk)) * rnstep + &
                      m2c%heatrt(j,i,kk)
            xq = xq + (m2c%qdyn(j,i,kk) + m2c%qpbl(j,i,kk)) * rnstep
          end if
          tn(n,k) = t2d(n,k) + xt * dtime
          qo(n,k) = q2d(n,k) + xq * dtime
          dhdt(n,k) = cpd * xt + wlhv * xq
        else
          tn(n,k) = t2d(n,k) + m2c%tten(j,i,kk) / m2c%psb(j,i) * dtime
          qo(n,k) = q2d(n,k) + m2c%qxten(j,i,kk,iqv) / m2c%psb(j,i) * dtime
          dhdt(n,k) = (cpd * m2c%tten(j,i,kk) + &
                       wlhv * m2c%qxten(j,i,kk,iqv)) / m2c%psb(j,i)
        end if
        if ( tn(n,k) < 200.0_rkx ) tn(n,k) = t2d(n,k)
        if ( qo(n,k) < qmin_drv ) qo(n,k) = qmin_drv
        outt(n,k) = d_zero
        outq(n,k) = d_zero
        outqc(n,k) = d_zero
        outu(n,k) = d_zero
        outv(n,k) = d_zero
        cupclw(n,k) = d_zero
        cnvwt(n,k) = d_zero
        zuo(n,k) = d_zero
        zdo(n,k) = d_zero
        zdm(n,k) = d_zero
        outts(n,k) = d_zero
        outqs(n,k) = d_zero
        outqcs(n,k) = d_zero
        outus(n,k) = d_zero
        outvs(n,k) = d_zero
        cupclws(n,k) = d_zero
        cnvwts(n,k) = d_zero
        zus(n,k) = d_zero
        subten_h(n,k) = d_zero
        subten_q(n,k) = d_zero
        subten_t(n,k) = d_zero
        subten_u(n,k) = d_zero
        subten_v(n,k) = d_zero
      end do
    end do

    ! Level of the boundary layer top
    do n = 1, nap
      i = iac(n)
      j = jac(n)
      kpbli(n) = 2
      do k = 2, ktf
        zh = zo(n,k) - ter11(n)
        if ( zh > m2c%zpbl(j,i) ) then
          kpbli(n) = k
          exit
        end if
      end do
    end do

    ! Boundary layer forcing (shallow closure) in the boundary layer only;
    ! shallow convection sees the state before the forcing of the other
    ! processes, except in the boundary layer
    do k = 1, kz
      do n = 1, nap
        tshall(n,k) = t2d(n,k)
        qshall(n,k) = q2d(n,k)
        if ( k > kpbli(n) ) dhdt(n,k) = d_zero
      end do
    end do

    ! Moisture convergence by the vertical advection
    do k = 2, ktf
      do n = 1, nap
        dq = q2d(n,k) - q2d(n,k-1)
        mconv(n) = mconv(n) + omeg(n,k)*dq*regrav
      end do
    end do

    call cu_gfl_deep_run(nap,ktf,1,nap,1,kz,sub3d,dicycle,grell_closure,ipr, &
                         ccn,ccnclean,dtime,0,kpbli,dhdt,xlandi,zo,forcing, &
                         t2d,q2d,ter11,tn,qo,po,psur,us,vs,qc2d,qi2d,rhoi, &
                         hfxi,qfxi,dxi,mconv,omeg,csum,cnvwt,zuo,zdo,zdm,edto, &
                         edtm,xmb,xmbm,xmbs,pret,outu,outv,outt,outq,outqc, &
                         kbcon,ktop,cupclw,frh_out,frh_out_far,ierr,ierrc, &
                         nchem,fscav,chem3d,wetdpc,do_smoke_transport,vcpool, &
                         subten_h,subten_q,subten_t,subten_u,subten_v, &
                         rand_mom,rand_vmas,rand_clos,nranflag,do_capsuppress, &
                         cap_suppress_j,k22,jmin,mc_thresh,f_thresh,pfrz)
    call neg_check('deep',1,dtime,q2d,outq,subten_q,outt,subten_t,outu, &
                   subten_u,outv,subten_v,outqc,pret,1,nap,1,kz,nap,ktf,ktop)

    if ( grell_shallow ) then
      ! Shallow convection everywhere, independent of the deep one, as the
      ! CCPP driver (the WRF and MPAS drivers allow it only where the deep
      ! convection is active)
      call cu_gfl_sh_run(us,vs,zo,t2d,q2d,ter11,tshall,qshall,po,psur,dhdt, &
                         kpbli,rhoi,hfxi,qfxi,xlandi,ichoice_shal,dtime, &
                         dxi,frhs,zus,xmbs,kbcons,ktops,k22s,ierrs,ierrcs, &
                         outts,outqs,outqcs,outus,outvs,cnvwts,prets,cupclws, &
                         nap,ktf,1,nap,1,kz,ipr)
    end if

    ! Output: tendencies of temperature, water vapour, wind, and of
    ! cloud water (warmer than grell_tcrit) or ice
    do k = 1, kz
      kk = kzp1 - k
      do n = 1, nap
        i = iac(n)
        j = jac(n)
        cu_tten(j,i,kk) = outt(n,k) + outts(n,k)
        cu_qten(j,i,kk,iqv) = outq(n,k) + outqs(n,k)
        cu_uten(j,i,kk) = outu(n,k) + outus(n,k)
        cu_vten(j,i,kk) = outv(n,k) + outvs(n,k)
        qdet = outqc(n,k) + outqcs(n,k)
        if ( t2d(n,k) < grell_tcrit ) then
          cu_qten(j,i,kk,iqi) = qdet
          cu_qten(j,i,kk,iqc) = d_zero
        else
          cu_qten(j,i,kk,iqc) = qdet
          cu_qten(j,i,kk,iqi) = d_zero
        end if
        if ( ipptls == 2 ) then
          cu_qdetr(j,i,kk) = qdet
          ! liquid part: deep condensate with the liquid fraction of the
          ! deep updraft (get_partition_liq_ice), shallow all liquid
          cu_qdetrl(j,i,kk) = outqc(n,k)*satliqfrac(t2d(n,k)) + &
                              outqcs(n,k)
        end if
      end do
    end do

    ! Cloud base and top, convective cloud fraction and in cloud water
    do n = 1, nap
      i = iac(n)
      j = jac(n)
      if ( pret(n) + prets(n) > dlowval ) then
        kmax = max(ktop(n),ktops(n))
        if ( ierr(n) == 0 .and. ktop(n) > 1 ) then
          cu_kbot(j,i) = kzp1 - kbcon(n)
        else
          cu_kbot(j,i) = kzp1 - kbcons(n)
        end if
        cu_ktop(j,i) = kzp1 - kmax
        if ( ierr(n) == 0 .and. zo(n,ktop(n))-zo(n,kbcon(n)) > 2000.0_rkx ) then
          ctype = 1
        else
          ctype = 2
        end if
        do k = 1, kmax
          kk = kzp1 - k
          mflx = xmb(n)*zuo(n,k) + xmbs(n)*zus(n,k)
          if ( mflx > d_zero ) then
            cf = cu_cloud_fraction(iconvcf,ctype,mflx,zo(n,k)-ter11(n), &
                   abs(zo(n,min(k+1,kz))-zo(n,k)), &
                   kfac_deep,kfac_shal,k2_const)
            cu_cldfrc(j,i,kk) = cf
            cu_cldlwc(j,i,kk) = cu_cloud_water(mflx,cupclw(n,k)+cupclws(n,k), &
                   d_one,cf)
          end if
        end do
        cu_prate(j,i) = cu_prate(j,i) + pret(n) + prets(n)
        ! The deep precipitation is frozen if the scheme has not melted
        ! it, the shallow one is all liquid.
        cu_rrate(j,i) = cu_rrate(j,i) + pret(n)*(d_one-pfrz(n)) + prets(n)
        cu_srate(j,i) = cu_srate(j,i) + pret(n)*pfrz(n)
        total_precip_points = total_precip_points + 1
        ! Chemistry: constant convective precipitation rate below the top
        if ( ichem == 1 ) then
          do k = 1, kmax - 1
            cu_convpr(j,i,kzp1-k) = pret(n) + prets(n)
          end do
        end if
      end if
    end do
#ifdef DEBUG
    call time_end(subroutine_name,idindx)
#endif
  end subroutine cuparan
  !
  ! GFL scheme (deep and shallow), from module_cu_gfl_deep.F90 and
  ! module_cu_gfl_sh.F90
  !
  ! This is Grell-Freitas-Li deep convection scheme module
  !
  integer(ik4) function my_maxloc1d(a,n)
    implicit none
    real(rkx), dimension(:), intent(in) :: a
    integer(ik4), intent(in) :: n

    real(rkx) :: imaxval
    integer(ik4) :: i

    imaxval = maxval(a)
    my_maxloc1d = 1
    do i = 1, n
      if ( a(i) == imaxval ) then
        my_maxloc1d = i
        return
      end if
    end do
    return
  end function my_maxloc1d

  ! Driver for the deep or congestus GFL routine.
  ! dicycle: diurnal cycle flag
  ! ichoice: choice of closure, use "0" for ensemble average
  ! ipr: this flag can be used for debugging prints
  ! ccn: not well tested yet
  ! dtime: dt over which forcing is applied
  ! imid: flag to turn on mid level convection
  ! kpbl: level of boundary layer height
  ! dhdt: boundary layer forcing (one closure for shallow)
  ! xland: land mask
  ! zo: heights above surface
  ! forcing: only diagnostic
  ! t: t before forcing
  ! q: q before forcing
  ! z1: terrain
  ! tn: t including forcing
  ! qo: q including forcing
  ! po: pressure (mb)
  ! psur: surface pressure (mb)
  ! us: u on mass points
  ! vs: v on mass points
  ! qc: qc on mass points
  ! qi: qi on mass points
  ! rho: density
  ! hfx: w/m2, positive upward
  ! qfx: w/m2, positive upward
  ! dx: dx is grid point dependent here
  ! mconv: integrated vertical advection of moisture
  ! omeg: omega (pa/s)
  ! csum: used to implement memory, set to zero if not avail
  ! cnvwt: gfs needs this
  ! zuo: nomalized updraft mass flux
  ! zdo: nomalized downdraft mass flux
  ! zdm: nomalized downdraft mass flux from mid scheme
  ! xmb_out: the xmb's may be needed for dicycle
  ! outu: momentum tendencies at mass points
  ! outt: temperature tendencies
  ! outq: q tendencies
  ! outqc: ql/qice tendencies
  ! kbcon: lfc of parcel from k22
  ! ktop: cloud top
  ! used for direct coupling to radiation, but with tuning factors
  ! frh_out: fractional coverage
  ! frh_out_far: fractional coverage - second row of grid points
  ! ierr: ierr flags are error flags, used for debugging
  ! ierrc: the following should be set to zero if not available
  ! subten_h: subsudence tendency for h
  ! subten_q: subsudence tendency for t
  ! subten_t: subsudence tendency for q
  ! subten_u: subsudence tendency for u
  ! subten_v: subsudence tendency for v
  ! for stochastics mom, if temporal and spatial patterns exist
  ! for stochastics vertmass, if temporal and spatial patterns exist
  ! for stochastics closures, if temporal and spatial patterns exist
  ! nranflag: flag to what you want perturbed
  ! ! 1 = momentum transport
  ! ! 2 = normalized vertical mass flux profile
  ! ! 3 = closures
  ! ! more is possible, talk to developer or
  ! ! implement yourself. pattern is expected to be
  ! ! betwee -1 and +1
  subroutine cu_gfl_deep_run(itf,ktf,its,ite,kts,kte,sub3d,dicycle,ichoice, &
                             ipr,ccn,ccnclean,dtime,imid,kpbl,dhdt,xland,zo, &
                             forcing,t,q,z1,tn,qo,po,psur,us,vs,qc,qi,rho,hfx, &
                             qfx,dx,mconv,omeg,csum,cnvwt,zuo,zdo,zdm,edto, &
                             edtm,xmb_out,xmbm_in,xmbs_in,pre,outu,outv,outt, &
                             outq,outqc,kbcon,ktop,cupclw,frh_out,frh_out_far, &
                             ierr,ierrc,nchem,fscav,chem3d,wetdpc_deep, &
                             do_smoke_transport,vcpool,subten_h,subten_q, &
                             subten_t,subten_u,subten_v,rand_mom,rand_vmas, &
                             rand_clos,nranflag,do_capsuppress,cap_suppress_j, &
                             k22,jmin,mc_thresh,f_thresh,pfrz)

    implicit none

    integer(ik4), intent(in) :: sub3d, nranflag, itf, ktf, its, ite, kts, kte
    integer(ik4), intent(in) :: ipr, imid, ichoice, nchem
    real(rkx), dimension(its:ite,4), intent(in) :: rand_clos
    real(rkx), dimension(its:ite), intent(in) :: rand_mom, rand_vmas

    integer(ik4), intent(in) :: do_capsuppress
    real(rkx), dimension(:), intent(in) :: cap_suppress_j
    !
    real(rkx), dimension(its:ite,1:maxens3) :: xf_ens, pr_ens
    ! outtem = output temp tendency (per s)
    ! outq   = output q tendency (per s)
    ! outqc  = output qc tendency (per s)
    ! pre    = output precip
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: cnvwt, outu, outv
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: outt, outq, outqc
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: cupclw
    real(rkx), dimension(its:ite), intent(out) :: frh_out, frh_out_far, vcpool
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: subten_h, subten_q
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: subten_t, subten_u
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: subten_v
    real(rkx), dimension(its:ite), intent(inout) :: pre, xmb_out
    ! Frozen fraction of pre
    real(rkx), dimension(its:ite), intent(out) :: pfrz
    real(rkx), dimension(its:ite), intent(in) :: mc_thresh, f_thresh, hfx, qfx
    real(rkx), dimension(its:ite), intent(in) :: xmbm_in, xmbs_in
    integer(ik4), dimension(its:ite), intent(inout) :: kbcon, ktop
    integer(ik4), dimension(its:ite), intent(in) :: kpbl
    !
    ! basic environmental input includes moisture convergence (mconv)
    ! omega (omeg), windspeed (us,vs), and a flag (ierr) to turn off
    ! convection for this call only and at that particular gridpoint
    !
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: dhdt, rho, t, po, us
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: vs, tn, qc, qi
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: omeg, q, qo, zuo
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: zdo, zdm
    real(rkx), dimension(its:ite), intent(in) :: dx, z1, psur, xland
    real(rkx), dimension(its:ite), intent(inout) :: mconv, ccn, edto, edtm
    real(rkx), dimension(:,:,:), intent(inout) :: chem3d
    logical, intent(in) :: do_smoke_transport
    real(rkx), dimension(:,:), intent(out) :: wetdpc_deep
    real(rkx), dimension(:), intent(in) :: fscav

    real(rkx), intent(in) :: dtime, ccnclean
    !
    !  local ensemble dependent variables in this routine
    !
    real(rkx), dimension(its:ite,1) :: xaa0_ens, edtc
    real(rkx), dimension(its:ite,kts:kte,1) :: dellat_ens, dellaqc_ens
    real(rkx), dimension(its:ite,kts:kte,1) :: dellaq_ens, pwo_ens
    !
    !
    !***************** the following are the basic environmental
    !                  variables. they carry a "_cup" if they are
    !                  on model cloud levels (staggered). they carry
    !                  an "o"-ending (z becomes zo), if they are the forced
    !                  variables. they are preceded by x (z becomes xz)
    !                  to indicate modification by some typ of cloud
    !
    ! z           = heights of model levels
    ! q           = environmental mixing ratio
    ! qes         = environmental saturation mixing ratio
    ! t           = environmental temp
    ! p           = environmental pressure
    ! he          = environmental moist static energy
    ! hes         = environmental saturation moist static energy
    ! z_cup       = heights of model cloud levels
    ! q_cup       = environmental q on model cloud levels
    ! qes_cup     = saturation q on model cloud levels
    ! t_cup       = temperature (kelvin) on model cloud levels
    ! p_cup       = environmental pressure
    ! he_cup = moist static energy on model cloud levels
    ! hes_cup = saturation moist static energy on model cloud levels
    ! gamma_cup = gamma on model cloud levels
    !
    ! hcd = moist static energy in downdraft
    ! zd normalized downdraft mass flux
    ! dby = buoancy term
    ! entr = entrainment rate
    ! zd   = downdraft normalized mass flux
    ! entr= entrainment rate
    ! hcd = h in model cloud
    ! bu = buoancy term
    ! zd = normalized downdraft mass flux
    ! gamma_cup = gamma on model cloud levels
    ! qcd = cloud q (including liquid water) after entrainment
    ! qrch = saturation q in cloud
    ! pwd = evaporate at that level
    ! pwev = total normalized integrated evaoprate (i2)
    ! entr= entrainment rate
    ! z1 = terrain elevation
    ! entr = downdraft entrainment rate
    ! jmin = downdraft originating level
    ! kdet = level above ground where downdraft start detraining
    ! psur        = surface pressure
    ! z1          = terrain elevation
    ! pr_ens = precipitation ensemble
    ! xf_ens = mass flux ensembles
    ! omeg = omega from large scale model
    ! mconv = moisture convergence from large scale model
    ! zd      = downdraft normalized mass flux
    ! zu      = updraft normalized mass flux
    ! dir     = "storm motion"
    ! mbdt    = arbitrary numerical parameter
    ! dtime   = dt over which forcing is applied
    ! kbcon       = lfc of parcel from k22
    ! k22         = updraft originating level
    ! ichoice       = flag if only want one closure (usually set to zero!)
    ! dby = buoancy term
    ! ktop = cloud top (output)
    ! xmb    = total base mass flux
    ! hc = cloud moist static energy
    ! hkb = moist static energy at originating level
    !
    real(rkx), dimension(its:ite,kts:kte,nchem) :: chem, chem_cup, chem_up
    real(rkx), dimension(its:ite,kts:kte,nchem) :: chem_down, dellac, chem_c
    real(rkx), dimension(its:ite,kts:kte,nchem) :: chem_pw, chem_pwd
    real(rkx), dimension(its:ite,nchem) :: chem_pwav, chem_psum
    real(rkx) :: dtime_max, sum1, sum2
    real(rkx), dimension(kts:kte) :: trac, trcflx_in, sub_tend, trc, trco
    real(rkx), dimension(kts:kte) :: dellac2
    real(rkx), dimension(its:ite,kts:kte) :: pwdper
    integer(ik4) :: nv
    !
    ! cd  = detrainment function for updraft
    ! cdd = detrainment function for downdraft
    ! dellat = change of temperature per unit mass flux of cloud ensemble
    ! dellaq = change of q per unit mass flux of cloud ensemble
    ! dellaqc = change of qc per unit mass flux of cloud ensemble
    real(rkx), dimension(its:ite,kts:kte) :: entr_rate_2d, mentrd_rate_2d, he
    real(rkx), dimension(its:ite,kts:kte) :: hes, qes, z, heo, heso, qeso, zo
    real(rkx), dimension(its:ite,kts:kte) :: xhe, xhes, xqes, xz, xt, xq
    real(rkx), dimension(its:ite,kts:kte) :: qes_cup, q_cup, he_cup, hes_cup
    real(rkx), dimension(its:ite,kts:kte) :: z_cup, p_cup, gamma_cup, t_cup
    real(rkx), dimension(its:ite,kts:kte) :: qeso_cup, qo_cup, heo_cup, heso_cup
    real(rkx), dimension(its:ite,kts:kte) :: zo_cup, po_cup, gammao_cup, tn_cup
    real(rkx), dimension(its:ite,kts:kte) :: xqes_cup, xq_cup, xhe_cup, xhes_cup
    real(rkx), dimension(its:ite,kts:kte) :: xz_cup, xt_cup, dby, hc, zu
    real(rkx), dimension(its:ite,kts:kte) :: clw_all, dbyo, qco, qrcdo, pwdo
    real(rkx), dimension(its:ite,kts:kte) :: pwo, hcdo, qcdo, dbydo, hco, qrco
    real(rkx), dimension(its:ite,kts:kte) :: dbyt, xdby, xhc, xzu, cd, cdd
    real(rkx), dimension(its:ite,kts:kte) :: dellah, dellaq, dellat, dellaqc
    real(rkx), dimension(its:ite,kts:kte) :: u_cup, v_cup, uc, vc, ucd, vcd
    real(rkx), dimension(its:ite,kts:kte) :: dellu, dellv
    !
    ! aa0 cloud work function for downdraft
    ! edt = epsilon
    ! aa0     = cloud work function without forcing effects
    ! aa1     = cloud work function with forcing effects
    ! xaa0    = cloud work function with cloud effects (ensemble dependent)
    ! edt     = epsilon
    !
    real(rkx), dimension(its:ite) :: edt, aa1, aa0, xaa0, hkb, hkbo, xhkb, xmb
    real(rkx), dimension(its:ite) :: pwavo, ccnloss, pwevo, bu, bud, cap_max
    real(rkx), dimension(its:ite) :: cap_max_increment, closure_n, psum, psumh
    real(rkx), dimension(its:ite) :: sig, sigd, sig_init, axx, edtmax, edtmin
    real(rkx), dimension(its:ite) :: entr_rate
    integer(ik4), dimension(its:ite) :: kzdown, kdet, k22, jmin, kstabi, kstabm
    integer(ik4), dimension(its:ite) :: k22x, xland1, ktopdby, kbconx, ierr2
    integer(ik4), dimension(its:ite) :: ierr3, kbmax

    integer(ik4), dimension(its:ite), intent(inout) :: ierr
    integer(ik4), dimension(its:ite), intent(in) :: csum
    integer(ik4) :: iloop, nens3, ki, kk, i, k
    real(rkx) :: dz, dzo, mbdt, radius, zcutdown, depth_min, zkbmax, z_detr
    real(rkx) :: zktop, dh, cap_maxs, trash, trash2, frh, frh_far, sig_thresh
    real(rkx) :: entdo, dp, subin, detdo, entup, detup, subdown, entdoj, entupk
    real(rkx) :: detupk, totmas
    real(rkx), dimension(its:ite) :: pefc

    real(rkx), dimension(its:ite) :: lambau, flux_tun, zws, ztexec, zqexec

    integer(ik4) :: jprnt, jmini, start_k22
    logical :: keep_going
    logical, dimension(its:ite) :: flg

    character(len=50), dimension(its:ite) :: ierrc
    character(len=4) :: cumulus
    real(rkx), dimension(its:ite,kts:kte) :: up_massentr, up_massdetr, c1d
    real(rkx), dimension(its:ite,kts:kte) :: up_massentro, up_massdetro
    real(rkx), dimension(its:ite,kts:kte) :: dd_massentro, dd_massdetro
    real(rkx), dimension(its:ite,kts:kte) :: up_massentru, up_massdetru
    real(rkx), dimension(its:ite,kts:kte) :: dd_massentru, dd_massdetru
    real(rkx) :: buo_flux, pgcon, pgc, blqe

    ! c0: HCB
    real(rkx), dimension(its:ite,2) :: xff_mid
    integer(ik4) :: iversion = 1
    real(rkx) :: denom, h_entr, umean, t_star, dq
    integer(ik4), intent(in) :: dicycle
    real(rkx), dimension(its:ite) :: aa1_bl, hkbo_bl, tau_bl, tau_ecmwf, wmean
    real(rkx), dimension(its:ite) :: xf_dicycle, c0
    real(rkx), dimension(its:ite,kts:kte) :: tn_bl, qo_bl, qeso_bl, heo_bl
    real(rkx), dimension(its:ite,kts:kte) :: heso_bl, qeso_cup_bl, qo_cup_bl
    real(rkx), dimension(its:ite,kts:kte) :: heo_cup_bl, heso_cup_bl
    real(rkx), dimension(its:ite,kts:kte) :: gammao_cup_bl, tn_cup_bl, hco_bl
    real(rkx), dimension(its:ite,kts:kte) :: dbyo_bl, dtempdz
    real(rkx), dimension(its:ite,10), intent(inout) :: forcing
    integer(ik4) :: turn
    integer(ik4), dimension(its:ite) :: pmin_lev, start_level, ktopkeep
    integer(ik4), dimension(its:ite,kts:kte) :: k_inv_layers
    ! hli for smoke/dust wet scavenging
    real(rkx), dimension(its:ite,kts:kte) :: c0t3d

    ! rainevap from sas
    real(rkx), dimension(40) :: zuh2
    real(rkx), dimension(its:ite) :: rntot, delqev, delq2, qevap, rn, qcond
    real(rkx) :: rain, t1, q1, elocp, evef, el2orc, g_rain
    real(rkx) :: e_dn, c_up, pgeoh, dts, fp, fpi, pmin, x_add, beta, beta_u
    real(rkx) :: tot_clw, cbeg, cmid, cend, const_a, const_b, const_c
    !---meltglac-------------------------------------------------

    real(rkx), dimension(its:ite,kts:kte) :: p_liq_ice, melting_layer, melting
    real(rkx), dimension(its:ite,kts:kte) :: buoysrc, dellat_d
    real(rkx), dimension(its:ite) :: beta_x, wlpool, umcl, vmcl, slope_pool
    real(rkx) :: aux, mcl_speed, total_dz, mx_buoy2, h_env, dpsum
    real(rkx), dimension(kts:kte) :: c_local, p_local, zd_local, massflx
    real(rkx), dimension(kts:kte) :: h_local

    integer(ik4) :: itemp
    !---meltglac-------------------------------------------------
    melting_layer(:,:) = 0.0_rkx
    melting(:,:) = 0.0_rkx
    flux_tun(:) = fluxtune
    h_local(:) = 0.0_rkx
    p_local(:) = 0.0_rkx
    zd_local(:) = 0.0_rkx
    cumulus = 'deep'
    if ( imid == 1 ) cumulus = 'mid'
    pmin = 150.0_rkx
    mx_buoy2 = (cpd*10.0_rkx) != 10004.0 J/kg
    if ( imid == 1 ) pmin = 75.0_rkx
    ktopdby(:) = 0
    elocp = wlhv/cpd
    el2orc = wlhv*wlhv/(rwat*cpd)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    ! proportionality constant to estimate pressure gradient of updraft
    ! (zhang and wu, 2003, jas)
    !
    pgcon = 0.0_rkx
    lambau(:) = 2.0_rkx
    if ( imid == 1 ) lambau(:) = 2.0_rkx
    ! here random must be between -1 and 1
    if ( nranflag == 1 ) then
      lambau(:) = 1.5_rkx+rand_mom(:)
    end if
    !
    !----------------------------------------------------
    ! Set cloud water to rain water conversion rate (c0)
    c0(:) = grell_c0_ocn
    do i = its,itf
      xland1(i) = int(xland(i)+0.0001_rkx) ! 1.
      if ( xland(i) > 1.5_rkx .or. xland(i) < 0.5_rkx ) then
        xland1(i) = 0
      end if
      if ( xland1(i) == 1 ) c0(i) = grell_c0_lnd
      if ( imid == 1 ) then
        c0(i) = 0.002_rkx
      end if
    end do
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    ztexec(:) = 0.0_rkx
    zqexec(:) = 0.0_rkx
    zws(:) = 0.0_rkx

    do i = its,itf
      !- buoyancy flux (h+le)
      buo_flux = (hfx(i)/cpd+ep1*t(i,1)*qfx(i)/wlhv)/rho(i,1)
      pgeoh = zo(i,2)*egrav
      !-convective-scale velocity w*
      zws(i) = max(0.0_rkx,flux_tun(i)*0.41_rkx*buo_flux*zo(i,2)*egrav /t(i,1))
      if ( zws(i) > tiny(pgeoh) ) then
        !-convective-scale velocity w*
        zws(i) = 1.2_rkx*zws(i)**0.3333_rkx
        !- temperature excess
        ztexec(i) = max(flux_tun(i)*hfx(i)/(rho(i,1)*zws(i)*cpd),0.0_rkx)
        !- moisture  excess
        zqexec(i) = max(flux_tun(i)*qfx(i)/wlhv/(rho(i,1)*zws(i)),0.0_rkx)
      end if
      !- zws for shallow convection closure (grant 2001)
      !- height of the pbl
      zws(i) = max(0.0_rkx,0.001_rkx-flux_tun(i)*0.41_rkx*buo_flux &
          *zo(i,kpbl(i))*egrav &
          /t(i,kpbl(i)))
      zws(i) = 1.2_rkx*zws(i)**0.3333_rkx
      zws(i) = zws(i)*rho(i,kpbl(i)) !check if zrho is correct
    end do
    cap_maxs = grell_capmax
    do i = its,itf
      sig(i) = 0.0_rkx
      sig_init(i) = 0.0_rkx
      edto(i) = 0.0_rkx
      closure_n(i) = 16.0_rkx
      xmb_out(i) = 0.0_rkx
      cap_max(i) = cap_maxs
      cap_max_increment(i) = 20.0_rkx
      !
      ! for water or ice
      !
      if ( xland1(i) == 0 ) then
        cap_max_increment(i) = 20.0_rkx
      else
        if ( ztexec(i) > 0.0_rkx ) cap_max(i) = cap_max(i)+25.0_rkx
        if ( ztexec(i) < 0.0_rkx ) cap_max(i) = cap_max(i)-25.0_rkx
      end if
#ifndef _OPENACC
      ierrc(i) = " "
#endif
    end do
    if ( use_excess == 0 ) then
      ztexec(:) = 0
      zqexec(:) = 0
    end if
    if ( do_capsuppress == 1 ) then
      do i = its,itf
        cap_max(i) = cap_maxs
        if ( abs(cap_suppress_j(i) - 1.0_rkx) < 0.1_rkx ) then
          cap_max(i) = cap_maxs+75.0_rkx
        else if ( abs(cap_suppress_j(i) - 0.0_rkx) < 0.1_rkx ) then
          cap_max(i) = 10.0_rkx
        end if
      end do
    end if
    !
    !--- initial entrainment rate (these may be changed later on in the
    !--- program
    !
    start_level(:) = kte

    do i = its,ite
      c1d(i,:) = 0.0_rkx
      entr_rate(i) = grell_entr
      if ( imid == 1 ) entr_rate(i) = 3.0e-4_rkx
      if ( dx(i) < dx_thresh ) entr_rate(i) = 1.0e-4_rkx
      radius = 0.2_rkx/entr_rate(i)
      frh = min(1.0_rkx,mathpi*radius*radius/dx(i)/dx(i))
      frh_far = frh/9.0_rkx
      if ( frh > frh_thresh ) then
        if ( sub3d == 0 ) then
          frh = frh_thresh
          radius = sqrt(frh*dx(i)*dx(i)/mathpi)
          entr_rate(i) = 0.2_rkx/radius
        else if ( sub3d == 1 ) then
          frh = min(frh_thresh,mathpi*radius*radius/dx(i)/dx(i))
          frh_far = frh/9.0_rkx
        end if
      end if
      sig(i) = (1.0_rkx-frh)**2
      frh_out(i) = frh !*sig(i)
      frh_out_far(i) = frh_far
      if ( imid == 0 .and. sub3d == 1 ) sig(i) = 1.0_rkx
      sig_init(i) = sig(i)
    end do
    sig_thresh = (1.0_rkx-frh_thresh)**2
    !
    !--- entrainment of mass
    !
    !
    !--- initial detrainmentrates
    !
    do k = kts,ktf
      do i = its,itf
        cnvwt(i,k) = 0.0_rkx
        zuo(i,k) = 0.0_rkx
        zdo(i,k) = 0.0_rkx
        z(i,k) = zo(i,k)
        xz(i,k) = zo(i,k)
        cupclw(i,k) = 0.0_rkx
        cd(i,k) = 0.1_rkx*entr_rate(i) !1.e-9 ! 1.*entr_rate
        if ( imid == 1 ) cd(i,k) = 0.5_rkx*entr_rate(i)
        cdd(i,k) = 1.0e-9_rkx
        hcdo(i,k) = 0.0_rkx
        qrcdo(i,k) = 0.0_rkx
        dellaqc(i,k) = 0.0_rkx
      end do
    end do
    !
    ! --- max/min allowed value for epsilon (ratio downdraft base mass
    ! flux/updraft
    !    base mass flux
    !
    edtmax(:) = grell_edtmax
    edtmin(:) = grell_edtmin
    !
    !--- minimum depth (m), clouds must have
    !
    depth_min = 1000.0_rkx
    !---  for RRFS allow only very deep convection
    if ( imid == 1 ) depth_min = 500.0_rkx
    !
    !--- maximum depth (mb) of capping
    !--- inversion (larger cap = no convection)
    !
    do i = its,itf
      kbmax(i) = 1
      aa0(i) = 0.0_rkx
      aa1(i) = 0.0_rkx
      edt(i) = 0.0_rkx
      kstabm(i) = ktf-1
      ierr2(i) = 0
      ierr3(i) = 0
    end do
    x_add = 0.0_rkx
    !
    !--- max height(m) above ground where updraft air can originate
    !
    zkbmax = 4000.0_rkx
    if ( imid == 1 ) zkbmax = 2000.0_rkx
    !
    !--- height(m) above which no downdrafts are allowed to originate
    !
    zcutdown = 4000.0_rkx
    !
    !--- depth(m) over which downdraft detrains all its mass
    !
    z_detr = 500.0_rkx
    !
    !--- environmental conditions, first heights
    !
    do i = its,itf
      do k = 1,maxens3
        xf_ens(i,k) = 0.0_rkx
        pr_ens(i,k) = 0.0_rkx
      end do
    end do
    !
    ! - Call cup_env() to calculate moist static energy, heights, qes
    !
    call cup_env(z,qes,he,hes,t,q,po,z1,psur,ierr,-1,itf,ktf,its,ite, &
                 kts,kte)
    call cup_env(zo,qeso,heo,heso,tn,qo,po,z1,psur,ierr,-1,itf,ktf,its, &
                 ite,kts,kte)

    !
    ! - Call cup_env_clev() to calculate environmental values on cloud levels
    !
    call cup_env_clev(t,qes,q,he,hes,z,po,qes_cup,q_cup,he_cup,hes_cup,z_cup, &
                      p_cup,gamma_cup,t_cup,psur,ierr,z1,itf,ktf,its,ite,kts, &
                      kte)
    call cup_env_clev(tn,qeso,qo,heo,heso,zo,po,qeso_cup,qo_cup,heo_cup, &
                      heso_cup,zo_cup,po_cup,gammao_cup,tn_cup,psur,ierr,z1, &
                      itf,ktf,its,ite,kts,kte)
    !---meltglac-------------------------------------------------
    ! Call get_partition_liq_ice() to calculate partition between liq/ice
    ! cloud contents
    call get_partition_liq_ice(ierr,tn,po_cup,p_liq_ice,melting_layer,itf,ktf, &
                               its,ite,kts,kte,cumulus)
    !---meltglac-------------------------------------------------
    do i = its,itf
      if ( ierr(i) == 0 ) then
        if ( kpbl(i) > 5 .and. imid == 1 ) cap_max(i) = po_cup(i,kpbl(i))
        u_cup(i,kts) = us(i,kts)
        v_cup(i,kts) = vs(i,kts)
        do k = kts+1,ktf
          u_cup(i,k) = 0.5_rkx*(us(i,k-1)+us(i,k))
          v_cup(i,k) = 0.5_rkx*(vs(i,k-1)+vs(i,k))
        end do
      end if
    end do
    do i = its,itf
      if ( ierr(i) == 0 ) then
        do k = kts,ktf
          if ( zo_cup(i,k) > zkbmax+z1(i) ) then
            kbmax(i) = k
            exit
          end if
        end do
        !
        ! - Compute the level where detrainment for downdraft starts (\p kdet)
        !
        do k = kts,ktf
          if ( zo_cup(i,k) > z_detr+z1(i) ) then
            kdet(i) = k
            exit
          end if
        end do
        !
      end if
    end do
    !
    !
    !
    ! - Determine level with highest moist static energy content (\p k22)
    !
    start_k22 = 2
    do i = its,itf
      if ( ierr(i) == 0 ) then
        k22(i) = maxloc(heo_cup(i,start_k22:kbmax(i)+2),1)+start_k22-1
        if ( k22(i) >= kbmax(i) ) then
          ierr(i) = 2
#ifndef _OPENACC
          ierrc(i) = "could not find k22"
#endif
          ktop(i) = 0
          k22(i) = 0
          kbcon(i) = 0
        end if
      end if
    end do

    !
    ! - call get_cloud_bc() and cup_kbcon() to determine the
    !! level of convective cloud base (\p kbcon)
    !
    do i = its,itf
      if ( ierr(i) == 0 ) then
        x_add = wlhv*zqexec(i)+cpd*ztexec(i)
        call get_cloud_bc(kte,he_cup(i,1:kte),hkb(i),k22(i),x_add)
        call get_cloud_bc(kte,heo_cup(i,1:kte),hkbo(i),k22(i),x_add)
      end if ! ierr
    end do

    jprnt = 0
    iloop = 1
    if ( imid == 1 ) iloop = 5
    call cup_kbcon(ierrc,cap_max_increment,iloop,k22,kbcon,heo_cup,heso_cup, &
                   hkbo,ierr,kbmax,po_cup,cap_max,ztexec,zqexec,jprnt,itf,ktf, &
                   its,ite,kts,kte,z_cup,entr_rate,heo,imid)
    !
    ! - Call cup_minimi() to increase detrainment in stable layers
    !
    call cup_minimi(heso_cup,kbcon,kstabm,kstabi,ierr,itf,ktf,its,ite,kts,kte)
    do i = its,itf
      if ( ierr(i) == 0 ) then
        frh = min(qo_cup(i,kbcon(i))/qeso_cup(i,kbcon(i)),1.0_rkx)
        if ( frh >= rh_thresh .and. sig(i) <= sig_thresh ) then
          !ierr(i)=231
          cycle
        end if
        !
        ! never go too low...
        !
        x_add = 0.0_rkx
        do k = kbcon(i)+1,ktf
          if ( po(i,kbcon(i))-po(i,k) > pmin+x_add ) then
            pmin_lev(i) = k
            exit
          end if
        end do
        !
        ! - Call get_cloud_bc() to initial conditions for updraft
        !
        start_level(i) = k22(i)
        x_add = wlhv*zqexec(i)+cpd*ztexec(i)
        call get_cloud_bc(kte,he_cup(i,1:kte),hkb(i),k22(i),x_add)
      end if
    end do
    !
    ! - Call get_inversion_layer() to get inversion layers for mid level cloud
    ! tops
    !
    if ( imid == 1 ) then
      call get_inversion_layers(ierr,p_cup,t_cup,z_cup,q_cup,qes_cup, &
                                k_inv_layers,kbcon,kstabi,dtempdz,itf,ktf,its, &
                                ite,kts,kte)
    end if
    do i = its,itf
      if ( kstabi(i) < kbcon(i) ) then
        kbcon(i) = 1
        ierr(i) = 1142
      end if
      do k = kts,ktf
        entr_rate_2d(i,k) = entr_rate(i)
      end do
      if ( ierr(i) == 0 ) then
        kbcon(i) = max(2,kbcon(i))
        do k = kts+1,ktf
          frh = min(qo_cup(i,k)/qeso_cup(i,k),1.0_rkx)
          entr_rate_2d(i,k) = entr_rate(i) *(1.3_rkx-frh)
        end do
        if ( imid == 1 ) then
          if ( k_inv_layers(i,2) > 0 .and. &
              (po_cup(i,k22(i))-po_cup(i, &
                k_inv_layers(i,2))) < 500.0_rkx ) then

            ktop(i) = min(kstabi(i),k_inv_layers(i,2))
            ktopdby(i) = ktop(i)
          else
            do k = kbcon(i)+1,ktf
              if ( (po_cup(i,k22(i))-po_cup(i,k)) > 500.0_rkx ) then
                ktop(i) = k
                ktopdby(i) = ktop(i)
                exit
              end if
            end do
          end if ! k_inv_lay
        end if

      end if
    end do
    !
    ! Call rates_up_pdf() to get normalized mass flux, entrainment and
    ! detrainmentrates for updraft
    !
    i = 0
    !- for mid level clouds we do not allow clouds taller than where stability
    !- changes
    if ( imid == 1 ) then
      call rates_up_pdf(rand_vmas,ipr,'mid',ktop,ierr,po_cup,entr_rate_2d, &
                        hkbo,heo,heso_cup,zo_cup,xland1,kstabi,k22,kbcon,its, &
                        ite,itf,kts,kte,ktf,zuo,kpbl,ktopdby,csum,pmin_lev)
    else
      call rates_up_pdf(rand_vmas,ipr,'deep',ktop,ierr,po_cup,entr_rate_2d, &
                        hkbo,heo,heso_cup,zo_cup,xland1,kstabi,k22,kbcon,its, &
                        ite,itf,kts,kte,ktf,zuo,kbcon,ktopdby,csum,pmin_lev)
    end if
    !
    !
    !
    do i = its,itf
      if ( ierr(i) == 0 ) then

        if ( k22(i) > 1 ) then
          do k = 1,k22(i) -1
            zuo(i,k) = 0.0_rkx
            zu(i,k) = 0.0_rkx
            xzu(i,k) = 0.0_rkx
          end do
        end if
        tot_clw = 0.0_rkx
        do k = k22(i),ktop(i)
          xzu(i,k) = zuo(i,k)
          zu(i,k) = zuo(i,k)
          tot_clw = tot_clw+qc(i,k)+qi(i,k)
        end do
        if ( tot_clw <= 0.0_rkx .and. dx(i) < dx_thresh ) sig(i) = 1.0_rkx
        sig_init(i) = sig(i)
        do k = ktop(i)+1,kte
          zuo(i,k) = 0.0_rkx
          zu(i,k) = 0.0_rkx
          xzu(i,k) = 0.0_rkx
        end do
      end if
    end do
    !
    ! - Call get_lateral_massflux() to calculate mass entrainment and
    ! detrainment
    !
    if ( imid == 1 ) then
      call get_lateral_massflux(itf,ktf,its,ite,kts,kte,ierr,ktop,zo_cup,zuo, &
                                cd,entr_rate_2d,up_massentro,up_massdetro, &
                                up_massentr,up_massdetr,3,kbcon,k22, &
                                up_massentru,up_massdetru,lambau)
    else
      call get_lateral_massflux(itf,ktf,its,ite,kts,kte,ierr,ktop,zo_cup,zuo, &
                                cd,entr_rate_2d,up_massentro,up_massdetro, &
                                up_massentr,up_massdetr,1,kbcon,k22, &
                                up_massentru,up_massdetru,lambau)
    end if
    !
    ! note: ktop here already includes overshooting, ktopdby is without
    ! overshooting
    !
    do k = kts,ktf
      do i = its,itf
        uc(i,k) = 0.0_rkx
        vc(i,k) = 0.0_rkx
        hc(i,k) = 0.0_rkx
        dby(i,k) = 0.0_rkx
        hco(i,k) = 0.0_rkx
        dbyo(i,k) = 0.0_rkx
      end do
    end do
    do i = its,itf
      if ( ierr(i) == 0 ) then
        do k = 1,start_level(i)
          uc(i,k) = u_cup(i,k)
          vc(i,k) = v_cup(i,k)
        end do
        do k = 1,start_level(i)-1
          hc(i,k) = he_cup(i,k)
          hco(i,k) = heo_cup(i,k)
        end do
        k = start_level(i)
        hc(i,k) = hkb(i)
        hco(i,k) = hkbo(i)
      end if
    end do
    !
    !---meltglac-------------------------------------------------
    !
    !--- 1st guess for moist static energy and dbyo (not including ice phase)
    !
    do i = its,itf
      ktopkeep(i) = 0
      dbyt(i,:) = 0.0_rkx
      if ( ierr(i) /= 0 ) cycle
      ktopkeep(i) = ktop(i)
      do k = start_level(i) +1,ktop(i) !mass cons option

        denom = zuo(i,k-1)-0.5_rkx*up_massdetro(i,k-1)+up_massentro(i,k-1)
        if ( denom < 1.0e-8_rkx ) then
          ierr(i) = 51
          exit
        end if
        hco(i,k) = (hco(i,k-1)*zuo(i,k-1)-0.5_rkx*up_massdetro(i,k-1) * &
             hco(i,k-1)+ up_massentro(i,k-1) *heo(i,k-1)) / &
             (zuo(i,k-1)-0.5_rkx*up_massdetro(i,k-1)+up_massentro(i,k-1))
        dbyo(i,k) = hco(i,k)-heso_cup(i,k)
      end do
      ! for now no overshooting (only very little)
      do k = ktop(i)-1,kbcon(i),-1
        if ( dbyo(i,k) > 0.0_rkx ) then
          ktopkeep(i) = k+1
          exit
        end if
      end do
    end do

    do i = its,itf
      kzdown(i) = 0
      if ( ierr(i) == 0 ) then
        zktop = (zo_cup(i,ktop(i))-z1(i))*0.6_rkx
        if ( imid == 1 ) zktop = (zo_cup(i,ktop(i))-z1(i))*0.4_rkx
        zktop = min(zktop+z1(i),zcutdown+z1(i))
        do k = kts,ktf
          if ( zo_cup(i,k) > zktop ) then
            kzdown(i) = k
            kzdown(i) = min(kzdown(i),kstabi(i)-1) !
            exit
          end if
        end do
      end if
    end do
    !
    ! - Call cup_minimi() to calculate downdraft originating level (\p jmin)
    !
    call cup_minimi(heso_cup,k22,kzdown,jmin,ierr,itf,ktf,its,ite,kts,kte)
    do i = its,itf
      if ( ierr(i) == 0 ) then
        !
        !-----srf-08aug2017-----begin
        ! if(imid .ne. 1 .and. melt_glac)
        ! jmin(i)=max(jmin(i),maxloc(melting_layer(i,:),1))
        !-----srf-08aug2017-----end

        !--- check whether it would have buoyancy, if there where
        !--- no entrainment/detrainment
        !
        jmini = jmin(i)
        keep_going = .true.
        do while ( keep_going )
          keep_going = .false.
          if ( jmini - 1 < kdet(i) ) kdet(i) = jmini-1
          if ( jmini >= ktop(i)-1 ) jmini = ktop(i) - 2
          ki = jmini
          hcdo(i,ki) = heso_cup(i,ki)
          dz = zo_cup(i,ki+1)-zo_cup(i,ki)
          dh = 0.0_rkx
          do k = ki-1,1,-1
            hcdo(i,k) = heso_cup(i,jmini)
            dz = zo_cup(i,k+1)-zo_cup(i,k)
            dh = dh+dz*(hcdo(i,k)-heso_cup(i,k))
            if ( dh > 0.0_rkx ) then
              jmini = jmini-1
              if ( jmini > 5 ) then
                keep_going = .true.
              else
                ierr(i) = 9
#ifndef _OPENACC
                ierrc(i) = "could not find jmini9"
#endif
                exit
              end if
            end if
          end do
        end do
        jmin(i) = jmini
        if ( jmini <= 5 ) then
          ierr(i) = 4
#ifndef _OPENACC
          ierrc(i) = "could not find jmini4"
#endif
        end if
      end if
    end do
    do i = its,itf
      if ( ierr(i) /= 0 ) cycle
      do k = ktop(i)+1,ktf
        hco(i,k) = heso_cup(i,k)
        dbyo(i,k) = 0.0_rkx
      end do
    end do
    !
    ! - Call cup_up_moisture() to calculate moisture properties of updraft
    !
    if ( imid == 1 ) then
      call cup_up_moisture('mid',ierr,zo_cup,qco,qrco,pwo,pwavo,p_cup,kbcon, &
                           ktop,dbyo,clw_all,xland1,qo,gammao_cup,zuo, &
                           qeso_cup,k22,qo_cup,c0,c0t3d,zqexec,ccn,ccnclean, &
                           rho,c1d,tn_cup,autoconv,up_massentr,up_massdetr, &
                           psum,psumh,1,itf,ktf,its,ite,kts,kte)
    else
      call cup_up_moisture('deep',ierr,zo_cup,qco,qrco,pwo,pwavo,p_cup,kbcon, &
                           ktop,dbyo,clw_all,xland1,qo,gammao_cup,zuo, &
                           qeso_cup,k22,qo_cup,c0,c0t3d,zqexec,ccn,ccnclean, &
                           rho,c1d,tn_cup,autoconv,up_massentr,up_massdetr, &
                           psum,psumh,1,itf,ktf,its,ite,kts,kte)
    end if
    !---meltglac-------------------------------------------------

    do i = its,itf

      ktopkeep(i) = 0
      dbyt(i,:) = 0.0_rkx
      if ( ierr(i) /= 0 ) cycle
      ktopkeep(i) = ktop(i)
      do k = start_level(i) +1,ktop(i) !mass cons option

        denom = zuo(i,k-1)-0.5_rkx*up_massdetro(i,k-1)+up_massentro(i,k-1)
        if ( denom < 1.0e-8_rkx ) then
          ierr(i) = 51
          exit
        end if

        hc(i,k) = (hc(i,k-1)*zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1)*hc(i,k-1)+ &
                   up_massentr(i,k-1)*he(i,k-1))   / &
                   (zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
                   +up_massentr(i,k-1))
        uc(i,k) = (uc(i,k-1)*zu(i,k-1)-0.5_rkx*up_massdetru(i,k-1) &
            *uc(i,k-1)+ up_massentru(i,k-1)*us(i,k-1) &
            -pgcon*0.5_rkx*(zu(i,k)+zu(i,k-1))*(u_cup(i,k)-u_cup(i,k-1))) / &
             (zu(i,k-1)-0.5_rkx*up_massdetru(i,k-1)+up_massentru(i,k-1))
        vc(i,k) = (vc(i,k-1)*zu(i,k-1)-0.5_rkx*up_massdetru(i,k-1) &
            *vc(i,k-1)+ up_massentru(i,k-1)*vs(i,k-1) &
            -pgcon*0.5_rkx*(zu(i,k)+zu(i,k-1))*(v_cup(i,k)-v_cup(i,k-1))) / &
             (zu(i,k-1)-0.5_rkx*up_massdetru(i,k-1) &
                           +up_massentru(i,k-1))
        dby(i,k) = hc(i,k)-hes_cup(i,k)
        hco(i,k) = (hco(i,k-1)*zuo(i,k-1)-0.5_rkx*up_massdetro(i,k-1) &
            *hco(i,k-1)+up_massentro(i,k-1) &
            *heo(i,k-1))/(zuo(i,k-1)-0.5_rkx*up_massdetro(i,k-1) &
            +up_massentro(i,k-1))
        !---meltglac-------------------------------------------------
        !
        !- include glaciation effects on hc,hco
        !                    ------ ice content --------
        hc(i,k) = hc(i,k)+(1.0_rkx-p_liq_ice(i,k))*qrco(i,k)*wlhf
        hco(i,k) = hco(i,k)+(1.0_rkx-p_liq_ice(i,k))*qrco(i,k)*wlhf

        dby(i,k) = hc(i,k)-hes_cup(i,k)
        !---meltglac-------------------------------------------------
        dbyo(i,k) = hco(i,k)-heso_cup(i,k)
        dz = zo_cup(i,k+1)-zo_cup(i,k)
        dbyt(i,k) = dbyt(i,k-1)+dbyo(i,k)*dz

      end do
      ! for now no overshooting (only very little)
      kk = maxloc(dbyt(i,:),1)
      ki = maxloc(zuo(i,:),1)
      !
      do k = ktop(i)-1,kbcon(i),-1
        if ( dbyo(i,k) > 0.0_rkx ) then
          ktopkeep(i) = k+1
          exit
        end if
      end do
    end do

    do i = its,itf
      if ( ierr(i) /= 0 ) cycle
      do k = ktop(i)+1,ktf
        hc(i,k) = hes_cup(i,k)
        uc(i,k) = u_cup(i,k)
        vc(i,k) = v_cup(i,k)
        hco(i,k) = heso_cup(i,k)
        dby(i,k) = 0.0_rkx
        dbyo(i,k) = 0.0_rkx
        zu(i,k) = 0.0_rkx
        zuo(i,k) = 0.0_rkx
        cd(i,k) = 0.0_rkx
        entr_rate_2d(i,k) = 0.0_rkx
        up_massentr(i,k) = 0.0_rkx
        up_massdetr(i,k) = 0.0_rkx
        up_massentro(i,k) = 0.0_rkx
        up_massdetro(i,k) = 0.0_rkx
      end do
    end do
    !
    do i = its,itf
      if ( ierr(i) /= 0 ) cycle
      if ( ktop(i) < kbcon(i)+2 ) then
        ierr(i) = 5
#ifndef _OPENACC
        ierrc(i) = 'ktop too small deep'
#endif
        ktop(i) = 0
      end if
    end do
    !
    ! - must have at least depth_min m between cloud convective base
    !     and cloud top.
    !
    do i = its,itf
      if ( ierr(i) == 0 ) then
        if ( jmin(i) - 1 < kdet(i) ) kdet(i) = jmin(i)-1
        if ( -zo_cup(i,kbcon(i))+zo_cup(i,ktop(i)) < depth_min ) then
          ierr(i) = 6
#ifndef _OPENACC
          ierrc(i) = "cloud depth very shallow"
#endif
        end if
      end if
    end do
    !
    ! --- normalized downdraft mass flux profile,also work on bottom
    ! detrainment
    !--- in this routine
    !
    do k = kts,ktf
      do i = its,itf
        zdo(i,k) = 0.0_rkx
        cdd(i,k) = 0.0_rkx
        dd_massentro(i,k) = 0.0_rkx
        dd_massdetro(i,k) = 0.0_rkx
        dd_massentru(i,k) = 0.0_rkx
        dd_massdetru(i,k) = 0.0_rkx
        hcdo(i,k) = heso_cup(i,k)
        ucd(i,k) = u_cup(i,k)
        vcd(i,k) = v_cup(i,k)
        dbydo(i,k) = 0.0_rkx
        mentrd_rate_2d(i,k) = entr_rate(i)
      end do
    end do

    do i = its,itf
      if ( ierr(i) /= 0 ) cycle
      beta = max(0.025_rkx,0.055_rkx-real(csum(i),rkx)*0.0015_rkx) !.02
      if ( imid == 1 ) beta = 0.025_rkx
      bud(i) = 0.0_rkx
      cdd(i,1:jmin(i)) = 0.1_rkx*entr_rate(i)
      cdd(i,jmin(i)) = 0.0_rkx
      dd_massdetro(i,:) = 0.0_rkx
      dd_massentro(i,:) = 0.0_rkx
      p_local(:) = po_cup(i,:)
      zd_local(:) = 0.0_rkx !zdo(i,:)
      call get_zu_zd_pdf_fim(0,p_local,rand_vmas(i),0.0_rkx,ipr,xland1(i), &
                             zuh2,4,ierr(i),kdet(i),jmin(i)+1,zd_local,kts, &
                             kte,ktf,beta,kpbl(i),csum(i),pmin_lev(i))
      zdo(i,kts:jmin(i)) = zd_local(kts:jmin(i))
      if ( zdo(i,jmin(i)) < 1.0e-8_rkx ) then
        zdo(i,jmin(i)) = 0.0_rkx
        jmin(i) = jmin(i)-1
        cdd(i,jmin(i):ktf) = 0.0_rkx
        zdo(i,jmin(i)+1:ktf) = 0.0_rkx
        if ( zdo(i,jmin(i)) < 1.0e-8_rkx ) then
          ierr(i) = 876
          cycle
        end if
      end if

      itemp = maxloc(zdo(i,:),1)
      do ki = jmin(i), itemp,-1
        !=> from jmin to maximum value zd -> change entrainment
        dzo = zo_cup(i,ki+1)-zo_cup(i,ki)
        dd_massdetro(i,ki) = cdd(i,ki)*dzo*zdo(i,ki+1)
        dd_massentro(i,ki) = zdo(i,ki)-zdo(i,ki+1)+dd_massdetro(i,ki)
        if ( dd_massentro(i,ki) < 0.0_rkx ) then
          dd_massentro(i,ki) = 0.0_rkx
          dd_massdetro(i,ki) = zdo(i,ki+1)-zdo(i,ki)
          if ( zdo(i,ki+1) > 0.0_rkx ) cdd(i,ki) = dd_massdetro(i,ki) &
              /(dzo*zdo(i,ki+1))
        end if
        if (zdo(i,ki+1) > 0.0_rkx) mentrd_rate_2d(i,ki) = dd_massentro(i,ki) &
            /(dzo*zdo(i,ki+1))
      end do
      mentrd_rate_2d(i,1) = 0.0_rkx
      do ki = itemp-1,1,-1
        !=> from maximum value zd to surface -> change detrainment
        dzo = zo_cup(i,ki+1)-zo_cup(i,ki)
        dd_massentro(i,ki) = mentrd_rate_2d(i,ki)*dzo*zdo(i,ki+1)
        dd_massdetro(i,ki) = zdo(i,ki+1)+dd_massentro(i,ki)-zdo(i,ki)
        if ( dd_massdetro(i,ki) < 0.0_rkx ) then
          dd_massdetro(i,ki) = 0.0_rkx
          dd_massentro(i,ki) = zdo(i,ki)-zdo(i,ki+1)
          if ( zdo(i,ki+1) > 0.0_rkx ) mentrd_rate_2d(i, &
              ki) = dd_massentro(i,ki) &
              /(dzo*zdo(i,ki+1))
        end if
        if ( zdo(i,ki+1) > 0.0_rkx ) cdd(i,ki) = dd_massdetro(i,ki) &
            /(dzo*zdo(i,ki+1))
      end do
      !
      ! - Compute downdraft moist static energy + moisture budget
      do k = 2,jmin(i)+1
        dd_massentru(i,k-1) = dd_massentro(i,k-1)+lambau(i) *dd_massdetro(i,k-1)
        dd_massdetru(i,k-1) = dd_massdetro(i,k-1)+lambau(i) *dd_massdetro(i,k-1)
      end do
      dbydo(i,jmin(i)) = hcdo(i,jmin(i))-heso_cup(i,jmin(i))
      bud(i) = dbydo(i,jmin(i))*(zo_cup(i,jmin(i)+1)-zo_cup(i,jmin(i)))
      ucd(i,jmin(i)+1) = 0.5_rkx*(uc(i,jmin(i)+1)+u_cup(i,jmin(i)+1))
      do ki = jmin(i),1,-1
        dzo = zo_cup(i,ki+1)-zo_cup(i,ki)
        h_entr = 0.5_rkx*(heo(i,ki)+0.5_rkx*(hco(i,ki)+hco(i,ki+1)))
        ucd(i,ki) = (ucd(i,ki+1)*zdo(i,ki+1) &
                    -0.5_rkx*dd_massdetru(i,ki)*ucd(i,ki+1)+ &
                   dd_massentru(i,ki)*us(i,ki) &
                   -pgcon*zdo(i,ki+1)*(us(i,ki+1)-us(i,ki)))   / &
                   (zdo(i,ki+1)-0.5_rkx*dd_massdetru(i,ki) &
                       +dd_massentru(i,ki))
        vcd(i,ki) = (vcd(i,ki+1)*zdo(i,ki+1) &
                    -0.5_rkx*dd_massdetru(i,ki)*vcd(i,ki+1)+ &
                   dd_massentru(i,ki)*vs(i,ki) &
                   -pgcon*zdo(i,ki+1)*(vs(i,ki+1)-vs(i,ki)))   / &
                   (zdo(i,ki+1)-0.5_rkx*dd_massdetru(i,ki) &
                       +dd_massentru(i,ki))
        hcdo(i,ki) = (hcdo(i,ki+1)*zdo(i,ki+1) &
                    -0.5_rkx*dd_massdetro(i,ki)*hcdo(i,ki+1)+ &
                   dd_massentro(i,ki)*h_entr)   / &
                   (zdo(i,ki+1)-0.5_rkx*dd_massdetro(i,ki) &
                       +dd_massentro(i,ki))
        dbydo(i,ki) = hcdo(i,ki)-heso_cup(i,ki)
        bud(i) = bud(i)+dbydo(i,ki)*dzo
      end do

      if ( bud(i) > 0 ) then
        ierr(i) = 7
#ifndef _OPENACC
        ierrc(i) = 'downdraft is not negatively buoyant '
#endif
      end if
    end do

    !
    ! - Call cup_dd_moisture() to calculate moisture properties of downdraft
    !
    call cup_dd_moisture(ierrc,zdo,hcdo,heso_cup,qcdo,qeso_cup,pwdo,qo_cup, &
                         zo_cup,dd_massentro,dd_massdetro,jmin,ierr, &
                         gammao_cup,pwevo,bu,qrcdo,po_cup,qo,heo,1,itf,ktf, &
                         its,ite,kts,kte)
    !
    do i = its,itf
      if ( ierr(i) /= 0 ) cycle
      do k = kts+1,ktop(i)
        dp = 100.0_rkx*(po_cup(i,1)-po_cup(i,2))
        cupclw(i,k) = qrco(i,k) ! my mod
        cnvwt(i,k) = zuo(i,k)*cupclw(i,k)*egrav/dp
      end do
    end do
    !
    ! - Call cup_up_aa0() to calculate workfunctions for updrafts
    !
    call cup_up_aa0(aa0,z,zu,dby,gamma_cup,t_cup,kbcon,ktop,ierr,itf,ktf,its, &
                    ite,kts,kte)
    call cup_up_aa0(aa1,zo,zuo,dbyo,gammao_cup,tn_cup,kbcon,ktop,ierr,itf,ktf, &
                    its,ite,kts,kte)

    do i = its,itf
      if ( ierr(i) /= 0 ) cycle
      if ( aa1(i) == 0.0_rkx ) then
        ierr(i) = 17
#ifndef _OPENACC
        ierrc(i) = "cloud work function zero"
#endif
      end if
      if ( aa1(i) <= aa0(i) .and. dx(i) < dx_thresh ) then
        ierr(i) = 18
      end if
      if ( cumulus == 'deep' .and. dx(i) < dx_thresh ) then
        trash = (aa1(i)-aa0(i))/dtime/frh_out(i)
        if ( trash < f_thresh(i) ) ierr(i) = 2242
        !if(trash.lt. (frh_out(i)/f_thresh(i)))ierr(i)=2242
      end if
    end do

    !
    !--- diurnal cycle closure
    !
    !--- aa1 from boundary layer (bl) processes only
    aa1_bl(:) = 0.0_rkx
    xf_dicycle(:) = 0.0_rkx
    tau_ecmwf(:) = 0.0_rkx
    !- way to calculate the fraction of cape consumed by shallow convection
    !iversion=1 ! ecmwf
    iversion = 0 ! orig
    !
    ! betchold et al 2008 time-scale of cape removal
    !
    ! wmean is of no meaning over land....
    ! still working on replacing it over water
    !
    do i = its,itf
      if ( ierr(i) == 0 ) then
        !- mean vertical velocity
        ! m/s ! in the future change for wmean == integral( w dz) /
        ! cloud_depth
        wmean(i) = 3.0_rkx
        if ( imid == 1 ) wmean(i) = 3.0_rkx
        !- time-scale cape removal from  betchold et al. 2008
        tau_ecmwf(i) = (zo_cup(i,ktop(i))- zo_cup(i,kbcon(i))) / wmean(i)
        tau_ecmwf(i) = max(tau_ecmwf(i),720.0_rkx)
        ! dx(i) must be in meters
        tau_ecmwf(i) = tau_ecmwf(i) &
            * (1.0061_rkx + 1.23e-2_rkx * (dx(i)/1000.0_rkx))
      end if
    end do
    tau_bl(:) = 0.0_rkx

    !
    if ( dicycle == 1 ) then
      do i = its,itf

        if ( ierr(i) == 0 ) then
          if ( xland1(i) == 0 ) then
            !- over water
            umean = 2.0_rkx+sqrt(0.5_rkx &
                *(us(i,1)**2+vs(i,1)**2+us(i,kbcon(i))**2 &
                +vs(i,kbcon(i))**2))
            tau_bl(i) = (zo_cup(i,kbcon(i))- z1(i)) /umean
          else
            !- over land
            tau_bl(i) = (zo_cup(i,ktopdby(i))- zo_cup(i,kbcon(i))) / wmean(i)
          end if

        end if
      end do
      !-get the profiles modified only by bl tendencies
      do i = its,itf
        tn_bl(i,:) = 0.0_rkx
        qo_bl(i,:) = 0.0_rkx
        if ( ierr(i) == 0 ) then
          !below kbcon -> modify profiles
          tn_bl(i,1:kbcon(i)) = tn(i,1:kbcon(i))
          qo_bl(i,1:kbcon(i)) = qo(i,1:kbcon(i))
          !above kbcon -> keep environment profiles
          tn_bl(i,kbcon(i)+1:ktf) = t(i,kbcon(i)+1:ktf)
          qo_bl(i,kbcon(i)+1:ktf) = q(i,kbcon(i)+1:ktf)
        end if
      end do
      ! > - Call cup_env() to calculate moist static energy, heights, qes,
      ! ... only by bl tendencies
      call cup_env(zo,qeso_bl,heo_bl,heso_bl,tn_bl,qo_bl,po,z1,psur,ierr,-1, &
                   itf,ktf,its,ite,kts,kte)
      ! > - Call cup_env_clev() to calculate environmental values on cloud
      ! levels only by bl tendencies
      call cup_env_clev(tn_bl,qeso_bl,qo_bl,heo_bl,heso_bl,zo,po,qeso_cup_bl, &
                        qo_cup_bl,heo_cup_bl,heso_cup_bl,zo_cup,po_cup, &
                        gammao_cup_bl,tn_cup_bl,psur,ierr,z1,itf,ktf,its,ite, &
                        kts,kte)

      if ( iversion == 1 ) then
        !-- version ecmwf
        t_star = 1.0_rkx

        !-- calculate pcape from bl forcing only
        ! - Call cup_up_aa1bl() to calculate ECMWF version diurnal cycle
        ! closure
        call cup_up_aa1bl(aa1_bl,t,tn,q,qo,dtime,zo_cup,zuo,dbyo_bl, &
                          gammao_cup_bl,tn_cup_bl,kbcon,ktop,ierr,itf,ktf,its, &
                          ite,kts,kte)
        do i = its,itf

          if ( ierr(i) == 0 ) then

            aa1_bl(i) = (aa1_bl(i)/t_star)* tau_bl(i)
          end if
        end do

      else

        !- version for real cloud-work function

        do i = its,itf
          if ( ierr(i) == 0 ) then
            hkbo_bl(i) = heo_cup_bl(i,k22(i))
          end if ! ierr
        end do
        do k = kts,ktf
          do i = its,itf
            hco_bl(i,k) = 0.0_rkx
            dbyo_bl(i,k) = 0.0_rkx
          end do
        end do
        do i = its,itf
          if ( ierr(i) == 0 ) then
            do k = 1,kbcon(i)-1
              hco_bl(i,k) = hkbo_bl(i)
            end do
            k = kbcon(i)
            hco_bl(i,k) = hkbo_bl(i)
            dbyo_bl(i,k) = hkbo_bl(i) - heso_cup_bl(i,k)
          end if
        end do
        !
        !
        do i = its,itf
          if ( ierr(i) == 0 ) then
            do k = kbcon(i)+1,ktop(i)
              hco_bl(i,k) = (hco_bl(i,k-1)*zuo(i,k-1) &
                  -0.5_rkx*up_massdetro(i,k-1)*hco_bl(i,k-1)+ &
                         up_massentro(i,k-1)*heo_bl(i,k-1))   / &
                         (zuo(i,k-1)-0.5_rkx*up_massdetro(i,k-1) &
                             +up_massentro(i,k-1))
              dbyo_bl(i,k) = hco_bl(i,k)-heso_cup_bl(i,k)
            end do
            do k = ktop(i)+1,ktf
              hco_bl(i,k) = heso_cup_bl(i,k)
              dbyo_bl(i,k) = 0.0_rkx
            end do
          end if
        end do
        ! - Call cup_ip_aa0() to calculate workfunctions for updrafts
        call cup_up_aa0(aa1_bl,zo,zuo,dbyo_bl,gammao_cup_bl,tn_cup_bl,kbcon, &
                        ktop,ierr,itf,ktf,its,ite,kts,kte)
        do i = its,itf

          if ( ierr(i) == 0 ) then
            !- get the increment on aa0 due the bl processes
            aa1_bl(i) = aa1_bl(i) - aa0(i)
            !- only for convection rooting in the pbl
            ! if(zo_cup(i,kbcon(i))-z1(i) > 500.0) then !- instead 500 ->
            ! zo_cup(kpbl(i))
            !   aa1_bl(i) = 0.0
            !else
            ! !- multiply aa1_bl the "normalized time-scale" - tau_bl/
            ! model_timestep
            aa1_bl(i) = aa1_bl(i)* tau_bl(i)/ dtime
            !endif
          end if
        end do
      end if
    end if ! version of implementation

    axx(:) = aa1(:)

    !
    ! - Call cup_dd_edt() to determine downdraft strength in terms of
    ! windshear
    !
    call cup_dd_edt(ierr,us,vs,zo,ktop,kbcon,edt,po,pwavo,pwo,ccn,ccnclean, &
                    pwevo,edtmax,edtmin,edtc,psum,psumh,rho,aeroevap,pefc, &
                    xland1,itf,ktf,its,ite,kts,kte)
    do i = its,itf
      if ( ierr(i) /= 0 ) cycle
      edto(i) = edtc(i,1)
    end do

    ! - Call get_melting_profile() to get melting profile
    call get_melting_profile(ierr,tn_cup,po_cup,p_liq_ice,melting_layer,qrco, &
                             pwo,edto,pwdo,melting,itf,ktf,its,ite,kts,kte, &
                             cumulus,pfrz)
    do k = kts,ktf
      do i = its,itf
        dellat_ens(i,k,1) = 0.0_rkx
        dellaq_ens(i,k,1) = 0.0_rkx
        dellaqc_ens(i,k,1) = 0.0_rkx
        pwo_ens(i,k,1) = 0.0_rkx
      end do
    end do
    !
    !--- change per unit mass that a model cloud would modify the environment
    !
    !--- 1. in bottom layer
    !
    do k = kts,kte
      do i = its,itf
        dellu(i,k) = 0.0_rkx
        dellv(i,k) = 0.0_rkx
        dellah(i,k) = 0.0_rkx
        dellat(i,k) = 0.0_rkx
        dellat_d(i,k) = 0.0_rkx
        dellaq(i,k) = 0.0_rkx
        dellaqc(i,k) = 0.0_rkx
        subten_h(i,k) = 0.0_rkx
        subten_q(i,k) = 0.0_rkx
        subten_t(i,k) = 0.0_rkx
        subten_u(i,k) = 0.0_rkx
        subten_v(i,k) = 0.0_rkx
      end do
    end do
    !
    !----------------------------------------------  cloud level ktop
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - model level ktop-1
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !
    !----------------------------------------------  cloud level k+2
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - model level k+1
    !
    !----------------------------------------------  cloud level k+1
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - model level k
    !
    !----------------------------------------------  cloud level k
    !
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !
    !----------------------------------------------  cloud level 3
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - model level 2
    !
    !----------------------------------------------  cloud level 2
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - model level 1
    !!$acc kernels
    ! MASS check
    do i = its,itf
      if ( ierr(i) /= 0 ) cycle
      do k = kts+1,ktop(i)
        ! these three are only used at or near mass detrainment and/or
        ! entrainment levels
        pgc = pgcon
        entupk = 0.0_rkx
        if ( k == k22(i)-1 ) entupk = zuo(i,k+1)
        detupk = 0.0_rkx
        entdoj = 0.0_rkx
        ! detrainment and entrainment for fowndrafts
        detdo = edto(i)*dd_massdetro(i,k)
        entdo = edto(i)*dd_massentro(i,k)
        ! entrainment/detrainment for updraft
        entup = up_massentro(i,k)
        detup = up_massdetro(i,k)
        ! subsidence by downdrafts only
        subin = -zdo(i,k+1)*edto(i)
        subdown = -zdo(i,k)*edto(i)
        !         special levels
        if ( k == ktop(i) ) then
          detupk = zuo(i,ktop(i))
          subin = 0.0_rkx
          subdown = 0.0_rkx
          detdo = 0.0_rkx
          entdo = 0.0_rkx
          entup = 0.0_rkx
          detup = 0.0_rkx
        end if
        totmas = subin-subdown+detup-entup-entdo+ &
               detdo-entupk-entdoj+detupk+zuo(i,k+1)-zuo(i,k)
        if ( abs(totmas) > 1.0e-6_rkx ) then
#ifndef _OPENACC
          write(0,123)'totmas=',k22(i),kbcon(i),k,entup,detup,edto(i), &
              zdo(i,k+1),dd_massdetro(i,k),dd_massentro(i,k)
123       format(a7,1x,3i3,2e12.4,1(1x,f5.2),3e12.4)
#endif
        end if
      end do
    end do
    ! END MASS check
    if ( sub3d == 0 ) then ! no subsidence split
      do i = its,itf
        if ( ierr(i) /= 0 ) cycle
        dp = 100.0_rkx*(po_cup(i,1)-po_cup(i,2))
        dellu(i,1) = pgcd*(edto(i)*zdo(i,2)*ucd(i,2) &
                  -edto(i)*zdo(i,2)*u_cup(i,2))*egrav/dp &
                  -zuo(i,2)*(uc(i,2)-u_cup(i,2)) *egrav/dp
        dellv(i,1) = pgcd*(edto(i)*zdo(i,2)*vcd(i,2) &
                  -edto(i)*zdo(i,2)*v_cup(i,2))*egrav/dp &
                 -zuo(i,2)*(vc(i,2)-v_cup(i,2)) *egrav/dp

        do k = kts+1,ktop(i)
          dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
          pgc = pgcon
          if ( k >= ktop(i) ) pgc = 0.0_rkx

          dellu(i,k) = -(zuo(i,k+1)*(uc(i,k+1)-u_cup(i,k+1)) - &
                         zuo(i,k)*(uc(i,k)-u_cup(i,k)))*egrav/dp &
                       +(zdo(i,k+1)*(ucd(i,k+1)-u_cup(i,k+1)) - &
                         zdo(i,k)*(ucd(i,k)-u_cup(i,k)))*egrav/dp*edto(i) &
                             *pgcd
          dellv(i,k) = -(zuo(i,k+1)*(vc(i,k+1)-v_cup(i,k+1)) - &
                        zuo(i,k)*(vc(i,k)-v_cup(i,k)))*egrav/dp &
                      +(zdo(i,k+1)*(vcd(i,k+1)-v_cup(i,k+1)) - &
                         zdo(i,k)*(vcd(i,k)-v_cup(i,k)))*egrav/dp*edto(i) &
                             *pgcd
        end do ! k
      end do ! i

      do i = its,itf
        if ( ierr(i) == 0 ) then

          dp = 100.0_rkx*(po_cup(i,1)-po_cup(i,2))

          dellah(i,1) = (edto(i)*zdo(i,2)*hcdo(i,2) &
                      -edto(i)*zdo(i,2)*heo_cup(i,2))*egrav/dp &
                      -zuo(i,2)*(hco(i,2)-heo_cup(i,2))*egrav/dp

          dellaq(i,1) = (edto(i)*zdo(i,2)*qcdo(i,2) &
                       -edto(i)*zdo(i,2)*qo_cup(i,2))*egrav/dp &
                       -zuo(i,2)*(qco(i,2)-qo_cup(i,2))*egrav/dp

          g_rain = 0.5_rkx*(pwo(i,1)+pwo(i,2))*egrav/dp
          ! pwdo < 0 and e_dn must > 0
          e_dn = -0.5_rkx*(pwdo(i,1)+pwdo(i,2))*egrav/dp*edto(i)
          dellaq(i,1) = dellaq(i,1)+ e_dn-g_rain
          dellat_d(i,1) = zdo(i,2)*edto(i)*(hcdo(i,2)-heo_cup(i,2))*egrav/dp

          do k = kts+1,ktop(i)
            dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
            ! these three are only used at or near mass detrainment and/or
            ! entrainment levels

            dellah(i,k) = -(zuo(i,k+1)*(hco(i,k+1)-heo_cup(i,k+1)) - &
                           zuo(i,k)*(hco(i,k)-heo_cup(i,k)))*egrav/dp &
                         +(zdo(i,k+1)*(hcdo(i,k+1)-heo_cup(i,k+1)) - &
                           zdo(i,k)*(hcdo(i,k)-heo_cup(i,k)))*egrav/dp*edto(i)

            !---meltglac-------------------------------------------------
            dellah(i,k) = dellah(i,k) - wlhf*melting(i,k)*egrav/dp

            !- check h conservation
            ! trash2 = trash2+ (dellah(i,k))*dp/g


            !-- take out cloud liquid water for detrainment
            detup = up_massdetro(i,k)
            dz = zo_cup(i,k)-zo_cup(i,k-1)
            if ( k < ktop(i) ) then
              dellaqc(i,k) = zuo(i,k)*c1d(i,k)*qrco(i,k)*dz/dp*egrav
            else
              dellaqc(i,k) = detup*0.5_rkx*(qrco(i,k+1)+qrco(i,k)) *egrav/dp
            end if
            !---
            g_rain = 0.5_rkx*(pwo(i,k)+pwo(i,k+1))*egrav/dp
            ! pwdo < 0 and e_dn must > 0
            e_dn = -0.5_rkx*(pwdo(i,k)+pwdo(i,k+1))*egrav/dp*edto(i)
            !-- condensation source term = detrained + flux divergence of
            !-- cloud liquid water (qrco) + converted to rain

            c_up = dellaqc(i,k)+(zuo(i,k+1)* qrco(i,k+1) - &
                               zuo(i,k)* qrco(i,k))*egrav/dp + g_rain
            !c_up = dellaqc(i,k)+ g_rain
            !-- water vapor budget
            ! -- = flux divergence z*(q_c - q_env)_up_and_down &
            !--   - condensation term + evaporation
            dellaq(i,k) = -(zuo(i,k+1)*(qco(i,k+1)-qo_cup(i,k+1)) - &
                           zuo(i,k)*(qco(i,k)-qo_cup(i,k)))*egrav/dp &
                         +(zdo(i,k+1)*(qcdo(i,k+1)-qo_cup(i,k+1)) - &
                           zdo(i,k)*(qcdo(i,k)-qo_cup(i,k)))*egrav/dp*edto(i) &
                         - c_up + e_dn
            if ( k <= jmin(i)-1 ) dellat_d(i,k) = &
                edto(i)*dd_massdetro(i,k)*(0.5_rkx*(hcdo(i,k+1)+hcdo(i,k)) &
                -heo(i,k)) &
                *egrav/dp

            !- check water conservation liq+condensed (including rainfall)
            ! trash= trash+ (dellaq(i,k)+dellaqc(i,k)+ g_rain-e_dn)*dp/g

          end do ! k
        end if
      end do

    else ! subsidence spreading
      call dellas_nosub(itf,ktf,its,ite,kts,kte,ierr,po_cup,us,u_cup,ucd,uc, &
                        up_massentro,up_massdetro,dd_massentro,dd_massdetro, &
                        edto,zuo,zdo,k22,jmin,ktop,dellu)
      call dellas_nosub(itf,ktf,its,ite,kts,kte,ierr,po_cup,vs,v_cup,vcd,vc, &
                        up_massentro,up_massdetro,dd_massentro,dd_massdetro, &
                        edto,zuo,zdo,k22,jmin,ktop,dellv)


      do i = its,itf
        do k = kts+1,ktop(i)
          dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
          pgc = pgcon
          if ( k >= ktop(i) ) pgc = 0.0_rkx

          subten_u(i,k) = -(zuo(i,k+1)*(-u_cup(i,k+1)) &
              - zuo(i,k)*(-u_cup(i,k)))*egrav/dp &
                          +(zdo(i,k+1)*(-u_cup(i,k+1)) &
                              - zdo(i,k)*(-u_cup(i,k)))*egrav/dp*edto(i)*pgcd
          subten_v(i,k) = -(zuo(i,k+1)*(-v_cup(i,k+1)) &
              - zuo(i,k)*(-v_cup(i,k)))*egrav/dp &
                          +(zdo(i,k+1)*(-v_cup(i,k+1)) &
                              - zdo(i,k)*(-v_cup(i,k)))*egrav/dp*edto(i)*pgcd
        end do
      end do

      call dellas_nosub(itf,ktf,its,ite,kts,kte,ierr,po_cup,heo,heo_cup,hcdo, &
                        hco,up_massentro,up_massdetro,dd_massentro, &
                        dd_massdetro,edto,zuo,zdo,k22,jmin,ktop,dellah)
      call dellas_nosub(itf,ktf,its,ite,kts,kte,ierr,po_cup,qo,qo_cup,qcdo, &
                        qco,up_massentro,up_massdetro,dd_massentro, &
                        dd_massdetro,edto,zuo,zdo,k22,jmin,ktop,dellaq)
      do i = its,itf
        if ( ierr(i) == 0 ) then

          dp = 100.0_rkx*(po_cup(i,1)-po_cup(i,2))

          dellat_d(i,1) = zdo(i,2)*edto(i)*(hcdo(i,2)-heo_cup(i,2))*egrav/dp


          ! --- moist static energy : flux form + source/sink terms + time
          ! explicit
          !
          if ( use_fct == 0 ) then
            do k = kts+1,ktop(i)
              dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
              ! these three are only used at or near mass detrainment and/or
              ! entrainment levels

              !---meltglac-------------------------------------------------
              dellah(i,k) = dellah(i,k) - wlhf*melting(i,k)*egrav/dp
              subten_h(i,k) = -(zuo(i,k+1)*(-heo_cup(i,k+1)) &
                  - zuo(i,k)*(-heo_cup(i,k)))*egrav/dp &
                              +(zdo(i,k+1)*(-heo_cup(i,k+1)) &
                                  - zdo(i,k)*(-heo_cup(i,k)))*egrav/dp*edto(i)
              dellah(i,k) = dellah(i,k) + subten_h(i,k)
            end do
          else ! use_fct=1 is preferred choice !
            !-- FCT scheme for the subsidence transport: d(M_env*S_env)/dz
            sub_tend(:) = 0.0_rkx ! dummy array
            trcflx_in(:) = 0.0_rkx ! dummy array
            massflx(:) = 0.0_rkx
            dtime_max = dtime
            p_local(kts:kte) = po_cup(i,kts:kte)
            h_local(kts:kte) = heo_cup(i,kts:kte)
            do k = kts,ktop(i)
              dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
              massflx(k) = -(zuo(i,k)  -edto(i)*zdo(i,k))
              trcflx_in(k) = massflx(k)*heo_cup(i,k)
              dtime_max = min(dtime_max,0.5_rkx*dp)
            end do
            call fct1d3(ktop(i),kte,dtime_max,p_local,h_local,massflx, &
                        trcflx_in(:),sub_tend(:),egrav)

            do k = kts,ktop(i)
              dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
              !- update with subsidence term from the FCT scheme
              dellah(i,k) = dellah(i,k) + sub_tend(k)
              !--- for output only
              subten_h(i,k) = sub_tend(k)
            end do ! k
          end if

          !---meltglac-------------------------------------------------

          do k = kts+1,ktop(i)
            !-- take out cloud liquid water for detrainment
            dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
            detup = up_massdetro(i,k)
            dz = zo_cup(i,k)-zo_cup(i,k-1)
            if ( k < ktop(i) ) then
              dellaqc(i,k) = zuo(i,k)*c1d(i,k)*qrco(i,k)*dz/dp*egrav
            else
              dellaqc(i,k) = detup*0.5_rkx*(qrco(i,k+1)+qrco(i,k)) *egrav/dp
            end if
            !---
          end do
          ! subsidence terms for q
          if ( use_fct == 0 ) then
            do k = kts+1,ktop(i)
              dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
              sub_tend(k) = -(zuo(i,k+1)*(-qo_cup(i,k+1)) - zuo(i,k) &
                  *(-qo_cup(i,k)))*egrav/dp &
                           +(zdo(i,k+1)*(-qo_cup(i,k+1)) - zdo(i,k) &
                               *(-qo_cup(i,k)))*egrav/dp*edto(i)
              subten_q(i,k) = sub_tend(k)
            end do
          else
            !-- FCT scheme for the subsidence transport: d(M_env*S_env)/dz
            sub_tend(:) = 0.0_rkx ! dummy array
            trcflx_in(:) = 0.0_rkx ! dummy array
            p_local(kts:kte) = po_cup(i,kts:kte)
            h_local(kts:kte) = qo_cup(i,kts:kte)
            massflx(:) = 0.0_rkx
            dtime_max = dtime

            do k = kts,ktop(i)
              dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
              massflx(k) = -(zuo(i,k)  -edto(i)*zdo(i,k))
              trcflx_in(k) = massflx(k)*qo_cup(i,k)
              dtime_max = min(dtime_max,0.5_rkx*dp)
            end do
            call fct1d3(ktop(i),kte,dtime_max,p_local,h_local,massflx, &
                        trcflx_in,sub_tend(:),egrav)
          end if

          !--- add the contribuition from the environ subsidence
          subten_q(i,kts:ktop(i)) = sub_tend(kts:ktop(i))
          dellaq(i,kts:ktop(i)) = dellaq(i,kts:ktop(i)) + sub_tend(kts:ktop(i))

          ! for cold pool calcs
          do k = 2,jmin(i)-1
            dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
            dellat_d(i,k) = edto(i)*dd_massdetro(i,k) &
                *(0.5_rkx*(hcdo(i,k+1)+hcdo(i,k))-heo(i,k))*egrav/dp
          end do
        end if ! ierr

      end do
    end if ! sub3d

444 format(1x,i2,1x,7e12.4) !,1x,f7.2,2x,e13.5)
    !
    !--- using dellas, calculate changed environmental profiles
    !
    mbdt = 0.1_rkx
    do i = its,itf
      xaa0_ens(i,1) = 0.0_rkx
    end do

    do i = its,itf
      if ( ierr(i) == 0 ) then
        do k = kts,ktf
          xhe(i,k) = dellah(i,k)*mbdt+heo(i,k)
          xq(i,k) = max(1.0e-16_rkx,dellaq(i,k)*mbdt+qo(i,k))
          dellat(i,k) = (1.0_rkx/cpd)*(dellah(i,k)-wlhv*dellaq(i,k))
          subten_t(i,k) = (1.0_rkx/cpd)*(subten_h(i,k)-wlhv*subten_q(i,k))
          xt(i,k) = dellat(i,k)*mbdt+tn(i,k)
          xt(i,k) = max(190.0_rkx,xt(i,k))
        end do

        ! Smooth dellas (HCB)
        do k = kts+1,ktf-1
          xt(i,k) = tn(i,k)+0.25_rkx*(dellat(i,k-1) + 2.0_rkx*dellat(i,k) &
              + dellat(i,k+1)) * mbdt
          xt(i,k) = max(190.0_rkx,xt(i,k))
          xq(i,k) = max(1.0e-16_rkx, qo(i,k)+0.25_rkx &
              *(dellaq(i,k-1) + 2.0_rkx*dellaq(i,k) + dellaq(i,k+1)) * mbdt)
          xhe(i,k) = heo(i,k)+0.25_rkx*(dellah(i,k-1) + 2.0_rkx*dellah(i,k) &
              + dellah(i,k+1)) * mbdt
        end do
      end if
    end do
    do i = its,itf
      if ( ierr(i) == 0 ) then
        xhe(i,ktf) = heo(i,ktf)
        xq(i,ktf) = qo(i,ktf)
        xt(i,ktf) = tn(i,ktf)
      end if
    end do
    !
    ! - Call cup_env() to calculate moist static energy, heights, qes
    !
    call cup_env(xz,xqes,xhe,xhes,xt,xq,po,z1,psur,ierr,-1,itf,ktf,its, &
                 ite,kts,kte)
    !
    ! - Call cup_env_clev() to calculate environmental values on cloud levels
    !
    call cup_env_clev(xt,xqes,xq,xhe,xhes,xz,po,xqes_cup,xq_cup,xhe_cup, &
                      xhes_cup,xz_cup,po_cup,gamma_cup,xt_cup,psur,ierr,z1, &
                      itf,ktf,its,ite,kts,kte)
    !
    !
    !**************************** static control
    !
    !--- moist static energy inside cloud
    !
    do k = kts,ktf
      do i = its,itf
        xhc(i,k) = 0.0_rkx
        xdby(i,k) = 0.0_rkx
      end do
    end do
    do i = its,itf
      if ( ierr(i) == 0 ) then
        x_add = wlhv*zqexec(i)+cpd*ztexec(i)
        call get_cloud_bc(kte,xhe_cup(i,1:kte),xhkb(i),k22(i),x_add)
        do k = 1,start_level(i)-1
          xhc(i,k) = xhe_cup(i,k)
        end do
        k = start_level(i)
        xhc(i,k) = xhkb(i)
      end if !ierr
    end do
    !
    !
    do i = its,itf
      if ( ierr(i) == 0 ) then
        do k = start_level(i)  +1,ktop(i)
          xhc(i,k) = (xhc(i,k-1)*xzu(i,k-1)-0.5_rkx*up_massdetro(i,k-1) &
              *xhc(i,k-1)  + &
                                             up_massentro(i,k-1)*xhe(i,k-1)) / &
                              (xzu(i,k-1)-0.5_rkx*up_massdetro(i,k-1) &
                                  +up_massentro(i,k-1))


          !---meltglac-------------------------------------------------
          !
          !- include glaciation effects on xhc
          !                          ------ ice content --------
          xhc(i,k) = xhc(i,k)+ wlhf*(1.0_rkx-p_liq_ice(i,k))*qrco(i,k)
          !---meltglac-------------------------------------------------

          xdby(i,k) = xhc(i,k)-xhes_cup(i,k)
        end do
        do k = ktop(i)+1,ktf
          xhc(i,k) = xhes_cup(i,k)
          xdby(i,k) = 0.0_rkx
        end do
      end if
    end do
    !
    ! - Call cup_up_aa0() to calculate workfunctions for updraft
    !
    call cup_up_aa0(xaa0,xz,xzu,xdby,gamma_cup,xt_cup,kbcon,ktop,ierr,itf,ktf, &
                    its,ite,kts,kte)
    do i = its,itf
      if ( ierr(i) == 0 ) then
        xaa0_ens(i,1) = xaa0(i)
        do k = kts,ktop(i)
          do nens3 = 1,maxens3
            if ( nens3 == 7 ) then
              !--- b=0
              pr_ens(i,nens3) = pr_ens(i,nens3) +pwo(i,k)+edto(i)*pwdo(i,k)
              !--- b=beta
            else if ( nens3 == 8 ) then
              pr_ens(i,nens3) = pr_ens(i,nens3)+ pwo(i,k)+edto(i)*pwdo(i,k)
              !--- b=beta/2
            else if ( nens3 == 9 ) then
              pr_ens(i,nens3) = pr_ens(i,nens3) +  pwo(i,k)+edto(i)*pwdo(i,k)
            else
              pr_ens(i,nens3) = pr_ens(i,nens3)+ pwo(i,k) +edto(i)*pwdo(i,k)
            end if
          end do
        end do
        if ( pr_ens(i,7) < 1.0e-6_rkx ) then
          ierr(i) = 18
#ifndef _OPENACC
          ierrc(i) = "total normalized condensate too small"
#endif
          do nens3 = 1,maxens3
            pr_ens(i,nens3) = 0.0_rkx
          end do
        end if
        do nens3 = 1,maxens3
          if ( pr_ens(i,nens3) < 1.0e-5_rkx ) then
            pr_ens(i,nens3) = 0.0_rkx
          end if
        end do
      end if
    end do
    !
    !--- large scale forcing
    !
    !
    !------- check wether aa0 should have been zero, assuming this
    !        ensemble is chosen
    !
    !
    do i = its,itf
      ierr2(i) = ierr(i)
      ierr3(i) = ierr(i)
      k22x(i) = k22(i)
    end do
    call cup_maximi(heo_cup,2,kbmax,k22x,ierr,itf,ktf,its,ite,kts,kte)
    iloop = 2
    call cup_kbcon(ierrc,cap_max_increment,iloop,k22x,kbconx,heo_cup,heso_cup, &
                   hkbo,ierr2,kbmax,po_cup,cap_max,ztexec,zqexec,0,itf,ktf, &
                   its,ite,kts,kte,z_cup,entr_rate,heo,imid)
    iloop = 3
    call cup_kbcon(ierrc,cap_max_increment,iloop,k22x,kbconx,heo_cup,heso_cup, &
                   hkbo,ierr3,kbmax,po_cup,cap_max,ztexec,zqexec,0,itf,ktf, &
                   its,ite,kts,kte,z_cup,entr_rate,heo,imid)
    !
    ! - Call cup_forcing_ens_3d() to calculate cloud base mass flux
    !
    do i = its,itf
      mconv(i) = 0
      if ( ierr(i) /= 0 ) cycle
      do k = 1,ktop(i)
        dq = (qo_cup(i,k+1)-qo_cup(i,k))
        mconv(i) = mconv(i)+omeg(i,k)*dq/egrav
      end do
      if ( mconv(i) < mc_thresh(i) .and. dx(i) < dx_thresh ) ierr(i) = 2242
    end do
    call cup_forcing_ens_3d(closure_n,xland1,aa0,aa1,xaa0_ens,mbdt,dtime,ierr, &
                            ierr2,ierr3,xf_ens,axx,forcing,maxens3,mconv, &
                            rand_clos,po_cup,ktop,omeg,zdo,zdm,k22,zuo,pr_ens, &
                            edto,edtm,kbcon,ichoice,imid,ipr,itf,ktf,its,ite, &
                            kts,kte,dicycle,tau_ecmwf,aa1_bl,xf_dicycle)
    !
    do k = kts,ktf
      do i = its,itf
        if ( ierr(i) == 0 ) then
          dellat_ens(i,k,1) = dellat(i,k)
          dellaq_ens(i,k,1) = dellaq(i,k)
          dellaqc_ens(i,k,1) = dellaqc(i,k)
          pwo_ens(i,k,1) = pwo(i,k) +edto(i)*pwdo(i,k)
        else
          dellat_ens(i,k,1) = 0.0_rkx
          dellaq_ens(i,k,1) = 0.0_rkx
          dellaqc_ens(i,k,1) = 0.0_rkx
          pwo_ens(i,k,1) = 0.0_rkx
        end if
      end do
    end do

    !
    !--- feedback
    !
    if ( imid == 1 .and. ichoice <= 2 ) then
      do i = its,itf
        !-boundary layer qe
        xff_mid(i,1) = 0.0_rkx
        xff_mid(i,2) = 0.0_rkx
        if ( ierr(i) == 0 ) then
          blqe = 0.0_rkx
          trash = 0.0_rkx
          if ( k22(i) < kpbl(i)+1 ) then
            do k = 1,kpbl(i)
              blqe = blqe+100.0_rkx*dhdt(i,k)*(po_cup(i,k)-po_cup(i,k+1)) /egrav
            end do
            trash = max((hco(i,kbcon(i))-heo_cup(i,kbcon(i))),1.0e1_rkx)
            xff_mid(i,1) = max(0.0_rkx,blqe/trash)
            xff_mid(i,1) = min(0.1_rkx,xff_mid(i,1))
          end if
          xff_mid(i,2) = min(0.1_rkx,0.03_rkx*zws(i))
          forcing(i,1) = xff_mid(i,1)
          forcing(i,2) = xff_mid(i,2)
        end if
      end do
    end if
    call cup_output_ens_3d(xff_mid,xf_ens,ierr,dellat_ens,dellaq_ens, &
                           dellaqc_ens,outt,outq,outqc,dx,subten_h,subten_q, &
                           subten_t,subten_u,subten_v,zuo,pre,pwo_ens,xmb, &
                           ktop,edto,pwdo,'deep',ierr2,ierr3,po_cup,pr_ens, &
                           maxens3,sig,closure_n,xland1,xmbm_in,xmbs_in, &
                           ichoice,imid,ipr,itf,ktf,its,ite,kts,kte,dicycle, &
                           xf_dicycle)
    if ( icoldpool > 0 .and. imid == 0 ) then
      buoysrc(:,:) = 0.0_rkx
      do i = its,itf
        vcpool(i) = 0.0_rkx
        wlpool(i) = 0.0_rkx
        total_dz = 0.0_rkx
        beta_x(i) = 0.0_rkx
        if ( ierr(i) > 0 ) cycle ! exit loopI
        do k = kts,jmin(i)-1
          buoysrc(i,k) = beta_x(i)-dellat_d(i,k)*xmb(i)*dtime !/sig(i)*cp
          if ( buoysrc(i,k) < epsx .or. total_dz > z_detr ) cycle
          h_env = heo(i,k)
          dz = zo(i,k+1)-zo(i,k)
          total_dz = total_dz + dz
          vcpool(i) = vcpool(i) + (egrav*dz*min(mx_buoy2,buoysrc(i,k)) /h_env)
          wlpool(i) = wlpool(i) + (egrav*dz*min(mx_buoy2,buoysrc(i,k)) /h_env)
        end do
        do k = kts,jmin(i)-1
          buoysrc(i,k) = -dellat_d(i,k)*xmb(i)*dtime
        end do
        vcpool(i) = min(10.0_rkx, kfr *sqrt(vcpool(i)))
        slope_pool(i) = alpha_dd
        wlpool(i) = min(10.0_rkx,  kfr &
            *sin(slope_pool(i)*mathpi/180.0_rkx) &
            * sqrt(wlpool(i)))
      end do ! i-loop
    end if ! icoldpool


    ! - Call rain_evap_below_cloudbase() to calculate evaporation below
    ! cloud base

    ! call rain_evap_below_cloudbase(itf,ktf,its,ite, &
    ! kts,kte,ierr,kbcon,xmb,psur,xland,qo_cup, &
    ! po_cup,qes_cup,pwavo,edto,pwevo,pre,outt,outq) !,outbuoy)

    !
    !
    ! - atmospheric composition tracers
    !
    ! ## Determine whether to perform aerosol transport
    if ( do_smoke_transport .and. nchem > 0 ) then
      !
      ! initialize tracers if they exist
      !
      chem(:,:,:) = 0.0_rkx
      do nv = 1,nchem
        do k = 1, ktf
          do i = 1, itf
            chem(i,k,nv) = max(qamin, chem3d(i,k,nv))
          end do
        end do
      end do

      wetdpc_deep = 0.0_rkx

      chem_pwav(:,:) = 0.0_rkx
      chem_psum(:,:) = 0.0_rkx
      chem_pw(:,:,:) = 0.0_rkx
      chem_pwd(:,:,:) = 0.0_rkx
      pwdper(:,:) = 0.0_rkx
      chem_down(:,:,:) = 0.0_rkx
      chem_up(:,:,:) = 0.0_rkx
      chem_c(:,:,:) = 0.0_rkx
      chem_cup(:,:,:) = 0.0_rkx

      do i = its,itf
        if ( ierr(i) == 0 ) then
          do k = kts,jmin(i)
            if ( pwavo(i) /= 0.0_rkx ) pwdper(i,k) = -edtc(i,1)*pwdo(i,k) &
                /pwavo(i)
          end do
          pwdper(i,:) = 0.0_rkx
          do nv = 1,nchem
            do k = kts+1,ktf
              chem_cup(i,k,nv) = 0.5_rkx*(chem(i,k-1,nv)+chem(i,k,nv))
            end do
            chem_cup(i,kts,nv) = chem(i,kts,nv)
            !
            ! in updraft
            !
            do k = 1,k22(i)
              chem_up(i,k,nv) = chem_cup(i,k,nv)
            end do
            do k = k22(i)+1,ktop(i)
              chem_up(i,k,nv) = (chem_up(i,k-1,nv)*zuo(i,k-1) &
                       -0.5_rkx*up_massdetr(i,k-1)*chem_up(i,k-1,nv)+ &
                       up_massentr(i,k-1)*chem(i,k-1,nv))   / &
                       (zuo(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
                           +up_massentr(i,k-1))
              chem_c(i,k,nv) = fscav(nv)*chem_up(i,k,nv)
              dz = zo_cup(i,k)-zo_cup(i,k-1)
              trash2 = chem_up(i,k,nv)-chem_c(i,k,nv)
              trash = chem_c(i,k,nv)/(1.0_rkx+c0t3d(i,k)*dz)
              chem_pw = c0t3d(i,k)*dz*trash*zuo(i,k)
              chem_up(i,k,nv) = trash2+trash
              chem_pwav(i,nv) = chem_pwav(i,nv)+chem_pw(i,k,nv) ! *g/dp
            end do
            do k = ktop(i)+1,ktf
              chem_up(i,k,nv) = chem_cup(i,k,nv)
            end do
            !
            ! in downdraft
            !
            chem_down(i,jmin(i)+1,nv) = chem_cup(i,jmin(i)+1,nv)
            chem_psum(i,nv) = 0.0_rkx
            do ki = jmin(i),2,-1
              dp = 100.0_rkx*(po_cup(i,ki)-po_cup(i,ki+1))
              chem_down(i,ki,nv) = (chem_down(i,ki+1,nv)*zdo(i,ki+1) &
                    -0.5_rkx*dd_massdetro(i,ki)*chem_down(i,ki+1,nv)+ &
                    dd_massentro(i,ki)*chem(i,ki,nv))   / &
                    (zdo(i,ki+1)-0.5_rkx*dd_massdetro(i,ki) &
                        +dd_massentro(i,ki))
              chem_down(i,ki,nv) = chem_down(i,ki,nv)+pwdper(i,ki) &
                  *chem_pwav(i,nv)
              chem_pwd(i,ki,nv) = max(0.0_rkx,pwdper(i,ki)*chem_pwav(i,nv))
            end do
            !   total wet deposition
            do k = 1,ktf-1
              dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
              chem_psum(i,nv) = chem_psum(i,nv)+chem_pw(i,k,nv)*egrav !/dp
            end do
            chem_psum(i,nv) = chem_psum(i,nv)*xmb(i)*dtime
            !
          end do ! nchem
        end if ! ierr=0
      end do ! i

      dellac(:,:,:) = 0.0_rkx

      do nv = 1,nchem
        do i = its,itf
          if ( ierr(i) == 0 ) then
            dp = 100.0_rkx*(po_cup(i,1)-po_cup(i,2))
            dellac(i,1,nv) = dellac(i,1,nv) &
                +(edto(i)*zdo(i,2)*chem_down(i,2,nv)) &
                *egrav/dp*xmb(i)
            if ( k22(i) == 2 ) then
              entupk = zuo(i,2)
              dellac(i,1,nv) = dellac(i,1,nv)-entupk*chem_cup(i,2,nv)*egrav/dp &
                  *xmb(i)
            end if
            do k = kts+1,ktop(i)-1
              detup = 0.0_rkx
              detdo = 0.0_rkx
              entup = 0.0_rkx
              entdo = 0.0_rkx
              entdoj = 0.0_rkx
              dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
              !  entrainment/detrainment for updraft
              entdo = edto(i)*dd_massentro(i,k)*chem(i,k,nv)
              detdo = edto(i)*dd_massdetro(i,k)*0.5_rkx &
                  *(chem_down(i,k+1,nv)+chem_down(i,k,nv))
              entup = up_massentro(i,k)*chem(i,k,nv)
              detup = up_massdetro(i,k)*0.5_rkx &
                  *(chem_up(i,k+1,nv)+chem_up(i,k,nv))
              !  special levels
              if ( k == k22(i)-1 ) then
                entup = zuo(i,k+1)*chem_cup(i,k+1,nv)
                detup = 0.0_rkx
              end if
              if ( k == jmin(i) ) entdoj = edto(i)*zdo(i,k)*chem_cup(i,k,nv)
              ! mass budget
              dellac(i,k,nv) = dellac(i,k,nv) + (detup+detdo-entdo-entup &
                  -entdoj)*egrav/dp*xmb(i)
            end do
            dellac(i,ktop(i),nv) = zuo(i,ktop(i))*chem_up(i,ktop(i), &
                nv)*egrav/dp*xmb(i)
          end if ! ierr
        end do ! i
      end do ! nchem loop

      ! fct for subsidence
      massflx(:) = 0.0_rkx
      do nv = 1,nchem
        do i = its,itf
          c_local(:) = 0.0_rkx
          if ( ierr(i) == 0 ) then
            trcflx_in(:) = 0.0_rkx
            dtime_max = dtime

            ! initialize fct routine
            do k = kts,ktop(i)
              dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
              dtime_max = min(dtime_max,0.5_rkx*dp)
              massflx(k) = -xmb(i)*(zuo(i,k)-edto(i)*zdo(i,k))
              trcflx_in(k) = massflx(k)*chem_cup(i,k,nv)
              c_local(k) = chem(i,k,nv)
            end do
            trcflx_in(1) = 0.0_rkx
            massflx(1) = 0.0_rkx
            p_local(kts:kte) = po_cup(i,kts:kte)
            call fct1d3(ktop(i),kte,dtime_max,p_local,c_local,massflx, &
                        trcflx_in,dellac2,egrav)
            do k = kts,ktop(i)
              trash = chem(i,k,nv)
              chem(i,k,nv) = chem(i,k,nv) + (dellac(i,k,nv)+dellac2(k))*dtime
              if ( chem(i,k,nv) < qamin ) then
                dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
                wetdpc_deep(i,nv) = wetdpc_deep(i,nv)+(qamin-chem(i,k,nv))*dp &
                    /egrav/dtime
                chem(i,k,nv) = qamin
              end if
            end do
          end if

        end do ! i
      end do ! nchem loop

      ! - Store aerosol concentrations if present
      do nv = 1, nchem
        do i = 1, itf
          do k = 1, ktf
            if ( ierr(i) == 0 ) then
              if ( k <= ktop(i) ) then
                dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
                wetdpc_deep(i,nv) = wetdpc_deep(i,nv) &
                    + ((chem3d(i,k,nv)-chem(i,k,nv))*dp/(egrav*dtime))
                chem3d(i,k,nv) = chem(i,k,nv)
              end if
            end if
          end do
          wetdpc_deep(i,nv) = max(wetdpc_deep(i,nv),qamin)
        end do
      end do

    end if ! nchem > 0

    k = 1
    do i = its,itf
      if ( ierr(i) == 0 .and. pre(i) > 0.0_rkx ) then
        forcing(i,6) = sig(i)
        pre(i) = max(pre(i),0.0_rkx)
        xmb_out(i) = xmb(i)
        outu(i,1) = dellu(i,1)*xmb(i)
        outv(i,1) = dellv(i,1)*xmb(i)
        do k = kts+1,ktop(i)
          outu(i,k) = 0.25_rkx*((dellu(i,k-1)-subten_u(i,k-1)) &
                    +2.0_rkx*(dellu(i,k)-subten_u(i,k)) &
                    +(dellu(i,k+1)-subten_u(i,k+1)))*xmb(i)
          outv(i,k) = 0.25_rkx*((dellv(i,k-1)-subten_v(i,k-1)) &
                    +2.0_rkx*(dellv(i,k)-subten_v(i,k)) &
                    +(dellv(i,k+1)-subten_v(i,k+1)))*xmb(i)
        end do
        subten_u(i,kts:ktop(i)) = subten_u(i,kts:ktop(i))*xmb(i)
        subten_v(i,kts:ktop(i)) = subten_v(i,kts:ktop(i))*xmb(i)
      else if ( ierr(i) /= 0 .or. pre(i) == 0.0_rkx ) then
        ktop(i) = 0
        pre(i) = 0.0_rkx
        xmb_out(i) = 0.0_rkx
        kbcon(i) = 0
        k22(i) = 0
        do k = kts,kte
          outt(i,k) = 0.0_rkx
          outq(i,k) = 0.0_rkx
          outqc(i,k) = 0.0_rkx
          outu(i,k) = 0.0_rkx
          outv(i,k) = 0.0_rkx
          cupclw(i,k) = 0.0_rkx
          cnvwt(i,k) = 0.0_rkx
          subten_h(i,k) = 0.0_rkx
          subten_q(i,k) = 0.0_rkx
          subten_t(i,k) = 0.0_rkx
          subten_u(i,k) = 0.0_rkx
          subten_v(i,k) = 0.0_rkx
        end do
      end if
    end do
    !-----downdraft_cold_pool---------------
    if ( icoldpool /= 0 .and. icoldpool /= 2 .and. imid == 0 ) then
      ! --- adding the gust front horizontal speed to the 2-d MCL wind
      ! --- only magnitude is augmented, direction is kept the same
      do i = its,itf
        umcl(i) = 0.0_rkx
        vmcl(i) = 0.0_rkx
        dpsum = 0.0_rkx
        if ( ierr(i) > 0 ) cycle
        do k = kts+1,ktop(i)-1
          trash = -(po_cup(i,k)-po_cup(i,kts))
          if ( trash > 300.0_rkx .and. trash < 600.0_rkx ) then
            dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
            umcl(i) = umcl(i)+us(i,k)*dp
            vmcl(i) = vmcl(i)+us(i,k)*dp
            dpsum = dpsum+dp
          end if
        end do
        umcl(i) = umcl(i)/dpsum
        vmcl(i) = vmcl(i)/dpsum

        mcl_speed = sqrt(umcl(i)**2 + vmcl(i)**2)
        aux = (mcl_speed + vcpool(i))/(mcl_speed+1.0e-6_rkx)
        umcl(i) = aux * umcl(i)
        vmcl(i) = aux * vmcl(i)
      end do
      ! --- gust front momentum impact
      do i = its,itf
        if ( ierr(i) > 0 .or. vcpool(i) <= 0.0_rkx ) cycle
        k = kts
        dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
        outu(i,k) = outu(i,k) + edto(i)*zdo(i,k+1)*umcl(i)*egrav/dp*xmb(i)
        outv(i,k) = outv(i,k) + edto(i)*zdo(i,k+1)*vmcl(i)*egrav/dp*xmb(i)
        do k = kts+1,kdet(i)
          dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
          outu(i,k) = outu(i,k) + edto(i)*dd_massdetro(i,k)*umcl(i) &
              *egrav/dp*xmb(i)
          outv(i,k) = outv(i,k) + edto(i)*dd_massdetro(i,k)*vmcl(i) &
              *egrav/dp*xmb(i)
        end do
      end do
    end if ! icoldpool
    if ( icoldpool == 1 ) vcpool(:) = 0.0_rkx

    ! rain evaporation as in sas
    !
    if ( irainevap == 1 ) then
      do i = its,itf
        rntot(i) = 0.0_rkx
        delqev(i) = 0.0_rkx
        delq2(i) = 0.0_rkx
        rn(i) = 0.0_rkx
        rntot(i) = 0.0_rkx
        rain = 0.0_rkx
        if ( ierr(i) == 0 ) then
          do k = ktop(i), 1, -1
            rain = pwo(i,k) + edto(i) * pwdo(i,k)
            rntot(i) = rntot(i) + rain * xmb(i)* 0.001_rkx * dtime
          end do
        end if
      end do
      do i = its,itf
        qevap(i) = 0.0_rkx
        flg(i) = .true.
        if ( ierr(i) == 0 ) then
          evef = edt(i) * grell_evfact * sig_init(i)**2
          do k = ktop(i), 1, -1
            rain = pwo(i,k) + edto(i) * pwdo(i,k)
            rn(i) = rn(i) + rain * xmb(i) * 0.001_rkx * dtime
            !if(po(i,k).gt.400.)then
            if ( flg(i) ) then
              q1 = qo(i,k)+(outq(i,k))*dtime
              t1 = tn(i,k)+(outt(i,k))*dtime
              qcond(i) = evef * (q1 - qeso(i,k)) &
                   / (1.0_rkx + el2orc * qeso(i,k) / t1**2)
              dp = -100.0_rkx*(p_cup(i,k+1)-p_cup(i,k))
              if ( rn(i) > 0.0_rkx .and. qcond(i) < 0.0_rkx ) then
                qevap(i) = -qcond(i) * (1.0_rkx &
                    -exp(-0.32_rkx*sqrt(dtime*rn(i))))
                qevap(i) = min(qevap(i), rn(i)*1000.0_rkx*egrav/dp)
                delq2(i) = delqev(i) + 0.001_rkx * qevap(i) * dp / egrav
              end if
              if ( rn(i) > 0.0_rkx .and. qcond(i) < 0.0_rkx .and. &
                   delq2(i) > rntot(i) ) then
                qevap(i) = 1000.0_rkx* egrav * (rntot(i) - delqev(i)) / dp
                flg(i) = .false.
              end if
              if ( rn(i) > 0.0_rkx .and. qevap(i) > 0.0_rkx ) then
                outq(i,k) = outq(i,k) + qevap(i)/dtime
                outt(i,k) = outt(i,k) - elocp * qevap(i)/dtime
                rn(i) = max(0.0_rkx,rn(i) - 0.001_rkx * qevap(i) * dp / egrav)
                pre(i) = pre(i) - qevap(i) * dp /egrav/dtime
                pre(i) = max(pre(i),0.0_rkx)
                delqev(i) = delqev(i) + 0.001_rkx*dp*qevap(i)/egrav
              end if
              !endif ! 400mb
            end if
          end do
          !       pre(i)=1000.*rn(i)/dtime
        end if
      end do
    end if

    do i = its,itf
      if ( ierr(i) == 0 ) then
        if ( aeroevap > 1 ) then
          ! aerosol scavagening
          ccnloss(i) = ccn(i)*pefc(i)*xmb(i) ! HCB
          ccn(i) = ccn(i) - ccnloss(i)*scav_factor
        end if
      end if
    end do

    !
    ! > - Since kinetic energy is being dissipated, add heating accordingly
    ! (from
    ! ecmwf)
    !
    do i = its,itf
      if ( ierr(i) == 0 ) then
        dts = 0.0_rkx
        fpi = 0.0_rkx
        do k = kts,ktop(i)
          dp = (po_cup(i,k)-po_cup(i,k+1))*100.0_rkx
          !total ke dissiptaion estimate
          dts = dts -(outu(i,k)*us(i,k)+outv(i,k)*vs(i,k))*dp/egrav
          ! fpi needed for calcualtion of conversion to pot.
          ! energyintegrated
          fpi = fpi  +sqrt(outu(i,k)*outu(i,k) + outv(i,k)*outv(i,k))*dp
        end do
        if ( fpi > 0.0_rkx ) then
          do k = kts,ktop(i)
            fp = sqrt((outu(i,k)*outu(i,k)+outv(i,k)*outv(i,k)))/fpi
            outt(i,k) = outt(i,k)+fp*dts*egrav/cpd
          end do
        end if
      end if
    end do

    !
    !---------------------------done------------------------------
    !

  end subroutine cu_gfl_deep_run


  ! Calculates tracer fluxes due to subsidence, only up-stream differencing
  !! is currently used but flux corrected transport can be turn on.
  subroutine fct1d3(ktop,n,dt,z,tracr,massflx,trflx_in,dellac,g)
    ! --- modify a 1-D array of tracer fluxes for the purpose of maintaining
    ! --- monotonicity (including positive-definiteness) in the tracer field
    ! --- during tracer transport.

    ! --- the underlying transport equation is   (d tracr/dt) = - (d trflx/dz)
    ! --- where  dz = |z(k+1)-z(k)| (k=1,...,n) and  trflx = massflx * tracr
    ! --- physical dimensions of tracr,trflx,dz are arbitrary to some extent
    ! --- but are subject to the constraint dim[trflx] = dim[tracr*(dz/dt)].

    ! --- note: tracr is carried in grid cells while z and fluxes are carried on
    ! --- interfaces. interface variables at index k are at grid location k-1/2.
    ! --- sign convention: mass fluxes are considered positive in +k direction.

    ! --- massflx and trflx_in  must be provided independently to allow the
    ! --- algorithm to generate an auxiliary low-order (diffusive) tracer flux
    ! --- as a stepping stone toward the final product trflx_out.

    implicit none
    ! number of grid cells
    ! dt, g: transport time step
    integer(ik4), intent(in) :: n, ktop
    real(rkx), intent(in) :: dt, g
    ! location of cell interfaces
    ! tracr: the transported variable
    real(rkx), dimension(n+0), intent(in) :: z
    real(rkx), dimension(n), intent(in) :: tracr
    ! mass flux across interfaces
    ! trflx_in: original tracer flux
    ! dellac: modified tracr flux
    ! trflx_out: modified tracr flux
    real(rkx), dimension(n+0), intent(in) :: massflx, trflx_in
    real(rkx), dimension(n+0), intent(out) :: dellac
    real(rkx), dimension(n+0) :: trflx_out, flx_lo, antifx, clipped
    integer(ik4) :: k, km1, kp1
    logical :: nan
    logical :: error = .false.
    logical :: vrbos = .true.
    real(rkx), dimension(n) :: dtovdz, trmax, trmin, soln_hi, totlin, totlout
    real(rkx), dimension(n) :: soln_lo, clipin, clipout
    real(rkx) :: arg
    ! prevent division by zero
    real(rkx), parameter :: epsil = 1.0e-22_rkx
    ! damper of antidff flux (1=no damping)
    real(rkx), parameter :: damp = 1.0_rkx
    ! NaN detector
    nan(arg) = .not. (arg >= 0.0_rkx .or. arg <= 0.0_rkx)
    dtovdz(:) = 0.0_rkx
    soln_lo(:) = 0.0_rkx
    antifx(:) = 0.0_rkx
    clipin(:) = 0.0_rkx
    totlin(:) = 0.0_rkx
    totlout(:) = 0.0_rkx
    clipout(:) = 0.0_rkx
    flx_lo(:) = 0.0_rkx
    trmin(:) = 0.0_rkx
    trmax(:) = 0.0_rkx
    clipped(:) = 0.0_rkx
    trflx_out(:) = 0.0_rkx
    do k = 1,ktop
      ! time step / grid spacing
      dtovdz(k) = 0.01_rkx*dt/abs(z(k+1)-z(k))*g
      if ( z(k) == z(k+1) ) error = .true.
    end do
    do k = 2,ktop
      if ( massflx(k) >= 0.0_rkx ) then
        flx_lo(k) = massflx(k)*tracr(k-1) ! low-order flux, upstream
      else
        flx_lo(k) = massflx(k)*tracr(k) ! low-order flux, upstream
      end if
      antifx(k) = trflx_in(k)-flx_lo(k) ! antidiffusive flux
    end do
    flx_lo(1) = trflx_in(1)
    flx_lo(ktop+1) = trflx_in(ktop+1)
    antifx(1) = 0.0_rkx
    antifx(ktop+1) = 0.0_rkx
    ! --- clip low-ord fluxes to make sure they don't violate
    ! positive-definiteness
    do k = 1,ktop
      ! total flux out
      totlout(k) = max(0.0_rkx,flx_lo(k+1))-min(0.0_rkx,flx_lo(k))
      clipout(k) = min(1.0_rkx,tracr(k)/max(epsil,totlout(k)) &
          / (1.0001_rkx*dtovdz(k)))
    end do

    do k = 2,ktop
      if ( massflx(k) >= 0.0_rkx ) then
        flx_lo(k) = flx_lo(k)*clipout(k-1)
      else
        flx_lo(k) = flx_lo(k)*clipout(k)
      end if
    end do
    if ( massflx(1) < 0.0_rkx ) flx_lo(1) = flx_lo(1)*clipout(1)
    if ( massflx(ktop+1) > 0.0_rkx ) flx_lo(ktop+1) = flx_lo(ktop+1) &
        *clipout(ktop)

    ! --- a positive-definite low-order (diffusive) solution can now be
    ! constructed

    do k = 1,ktop
      ! low-ord solutn
      soln_lo(k) = tracr(k)-(flx_lo(k+1)-flx_lo(k))*dtovdz(k)
      dellac(k) = -(flx_lo(k+1)-flx_lo(k))*dtovdz(k)/dt
      !dellac(k)=soln_lo(k)
    end do
    return
    do k = 1,ktop
      km1 = max(1,k-1)
      kp1 = min(ktop,k+1)
      trmax(k) = max(soln_lo(km1),soln_lo(k),soln_lo(kp1), &
                          tracr(km1),tracr(k),tracr(kp1)) ! upper bound
      trmin(k) = max(0.0_rkx,min(soln_lo(km1),soln_lo(k),soln_lo(kp1), &
                          tracr(km1),tracr(k),tracr(kp1))) ! lower bound
    end do

    do k = 1,ktop
      ! total flux in
      totlin(k) = max(0.0_rkx,antifx(k))-min(0.0_rkx,antifx(k+1))
      ! total flux out
      totlout(k) = max(0.0_rkx,antifx(k+1))-min(0.0_rkx,antifx(k))

      clipin(k) = min(damp,(trmax(k)-soln_lo(k))/max(epsil,totlin(k)) &
          / (1.0001_rkx*dtovdz(k)))
      clipout(k) = min(damp,(soln_lo(k)-trmin(k))/max(epsil,totlout(k)) &
          / (1.0001_rkx*dtovdz(k)))
#ifndef _OPENACC
      if ( nan(clipin(k)) ) write(stderr,*) &
            '(fct1d) error: clipin is NaN,  k=',k
      if ( nan(clipout(k)) ) write(stderr,*) &
            '(fct1d) error: clipout is NaN,  k=',k
#endif
      if ( clipin(k) < 0.0_rkx ) then
        error = .true.
      end if
      if ( clipout(k) < 0.0_rkx ) then
        error = .true.
      end if
      ! 100 format (a,i3/(4(a10,"=",es9.2)))
    end do

    do k = 2,ktop
      if ( antifx(k) > 0.0_rkx ) then
        clipped(k) = antifx(k)*min(clipout(k-1),clipin(k))
      else
        clipped(k) = antifx(k)*min(clipout(k),clipin(k-1))
      end if
      trflx_out(k) = flx_lo(k)+clipped(k)
      if ( nan(trflx_out(k)) ) then
#ifndef _OPENACC
        write(stderr,*) '(fct1d) error: trflx_out is NaN,  k=',k
#endif
        error = .true.
      end if
    end do
    trflx_out(1) = trflx_in(1)
    trflx_out(ktop+1) = trflx_in(ktop+1)
    do k = 1,ktop
      soln_hi(k) = tracr(k)-(trflx_out(k+1)-trflx_out(k))*dtovdz(k)
      dellac(k) = -g*(trflx_out(k+1)-trflx_out(k))*dtovdz(k)/dt
      !dellac(k)=soln_hi(k)
    end do

#ifndef _OPENACC
    if ( vrbos .or. error ) then
      !     do k=2,ktop
      !       write(32,99)k,                                          &
      !       'tracr(k)', tracr(k),                                   &
      !       'flx_in(k)', trflx_in(k),                               &
      !       'flx_in(k+1)', trflx_in(k+1),                           &
      !       'flx_lo(k)', flx_lo(k),                                 &
      !       'flx_lo(k+1)', flx_lo(k+1),                             &
      !       'soln_lo(k)', soln_lo(k),                               &
      !       'trmin(k)', trmin(k),                                   &
      !       'trmax(k)', trmax(k),                                   &
      !       'totlin(k)', totlin(k),                                 &
      !       'totlout(k)', totlout(k),                               &
      !       'clipin(k-1)', clipin(k-1),                             &
      !       'clipin(k)', clipin(k),                                 &
      !       'clipout(k-1)', clipout(k-1),                           &
      !       'clipout(k)', clipout(k),                               &
      !       'antifx(k)', antifx(k),                                 &
      !       'antifx(k+1)', antifx(k+1),                             &
      !       'clipped(k)', clipped(k),                               &
      !       'clipped(k+1)', clipped(k+1),                           &
      !       'flx_out(k)', trflx_out(k),                             &
      !       'flx_out(k+1)', trflx_out(k+1),                         &
      !       'dt/dz(k)', dtovdz(k),                                  &
      !       'final', tracr(k)-(trflx_out(k+1)-trflx_out(k))*dtovdz(k)
      ! 99    format ('(trc1d)   k =',i4/(3(a13,'=',es13.6)))
      !     end do
      if ( error ) stop '(fct1d error)'
    end if
#endif

    return
  end subroutine fct1d3

  ! Calculates rain evaporation below cloud base.
  ! pre, outt, outq: ,outbuoy)
  subroutine rain_evap_below_cloudbase(itf,ktf,its,ite,kts,kte,ierr,kbcon,xmb, &
                                       psur,xland,qo_cup,po_cup,qes_cup,pwavo, &
                                       edto,pwevo,pre,outt,outq)

    implicit none
    ! alp1: 1/sec
    ! alp2: unitless
    ! alp3: unitless
    ! c_conv: conv fraction area, unitless
    real(rkx), parameter :: alp1 = 5.44e-4_rkx
    real(rkx), parameter :: alp2 = 5.09e-3_rkx
    real(rkx), parameter :: alp3 = 0.5777_rkx
    real(rkx), parameter :: c_conv = 0.05_rkx


    ! outt, outq: ,outbuoy
    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    integer(ik4), dimension(its:ite), intent(in) :: ierr, kbcon
    real(rkx), dimension(its:ite), intent(in) :: psur, xland, pwavo, edto, pwevo
    real(rkx), dimension(its:ite), intent(in) :: xmb
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: po_cup, qo_cup, qes_cup
    real(rkx), dimension(its:ite), intent(inout) :: pre
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: outt, outq

    !real,    dimension(its:ite)        ,intent(out)      :: tot_evap_bcb
    !real,    dimension(its:ite,kts:kte),intent(out) :: evap_bcb,net_prec_bcb

    !-- locals
    integer(ik4) :: i, k
    real(rkx) :: rh_cr, del_t, del_q, dp, q_deficit
    real(rkx), dimension(its:ite,kts:kte) :: evap_bcb, net_prec_bcb
    real(rkx), dimension(its:ite) :: tot_evap_bcb

    do i = its,itf
      evap_bcb(i,:) = 0.0_rkx
      net_prec_bcb(i,:) = 0.0_rkx
      tot_evap_bcb(i) = 0.0_rkx
      if ( ierr(i) /= 0 ) cycle

      !-- critical rel humidity
      rh_cr = 0.9_rkx*xland(i)+0.7_rkx*(1-xland(i))
      !RH_cr=1.

      !-- net precipitation (after downdraft evap) at cloud base, available to
      !evap
      k = kbcon(i)
      !net_prec_bcb(i,k) = xmb(i)*(pwavo(i)+edto(i)*pwevo(i)) !-- pwevo<0.
      net_prec_bcb(i,k) = pre(i)

      do k = kbcon(i)-1, kts, -1

        q_deficit = max(0.0_rkx,(rh_cr*qes_cup(i,k) -qo_cup(i,k)))

        if ( q_deficit < 1.0e-6_rkx ) then
          net_prec_bcb(i,k) = net_prec_bcb(i,k+1)
          cycle
        end if

        dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))

        !--units here: kg[water]/kg[air}/sec
        evap_bcb(i,k) = c_conv * alp1 * q_deficit * &
                       (sqrt(po_cup(i,k)/psur(i))/alp2 *net_prec_bcb(i,k+1) &
                           /c_conv)**alp3

        !--units here: kg[water]/kg[air}/sec * kg[air]/m3 * m = kg[water]/m2/sec
        evap_bcb(i,k) = evap_bcb(i,k)*dp/egrav

        if ( (net_prec_bcb(i,k+1) - evap_bcb(i,k)) < 0.0_rkx ) cycle
        if ( (pre(i) - evap_bcb(i,k)) < 0.0_rkx ) cycle
        net_prec_bcb(i,k) = net_prec_bcb(i,k+1) - evap_bcb(i,k)

        tot_evap_bcb(i) = tot_evap_bcb(i)+evap_bcb(i,k)

        !-- feedback
        ! > 0., units: kg[water]/kg[air}/sec
        del_q = evap_bcb(i,k)*egrav/dp
        del_t = -evap_bcb(i,k)*egrav/dp*(wlhv/cpd) ! < 0., units: K/sec
        outq(i,k) = outq(i,k) + del_q
        outt(i,k) = outt(i,k) + del_t
        !outbuoy(i,k) = outbuoy(i,k) + cp*del_t+xlv*del_q

        pre(i) = pre(i) - evap_bcb(i,k)
      end do
    end do

  end subroutine rain_evap_below_cloudbase

  ! Calculates strength of downdraft based on windshear and/or
  !! aerosol content.
  subroutine cup_dd_edt(ierr,us,vs,z,ktop,kbcon,edt,p,pwav,pw,ccn,ccnclean, &
                        pwev,edtmax,edtmin,edtc,psum2,psumh,rho,aeroevap,pefc, &
                        xland1,itf,ktf,its,ite,kts,kte)

    implicit none

    integer(ik4), intent(in) :: aeroevap, itf, ktf, its, ite, kts, kte
    !
    ! ierr error value, maybe modified in this routine
    !
    ! HCB
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: rho, us, vs, z, p, pw
    real(rkx), dimension(its:ite,1), intent(out) :: edtc
    real(rkx), dimension(its:ite), intent(out) :: pefc, edt
    real(rkx), dimension(its:ite), intent(in) :: pwav, pwev, psum2, psumh
    real(rkx), dimension(its:ite), intent(in) :: edtmax, edtmin
    integer(ik4), dimension(its:ite), intent(in) :: ktop, kbcon, xland1
    real(rkx), intent(in) :: ccnclean
    real(rkx), dimension(its:ite), intent(inout) :: ccn
    integer(ik4), dimension(its:ite), intent(inout) :: ierr
    !
    !  local variables in this routine
    !

    integer(ik4) :: i, k, kk
    real(rkx) :: einc, pef, pefb, prezk, zkbc, prop_c, aeroadd, alpha3, beta3
    real(rkx), dimension(its:ite) :: vshear, sdp, vws
    prop_c = 0.0_rkx !10.386
    alpha3 = 0.75_rkx
    beta3 = -0.15_rkx
    pefc(:) = 0.0_rkx
    pefb = 0.0_rkx
    pef = 0.0_rkx

    !
    !--- determine downdraft strength in terms of windshear
    !
    ! */ calculate an average wind shear over the depth of the cloud
    !
    do i = its,itf
      edt(i) = 0.0_rkx
      vws(i) = 0.0_rkx
      sdp(i) = 0.0_rkx
      vshear(i) = 0.0_rkx
    end do
    do i = its,itf
      edtc(i,1) = 0.0_rkx
    end do
    do kk = kts,ktf-1
      do i = its,itf
        if ( ierr(i) /= 0 ) cycle
        if ( kk <= min0(ktop(i),ktf) .and. kk >= kbcon(i) ) then
          vws(i) = vws(i)+ &
              (abs((us(i,kk+1)-us(i,kk))/(z(i,kk+1)-z(i,kk))) &
              +   abs((vs(i,kk+1)-vs(i,kk))/(z(i,kk+1)-z(i,kk)))) * &
              (p(i,kk) - p(i,kk+1))
          sdp(i) = sdp(i) + p(i,kk) - p(i,kk+1)
        end if
        if ( kk == ktf-1 ) vshear(i) = 1.0e3_rkx * vws(i) / sdp(i)
      end do
    end do
    do i = its,itf
      if ( ierr(i) == 0 ) then
        pef = (1.591_rkx-0.639_rkx*vshear(i)+0.0953_rkx*(vshear(i)**2) &
            -0.00496_rkx*(vshear(i)**3))
        if ( pef > 0.9_rkx ) pef = 0.9_rkx
        if ( pef < 0.1_rkx ) pef = 0.1_rkx
        !
        !--- cloud base precip efficiency
        !
        zkbc = z(i,kbcon(i))*3.281e-3_rkx
        prezk = 0.02_rkx
        if ( zkbc > 3.0_rkx ) then
          prezk = 0.96729352_rkx+zkbc &
              *(-0.70034167_rkx+zkbc*(0.162179896_rkx+zkbc &
              *(- 1.2569798e-2_rkx+zkbc*(4.2772e-4_rkx-zkbc*5.44e-6_rkx))))
        end if
        if ( zkbc > 25 ) then
          prezk = 2.4_rkx
        end if
        pefb = 1.0_rkx/(1.0_rkx+prezk)
        if ( pefb > 0.9_rkx ) pefb = 0.9_rkx
        if ( pefb < 0.1_rkx ) pefb = 0.1_rkx
        pefb = pef

        edt(i) = 1.0_rkx-0.5_rkx*(pefb+pef)
        if ( aeroevap > 1 ) then
          pefb = 0.5_rkx
          if ( xland1(i) == 1 ) pefb = 0.3_rkx
          aeroadd = 0.0_rkx
          if ( (psumh(i) > 0.0_rkx) .and. (psum2(i) > 0.0_rkx) ) then
            aeroadd = ((ccnclean)**beta3)*(psumh(i)**(alpha3-1))
            prop_c = pefb/aeroadd
            aeroadd = ((ccn(i))**beta3)*(psum2(i)**(alpha3-1))
            aeroadd = prop_c*aeroadd
            pefc(i) = aeroadd

            if ( pefc(i) > 0.9_rkx ) pefc(i) = 0.9_rkx
            if ( pefc(i) < 0.1_rkx ) pefc(i) = 0.1_rkx
            edt(i) = 1.0_rkx-pefc(i)
          end if
        end if


        !--- edt here is 1-precipeff!
        edtc(i,1) = edt(i)
      end if
    end do
    do i = its,itf
      if ( ierr(i) == 0 ) then
        edtc(i,1) = -edtc(i,1)*psum2(i)/pwev(i)
        if ( edtc(i,1) > edtmax(i) ) edtc(i,1) = edtmax(i)
        if ( edtc(i,1) < edtmin(i) ) edtc(i,1) = edtmin(i)
      end if
    end do

  end subroutine cup_dd_edt

  ! Calcultes moisture properties of downdrafts.
  subroutine cup_dd_moisture(ierrc,zd,hcd,hes_cup,qcd,qes_cup,pwd,q_cup,z_cup, &
                             dd_massentr,dd_massdetr,jmin,ierr,gamma_cup,pwev, &
                             bu,qrcd,p_cup,q,he,iloop,itf,ktf,its,ite,kts,kte)

    implicit none

    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    ! cdd= detrainment function
    ! q = environmental q on model levels
    ! q_cup = environmental q on model cloud levels
    ! qes_cup = saturation q on model cloud levels
    ! hes_cup = saturation h on model cloud levels
    ! hcd = h in model cloud
    ! bu = buoancy term
    ! zd = normalized downdraft mass flux
    ! gamma_cup = gamma on model cloud levels
    ! mentr_rate = entrainment rate
    ! qcd = cloud q (including liquid water) after entrainment
    ! qrch = saturation q in cloud
    ! pwd = evaporate at that level
    ! pwev = total normalized integrated evaoprate (i2)
    ! entr= entrainment rate
    !
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: zd, hes_cup, hcd
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: qes_cup, q_cup, z_cup
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: dd_massentr
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: dd_massdetr, gamma_cup
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: q, he, p_cup
    integer(ik4), intent(in) :: iloop
    integer(ik4), dimension(its:ite), intent(in) :: jmin
    integer(ik4), dimension(its:ite), intent(inout) :: ierr
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: qcd, qrcd, pwd
    real(rkx), dimension(its:ite), intent(out) :: pwev, bu
    character(len=50), dimension(its:ite) :: ierrc
    !
    !  local variables in this routine
    !

    integer(ik4) :: i, k, ki
    real(rkx) :: denom, dp, dh, dz, dqeva

    do i = its,itf
      bu(i) = 0.0_rkx
      pwev(i) = 0.0_rkx
    end do
    do k = kts,ktf
      do i = its,itf
        qcd(i,k) = 0.0_rkx
        qrcd(i,k) = 0.0_rkx
        pwd(i,k) = 0.0_rkx
      end do
    end do
    !
    !
    !
    do i = its,itf
      if ( ierr(i) == 0 ) then
        k = jmin(i)
        dz = z_cup(i,k+1)-z_cup(i,k)
        dp = -100.0_rkx*(p_cup(i,k+1)-p_cup(i,k))
        qcd(i,k) = q_cup(i,k)
        dh = hcd(i,k)-hes_cup(i,k)
        if ( dh < 0 ) then
          qrcd(i,k) = (qes_cup(i,k)+(1.0_rkx/wlhv)*(gamma_cup(i,k) &
                    /(1.0_rkx+gamma_cup(i,k)))*dh)
        else
          qrcd(i,k) = qes_cup(i,k)
        end if
        pwd(i,jmin(i)) = zd(i,jmin(i))*min(0.0_rkx,qcd(i,k)-qrcd(i,k))
        qcd(i,k) = qrcd(i,k)
        pwev(i) = pwev(i)+pwd(i,jmin(i))*egrav/dp ! *dz
        !
        bu(i) = dz*dh
        do ki = jmin(i)-1,1,-1
          dz = z_cup(i,ki+1)-z_cup(i,ki)
          dp = -100.0_rkx*(p_cup(i,ki+1)-p_cup(i,ki))
          ! qcd(i,ki) = (qcd(i,ki+1)*(1.-.5*cdd(i,ki+1)*dz) &
          !           + entr*dz*q(i,ki))/(1.+entr*dz-.5*cdd(i,ki+1)*dz)
          ! dz = qcd(i,ki)
          denom = zd(i,ki+1)-0.5_rkx*dd_massdetr(i,ki)+dd_massentr(i,ki)
          if ( denom < 1.0e-16_rkx ) then
            ierr(i) = 51
            exit
          end if
          qcd(i,ki) = (qcd(i,ki+1)*zd(i,ki+1) &
                   -0.5_rkx*dd_massdetr(i,ki)*qcd(i,ki+1)+ &
                   dd_massentr(i,ki)*q(i,ki))   / &
                   (zd(i,ki+1)-0.5_rkx*dd_massdetr(i,ki)+dd_massentr(i,ki))
          !
          !--- to be negatively buoyant, hcd should be smaller than hes!
          ! --- ideally, dh should be negative till dd hits ground, but that is
          ! not always
          !--- the case
          !
          dh = hcd(i,ki)-hes_cup(i,ki)
          bu(i) = bu(i)+dz*dh
          qrcd(i,ki) = qes_cup(i,ki)+(1.0_rkx/wlhv)*(gamma_cup(i,ki) &
                   /(1.0_rkx+gamma_cup(i,ki)))*dh
          dqeva = qcd(i,ki)-qrcd(i,ki)
          if ( dqeva > 0.0_rkx ) then
            dqeva = 0.0_rkx
            qrcd(i,ki) = qcd(i,ki)
          end if
          pwd(i,ki) = zd(i,ki)*dqeva
          qcd(i,ki) = qrcd(i,ki)
          pwev(i) = pwev(i)+pwd(i,ki)*egrav/dp
        end do
        !
        !--- end loop over i
        if ( (pwev(i) == 0.0_rkx) .and. (iloop == 1) ) then
          ierr(i) = 7
#ifndef _OPENACC
          ierrc(i) = "problem with buoy in cup_dd_moisture"
#endif
        end if
        if ( bu(i) >= 0 .and. iloop == 1 ) then
          ierr(i) = 7
#ifndef _OPENACC
          ierrc(i) = "problem2 with buoy in cup_dd_moisture"
#endif
        end if
      end if
    end do

  end subroutine cup_dd_moisture

  ! Calculates environmental moist static energy, saturation
  !! moist static energy, heights, and saturation mixing ratio.
  subroutine cup_env(z,qes,he,hes,t,q,p,z1,psur,ierr,itest,itf,ktf,its, &
                     ite,kts,kte)

    implicit none

    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    !
    !
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: p, t, q
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: hes, qes
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: he, z
    real(rkx), dimension(its:ite), intent(in) :: psur, z1
    integer(ik4), dimension(its:ite), intent(inout) :: ierr
    integer(ik4), intent(in) :: itest
    !
    !  local variables in this routine
    !

    integer(ik4) :: i, k
    !     real(rkx), dimension (1:2) :: ae,be,ht
    real(rkx), dimension(its:ite,kts:kte) :: tv
    real(rkx) :: e, tvbar
    !     real(rkx), external :: satvap
    !     real(rkx) :: satvap


    !      ht(1)=xlv/cp
    !      ht(2)=2.834e6/cp
    !      be(1)=.622*ht(1)/.286
    !      ae(1)=be(1)/273.+alog(610.71)
    !      be(2)=.622*ht(2)/.286
    !      ae(2)=be(2)/273.+alog(610.71)
    do k = kts,ktf
      do i = its,itf
        if ( ierr(i) == 0 ) then
          e = satvap(t(i,k))
          qes(i,k) = ep2*e/max(1.0e-8_rkx,(p(i,k)-e))
          if ( qes(i,k) <= 1.0e-16_rkx ) qes(i,k) = 1.0e-16_rkx
          if ( qes(i,k) < q(i,k) ) qes(i,k) = q(i,k)
          !       if(q(i,k).gt.qes(i,k))q(i,k)=qes(i,k)
          tv(i,k) = t(i,k)+ep1*q(i,k)*t(i,k)
        end if
      end do
    end do
    !
    !--- z's are calculated with changed h's and q's and t's
    !--- if itest=2
    !
    if ( itest == 1 .or. itest == 0 ) then
      do i = its,itf
        if ( ierr(i) == 0 ) then
          z(i,1) = max(0.0_rkx,z1(i))-(log(p(i,1))- &
              log(psur(i)))*rgas*tv(i,1)/egrav
        end if
      end do

      ! --- calculate heights
      do k = kts+1,ktf
        do i = its,itf
          if ( ierr(i) == 0 ) then
            tvbar = 0.5_rkx*tv(i,k)+0.5_rkx*tv(i,k-1)
            z(i,k) = z(i,k-1)-(log(p(i,k))- log(p(i,k-1)))*rgas*tvbar/egrav
          end if
        end do
      end do
    else if ( itest == 2 ) then
      do k = kts,ktf
        do i = its,itf
          if ( ierr(i) == 0 ) then
            z(i,k) = (he(i,k)-cpd*t(i,k)-wlhv*q(i,k))/egrav
            z(i,k) = max(1.0e-3_rkx,z(i,k))
          end if
        end do
      end do
    else if ( itest == -1 ) then
    end if
    !
    !--- calculate moist static energy - he
    !    saturated moist static energy - hes
    !
    do k = kts,ktf
      do i = its,itf
        if ( ierr(i) == 0 ) then
          if ( itest <= 0 ) he(i,k) = egrav*z(i,k)+cpd*t(i,k)+wlhv*q(i,k)
          hes(i,k) = egrav*z(i,k)+cpd*t(i,k)+wlhv*qes(i,k)
          if ( he(i,k) >= hes(i,k) ) he(i,k) = hes(i,k)
        end if
      end do
    end do

  end subroutine cup_env

  ! Calculates environmental values on cloud levels.
  ! \param   t      environmental temperature
  !!\param   qes    environmental saturation mixing ratio
  !!\param   q      environmental mixing ratio
  !!\param   he     environmental moist static energy
  !!\param   hes    environmental saturation moist static energy
  !!\param   z      environmental heights
  !!\param   p         environmental pressure
  !!\param   qes_cup   environmental saturation mixing ratio on cloud levels
  !!\param   q_cup     environmental mixing ratio on cloud levels
  !!\param   he_cup    environmental moist static energy on cloud levels
  !! \param hes_cup environmental saturation moist static energy on cloud
  !! levels
  !!\param   z_cup     environmental heights on cloud levels
  !!\param   p_cup     environmental pressure on cloud levels
  !!\param   gamma_cup gamma on cloud levels
  !!\param   t_cup     environmental temperature on cloud levels
  !!\param   psur      surface pressure
  !!\param   ierr      error value, maybe modified in this routine
  !!\param   z1        terrain elevation
  !!\param itf,ktf,its,ite,kts,kte   horizontal and vertical dimension
  subroutine cup_env_clev(t,qes,q,he,hes,z,p,qes_cup,q_cup,he_cup,hes_cup, &
                          z_cup,p_cup,gamma_cup,t_cup,psur,ierr,z1,itf,ktf, &
                          its,ite,kts,kte)

    implicit none

    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    !
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: qes, q, he, hes, z, p
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: t
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: qes_cup, q_cup, he_cup
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: hes_cup, z_cup, p_cup
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: gamma_cup, t_cup
    real(rkx), dimension(its:ite), intent(in) :: psur, z1
    integer(ik4), dimension(its:ite), intent(inout) :: ierr
    !
    !  local variables in this routine
    !

    integer(ik4) :: i, k

    do k = kts,ktf
      do i = its,itf
        qes_cup(i,k) = 0.0_rkx
        q_cup(i,k) = 0.0_rkx
        hes_cup(i,k) = 0.0_rkx
        he_cup(i,k) = 0.0_rkx
        z_cup(i,k) = 0.0_rkx
        p_cup(i,k) = 0.0_rkx
        t_cup(i,k) = 0.0_rkx
        gamma_cup(i,k) = 0.0_rkx
      end do
    end do
    do k = kts+1,ktf
      do i = its,itf
        if ( ierr(i) == 0 ) then
          qes_cup(i,k) = 0.5_rkx*(qes(i,k-1)+qes(i,k))
          q_cup(i,k) = 0.5_rkx*(q(i,k-1)+q(i,k))
          hes_cup(i,k) = 0.5_rkx*(hes(i,k-1)+hes(i,k))
          he_cup(i,k) = 0.5_rkx*(he(i,k-1)+he(i,k))
          if ( he_cup(i,k) > hes_cup(i,k) ) he_cup(i,k) = hes_cup(i,k)
          z_cup(i,k) = 0.5_rkx*(z(i,k-1)+z(i,k))
          p_cup(i,k) = 0.5_rkx*(p(i,k-1)+p(i,k))
          t_cup(i,k) = 0.5_rkx*(t(i,k-1)+t(i,k))
          gamma_cup(i,k) = (wlhv/cpd)*(wlhv/(rwat*t_cup(i,k) &
                         *t_cup(i,k)))*qes_cup(i,k)
        end if
      end do
    end do
    do i = its,itf
      if ( ierr(i) == 0 ) then
        qes_cup(i,1) = qes(i,1)
        q_cup(i,1) = q(i,1)
        !       hes_cup(i,1)=hes(i,1)
        !       he_cup(i,1)=he(i,1)
        hes_cup(i,1) = egrav*z1(i)+cpd*t(i,1)+wlhv*qes(i,1)
        he_cup(i,1) = egrav*z1(i)+cpd*t(i,1)+wlhv*q(i,1)
        z_cup(i,1) = 0.5_rkx*(z(i,1)+z1(i))
        p_cup(i,1) = 0.5_rkx*(p(i,1)+psur(i))
        z_cup(i,1) = z1(i)
        p_cup(i,1) = psur(i)
        t_cup(i,1) = t(i,1)
        gamma_cup(i,1) = wlhv/cpd*(wlhv/(rwat*t_cup(i,1) &
                       *t_cup(i,1)))*qes_cup(i,1)
      end if
    end do
  end subroutine cup_env_clev

  ! Calculates an ensemble of closures and the resulting ensemble
  !! average to determine cloud base mass-flux.
  subroutine cup_forcing_ens_3d(closure_n,xland,aa0,aa1,xaa0,mbdt,dtime,ierr, &
                                ierr2,ierr3,xf_ens,axx,forcing,maxens3,mconv, &
                                rand_clos,p_cup,ktop,omeg,zd,zdm,k22,zu, &
                                pr_ens,edt,edtm,kbcon,ichoice,imid,ipr,itf, &
                                ktf,its,ite,kts,kte,dicycle,tau_ecmwf,aa1_bl, &
                                xf_dicycle)

    implicit none

    integer(ik4), intent(in) :: imid, ipr, itf, ktf, its, ite, kts, kte, maxens3
    !
    ! ierr error value, maybe modified in this routine
    ! pr_ens = precipitation ensemble
    ! xf_ens = mass flux ensembles
    ! massfln = downdraft mass flux ensembles used in next timestep
    ! omeg = omega from large scale model
    ! mconv = moisture convergence from large scale model
    ! zd      = downdraft normalized mass flux
    ! zu      = updraft normalized mass flux
    ! aa0     = cloud work function without forcing effects
    ! aa1     = cloud work function with forcing effects
    ! xaa0    = cloud work function with cloud effects (ensemble dependent)
    ! edt     = epsilon
    ! dir     = "storm motion"
    ! mbdt    = arbitrary numerical parameter
    ! dtime   = dt over which forcing is applied
    ! iact_gr_old = flag to tell where convection was active
    ! kbcon       = lfc of parcel from k22
    ! k22         = updraft originating level
    ! ichoice       = flag if only want one closure (usually set to zero!)
    !
    real(rkx), dimension(its:ite,1:maxens3), intent(inout) :: pr_ens, xf_ens
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: zd, zu, p_cup, zdm
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: omeg
    real(rkx), dimension(its:ite,1), intent(in) :: xaa0
    real(rkx), dimension(its:ite,4), intent(in) :: rand_clos
    real(rkx), dimension(its:ite), intent(in) :: aa1, edt, edtm, mconv, axx
    real(rkx), dimension(its:ite), intent(in) :: aa1_bl, tau_ecmwf
    real(rkx), dimension(its:ite), intent(inout) :: aa0, closure_n, xf_dicycle
    real(rkx), intent(in) :: mbdt, dtime
    integer(ik4), dimension(its:ite), intent(inout) :: k22, kbcon, ktop, ierr
    integer(ik4), dimension(its:ite), intent(inout) :: ierr2, ierr3
    integer(ik4), dimension(its:ite), intent(in) :: xland
    integer(ik4), intent(in) :: ichoice, dicycle
    real(rkx), dimension(its:ite,10), intent(inout) :: forcing
    !- local var
    real(rkx) :: xff_dicycle
    !
    !  local variables in this routine
    !

    real(rkx), dimension(1:maxens3) :: xff_ens3
    real(rkx), dimension(1) :: xk
    integer(ik4) :: kk, i, k, n, ne
    !     integer, parameter :: mkxcrt=15
    ! real(rkx), dimension(1:mkxcrt) :: &
    !       pcrit,acrit,acritt
    ! a1, a_ave, xff0, xomg: ,aclim1,aclim2,aclim3,aclim4
    integer(ik4), dimension(its:ite) :: kloc
    real(rkx) :: a1, a_ave, xff0, xomg

    real(rkx), dimension(its:ite) :: ens_adj



    !
    ens_adj(:) = 1.0_rkx
    xff_dicycle = 0.0_rkx

    !--- large scale forcing
    !
    do i = its,itf
      kloc(i) = 1
      if ( ierr(i) == 0 ) then
        !           kloc(i)=maxloc(zu(i,:),1)
        kloc(i) = kbcon(i)
        ens_adj(i) = 1.0_rkx
        !ss --- comment out adjustment over ocean
        ! ss if(ierr2(i).gt.0.and.ierr3(i).eq.0)ens_adj(i)=0.666 ! 2./3.
        !ss           if(ierr2(i).gt.0.and.ierr3(i).gt.0)ens_adj(i)=0.333
        !
        a_ave = 0.0_rkx
        a_ave = axx(i)
        a_ave = max(0.0_rkx,a_ave)
        a_ave = min(a_ave,aa1(i))
        a_ave = max(0.0_rkx,a_ave)
        xff_ens3(:) = 0.0_rkx
        xff0 = (aa1(i)-aa0(i))/dtime
        xff_ens3(1) = max(0.0_rkx,(aa1(i)-aa0(i))/dtime)
        xff_ens3(2) = max(0.0_rkx,(aa1(i)-aa0(i))/dtime)
        xff_ens3(3) = max(0.0_rkx,(aa1(i)-aa0(i))/dtime)
        xff_ens3(16) = max(0.0_rkx,(aa1(i)-aa0(i))/dtime)
        forcing(i,1) = xff_ens3(2)
        !             if(forcing(i,1).lt.0.4)ierr(i)=2242
        !             if(forcing(i,1).lt.0.4)cycle
        !
        !--- omeg is in bar/s, mconv done with omeg in pa/s
        !     more like brown (1979), or frank-cohen (199?)
        !
        ! average aaround kbcon
        !
        xomg = 0.0_rkx
        kk = 0
        xff_ens3(4) = 0.0_rkx
        xff_ens3(5) = 0.0_rkx
        xff_ens3(6) = 0.0_rkx
        do k = kbcon(i)-1,kbcon(i)+1
          if ( zu(i,k) > 0.0_rkx ) then
            ! /max(0.3,(1.-(edt(i)*zd(i,k)-edtm(i)*zdm(i,k))/zu(i,k))
            ! )
            xomg = xomg-omeg(i,k)/egrav
            kk = kk+1
          end if
        end do
        if ( kk > 0 ) xff_ens3(4) = xomg/real(kk,rkx)
        !if(xff_ens3(4) < 0.)ierr(i)=3342
        !xff_ens3(4)=0  !! test only

        !
        ! max below kbcon
        !             xff_ens3(6)=-omeg(i,k22(i))/9.81
        !             do k=k22(i),kbcon(i)
        !                     xomg=-omeg(i,k)/9.81
        !                     if(xomg.gt.xff_ens3(6))xff_ens3(6)=xomg
        !             enddo
        !
        ! if(zu(i,kbcon(i)) >
        ! 0)xff_ens3(6)=betajb*xff_ens3(6)/zu(i,kbcon(i))
        xff_ens3(4) = betajb*xff_ens3(4)
        xff_ens3(5) = xff_ens3(4)
        xff_ens3(6) = xff_ens3(4)
        forcing(i,2) = xff_ens3(4)
        if ( xff_ens3(4) < 0.0_rkx ) xff_ens3(4) = 0.0_rkx
        if ( xff_ens3(5) < 0.0_rkx ) xff_ens3(5) = 0.0_rkx
        if ( xff_ens3(6) < 0.0_rkx ) xff_ens3(6) = 0.0_rkx
        xff_ens3(14) = xff_ens3(4)
        !
        !--- more like krishnamurti et al.; pick max and average values
        !
        ! /max(0.5,(1.-edt(i)*zd(i,kbcon(i))/zu(i,kloc(i))))
        xff_ens3(7) = mconv(i)
        ! /max(0.5,(1.-edt(i)*zd(i,kbcon(i))/zu(i,kloc(i))))
        xff_ens3(8) = mconv(i)
        ! /max(0.5,(1.-edt(i)*zd(i,kbcon(i))/zu(i,kloc(i))))
        xff_ens3(9) = mconv(i)
        ! /max(0.5,(1.-edt(i)*zd(i,kbcon(i))/zu(i,kloc(i))))
        xff_ens3(15) = mconv(i)
        forcing(i,3) = xff_ens3(8)
        !
        !--- more like fritsch chappel or kain fritsch (plus triggers)
        !
        xff_ens3(10) = aa1(i)/tau_ecmwf(i)
        xff_ens3(11) = aa1(i)/tau_ecmwf(i)
        xff_ens3(12) = aa1(i)/tau_ecmwf(i)
        xff_ens3(13) = (aa1(i))/tau_ecmwf(i) !(60.*15.) !tau_ecmwf(i)
        forcing(i,4) = xff_ens3(10)
        !             forcing(i,5)= aa1_bl(i)/tau_ecmwf(i)

        !!- more like bechtold et al. (jas 2014)
        !! if(dicycle == 1) xff_dicycle = max(0.,aa1_bl(i)/tau_ecmwf(i))
        !! !(60.*30.)
        !! !tau_ecmwf(i)
        !gtest
        if ( ichoice == 0 ) then
          if ( xff0 < 0.0_rkx ) then
            !ierr(i)=142
            xff_ens3(:) = 0.0_rkx
            xff_ens3(1) = 0.0_rkx
            xff_ens3(2) = 0.0_rkx
            xff_ens3(3) = 0.0_rkx
            xff_ens3(10) = 0.0_rkx
            xff_ens3(11) = 0.0_rkx
            xff_ens3(12) = 0.0_rkx
            xff_ens3(13) = 0.0_rkx
            xff_ens3(16) = 0.0_rkx
            !                    closure_n(i)=12.
            !                    xff_dicycle = 0.
          end if !xff0
        end if ! ichoice

        xk(1) = (xaa0(i,1)-aa1(i))/mbdt
        forcing(i,8) = mbdt*xk(1)/aa1(i)
        ! if(forcing(i,1).lt.0. .or. forcing(i,8).gt.-4.)ierr(i)=333
        !             if(forcing(i,2).lt.-0.05)ierr(i)=333
        !             forcing(i,4)=aa0(i)
        !             forcing(i,5)=aa1(i)
        !             forcing(i,6)=xaa0(i,1)
        !             forcing(i,7)=xk(1)
        if ( xk(1) < 0 .and. xk(1) > -0.01_rkx*mbdt ) xk(1) = -0.01_rkx*mbdt
        if ( xk(1) >= 0 .and. xk(1) < 1.0e-2_rkx ) xk(1) = 1.0e-2_rkx
        !   enddo
        !
        !--- add up all ensembles
        !
        !
        ! over water, enfor!e small cap for some of the closures
        !
        if ( xland(i) < 0.1_rkx ) then
          if ( ierr2(i) > 0 .or. ierr3(i) > 0 ) then
            xff_ens3(1) = ens_adj(i)*xff_ens3(1)
            xff_ens3(2) = ens_adj(i)*xff_ens3(2)
            xff_ens3(3) = ens_adj(i)*xff_ens3(3)
            xff_ens3(4) = ens_adj(i)*xff_ens3(4)
            xff_ens3(5) = ens_adj(i)*xff_ens3(5)
            xff_ens3(6) = ens_adj(i)*xff_ens3(6)
            xff_ens3(7) = ens_adj(i)*xff_ens3(7)
            xff_ens3(8) = ens_adj(i)*xff_ens3(8)
            xff_ens3(9) = ens_adj(i)*xff_ens3(9)
            xff_ens3(10) = ens_adj(i)*xff_ens3(10)
            xff_ens3(11) = ens_adj(i)*xff_ens3(11)
            xff_ens3(12) = ens_adj(i)*xff_ens3(12)
            xff_ens3(13) = ens_adj(i)*xff_ens3(13)
            xff_ens3(14) = ens_adj(i)*xff_ens3(14)
            xff_ens3(15) = ens_adj(i)*xff_ens3(15)
            xff_ens3(16) = ens_adj(i)*xff_ens3(16)
            !!                      !srf
            !!                       xff_dicycle = ens_adj(i)*xff_dicycle
            !!                      !srf end
            !                      xff_ens3(7) =0.
            !                      xff_ens3(8) =0.
            !                      xff_ens3(9) =0.
          end if ! ierr2
        end if ! xland
        !
        ! end water treatment
        !
        !

        !
        !--- special treatment for stability closures
        !
        if ( xk(1) < 0.0_rkx ) then
          if ( xff_ens3(1) > 0 ) xf_ens(i,1) = max(0.0_rkx,-xff_ens3(1)/xk(1))
          if ( xff_ens3(2) > 0 ) xf_ens(i,2) = max(0.0_rkx,-xff_ens3(2)/xk(1))
          if ( xff_ens3(3) > 0 ) xf_ens(i,3) = max(0.0_rkx,-xff_ens3(3)/xk(1))
          if ( xff_ens3(16) > 0 ) xf_ens(i,16) = max(0.0_rkx, &
              -xff_ens3(16)/xk(1))
          xf_ens(i,1) = xf_ens(i,1)+xf_ens(i,1)*rand_clos(i,1)
          xf_ens(i,2) = xf_ens(i,2)+xf_ens(i,2)*rand_clos(i,1)
          xf_ens(i,3) = xf_ens(i,3)+xf_ens(i,3)*rand_clos(i,1)
          xf_ens(i,16) = xf_ens(i,16)+xf_ens(i,16)*rand_clos(i,1)
        else
          xff_ens3(1) = 0
          xff_ens3(2) = 0
          xff_ens3(3) = 0
          xff_ens3(16) = 0
        end if
        forcing(i,5) = xf_ens(i,1)
        !
        !--- if iresult.eq.1, following independent of xff0
        !
        xf_ens(i,4) = max(0.0_rkx,xff_ens3(4))
        xf_ens(i,5) = max(0.0_rkx,xff_ens3(5))
        xf_ens(i,6) = max(0.0_rkx,xff_ens3(6))
        xf_ens(i,14) = max(0.0_rkx,xff_ens3(14))
        a1 = max(1.0e-3_rkx,pr_ens(i,7))
        xf_ens(i,7) = max(0.0_rkx,xff_ens3(7)/a1)
        a1 = max(1.0e-3_rkx,pr_ens(i,8))
        xf_ens(i,8) = max(0.0_rkx,xff_ens3(8)/a1)
        !              forcing(i,7)=xf_ens(i,8)
        a1 = max(1.0e-3_rkx,pr_ens(i,9))
        xf_ens(i,9) = max(0.0_rkx,xff_ens3(9)/a1)
        a1 = max(1.0e-3_rkx,pr_ens(i,15))
        xf_ens(i,15) = max(0.0_rkx,xff_ens3(15)/a1)
        xf_ens(i,4) = xf_ens(i,4)+xf_ens(i,4)*rand_clos(i,2)
        xf_ens(i,5) = xf_ens(i,5)+xf_ens(i,5)*rand_clos(i,2)
        xf_ens(i,6) = xf_ens(i,6)+xf_ens(i,6)*rand_clos(i,2)
        xf_ens(i,14) = xf_ens(i,14)+xf_ens(i,14)*rand_clos(i,2)
        xf_ens(i,7) = xf_ens(i,7)+xf_ens(i,7)*rand_clos(i,3)
        xf_ens(i,8) = xf_ens(i,8)+xf_ens(i,8)*rand_clos(i,3)
        xf_ens(i,9) = xf_ens(i,9)+xf_ens(i,9)*rand_clos(i,3)
        xf_ens(i,15) = xf_ens(i,15)+xf_ens(i,15)*rand_clos(i,3)
        if ( xk(1) < 0.0_rkx ) then
          xf_ens(i,10) = max(0.0_rkx,-xff_ens3(10)/xk(1))
          xf_ens(i,11) = max(0.0_rkx,-xff_ens3(11)/xk(1))
          xf_ens(i,12) = max(0.0_rkx,-xff_ens3(12)/xk(1))
          xf_ens(i,13) = max(0.0_rkx,-xff_ens3(13)/xk(1))
          xf_ens(i,10) = xf_ens(i,10)+xf_ens(i,10)*rand_clos(i,4)
          xf_ens(i,11) = xf_ens(i,11)+xf_ens(i,11)*rand_clos(i,4)
          xf_ens(i,12) = xf_ens(i,12)+xf_ens(i,12)*rand_clos(i,4)
          xf_ens(i,13) = xf_ens(i,13)+xf_ens(i,13)*rand_clos(i,4)
          forcing(i,7) = xf_ens(i,11)
        else
          xf_ens(i,10) = 0.0_rkx
          xf_ens(i,11) = 0.0_rkx
          xf_ens(i,12) = 0.0_rkx
          xf_ens(i,13) = 0.0_rkx
          !forcing(i,8)=0.
        end if
        !srf-begin
        !!              if(xk(1).lt.0.)then
        !! xf_dicycle(i) = max(0.,-xff_dicycle /xk(1))
        !!                forcing(i,9)=xf_dicycle(i)
        !!              else
        !!                 xf_dicycle(i)      = 0.
        !!              endif
        !srf-end
        if ( ichoice >= 1 ) then
          !                 closure_n(i)=0.
          xf_ens(i,1) = xf_ens(i,ichoice)
          xf_ens(i,2) = xf_ens(i,ichoice)
          xf_ens(i,3) = xf_ens(i,ichoice)
          xf_ens(i,4) = xf_ens(i,ichoice)
          xf_ens(i,5) = xf_ens(i,ichoice)
          xf_ens(i,6) = xf_ens(i,ichoice)
          xf_ens(i,7) = xf_ens(i,ichoice)
          xf_ens(i,8) = xf_ens(i,ichoice)
          xf_ens(i,9) = xf_ens(i,ichoice)
          xf_ens(i,10) = xf_ens(i,ichoice)
          xf_ens(i,11) = xf_ens(i,ichoice)
          xf_ens(i,12) = xf_ens(i,ichoice)
          xf_ens(i,13) = xf_ens(i,ichoice)
          xf_ens(i,14) = xf_ens(i,ichoice)
          xf_ens(i,15) = xf_ens(i,ichoice)
          xf_ens(i,16) = xf_ens(i,ichoice)
        end if
      else if ( ierr(i) /= 20 .and. ierr(i) /= 0 ) then
        do n = 1,maxens3
          xf_ens(i,n) = 0.0_rkx
          !!
          !!                 xf_dicycle(i) = 0.
          !!
        end do
      end if ! ierror
    end do


    !-
    !- diurnal cycle mass flux
    !-
    if ( dicycle == 1 ) then
      do i = its,itf
        xf_dicycle(i) = 0.0_rkx
        if ( ierr(i) /= 0 ) cycle

        xk(1) = (xaa0(i,1)-aa1(i))/mbdt
        !            forcing(i,8)=xk(1)
        if ( xk(1) < 0 .and. xk(1) > -0.01_rkx*mbdt ) xk(1) = -0.01_rkx*mbdt
        if ( xk(1) >= 0 .and. xk(1) < 1.0e-2_rkx ) xk(1) = 1.0e-2_rkx

        xff_dicycle = (aa1(i)-aa1_bl(i))/tau_ecmwf(i)
        !            forcing(i,8)=xff_dicycle
        if ( xk(1) < 0 ) xf_dicycle(i) = max(0.0_rkx,-xff_dicycle/xk(1))

        xf_dicycle(i) = xf_ens(i,10)-xf_dicycle(i)
        !            forcing(i,6)=xf_dicycle(i)
      end do
    else
      xf_dicycle(:) = 0.0_rkx
    end if
    !---------



  end subroutine cup_forcing_ens_3d

  ! Calculates the level of convective cloud base.
  subroutine cup_kbcon(ierrc,cap_inc,iloop_in,k22,kbcon,he_cup,hes_cup,hkb, &
                       ierr,kbmax,p_cup,cap_max,ztexec,zqexec,jprnt,itf,ktf, &
                       its,ite,kts,kte,z_cup,entr_rate,heo,imid)

    implicit none
    !

    ! only local wrf dimensions are need as of now in this routine

    integer(ik4), intent(in) :: jprnt, itf, ktf, imid, its, ite, kts, kte
    !
    !
    !
    ! ierr error value, maybe modified in this routine
    !
    ! hkb: ,cap_max
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: he_cup, hes_cup, p_cup
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: z_cup, heo
    real(rkx), dimension(its:ite), intent(in) :: entr_rate, ztexec, zqexec
    real(rkx), dimension(its:ite), intent(in) :: cap_inc, cap_max
    real(rkx), dimension(its:ite), intent(inout) :: hkb
    integer(ik4), dimension(its:ite), intent(in) :: kbmax
    integer(ik4), dimension(its:ite), intent(inout) :: kbcon, k22, ierr
    integer(ik4), intent(in) :: iloop_in
    character(len=50), dimension(its:ite) :: ierrc
    integer(ik4), dimension(its:ite) :: iloop, start_level
    !
    !  local variables in this routine
    !

    integer(ik4) :: i, k
    real(rkx) :: x_add, pbcdif, plus, hetest, dz
    real(rkx), dimension(its:ite,kts:kte) :: hcot

    !
    !--- determine the level of convective cloud base  - kbcon
    !
    iloop(:) = iloop_in

    do i = its,itf
      kbcon(i) = 1
      !
      ! reset iloop for mid level convection
      if ( cap_max(i) > 200 .and. imid == 1 ) iloop(i) = 5
      !
      if ( ierr(i) /= 0 ) cycle
      start_level(i) = k22(i)
      kbcon(i) = k22(i)+1
      if ( iloop(i) == 5 ) kbcon(i) = k22(i)
      !      if(iloop_in.eq.5)start_level(i)=kbcon(i)
      !== including entrainment for hetest
      hcot(i,1:start_level(i)) = hkb(i)
      do k = start_level(i)+1,kbmax(i)+3
        dz = z_cup(i,k)-z_cup(i,k-1)
        hcot(i,k) = ((1.0_rkx-0.5_rkx*entr_rate(i)*dz)*hcot(i,k-1) &
                      + entr_rate(i)*dz*heo(i,k-1))/ &
                   (1.0_rkx+0.5_rkx*entr_rate(i)*dz)
      end do
      !==

      kbcon_search: do
        ! Raise kbcon until the parcel is buoyant
        do
          hetest = hcot(i,kbcon(i)) !hkb(i) ! he_cup(i,k22(i))
          if ( hetest >= hes_cup(i,kbcon(i)) ) exit
          kbcon(i) = kbcon(i)+1
          if ( kbcon(i) > kbmax(i)+2 ) then
            if ( iloop(i) /= 4 ) then
              ierr(i) = 3
#ifndef _OPENACC
              ierrc(i) = "could not find reasonable kbcon in cup_kbcon"
#endif
            end if
            exit kbcon_search
          end if
        end do

        !     cloud base pressure and max moist static energy pressure
        !     i.e., the depth (in mb) of the layer of negative buoyancy
        if ( kbcon(i)-k22(i) == 1 ) exit kbcon_search
        if ( iloop(i) == 5 .and. (kbcon(i)-k22(i)) <= 2 ) exit kbcon_search
        pbcdif = -p_cup(i,kbcon(i))+p_cup(i,k22(i))
        plus = max(25.0_rkx,cap_max(i)-real(iloop(i)-1,rkx)*cap_inc(i))
        if ( iloop(i) == 4 ) plus = cap_max(i)
        !
        ! for shallow convection, if cap_max is greater than 25, it is the
        ! pressure at
        ! pbltop
        if ( iloop(i) == 5 ) plus = 150.0_rkx
        if ( iloop(i) == 5 .and. cap_max(i) > 200 ) pbcdif = &
            -p_cup(i,kbcon(i)) &
            +cap_max(i)
        if ( pbcdif <= plus ) exit kbcon_search
        k22(i) = k22(i)+1
        kbcon(i) = k22(i)+1
        !==     since k22 has be changed, hkb has to be re-calculated
        x_add = wlhv*zqexec(i)+cpd*ztexec(i)
        call get_cloud_bc(kte,he_cup(i,1:kte),hkb(i),k22(i),x_add)

        start_level(i) = k22(i)
        !        if(iloop_in.eq.5)start_level(i)=kbcon(i)
        hcot(i,1:start_level(i)) = hkb(i)
        do k = start_level(i)+1,kbmax(i)+3
          dz = z_cup(i,k)-z_cup(i,k-1)

          hcot(i,k) = ((1.0_rkx-0.5_rkx*entr_rate(i)*dz)*hcot(i,k-1) &
                        + entr_rate(i)*dz*heo(i,k-1))/ &
                     (1.0_rkx+0.5_rkx*entr_rate(i)*dz)
        end do
        !==

        if ( iloop(i) == 5 ) kbcon(i) = k22(i)
        if ( kbcon(i) > kbmax(i)+2 ) then
          if ( iloop(i) /= 4 ) then
            ierr(i) = 3
#ifndef _OPENACC
            ierrc(i) = "could not find reasonable kbcon in cup_kbcon"
#endif
          end if
          exit kbcon_search
        end if
      end do kbcon_search
    end do

  end subroutine cup_kbcon

  ! Calculates the level at which the maximum value in an array
  !! occurs.
  subroutine cup_maximi(array,ks,ke,maxx,ierr,itf,ktf,its,ite,kts,kte)

    implicit none
    !
    !  on input
    !

    ! only local wrf dimensions are need as of now in this routine

    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    ! array input array
    ! x output array with return values
    ! kt output array of levels
    ! ks,kend  check-range
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: array
    integer(ik4), dimension(its:ite), intent(in) :: ierr, ke
    integer(ik4), intent(in) :: ks
    integer(ik4), dimension(its:ite), intent(out) :: maxx
    real(rkx), dimension(its:ite) :: x
    real(rkx) :: xar
    integer(ik4) :: i, k

    do i = its,itf
      maxx(i) = ks
      if ( ierr(i) == 0 ) then
        x(i) = array(i,ks)
        !
        do k = ks,ke(i)
          xar = array(i,k)
          if ( xar >= x(i) ) then
            x(i) = xar
            maxx(i) = k
          end if
        end do
      end if
    end do

  end subroutine cup_maximi

  ! Calculates the level at which the minimum value in an array occurs.
  subroutine cup_minimi(array,ks,kend,kt,ierr,itf,ktf,its,ite,kts,kte)

    implicit none
    !
    !  on input
    !

    ! only local wrf dimensions are need as of now in this routine

    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    ! array input array
    ! x output array with return values
    ! kt output array of levels
    ! ks,kend  check-range
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: array
    integer(ik4), dimension(its:ite), intent(in) :: ierr, ks, kend
    integer(ik4), dimension(its:ite), intent(out) :: kt
    real(rkx), dimension(its:ite) :: x
    integer(ik4) :: i, k, kstop

    do i = its,itf
      kt(i) = ks(i)
      if ( ierr(i) == 0 ) then
        x(i) = array(i,ks(i))
        kstop = max(ks(i)+1,kend(i))
        !
        do k = ks(i)+1,kstop
          if ( array(i,k) < x(i) ) then
            x(i) = array(i,k)
            kt(i) = k
          end if
        end do
      end if
    end do

  end subroutine cup_minimi

  ! Calculates the cloud work functions for updrafts.
  subroutine cup_up_aa0(aa0,z,zu,dby,gamma_cup,t_cup,kbcon,ktop,ierr,itf,ktf, &
                        its,ite,kts,kte)

    implicit none
    !
    !  on input
    !

    ! only local wrf dimensions are need as of now in this routine

    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    ! aa0 cloud work function
    ! gamma_cup = gamma on model cloud levels
    ! t_cup = temperature (kelvin) on model cloud levels
    ! dby = buoancy term
    ! zu= normalized updraft mass flux
    ! z = heights of model levels
    ! ierr error value, maybe modified in this routine
    !
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: z, zu, gamma_cup, t_cup
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: dby
    integer(ik4), dimension(its:ite), intent(in) :: kbcon, ktop
    !
    ! input and output
    !


    integer(ik4), dimension(its:ite), intent(inout) :: ierr
    real(rkx), dimension(its:ite), intent(out) :: aa0
    !
    !  local variables in this routine
    !

    integer(ik4) :: i, k
    real(rkx) :: dz, da
    !
    do i = its,itf
      aa0(i) = 0.0_rkx
    end do
    do k = kts+1,ktf
      do i = its,itf
        if ( ierr(i) /= 0 ) cycle
        if ( k < kbcon(i) ) cycle
        if ( k > ktop(i) ) cycle
        dz = z(i,k)-z(i,k-1)
        da = zu(i,k)*dz*(egrav/(cpd*( &
               (t_cup(i,k)))))*dby(i,k-1)/ &
            (1.0_rkx+gamma_cup(i,k))
        aa0(i) = aa0(i)+max(0.0_rkx,da)
        if ( aa0(i) < 0.0_rkx ) aa0(i) = 0.0_rkx
      end do
    end do

  end subroutine cup_up_aa0

  !====================================================================

  ! Checks for negative or excessive tendencies and corrects in a mass
  !! conversing way by adjusting the cloud base mass-flux.
  subroutine neg_check(name,j,dt,q,outq,sq,outt,st,outu,su,outv,sv,outqc,pret, &
                       its,ite,kts,kte,itf,ktf,ktop)

    integer(ik4), intent(in) :: j, its, ite, kts, kte, itf, ktf
    integer(ik4), dimension(its:ite), intent(in) :: ktop

    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: outq, outt, outqc
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: outu, outv, sq, st
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: su, sv, q
    real(rkx), dimension(its:ite), intent(inout) :: pret
    character(len=*), intent(in) :: name
    real(rkx), intent(in) :: dt
    real(rkx) :: names, scalef, thresh, qmem, qmemf, qmem2, qtest, qmem1
    integer(ik4) :: i, k, icheck
    !
    ! first do check on vertical heating rate
    !
    thresh = 800.01_rkx
    !      thresh=200.01        !ss
    !      thresh=250.01
    names = 1.0_rkx
    if ( name == 'shallow' .or. name == 'mid' ) then
      thresh = 148.01_rkx
      names = 1.0_rkx
    end if
    scalef = 86400.0_rkx
    icheck = 0
    !if(icheck > 0 ) then
    do i = its,itf
      if ( ktop(i) <= 2 ) cycle
      icheck = 0
      qmemf = 1.0_rkx
      qmem = 0.0_rkx
      do k = kts,ktop(i)
        qmem = (outt(i,k)+st(i,k))*86400.0_rkx
        if ( qmem > thresh ) then
          qmem2 = thresh/qmem
          qmemf = min(qmemf,qmem2)
          icheck = 1
        end if
        if ( qmem < -0.5_rkx*thresh*names ) then
          qmem2 = -0.5_rkx*names*thresh/qmem
          qmemf = min(qmemf,qmem2)
          icheck = 2
          !
          !
        end if
      end do
      do k = kts,ktop(i)
        outq(i,k) = outq(i,k)*qmemf
        sq(i,k) = sq(i,k)*qmemf
        outt(i,k) = outt(i,k)*qmemf
        st(i,k) = st(i,k)*qmemf
        outu(i,k) = outu(i,k)*qmemf
        su(i,k) = su(i,k)*qmemf
        outv(i,k) = outv(i,k)*qmemf
        sv(i,k) = sv(i,k)*qmemf
        outqc(i,k) = outqc(i,k)*qmemf
      end do
      pret(i) = pret(i)*qmemf
    end do
    !endif
    !      return
    !
    ! check whether routine produces negative q's. this can happen, since
    ! tendencies are calculated based on forced q's. this should have no
    ! influence on conservation properties, it scales linear through all
    ! tendencies
    !
    !      return
    !      write(14,*)'return'
    thresh = 1.0e-32_rkx
    do i = its,itf
      if ( ktop(i) <= 2 ) cycle
      qmemf = 1.0_rkx
      do k = kts,ktop(i)
        qmem = outq(i,k)+sq(i,k)
        if ( abs(qmem) > 0.0_rkx .and. q(i,k) > 1.0e-6_rkx ) then
          qtest = q(i,k)+(outq(i,k)+sq(i,k))*dt
          if ( qtest < thresh ) then
            !
            ! qmem2 would be the maximum allowable tendency
            !
            qmem1 = abs(outq(i,k)+sq(i,k))
            qmem2 = abs((thresh-q(i,k))/dt)
            qmemf = min(qmemf,qmem2/qmem1)
            qmemf = max(0.0_rkx,qmemf)
          end if
        end if
      end do
      do k = kts,ktop(i)
        outq(i,k) = outq(i,k)*qmemf
        sq(i,k) = sq(i,k)*qmemf
        outt(i,k) = outt(i,k)*qmemf
        st(i,k) = st(i,k)*qmemf
        outu(i,k) = outu(i,k)*qmemf
        su(i,k) = su(i,k)*qmemf
        outv(i,k) = outv(i,k)*qmemf
        sv(i,k) = sv(i,k)*qmemf
        outqc(i,k) = outqc(i,k)*qmemf
      end do
      pret(i) = pret(i)*qmemf
      !      if(pret(i).lt.0.0001)then
      !              pret(i)=0.
      !              do k=kts,ktop(i)
      !                 outq(i,k)=0.
      !                 sq(i,k)=0.
      !                 outt(i,k)=0.
      !                 st(i,k)=0.
      !                 outu(i,k)=0.
      !                 su(i,k)=0.
      !                 outv(i,k)=0.
      !                 sv(i,k)=0.
      !                 outqc(i,k)=0.
      !              enddo
      !      endif
    end do
  end subroutine neg_check

  ! This subroutine calculates final output fields including
  !! physical tendencies, precipitation, and mass-flux.
  subroutine cup_output_ens_3d(xff_mid,xf_ens,ierr,dellat,dellaq,dellaqc, &
                               outtem,outq,outqc,dx,subten_h,subten_q, &
                               subten_t,subten_u,subten_v,zu,pre,pw,xmb,ktop, &
                               edt,pwd,name,ierr2,ierr3,p_cup,pr_ens,maxens3, &
                               sig,closure_n,xland1,xmbm_in,xmbs_in,ichoice, &
                               imid,ipr,itf,ktf,its,ite,kts,kte,dicycle, &
                               xf_dicycle)

    implicit none
    !
    !  on input
    !
    ! only local wrf dimensions are need as of now in this routine

    integer(ik4), intent(in) :: ichoice, imid, ipr, itf, ktf, its, ite, kts, kte
    integer(ik4), intent(in) :: maxens3
    ! xf_ens = ensemble mass fluxes
    ! pr_ens = precipitation ensembles
    ! dellat = change of temperature per unit mass flux of cloud ensemble
    ! dellaq = change of q per unit mass flux of cloud ensemble
    ! dellaqc = change of qc per unit mass flux of cloud ensemble
    ! outtem = output temp tendency (per s)
    ! outq   = output q tendency (per s)
    ! outqc  = output qc tendency (per s)
    ! pre    = output precip
    ! xmb    = total base mass flux
    ! xfac1  = correction factor
    ! pw = pw -epsilon*pd (ensemble dependent)
    ! ierr error value, maybe modified in this routine
    !
    real(rkx), dimension(its:ite,1:maxens3), intent(inout) :: xf_ens, pr_ens
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: outtem, outq, outqc
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: subten_h, subten_q
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: subten_t, subten_u
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: subten_v
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: zu, pwd, p_cup
    real(rkx), dimension(its:ite), intent(in) :: sig, xmbm_in, xmbs_in, edt, dx
    real(rkx), dimension(its:ite), intent(in) :: xf_dicycle
    real(rkx), dimension(its:ite,2), intent(in) :: xff_mid
    real(rkx), dimension(its:ite), intent(inout) :: pre, xmb, closure_n
    real(rkx), dimension(its:ite,kts:kte,1), intent(in) :: dellat, dellaqc
    real(rkx), dimension(its:ite,kts:kte,1), intent(in) :: dellaq, pw
    integer(ik4), dimension(its:ite), intent(in) :: ktop, xland1
    integer(ik4), dimension(its:ite), intent(inout) :: ierr, ierr2, ierr3
    integer(ik4), intent(in) :: dicycle
    !
    !  local variables in this routine
    !

    integer(ik4) :: i, k, n
    real(rkx) :: clos_wei, dtt, dp, dtq, dtqc, dtpw, dtpwd
    real(rkx), dimension(its:ite) :: pre2, xmb_ave, pwtot
    !
    character(len=*), intent(in) :: name

    !
    do k = kts,kte
      do i = its,ite
        outtem(i,k) = 0.0_rkx
        outq(i,k) = 0.0_rkx
        outqc(i,k) = 0.0_rkx
      end do
    end do
    do i = its,itf
      pre(i) = 0.0_rkx
      xmb(i) = 0.0_rkx
    end do
    do i = its,itf
      if ( ierr(i) == 0 ) then
        do n = 1,maxens3
          if ( pr_ens(i,n) <= 0.0_rkx ) then
            xf_ens(i,n) = 0.0_rkx
          end if
        end do
      end if
    end do
    !
    !--- calculate ensemble average mass fluxes
    !

    !
    !-- now do feedback
    !
    !!!!! deep convection !!!!!!!!!!
    if ( imid == 0 ) then
      do i = its,itf
        if ( ierr(i) == 0 ) then
          k = 0
          xmb_ave(i) = 0.0_rkx
          do n = 1,maxens3
            k = k+1
            xmb_ave(i) = xmb_ave(i)+xf_ens(i,n)

          end do
          xmb_ave(i) = xmb_ave(i)/real(k,rkx)
          !srf begin
          if ( dicycle == 2 ) then
            xmb_ave(i) = xmb_ave(i)-max(0.0_rkx,xmbs_in(i))
            xmb_ave(i) = max(0.0_rkx,xmb_ave(i))
          else if ( dicycle == 1 ) then
            !           xmb_ave(i)=min(xmb_ave(i),xmb_ave(i) - xf_dicycle(i))
            xmb_ave(i) = xmb_ave(i) - xf_dicycle(i)
            xmb_ave(i) = max(0.0_rkx,xmb_ave(i))
          end if
          ! --- now use proper count of how many closures were actually
          !       used in cup_forcing_ens (including screening of some
          !       closures over water) to properly normalize xmb
          clos_wei = 16.0_rkx/max(1.0_rkx,closure_n(i))
          xmb_ave(i) = min(xmb_ave(i),100.0_rkx)
          xmb(i) = clos_wei*sig(i)*xmb_ave(i)

          if ( xmb(i) < 1.0e-16_rkx ) then
            ierr(i) = 19
          end if
          !           xfac1(i)=xmb(i)
          !           xfac2(i)=xmb(i)

        end if
      end do
      !!!!! not so deep convection !!!!!!!!!!
    else ! imid == 1
      do i = its,itf
        xmb_ave(i) = 0.0_rkx
        if ( ierr(i) == 0 ) then
          ! ! first get xmb_ves, depend on ichoicee
          !
          if ( ichoice == 1 .or. ichoice == 2 ) then
            xmb_ave(i) = sig(i)*xff_mid(i,ichoice)
          else if ( ichoice > 2 ) then
            k = 0
            do n = 1,maxens3
              k = k+1
              xmb_ave(i) = xmb_ave(i)+xf_ens(i,n)
            end do
            xmb_ave(i) = xmb_ave(i)/real(k,rkx)
          else if ( ichoice == 0 ) then
            xmb_ave(i) = 0.5_rkx*sig(i)*(xff_mid(i,1)+xff_mid(i,2))
          end if ! ichoice gt.2
          ! which dicycle method
          if ( dicycle == 2 ) then
            xmb(i) = max(0.0_rkx,xmb_ave(i)-xmbs_in(i))
          else if ( dicycle == 1 ) then
            !             xmb(i)=min(xmb_ave(i),xmb_ave(i) - xf_dicycle(i))
            xmb(i) = xmb_ave(i) - xf_dicycle(i)
            xmb(i) = max(0.0_rkx,xmb_ave(i))
          else if ( dicycle == 0 ) then
            xmb(i) = max(0.0_rkx,xmb_ave(i))
          end if ! dicycle=1,2
        end if ! ierr >0
      end do ! i
    end if ! imid=1

    do i = its,itf
      if ( ierr(i) == 0 ) then
        dtpw = 0.0_rkx
        do k = kts,ktop(i)
          dtpw = dtpw+pw(i,k,1)
          outtem(i,k) = xmb(i)* (dellat(i,k,1)-subten_t(i,k))
          outq(i,k) = xmb(i)* (dellaq(i,k,1)-subten_q(i,k))
          subten_t(i,k) = subten_t(i,k)*xmb(i)
          subten_q(i,k) = subten_q(i,k)*xmb(i)
          subten_h(i,k) = subten_h(i,k)*xmb(i)
          outqc(i,k) = xmb(i)* dellaqc(i,k,1)
        end do
        pre(i) = pre(i)+xmb(i)*dtpw
      else
        do k = kts,ktf
          outtem(i,k) = 0.0_rkx
          outq(i,k) = 0.0_rkx
          subten_t(i,k) = 0.0_rkx
          subten_q(i,k) = 0.0_rkx
          subten_h(i,k) = 0.0_rkx
          outqc(i,k) = 0.0_rkx
        end do
        pre(i) = 0.0_rkx
      end if
      !        if(pre(i).lt.0.0001)then
      !             ierr(i)=45
      !             do k=kts,ktf
      !               outtem(i,k)=0.
      !               outq(i,k)  = 0.
      !               subten_t(i,k)=0.
      !               subten_q(i,k)=0.
      !               subten_h(i,k)=0.
      !               outqc(i,k) = 0.
      !             enddo
      !             pre(i)=0.
      !        endif
    end do
#ifndef _OPENACC
124 format(1x,i3,4e13.4)
125 format(1x,2e13.4)
#endif

  end subroutine cup_output_ens_3d
  !-------------------------------------------------------
  ! Calculates moisture properties of the updraft.
  subroutine cup_up_moisture(name,ierr,z_cup,qc,qrc,pw,pwav,p_cup,kbcon,ktop, &
                             dby,clw_all,xland1,q,gamma_cup,zu,qes_cup,k22, &
                             qe_cup,c0,c0t3d,zqexec,ccn,ccnclean,rho,c1d,t, &
                             autoconv,up_massentr,up_massdetr,psum,psumh, &
                             itest,itf,ktf,its,ite,kts,kte)

    implicit none
    ! <berry--size dispersion (martime)
    real(rkx), parameter :: bdispm = 0.366_rkx
    ! <berry--size dispersion (continental)
    real(rkx), parameter :: bdispc = 0.146_rkx
    !
    !  on input
    !

    ! only local wrf dimensions are need as of now in this routine

    integer(ik4), intent(in) :: autoconv, itest, itf, ktf, its, ite, kts, kte
    ! cd= detrainment function
    ! q = environmental q on model levels
    ! qe_cup = environmental q on model cloud levels
    ! qes_cup = saturation q on model cloud levels
    ! dby = buoancy term
    ! cd= detrainment function
    ! zu = normalized updraft mass flux
    ! gamma_cup = gamma on model cloud levels
    !
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: p_cup, rho, q, zu
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: gamma_cup, qe_cup
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: up_massentr
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: up_massdetr, dby
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: qes_cup, z_cup
    real(rkx), dimension(its:ite), intent(in) :: zqexec, c0
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: c0t3d
    ! entr= entrainment rate
    ! HCB
    integer(ik4), dimension(its:ite), intent(in) :: kbcon, ktop, k22, xland1
    real(rkx), intent(in) :: ccnclean
    !
    ! input and output
    !

    ! ierr error value, maybe modified in this routine

    integer(ik4), dimension(its:ite), intent(inout) :: ierr
    character(len=*), intent(in) :: name
    ! qc = cloud q (including liquid water) after entrainment
    ! qrch = saturation q in cloud
    ! qrc = liquid water content in cloud after rainout
    ! pw = condensate that will fall out at that level
    ! pwav = totan normalized integrated condensate (i1)
    ! c0 = conversion rate (cloud to rain)

    real(rkx), dimension(its:ite,kts:kte), intent(out) :: qc, qrc, pw, clw_all
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: c1d
    real(rkx), dimension(its:ite,kts:kte) :: qch, qrcb, pwh, clw_allh, c1d_b, t
    real(rkx), dimension(its:ite) :: pwavh
    real(rkx), dimension(its:ite), intent(out) :: pwav, psum, psumh
    real(rkx), dimension(its:ite), intent(in) :: ccn
    !
    !  local variables in this routine
    !

    integer(ik4) :: iprop, iall, i, k
    integer(ik4), dimension(its:ite) :: start_level, kklev
    real(rkx) :: prop_ave, qrcb_h, dp, rhoc, qrch, qaver, dz, berryc0
    real(rkx) :: q1, berryc, denom, c0t, c0_iceconv
    real(rkx), dimension(kts:kte) :: prop_b
    real(rkx), dimension(its:ite) :: bdsp
    !
    real(rkx), parameter :: zero = 0
    logical :: is_mid

    is_mid = (name == 'mid')

    prop_b(kts:kte) = 0
    iall = 0
    c0_iceconv = 0.01_rkx
    c1d_b = c1d
    bdsp(:) = bdispm
    c0t3d = 0.0_rkx

    !
    !--- no precip for small clouds
    !
    !        if(name.eq.'shallow')then
    !            c0=0.002
    !        endif
    do i = its,itf
      pwav(i) = 0.0_rkx
      pwavh(i) = 0.0_rkx
      psum(i) = 0.0_rkx
      psumh(i) = 0.0_rkx
      if ( xland1(i) == 0 ) then
        bdsp(i) = bdispm
      else
        bdsp(i) = bdispc
      end if
    end do
    do k = kts,ktf
      do i = its,itf
        pw(i,k) = 0.0_rkx
        pwh(i,k) = 0.0_rkx
        qc(i,k) = 0.0_rkx
        if ( ierr(i) == 0 ) qc(i,k) = qe_cup(i,k)
        if ( ierr(i) == 0 ) qch(i,k) = qe_cup(i,k)
        clw_all(i,k) = 0.0_rkx
        clw_allh(i,k) = 0.0_rkx
        qrc(i,k) = 0.0_rkx
        qrcb(i,k) = 0.0_rkx
      end do
    end do

    do i = its,itf
      if ( ierr(i) == 0 ) then
        start_level = k22(i)
        call get_cloud_bc(kte,qe_cup(i,1:kte),qaver,k22(i),zero)
        qaver = qaver
        k = start_level(i)
        qc(i,k) = qaver
        qch(i,k) = qaver
        do k = 1,start_level(i)-1
          qc(i,k) = qe_cup(i,k)
          qch(i,k) = qe_cup(i,k)
        end do
        !
        !  initialize below originating air
        !
      end if
    end do


    do i = its,itf
      !c0=.004 HCB tuning
      if ( ierr(i) == 0 ) then

        ! below lfc, but maybe above lcl
        !
        !            if(name == "deep" )then
        do k = k22(i)+1,kbcon(i)
          if ( t(i,k) > tzero ) then
            c0t = c0(i)
          else
            c0t = c0(i) * exp(c0_iceconv * (t(i,k) - tzero))
          end if
          c0t3d(i,k) = c0t
          qc(i,k) = (qc(i,k-1)*zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
              * qc(i,k-1) &
              + &
                     up_massentr(i,k-1)*q(i,k-1))   / &
                     (zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
                         +up_massentr(i,k-1))
          !              qrch=qes_cup(i,k)
          qrch = qes_cup(i,k)+(1.0_rkx/wlhv)*(gamma_cup(i,k) &
              /(1.0_rkx+gamma_cup(i,k)))*dby(i,k)
          if ( k < kbcon(i) ) qrch = qc(i,k)
          if ( qc(i,k) > qrch ) then
            dz = z_cup(i,k)-z_cup(i,k-1)
            qrc(i,k) = (qc(i,k)-qrch)/(1.0_rkx+c0t*dz)
            pw(i,k) = c0t*dz*qrc(i,k)*zu(i,k)
            qc(i,k) = qrch+qrc(i,k)
            clw_all(i,k) = qrc(i,k)
          end if
          clw_allh(i,k) = clw_all(i,k)
          qrcb(i,k) = qrc(i,k)
          pwh(i,k) = pw(i,k)
          qch(i,k) = qc(i,k)
        end do
        !           endif
        !
        !now do the rest
        !
        kklev(i) = maxloc(zu(i,:),1)
        do k = kbcon(i)+1,ktop(i)
          if ( t(i,k) > tzero ) then
            c0t = c0(i)
          else
            c0t = c0(i) * exp(c0_iceconv * (t(i,k) - tzero))
          end if
          if ( is_mid ) c0t = 0.004_rkx
          c0t3d(i,k) = c0t

          if ( autoconv > 1 ) c0t = c0(i)
          denom = zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1)+up_massentr(i,k-1)
          if ( denom < 1.0e-16_rkx ) then
            ierr(i) = 51
            exit
          end if


          rhoc = 0.5_rkx*(rho(i,k)+rho(i,k-1))
          dz = z_cup(i,k)-z_cup(i,k-1)
          dp = -100.0_rkx*(p_cup(i,k)-p_cup(i,k-1))
          !
          !--- saturation  in cloud, this is what is allowed to be in it
          !
          qrch = qes_cup(i,k)+(1.0_rkx/wlhv)*(gamma_cup(i,k) &
              /(1.0_rkx+gamma_cup(i,k)))*dby(i,k)
          !
          !------    1. steady state plume equation, for what could
          !------       be in cloud without condensation
          !
          !
          qc(i,k) = (qc(i,k-1)*zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
              * qc(i,k-1)+ &
                    up_massentr(i,k-1)*q(i,k-1))   / &
                    (zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
                        +up_massentr(i,k-1))
          qch(i,k) = (qch(i,k-1)*zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
              *qch(i,k-1)+ &
                    up_massentr(i,k-1)*q(i,k-1))   / &
                    (zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
                        +up_massentr(i,k-1))

          if ( qc(i,k) <= qrch ) then
            qc(i,k) = qrch+1.0e-8_rkx
          end if
          if ( qch(i,k) <= qrch ) then
            qch(i,k) = qrch+1.0e-8_rkx
          end if
          !
          !------- total condensed water before rainout
          !
          clw_all(i,k) = max(0.0_rkx,qc(i,k)-qrch)
          qrc(i,k) = max(0.0_rkx,(qc(i,k)-qrch)) ! /(1.+c0(i)*dz*zu(i,k))
          clw_allh(i,k) = max(0.0_rkx,qch(i,k)-qrch)
          qrcb(i,k) = max(0.0_rkx,(qch(i,k)-qrch)) ! /(1.+c0(i)*dz*zu(i,k))
          ! Condensate detrainment rate, deep and mid-level updrafts
          if ( k > kbcon(i)+1 ) then
            c1d(i,k) = grell_clwdet*up_massdetr(i,k-1)
            c1d_b(i,k) = grell_clwdet*up_massdetr(i,k-1)
          end if

          if ( autoconv == 2 ) then
            !
            ! normalized berry
            !
            ! first calculate for average conditions, used in cup_dd_edt!
            ! this will also determine proportionality constant prop_b,
            ! which, if applied,
            ! would give the same results as c0 under these conditions
            !
            ! Berry conversion for clean atmosphere
            !
            q1 = 1.0e3_rkx*rhoc*clw_allh(i,k)
            ! pwh units are kg/kg, but normalized by mass flux. So with
            ! massflux kg/m^2/s
            pwh(i,k) = c0t*dz*zu(i,k)*clw_allh(i,k)
            qrcb_h = (qch(i,k)-qrch)/(1.0_rkx+(c1d_b(i,k)+c0t)*dz)
            qrcb(i,k) = 0.0_rkx
            ! unit (B) = g/m^3/s
            berryc0 = (q1*q1/(60.0_rkx &
                *(5.0_rkx + 0.0366_rkx*ccnclean*1.0e1_rkx/ &
                (q1 * bdsp(i)))))
            ! normalize Berry: berryc0=berryc0*g/dp*dz*zu = pwh, unts
            ! become kg/kg
            ! set 1:
            berryc0 = 1.0e-3_rkx*berryc0*egrav/dp*dz
            prop_b(k) = pwh(i,k)/berryc0
            qrcb(i,k) = qrcb_h
            if ( qrcb(i,k) <= 0.0_rkx ) then
              pwh(i,k) = 0.0_rkx
            end if
            qch(i,k) = qrcb(i,k)+qrch
            pwavh(i) = pwavh(i)+pwh(i,k)
            psumh(i) = psumh(i)+pwh(i,k)*egrav/dp !dz !dp/g !*dp ! HCB
            ! then the real berry
            !
            q1 = 1.0e3_rkx*rhoc*clw_all(i,k)
            berryc = (q1*q1/(60.0_rkx &
                *(5.0_rkx + 0.0366_rkx*ccn(i)*1.0e1_rkx/ &
                (q1 * bdsp(i)))))
            berryc = 1.0e-3_rkx*berryc*egrav/dp*dz
            pw(i,k) = prop_b(k)*berryc !*dz/zu(i,k)
            ! use berryc now as new c0 for this level
            berryc = pw(i,k)/(dz*zu(i,k)*clw_all(i,k))
            if ( qrc(i,k) <= 0.0_rkx ) then
              berryc = 0.0_rkx
            end if
            qrc(i,k) = (max(0.0_rkx,(qc(i,k)-qrch)) /(1+(c1d(i,k)+berryc)*dz))
            if ( qrc(i,k) < 0.0_rkx ) then
              qrc(i,k) = 0.0_rkx
              pw(i,k) = 0.0_rkx
            end if
            qc(i,k) = qrc(i,k)+qrch

            !  if not running with berry at all, do the following
            !
          else
            ! create clw detrainment profile that depends on mass
            ! detrainment and
            ! in-cloud clw/ice
            !
            qrc(i,k) = (qc(i,k)-qrch)/(1.0_rkx+(c1d(i,k)+c0t)*dz)
            if ( qrc(i,k) < 0.0_rkx ) then ! hli new test 02/12/19
              qrc(i,k) = 0.0_rkx
            end if
            pw(i,k) = c0t*dz*qrc(i,k)*zu(i,k)

            !-----srf-08aug2017-----begin
            ! kg[rain]/kg[air]
            !-----srf-08aug2017-----end
            if ( qrc(i,k) < 0 ) then
              qrc(i,k) = 0.0_rkx
              pw(i,k) = 0.0_rkx
            end if
            qc(i,k) = qrc(i,k)+qrch
          end if !autoconv
          pwav(i) = pwav(i)+pw(i,k)
          psum(i) = psum(i)+pw(i,k)*egrav/dp ! HCB
        end do ! k=kbcon,ktop
        ! do not include liquid/ice in qc
        do k = k22(i)+1,ktop(i)
          qc(i,k) = qc(i,k)-qrc(i,k)
        end do
      end if ! ierr
    !
    !--- integrated normalized ondensate
    !
    end do
    prop_ave = 0.0_rkx
    iprop = 0
    do k = kts,kte
      prop_ave = prop_ave+prop_b(k)
      if ( prop_b(k) > 0 ) iprop = iprop+1
    end do
    iprop = max(iprop,1)

  end subroutine cup_up_moisture

  !--------------------------------------------------------------------
  ! Saturation vapor pressure (hPa): RegCM saturation over ice below
  ! -20 C, over liquid water above, as the GFL formulation
  real(rkx) function satvap(temp2)
    implicit none
    real(rkx) :: temp2
    if ( temp2 < tzero - 20.0_rkx ) then
      satvap = esatice(temp2) * d_r100
    else
      satvap = esatliq(temp2) * d_r100
    end if
  end function satvap
  !--------------------------------------------------------------------
  ! Calculates the average value of a variable at the updraft originating level.
  subroutine get_cloud_bc(mzp,array,x_aver,k22,add)
    implicit none
    integer(ik4), intent(in) :: mzp, k22
    real(rkx), dimension(:), intent(in) :: array
    real(rkx), intent(in) :: add
    real(rkx), intent(out) :: x_aver
    integer(ik4) :: i, local_order_aver, order_aver

    !-- dimension of the average
    !-- a) to pick the value at k22 level, instead of a average between
    !--    k22-order_aver, ..., k22-1, k22 set order_aver=1)
    !-- b) to average between 1 and k22 => set order_aver = k22
    order_aver = 3 !=> average between k22, k22-1 and k22-2

    local_order_aver = min(k22,order_aver)

    x_aver = 0.0_rkx
    do i = 1,local_order_aver
      x_aver = x_aver + array(k22-i+1)
    end do
    x_aver = x_aver/real(local_order_aver,rkx)
    x_aver = x_aver + add

  end subroutine get_cloud_bc
  ! ============================================================================
  ! Driver for the normalized mass-flux routine.
  subroutine rates_up_pdf(rand_vmas,ipr,name,ktop,ierr,p_cup,entr_rate_2d, &
                          hkbo,heo,heso_cup,z_cup,xland,kstabi,k22,kbcon,its, &
                          ite,itf,kts,kte,ktf,zuo,kpbl,ktopdby,csum,pmin_lev)
    implicit none
    character(len=*), intent(in) :: name
    integer(ik4), intent(in) :: ipr, its, ite, itf, kts, kte, ktf
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: entr_rate_2d, zuo
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: p_cup, heo, heso_cup
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: z_cup
    real(rkx), dimension(its:ite), intent(in) :: hkbo, rand_vmas
    integer(ik4), dimension(its:ite), intent(in) :: kstabi, k22, kpbl, csum
    integer(ik4), dimension(its:ite), intent(in) :: xland, pmin_lev
    integer(ik4), dimension(its:ite), intent(inout) :: kbcon, ierr, ktop
    integer(ik4), dimension(its:ite), intent(inout) :: ktopdby

    !-local vars
    real(rkx), dimension(its:ite,kts:kte) :: hcot
    real(rkx) :: entr_init, beta_u, dz, dbythresh, dzh2, zustart, zubeg, massent
    real(rkx) :: massdetr
    real(rkx), dimension(kts:kte) :: dby, dbm, zux, p_local, zu_local
    real(rkx), dimension(40) :: zuh2, zh2
    integer(ik4) :: kklev, i, kk, kbegin, k, kfinalzu
    integer(ik4), dimension(its:ite) :: start_level
    logical :: is_deep, is_mid, is_shallow
    !
    zustart = 0.1_rkx
    dbythresh = 0.8_rkx !.0.95 ! 0.85, 0.6
    if ( name == 'shallow' .or. name == 'mid' ) dbythresh = 1.0_rkx

    !dby(:)=0.

    is_deep = (name == 'deep')
    is_mid = (name == 'mid')
    is_shallow = (name == 'shallow')

    do i = its,itf
      if ( ierr(i) > 0 ) cycle
      zux(:) = 0.0_rkx
      beta_u = max(0.1_rkx,0.2_rkx-real(csum(i),rkx)*0.01_rkx)
      zuo(i,:) = 0.0_rkx
      dby(:) = 0.0_rkx
      dbm(:) = 0.0_rkx
      kbcon(i) = max(kbcon(i),2)
      start_level(i) = max(1,k22(i))
      zuo(i,start_level(i)) = zustart
      zux(start_level(i)) = zustart
      entr_init = entr_rate_2d(i,kts)
      do k = start_level(i)+1,kbcon(i)
        dz = z_cup(i,k)-z_cup(i,k-1)
        massent = dz*entr_rate_2d(i,k-1)*zuo(i,k-1)
        !          massdetr=dz*1.e-9*zuo(i,k-1)
        massdetr = dz*0.1_rkx*entr_init*zuo(i,k-1)
        zuo(i,k) = zuo(i,k-1)+massent-massdetr
        zux(k) = zuo(i,k)
      end do
      zubeg = zustart !zuo(i,kbcon(i))
      if ( is_deep ) then
        ktop(i) = 0
        hcot(i,start_level(i)) = hkbo(i)
        dz = z_cup(i,start_level(i))-z_cup(i,start_level(i)-1)
        do k = start_level(i)+1,ktf-2
          dz = z_cup(i,k)-z_cup(i,k-1)

          hcot(i,k) = ((1.0_rkx-0.5_rkx*entr_rate_2d(i,k-1)*dz)*hcot(i,k-1) &
                     + entr_rate_2d(i,k-1)*dz*heo(i,k-1))/ &
                     (1.0_rkx+0.5_rkx*entr_rate_2d(i,k-1)*dz)
          if ( k >= kbcon(i) ) dby(k) = dby(k-1)+(hcot(i,k)-heso_cup(i,k))*dz
          if ( k >= kbcon(i) ) dbm(k) = hcot(i,k)-heso_cup(i,k)
        end do
        ktopdby(i) = maxloc(dby(:),1)
        kklev = maxloc(dbm(:),1)
        kfinalzu = ktf-2
        do k = maxloc(dby(:),1)+1,ktf-2
          if ( dby(k) < dbythresh*maxval(dby) ) then
            kfinalzu = k  - 1
            exit
          end if
        end do
        ktop(i) = kfinalzu
        ktop(i) = ktopdby(i) ! HCB
        kklev = min(kklev+3,ktop(i)-2)
        !
        ! at least overshoot by one level
        !
        !        kfinalzu=min(max(kfinalzu,ktopdby(i)+1),ktopdby(i)+2)
        !        ktop(i)=kfinalzu
        if ( kfinalzu <= kbcon(i)+2 ) then
          ierr(i) = 41
          ktop(i) = 0
        else
          p_local(:) = p_cup(i,:)
          zu_local(:) = zuo(i,:)

          call get_zu_zd_pdf_fim(kklev,p_local,rand_vmas(i),zubeg,ipr, &
                                 xland(i),zuh2,1,ierr(i),k22(i),kfinalzu+1, &
                                 zu_local,kts,kte,ktf,beta_u,kbcon(i),csum(i), &
                                 pmin_lev(i))
          zuo(i,kts:ktf) = zu_local(kts:ktf)
        end if
      end if ! end deep
      if ( is_mid ) then
        if ( ktop(i) <= kbcon(i)+2 ) then
          ierr(i) = 41
          ktop(i) = 0
        else
          kfinalzu = ktop(i)
          ktopdby(i) = ktop(i)+1
          p_local(:) = p_cup(i,:)
          zu_local(:) = zuo(i,:)
          call get_zu_zd_pdf_fim(kklev,p_local,rand_vmas(i),zubeg,ipr, &
                                 xland(i),zuh2,3,ierr(i),k22(i),ktopdby(i)+1, &
                                 zu_local,kts,kte,ktf,beta_u,kbcon(i),csum(i), &
                                 pmin_lev(i))
          zuo(i,kts:ktf) = zu_local(kts:ktf)
        end if
      end if ! mid
      if ( is_shallow ) then
        if ( ktop(i) <= kbcon(i)+2 ) then
          ierr(i) = 41
          ktop(i) = 0
        else
          kfinalzu = ktop(i)
          ktopdby(i) = ktop(i)+1
          p_local(:) = p_cup(i,:)
          zu_local(:) = zuo(i,:)
          call get_zu_zd_pdf_fim(kbcon(i),p_local,rand_vmas(i),zubeg,ipr, &
                                 xland(i),zuh2,2,ierr(i),k22(i),ktopdby(i)+1, &
                                 zu_local,kts,kte,ktf,beta_u,kbcon(i),csum(i), &
                                 pmin_lev(i))
          zuo(i,kts:ktf) = zu_local(kts:ktf)

        end if
      end if ! shal
    end do

  end subroutine rates_up_pdf
  !-------------------------------------------------------------------------
  ! > Calculates a normalized mass-flux profile for updrafts and downdrafts
  ! using
  ! the beta function.
  subroutine get_zu_zd_pdf_fim(kklev,p,rand_vmas,zubeg,ipr,xland,zuh2,draft, &
                               ierr,kb,kt,zu,kts,kte,ktf,max_mass,kpbli,csum, &
                               pmin_lev)

    implicit none
    ! real(rkx), parameter :: beta_deep=1.3,g_beta_deep=0.8974707
    ! real(rkx), parameter :: beta_deep=1.2,g_beta_deep=0.8974707
    ! real(rkx), parameter :: beta_sh=2.5,g_beta_sh=1.329340
    real(rkx), parameter :: beta_sh = 2.2_rkx
    real(rkx), parameter :: g_beta_sh = 0.8974707_rkx
    real(rkx), parameter :: beta_mid = 1.3_rkx
    real(rkx), parameter :: g_beta_mid = 0.8974707_rkx
    ! real(rkx), parameter :: beta_mid=1.8,g_beta_mid=0.8974707
    real(rkx), parameter :: beta_dd = 4.0_rkx
    real(rkx), parameter :: g_beta_dd = 6.0_rkx
    integer(ik4), intent(in) :: ipr, xland, kb, kklev, kt, kts, kte, ktf, kpbli
    integer(ik4), intent(in) :: csum, pmin_lev, draft
    real(rkx), intent(in) :: max_mass, zubeg
    real(rkx), dimension(kts:kte), intent(inout) :: zu
    real(rkx), dimension(kts:kte), intent(in) :: p
    real(rkx) :: trash, beta_deep
    real(rkx), dimension(kts:kte) :: zuh
    real(rkx), dimension(1:40) :: zuh2
    integer(ik4), intent(inout) :: ierr

    !- local var
    integer(ik4) :: k1, kk, k, kb_adj, kpbli_adj, kmax
    real(rkx) :: maxlim, krmax, kratio, tunning, fzu, rand_vmas, lev_start, a, b
    real(rkx) :: x1, y1, g_a, g_b, alpha2, g_alpha2
    !
    ! very simple lookup tables
    !
    real(rkx), dimension(30) :: alpha, g_alpha
    data   (alpha(k),k=1,30)/3.699999_rkx,3.699999_rkx,3.699999_rkx, &
        3.699999_rkx, &
                  3.024999_rkx,2.559999_rkx,2.249999_rkx,2.028571_rkx, &
                      1.862500_rkx, &
                  1.733333_rkx,1.630000_rkx,1.545454_rkx,1.475000_rkx, &
                      1.415385_rkx, &
                  1.364286_rkx,1.320000_rkx,1.281250_rkx,1.247059_rkx, &
                      1.216667_rkx, &
                  1.189474_rkx,1.165000_rkx,1.142857_rkx,1.122727_rkx, &
                      1.104348_rkx, &
                  1.087500_rkx,1.075000_rkx,1.075000_rkx,1.075000_rkx, &
                      1.075000_rkx,1.075000_rkx/
    data (g_alpha(k),k=1,30)/4.170645_rkx,4.170645_rkx,4.170645_rkx, &
        4.170645_rkx, &
                  2.046925_rkx, 1.387837_rkx, 1.133003_rkx, 1.012418_rkx, &
                      0.9494680_rkx, &
                  0.9153771_rkx,0.8972442_rkx,0.8885444_rkx, &
                      0.8856795_rkx,0.8865333_rkx, &
                  0.8897996_rkx,0.8946404_rkx,0.9005030_rkx, &
                      0.9070138_rkx,0.9139161_rkx, &
                  0.9210315_rkx,0.9282347_rkx,0.9354376_rkx, &
                      0.9425780_rkx,0.9496124_rkx, &
                  0.9565111_rkx,0.9619183_rkx,0.9619183_rkx, &
                      0.9619183_rkx,0.9619183_rkx, &
                      0.9619183_rkx/

    !- kb cannot be at 1st level

    !-- fill zu with zeros
    zu(:) = 0.0_rkx
    zuh(:) = 0.0_rkx
    kb_adj = max(kb,2)

    ! Dan: replaced draft string with integer
    !  up = 1
    !  sh2 = 2
    !  mid = 3
    !  down = 4
    !  downm = 5

    if ( draft == 1 ) then
      lev_start = min(0.9_rkx,0.1_rkx+csum*0.013_rkx)
      kb_adj = max(kb,2)
      ! trash is the depth of the cloud
      trash = -p(kt)+p(kb_adj)
      tunning = p(kklev)
      if ( rand_vmas /= 0.0_rkx ) tunning = p(kklev-1)+0.1_rkx*rand_vmas*trash
      beta_deep = 1.3_rkx +(1.0_rkx-trash/1200.0_rkx)
      tunning = min(0.95_rkx, (tunning-p(kb_adj))/(p(kt)-p(kb_adj))) !=.6
      tunning = max(0.02_rkx, tunning)
      alpha2 = (tunning*(beta_deep -2.0_rkx)+1.0_rkx)/(1.0_rkx-tunning)
      do k = 27,3,-1
        if ( alpha(k) >= alpha2 ) exit
      end do
      k1 = k+1
      if ( alpha(k1) /= alpha(k1-1) ) then
        !           write(0,*)'k1 = ',k1
        a = alpha(k1)-alpha(k1-1)
        b = alpha(k1-1)*(k1) -(k1-1)*alpha(k1)
        x1 = (alpha2-b)/a
        y1 = a*x1+b
        !           write(0,*)'x1,y1,a,b ',x1,y1,a,b
        g_a = g_alpha(k1)-g_alpha(k1-1)
        g_b = g_alpha(k1-1)*k1 - (k1-1)*g_alpha(k1)
        g_alpha2 = g_a*x1+g_b
        !           write(0,*)'g_a,g_b,g_alpha2 ',g_a,g_b,g_alpha2
      else
        g_alpha2 = g_alpha(k1)
      end if

      !    fzu = gamma(alpha2 + beta_deep)/(g_alpha2*g_beta_deep)
      fzu = gamma(alpha2 + beta_deep)/(gamma(alpha2)*gamma(beta_deep))
      zu(kb_adj) = zubeg
      do k = kb_adj+1,min(kte,kt-1)
        kratio = (p(k)-p(kb_adj))/(p(kt)-p(kb_adj)) !float(k)/float(kt+1)
        zu(k) = zubeg+fzu*kratio**(alpha2-1.0_rkx) &
            * (1.0_rkx-kratio)**(beta_deep-1.0_rkx)
      end do

      if ( zu(kpbli) > 0.0_rkx ) &
          zu(kts:min(ktf,kt-1)) = zu(kts:min(ktf,kt-1))/zu(kpbli)
      do k = my_maxloc1d(zu(:),kte),1,-1
        if ( zu(k) < 1.0e-6_rkx ) then
          kb_adj = k+1
          exit
        end if
      end do
      kb_adj = max(2,kb_adj)
      do k = kts,kb_adj-1
        zu(k) = 0.0_rkx
      end do
      maxlim = 1.2_rkx
      a = maxval(zu)-zu(kb_adj)
      do k = kb_adj,kt
        trash = zu(k)
        if ( a > maxlim ) then
          zu(k) = (zu(k)-zu(kb_adj))*maxlim/a+zu(kb_adj)
          !        if(p(kt).gt.400.)write(32,122)k,p(k),zu(k),trash
        end if
      end do
#ifndef _OPENACC
122   format(1x,i4,1x,f8.1,1x,f6.2,1x,f6.2)
#endif
    else if ( draft == 2 ) then
      k = kklev
      if ( kpbli > 5 ) k = kpbli
      !new nov18
      tunning = p(kklev) !p(kpbli+1) !p(kklev) !p(kt)+(p(kpbli)-p(kt))*lev_start
      !end new
      tunning = min(0.95_rkx, (tunning-p(kb_adj))/(p(kt)-p(kb_adj))) !=.6
      tunning = max(0.02_rkx, tunning)
      alpha2 = (tunning*(beta_sh -2.0_rkx)+1.0_rkx)/(1.0_rkx-tunning)
      do k = 27,3,-1
        if ( alpha(k) >= alpha2 ) exit
      end do
      k1 = k+1
      if ( alpha(k1) /= alpha(k1-1) ) then
        a = alpha(k1)-alpha(k1-1)
        b = alpha(k1-1)*(k1) -(k1-1)*alpha(k1)
        x1 = (alpha2-b)/a
        y1 = a*x1+b
        g_a = g_alpha(k1)-g_alpha(k1-1)
        g_b = g_alpha(k1-1)*k1 - (k1-1)*g_alpha(k1)
        g_alpha2 = g_a*x1+g_b
      else
        g_alpha2 = g_alpha(k1)
      end if

      fzu = gamma(alpha2 + beta_sh)/(g_alpha2*g_beta_sh)
      zu(kb_adj) = zubeg
      do k = kb_adj+1,min(kte,kt-1)
        kratio = (p(k)-p(kb_adj))/(p(kt)-p(kb_adj)) !float(k)/float(kt+1)
        zu(k) = zubeg+fzu*kratio**(alpha2-1.0_rkx) &
            * (1.0_rkx-kratio)**(beta_sh-1.0_rkx)
      end do

      !   beta    = 2.5 !2.5 ! max(2.5,2./tunning)
      !   if(maxval(zu(kts:min(ktf,kt+1))).gt.0.)  &
      ! zu(kts:min(ktf,kt+1))=
      ! zu(kts:min(ktf,kt+1))/maxval(zu(kts:min(ktf,kt+1)))
      if ( zu(kpbli) > 0.0_rkx ) &
          zu(kts:min(ktf,kt-1)) = zu(kts:min(ktf,kt-1))/zu(kpbli)
      do k = my_maxloc1d(zu(:),kte),1,-1
        if ( zu(k) < 1.0e-6_rkx ) then
          kb_adj = k+1
          exit
        end if
      end do
      maxlim = 1.0_rkx
      a = maxval(zu)-zu(kb_adj)
      do k = kts,kt
        if ( a > maxlim ) zu(k) = (zu(k)-zu(kb_adj))*maxlim/a+zu(kb_adj)
        !       write(32,122)k,p(k),zu(k)
      end do

    else if ( draft == 3 ) then
      kb_adj = max(kb,2)
      tunning = 0.5_rkx*(p(kt)+p(kpbli)) !p(kt)+(p(kb_adj)-p(kt))*.9 !*.33
      !new nov18
      ! tunning=p(kpbli) !p(kpbli+1) !p(kklev) !p(kt)+(p(kpbli)-p(kt))*lev_start
      !end new
      tunning = min(0.95_rkx, (tunning-p(kb_adj))/(p(kt)-p(kb_adj))) !=.6
      tunning = max(0.02_rkx, tunning)
      alpha2 = (tunning*(beta_mid -2.0_rkx)+1.0_rkx)/(1.0_rkx-tunning)
      do k = 27,3,-1
        if ( alpha(k) >= alpha2 ) exit
      end do
      k1 = k+1
      if ( alpha(k1) /= alpha(k1-1) ) then
        a = alpha(k1)-alpha(k1-1)
        b = alpha(k1-1)*(k1) -(k1-1)*alpha(k1)
        x1 = (alpha2-b)/a
        y1 = a*x1+b
        g_a = g_alpha(k1)-g_alpha(k1-1)
        g_b = g_alpha(k1-1)*k1 - (k1-1)*g_alpha(k1)
        g_alpha2 = g_a*x1+g_b
      else
        g_alpha2 = g_alpha(k1)
      end if

      !    fzu = gamma(alpha2 + beta_deep)/(g_alpha2*g_beta_deep)
      fzu = gamma(alpha2 + beta_mid)/(gamma(alpha2)*gamma(beta_mid))
      !    fzu = gamma(alpha2 + beta_mid)/(g_alpha2*g_beta_mid)
      zu(kb_adj) = zubeg
      do k = kb_adj+1,min(kte,kt-1)
        kratio = (p(k)-p(kb_adj))/(p(kt)-p(kb_adj)) !float(k)/float(kt+1)
        zu(k) = zubeg+fzu*kratio**(alpha2-1.0_rkx) &
            * (1.0_rkx-kratio)**(beta_mid-1.0_rkx)
      end do

      if ( zu(kpbli) > 0.0_rkx ) &
          zu(kts:min(ktf,kt-1)) = zu(kts:min(ktf,kt-1))/zu(kpbli)
      do k = my_maxloc1d(zu(:),kte),1,-1
        if ( zu(k) < 1.0e-6_rkx ) then
          kb_adj = k+1
          exit
        end if
      end do
      kb_adj = max(2,kb_adj)
      do k = kts,kb_adj-1
        zu(k) = 0.0_rkx
      end do
      maxlim = 1.5_rkx
      a = maxval(zu)-zu(kb_adj)
      do k = kts,kt
        if ( a > maxlim ) zu(k) = (zu(k)-zu(kb_adj))*maxlim/a+zu(kb_adj)
        !       write(33,122)k,p(k),zu(k)
      end do

    else if ( draft == 4 .or. draft == 5 ) then

      tunning = p(kb)
      tunning = min(0.95_rkx, (tunning-p(1))/(p(kt)-p(1))) !=.6
      tunning = max(0.02_rkx, tunning)
      alpha2 = (tunning*(beta_dd -2.0_rkx)+1.0_rkx)/(1.0_rkx-tunning)
      do k = 27,3,-1
        if ( alpha(k) >= alpha2 ) exit
      end do
      k1 = k+1
      if ( alpha(k1) /= alpha(k1-1) ) then
        a = alpha(k1)-alpha(k1-1)
        b = alpha(k1-1)*(k1) -(k1-1)*alpha(k1)
        x1 = (alpha2-b)/a
        y1 = a*x1+b
        g_a = g_alpha(k1)-g_alpha(k1-1)
        g_b = g_alpha(k1-1)*k1 - (k1-1)*g_alpha(k1)
        g_alpha2 = g_a*x1+g_b
      else
        g_alpha2 = g_alpha(k1)
      end if

      fzu = gamma(alpha2 + beta_dd)/(g_alpha2*g_beta_dd)
      !   fzu = gamma(alpha2 + beta_dd)/(gamma(alpha2)*gamma(beta_dd))
      zu(:) = 0.0_rkx
      do k = 2,min(kte,kt-1)
        kratio = (p(k)-p(1))/(p(kt)-p(1)) !float(k)/float(kt+1)
        zu(k) = fzu*kratio**(alpha2-1.0_rkx) &
            * (1.0_rkx-kratio)**(beta_dd-1.0_rkx)
      end do

      fzu = maxval(zu(kts:min(ktf,kt-1)))
      if ( fzu > 0.0_rkx ) zu(kts:min(ktf,kt-1)) = zu(kts:min(ktf,kt-1))/fzu
      zu(1) = 0.0_rkx
      do k = 1,kb-2 !kb,2,-1
        zu(kb-k) = zu(kb-k+1)-zu(kb)*(p(kb-k)-p(kb-k+1))/(p(1)-p(kb))
      end do
      zu(1) = 0.0_rkx
    end if
  end subroutine get_zu_zd_pdf_fim

  !-------------------------------------------------------------------------
  ! Calculates the cloud work function based on boundary layer forcing.
  subroutine cup_up_aa1bl(aa0,t,tn,q,qo,dtime,z_cup,zu,dby,gamma_cup,t_cup, &
                          kbcon,ktop,ierr,itf,ktf,its,ite,kts,kte)

    implicit none
    !
    !  on input
    !

    ! only local wrf dimensions are need as of now in this routine

    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    ! aa0 cloud work function
    ! gamma_cup = gamma on model cloud levels
    ! t_cup = temperature (kelvin) on model cloud levels
    ! dby = buoancy term
    ! zu= normalized updraft mass flux
    ! z = heights of model levels
    ! ierr error value, maybe modified in this routine
    !
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: z_cup, zu, gamma_cup
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: t_cup, dby, t, tn, q
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: qo
    integer(ik4), dimension(its:ite), intent(in) :: kbcon, ktop
    real(rkx), intent(in) :: dtime
    !
    ! input and output
    !
    integer(ik4), dimension(its:ite), intent(inout) :: ierr
    real(rkx), dimension(its:ite), intent(out) :: aa0
    !
    !  local variables in this routine
    !
    integer(ik4) :: i, k
    real(rkx) :: dz, da
    !
    do i = its,itf
      aa0(i) = 0.0_rkx
    end do
    do i = its,itf
      do k = kts,kbcon(i)
        if ( ierr(i) /= 0 ) cycle
        !           if(k.gt.kbcon(i)) cycle

        dz = (z_cup(i,k+1)-z_cup(i,k))*egrav
        da = dz*(tn(i,k)*(1.0_rkx+ep1*qo(i,k))-t(i,k) &
            *(1.0_rkx+ep1*q(i,k)))/dtime
        aa0(i) = aa0(i)+da
      end do
    end do

  end subroutine cup_up_aa1bl
  !----------------------------------------------------------------------
  ! > Finds temperature inversions using the first and second derivative of
  ! temperature.
  subroutine get_inversion_layers(ierr,p_cup,t_cup,z_cup,qo_cup,qeso_cup, &
                                  k_inv_layers,kstart,kend,dtempdz,itf,ktf, &
                                  its,ite,kts,kte)

    implicit none
    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    integer(ik4), dimension(its:ite), intent(in) :: ierr, kstart, kend
    integer(ik4), dimension(its:ite) :: kend_p3

    real(rkx), dimension(its:ite,kts:kte), intent(in) :: p_cup, t_cup, z_cup
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: qo_cup, qeso_cup
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: dtempdz
    integer(ik4), dimension(its:ite,kts:kte), intent(out) :: k_inv_layers
    !-local vars
    real(rkx) :: dp, l_mid, l_shal
    real(rkx), dimension(kts:kte) :: first_deriv, sec_deriv
    integer(ik4) :: ken, kadd, kj, i, k, ilev, kk, ix, k800, k550, mid, shal
    !
    !-initialize k_inv_layers as undef
    l_mid = 300.0_rkx
    l_shal = 100.0_rkx
    k_inv_layers(:,:) = 1
    do i = its,itf
      if ( ierr(i) == 0 ) then
        sec_deriv(:) = 0.0_rkx
        kend_p3(i) = kend(i)+3
        do k = kts+1,kend_p3(i)+4
          !-  get the 1st der
          first_deriv(k) = (t_cup(i,k+1)-t_cup(i,k-1)) &
              /(z_cup(i,k+1)-z_cup(i,k-1))
          dtempdz(i,k) = first_deriv(k)
        end do
        do k = kts+2,kend_p3(i)+3
          !  get the 2nd der
          sec_deriv(k) = (first_deriv(k+1)-first_deriv(k-1)) &
              /(z_cup(i,k+1)-z_cup(i,k-1))
          sec_deriv(k) = abs(sec_deriv(k))
        end do

        ilev = max(kts+3,kstart(i)+1)
        ix = 1
        k = ilev
        do while ( ilev < kend_p3(i) ) !(z_cup(i,ilev)<15000.)
          do kk = k,kend_p3(i)+2 !k,ktf-2

            if ( sec_deriv(kk) < sec_deriv(kk+1) .and. &
                sec_deriv(kk) < sec_deriv(kk-1) ) then
              k_inv_layers(i,ix) = kk
              ix = min(5,ix+1)
              ilev = kk+1
              exit
            end if
            ilev = kk+1
          end do
          k = ilev
        end do
        !- 2nd criteria
        kadd = 0
        ken = maxloc(k_inv_layers(i,:),1)
        do k = 1,ken
          kk = k_inv_layers(i,k+kadd)
          if ( kk == 1 ) exit

          if ( dtempdz(i,kk) < dtempdz(i,kk-1) .and. &
              ! the layer is not a local maximum
              dtempdz(i,kk) < dtempdz(i,kk+1) ) then
            kadd = kadd+1
            do kj = k,ken
              if ( k_inv_layers(i,kj+kadd) > 1 ) k_inv_layers(i, &
                  kj) = k_inv_layers(i,kj+kadd)
              if ( k_inv_layers(i,kj+kadd) == 1 ) k_inv_layers(i,kj) = 1
            end do
          end if
        end do
      end if
    end do
100 format(1x,16i3)
    !- find the locations of inversions around 800 and 550 hpa
    do i = its,itf
      if ( ierr(i) /= 0 ) cycle

      !- now find the closest layers of 800 and 550 hpa.
      sec_deriv(:) = 1.0e9_rkx
      ! kts,kte !kstart(i),kend(i) !kts,kte
      do k = 1,maxloc(k_inv_layers(i,:),1)
        dp = p_cup(i,k_inv_layers(i,k))-p_cup(i,kstart(i))
        sec_deriv(k) = abs(dp)-l_shal
      end do
      k800 = minloc(abs(sec_deriv),1)
      sec_deriv(:) = 1.0e9_rkx

      ! kts,kte !kstart(i),kend(i) !kts,kte
      do k = 1,maxloc(k_inv_layers(i,:),1)
        dp = p_cup(i,k_inv_layers(i,k))-p_cup(i,kstart(i))
        sec_deriv(k) = abs(dp)-l_mid
      end do
      k550 = minloc(abs(sec_deriv),1)
      !-save k800 and k550 in k_inv_layers array
      shal = 1
      mid = 2
      ! this is for shallow convection
      k_inv_layers(i,shal) = k_inv_layers(i,k800)
      ! this is for mid/congestus convection
      k_inv_layers(i,mid) = k_inv_layers(i,k550)
      k_inv_layers(i,mid+1:kte) = -1
    end do

  end subroutine get_inversion_layers
  ! ----------------------------------------------------------------------------

  ! Calculates mass entranment and detrainment rates.
  subroutine get_lateral_massflux(itf,ktf,its,ite,kts,kte,ierr,ktop,zo_cup, &
                                  zuo,cd,entr_rate_2d,up_massentro, &
                                  up_massdetro,up_massentr,up_massdetr,draft, &
                                  kbcon,k22,up_massentru,up_massdetru,lambau)

    implicit none
    integer(ik4), intent(in) :: draft, itf, ktf, its, ite, kts, kte
    integer(ik4), dimension(its:ite), intent(in) :: ierr, ktop, kbcon, k22
    !real(rkx),    intent(in),  optional , dimension(its:ite):: lambau
    real(rkx), dimension(its:ite), intent(inout), optional :: lambau
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: zo_cup, zuo
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: cd, entr_rate_2d
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: up_massentro
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: up_massdetro
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: up_massentr
    real(rkx), dimension(its:ite,kts:kte), intent(out) :: up_massdetr
    real(rkx), dimension(its:ite,kts:kte), intent(out), optional :: up_massentru
    real(rkx), dimension(its:ite,kts:kte), intent(out), optional :: up_massdetru
    !-- local vars
    integer(ik4) :: i, k, incr1, incr2, turn
    real(rkx) :: dz, trash, trash2

    do k = kts,kte
      do i = its,ite
        up_massentro(i,k) = 0.0_rkx
        up_massdetro(i,k) = 0.0_rkx
        up_massentr(i,k) = 0.0_rkx
        up_massdetr(i,k) = 0.0_rkx
      end do
    end do
    if ( present(up_massentru) .and. present(up_massdetru) ) then
      do k = kts,kte
        do i = its,ite
          up_massentru(i,k) = 0.0_rkx
          up_massdetru(i,k) = 0.0_rkx
        end do
      end do
    end if
    do i = its,itf
      if ( ierr(i) == 0 ) then

        do k = max(2,k22(i)+1),maxloc(zuo(i,:),1)
          !=> below maximum value zu -> change entrainment
          dz = zo_cup(i,k)-zo_cup(i,k-1)

          up_massdetro(i,k-1) = cd(i,k-1)*dz*zuo(i,k-1)
          up_massentro(i,k-1) = zuo(i,k)-zuo(i,k-1)+up_massdetro(i,k-1)
          if ( up_massentro(i,k-1) < 0.0_rkx ) then
            up_massentro(i,k-1) = 0.0_rkx
            up_massdetro(i,k-1) = zuo(i,k-1)-zuo(i,k)
            if ( zuo(i,k-1) > 0.0_rkx ) cd(i,k-1) = up_massdetro(i,k-1) &
                /(dz*zuo(i,k-1))
          end if
          if (zuo(i,k-1) > 0.0_rkx) entr_rate_2d(i,k &
              -1) = (up_massentro(i,k-1)) &
              /(dz*zuo(i,k-1))
        end do
        do k = maxloc(zuo(i,:),1)+1,ktop(i)
          !=> above maximum value zu -> change detrainment
          dz = zo_cup(i,k)-zo_cup(i,k-1)
          up_massentro(i,k-1) = entr_rate_2d(i,k-1)*dz*zuo(i,k-1)
          up_massdetro(i,k-1) = zuo(i,k-1)+up_massentro(i,k-1)-zuo(i,k)
          if ( up_massdetro(i,k-1) < 0.0_rkx ) then
            up_massdetro(i,k-1) = 0.0_rkx
            up_massentro(i,k-1) = zuo(i,k)-zuo(i,k-1)
            if (zuo(i,k-1) > 0.0_rkx) entr_rate_2d(i,k &
                -1) = (up_massentro(i,k-1)) &
                /(dz*zuo(i,k-1))
          end if

          if ( zuo(i,k-1) > 0.0_rkx ) cd(i,k-1) = up_massdetro(i,k-1) &
              /(dz*zuo(i,k-1))
        end do
        up_massdetro(i,ktop(i)) = zuo(i,ktop(i))
        up_massentro(i,ktop(i)) = 0.0_rkx
        do k = ktop(i)+1,ktf
          cd(i,k) = 0.0_rkx
          entr_rate_2d(i,k) = 0.0_rkx
          up_massentro(i,k) = 0.0_rkx
          up_massdetro(i,k) = 0.0_rkx
        end do
        do k = 2,ktf-1
          up_massentr(i,k-1) = up_massentro(i,k-1)
          up_massdetr(i,k-1) = up_massdetro(i,k-1)
        end do
        ! Dan: draft
        !  deep = 1
        !  shallow = 2
        !  mid = 3
        if ( present(up_massentru) .and. present(up_massdetru) .and. draft == &
            1 ) then
          !turn=maxloc(zuo(i,:),1)
          !do k=2,turn
          ! up_massentru(i,k-1)=up_massentro(i,k-1)+.1*lambau(i)*up_massentro(i,
          ! k-1)
          ! up_massdetru(i,k-1)=up_massdetro(i,k-1)+.1*lambau(i)*up_massentro(i,
          ! k-1)
          !enddo
          !do k=turn+1,ktf-1
          do k = 2,ktf-1
            up_massentru(i,k-1) = up_massentro(i,k-1)+lambau(i) &
                *up_massdetro(i,k-1)
            up_massdetru(i,k-1) = up_massdetro(i,k-1)+lambau(i) &
                *up_massdetro(i,k-1)
          end do
        else if ( present(up_massentru) .and. present(up_massdetru) .and. &
            draft == 2 ) then
          do k = 2,ktf-1
            up_massentru(i,k-1) = up_massentro(i,k-1)+lambau(i) &
                *up_massdetro(i,k-1)
            up_massdetru(i,k-1) = up_massdetro(i,k-1)+lambau(i) &
                *up_massdetro(i,k-1)
          end do
        else if ( present(up_massentru) .and. present(up_massdetru) .and. &
            draft == 3 ) then
          lambau(i) = 0.0_rkx
          do k = 2,ktf-1
            up_massentru(i,k-1) = up_massentro(i,k-1)+lambau(i) &
                *up_massdetro(i,k-1)
            up_massdetru(i,k-1) = up_massdetro(i,k-1)+lambau(i) &
                *up_massdetro(i,k-1)
          end do
        end if

        trash = 0.0_rkx
        trash2 = 0.0_rkx
        do k = k22(i)+1,ktop(i)
          trash2 = trash2+entr_rate_2d(i,k)
        end do
        do k = k22(i)+1,kbcon(i)
          trash = trash+entr_rate_2d(i,k)
        end do

      end if
    end do
  end subroutine get_lateral_massflux
  !---meltglac-------------------------------------------------

  ! Calculates the partition between cloud water and cloud ice.
  subroutine get_partition_liq_ice(ierr,tn,po_cup,p_liq_ice,melting_layer,itf, &
                                   ktf,its,ite,kts,kte,cumulus)
    implicit none
    character(len=*), intent(in) :: cumulus
    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: tn, po_cup
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: p_liq_ice
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: melting_layer
    integer(ik4), dimension(its:ite), intent(in) :: ierr
    integer(ik4) :: i, k
    real(rkx) :: dp
    real(rkx), dimension(its:ite) :: norm
    real(rkx), parameter :: t1 = 276.16_rkx

    ! hli initialize at the very beginning
    p_liq_ice(:,:) = 1.0_rkx
    melting_layer(:,:) = 0.0_rkx
    ! -- get function of t for partition of total condensate into liq and ice
    ! phases.
    if ( melt_glac .and. cumulus == 'deep' ) then
      do i = its,itf
        if ( ierr(i) == 0 ) then
          do k = kts,ktf

            if ( tn(i,k) <= t_ice ) then

              p_liq_ice(i,k) = 0.0_rkx
            else if ( tn(i,k) > t_ice .and. tn(i,k) < tzero ) then

              p_liq_ice(i,k) = ((tn(i,k)-t_ice)/(tzero-t_ice))**2
            else
              p_liq_ice(i,k) = 1.0_rkx
            end if

            !melting_layer(i,k) = p_liq_ice(i,k) * (1.-p_liq_ice(i,k))
          end do
        end if
      end do
      ! -- define the melting layer (the layer will be between t_0+1 < temp <
      ! t_1
      do i = its,itf
        if ( ierr(i) == 0 ) then
          do k = kts,ktf
            if ( tn(i,k) <= tzero+1 ) then
              melting_layer(i,k) = 0.0_rkx

            else if ( tn(i,k) > tzero+1 .and. tn(i,k) < t1 ) then
              melting_layer(i,k) = ((tn(i,k)-tzero+1)/(t1-tzero+1))**2

            else
              melting_layer(i,k) = 1.0_rkx
            end if
            melting_layer(i,k) = melting_layer(i,k)*(1-melting_layer(i,k))
          end do
        end if
      end do
      !-normalize vertical integral of melting_layer to 1
      norm(:) = 0.0_rkx
      !do k=kts,ktf
      do i = its,itf
        if ( ierr(i) == 0 ) then
          do k = kts,ktf-1
            dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
            norm(i) = norm(i) + melting_layer(i,k)*dp/egrav
          end do
        end if
      end do
      ! -- no level in the melting layer, but warmer ones below: melt in the
      ! uppermost of them. The heat is taken from the levels above kts only.
      do i = its,itf
        if ( ierr(i) == 0 .and. norm(i) < 1.0e-3_rkx ) then
          do k = ktf-1,kts+1,-1
            if ( tn(i,k) >= t1 ) then
              melting_layer(i,:) = 0.0_rkx
              melting_layer(i,k) = 1.0_rkx
              norm(i) = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))/egrav
              exit
            end if
          end do
        end if
      end do
      do i = its,itf
        if ( ierr(i) == 0 ) then
          melting_layer(i,:) = melting_layer(i,:)/(norm(i)+1.0e-6_rkx) &
              *(100*(po_cup(i,kts)-po_cup(i,ktf))/egrav)
        end if
      end do
      !--check
      ! norm(:) = 0.0_rkx
      ! do k = kts, ktf-1
      !   do i = its, itf
      !     dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
      !     norm(i) = norm(i) + melting_layer(i,k)*dp*regrav / &
      !        (100.0_rkx*(po_cup(i,kts)-po_cup(i,ktf))*regrav)
      !   end do
      ! end do
    else
      p_liq_ice(:,:) = 1.0_rkx
      melting_layer(:,:) = 0.0_rkx
    end if
  end  subroutine get_partition_liq_ice

  ! ---------------------------------------------------------------------------

  ! Calculates the melting profile.
  subroutine get_melting_profile(ierr,tn_cup,po_cup,p_liq_ice,melting_layer, &
                                 qrco,pwo,edto,pwdo,melting,itf,ktf,its,ite, &
                                 kts,kte,cumulus,pfrz)
    implicit none
    character(len=*), intent(in) :: cumulus
    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    integer(ik4), dimension(its:ite), intent(in) :: ierr
    real(rkx), dimension(its:ite), intent(in) :: edto
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: tn_cup, po_cup, qrco
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: pwo, pwdo, p_liq_ice
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: melting_layer
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: melting
    ! Frozen fraction of the precipitation left after the melting
    real(rkx), dimension(its:ite), intent(out) :: pfrz
    integer(ik4) :: i, k
    real(rkx) :: dp, total_pwo, total_melt
    real(rkx), dimension(its:ite) :: norm, total_pwo_solid_phase
    real(rkx), dimension(its:ite,kts:kte) :: pwo_solid_phase, pwo_eff

    if ( melt_glac .and. cumulus == 'deep' ) then
      ! -- set melting mixing ratio to zero for columns that do not have deep
      ! convection
      do i = its,itf
        if ( ierr(i) > 0 ) melting(i,:) = 0.0_rkx
      end do

      !-- now, get it for columns where deep convection is activated
      total_pwo_solid_phase(:) = 0.0_rkx

      !do k=kts,ktf
      do k = kts,ktf-1
        do i = its,itf
          if ( ierr(i) /= 0 ) cycle
          dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))

          !-- effective precip (after evaporation by downdraft)
          pwo_eff(i,k) = 0.5_rkx*(pwo(i,k)+pwo(i,k+1) + edto(i) &
              *(pwdo(i,k)+pwdo(i,k+1)))

          !-- precipitation at solid phase(ice/snow)
          pwo_solid_phase(i,k) = (1.0_rkx-p_liq_ice(i,k))*pwo_eff(i,k)

          !-- integrated precip at solid phase(ice/snow)
          total_pwo_solid_phase(i) = total_pwo_solid_phase(i) &
              +pwo_solid_phase(i,k)*dp/egrav
        end do
      end do

      do k = kts,ktf
        do i = its,itf
          if ( ierr(i) /= 0 ) cycle
          !-- melting profile (kg/kg)
          melting(i,k) = melting_layer(i,k)*(total_pwo_solid_phase(i)/(100 &
              *(po_cup(i,kts)-po_cup(i,ktf))/egrav))
        end do
      end do

      !-- the solid precipitation not melted reaches the ground frozen
      do i = its,itf
        pfrz(i) = 0.0_rkx
        if ( ierr(i) /= 0 ) cycle
        total_pwo = 0.0_rkx
        total_melt = 0.0_rkx
        do k = kts,ktf-1
          dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
          total_pwo = total_pwo + pwo_eff(i,k)*dp/egrav
          total_melt = total_melt + melting(i,k)*dp/egrav
        end do
        if ( total_pwo > 0.0_rkx ) then
          pfrz(i) = max(total_pwo_solid_phase(i)-total_melt,0.0_rkx)/total_pwo
          pfrz(i) = min(pfrz(i),1.0_rkx)
        end if
      end do

      !-- check conservation of total solid phase precip
      !       norm(:)=0.
      !        do k=kts,ktf-1
      !          do i=its,itf
      !             dp = 100.*(po_cup(i,k)-po_cup(i,k+1))
      !             norm(i) = norm(i) + melting(i,k)*dp/g
      !          enddo
      !        enddo
      !--
    else
      !-- no melting allowed in this run
      melting(:,:) = 0.0_rkx
      pfrz(:) = 0.0_rkx
    end if
  end  subroutine get_melting_profile
  !---meltglac-------------------------------------------------
  !-----srf-08aug2017-----begin
  ! Calculates the cloud top height.
  subroutine get_cloud_top(name,ktop,ierr,p_cup,entr_rate_2d,hkbo,heo, &
                           heso_cup,z_cup,kstabi,k22,kbcon,its,ite,itf,kts, &
                           kte,ktf,zuo,kpbl,klcl,hcot)
    implicit none
    ! find_ktop_option: 0=original, 1=new
    integer(ik4), intent(in) :: its, ite, itf, kts, kte, ktf
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: entr_rate_2d, zuo
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: p_cup, heo, heso_cup
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: z_cup
    real(rkx), dimension(its:ite), intent(in) :: hkbo
    integer(ik4), dimension(its:ite), intent(in) :: kstabi, k22, kbcon, kpbl
    integer(ik4), dimension(its:ite), intent(in) :: klcl
    integer(ik4), dimension(its:ite), intent(inout) :: ierr, ktop
    real(rkx), dimension(its:ite,kts:kte) :: hcot
    character(len=*), intent(in) :: name
    real(rkx) :: dz, dh, dbythresh
    real(rkx), dimension(kts:kte) :: dby
    integer(ik4) :: i, k, ipr, kdefi, kstart, kbegzu, kfinalzu
    integer(ik4), dimension(its:ite) :: start_level
    integer(ik4), parameter :: find_ktop_option = 1

    ! 0.95 ! the range of this parameter is 0-1, higher => lower
    dbythresh = 0.8_rkx
    ! overshoting (cheque aa0 calculation)
    ! rainfall is too sensible this parameter
    ! for now, keep =1.
    if ( name == 'shallow' .or. name == 'mid' ) then
      dbythresh = 1.0_rkx
    end if
    do i = its,itf
      kfinalzu = ktf-2
      ktop(i) = kfinalzu
      if ( ierr(i) == 0 ) then
        dby(kts:kte) = 0.0_rkx

        start_level(i) = kbcon(i)
        !-- hcot below kbcon
        hcot(i,kts:start_level(i)) = hkbo(i)

        dz = z_cup(i,start_level(i))-z_cup(i,start_level(i)-1)
        dby(start_level(i)) = (hcot(i,start_level(i)) &
            -heso_cup(i,start_level(i))) &
            *dz

        do k = start_level(i)+1,ktf-2
          dz = z_cup(i,k)-z_cup(i,k-1)

          hcot(i,k) = ((1.0_rkx-0.5_rkx*entr_rate_2d(i,k-1)*dz)*hcot(i,k-1) &
                             +entr_rate_2d(i,k-1)*dz *heo(i,k-1))/ &
                      (1.0_rkx+0.5_rkx*entr_rate_2d(i,k-1)*dz)
          dby(k) = dby(k-1)+(hcot(i,k)-heso_cup(i,k))*dz
        end do
        if ( find_ktop_option == 0 ) then
          do k = maxloc(dby(:),1),ktf-2
            if ( dby(k) < dbythresh*maxval(dby) ) then
              kfinalzu = k - 1
              ktop(i) = kfinalzu
              exit
            end if
          end do
        else
          do k = start_level(i)+1,ktf-2
            if ( hcot(i,k) < heso_cup(i,k) ) then
              kfinalzu = k - 1
              ktop(i) = kfinalzu
              exit
            end if
          end do
        end if
        if ( kfinalzu <= kbcon(i)+1 ) ierr(i) = 41
      end if
    end do
  end subroutine get_cloud_top
  subroutine dellas_nosub(itf,ktf,its,ite,kts,kte,ierr,po_cup,tracer_env, &
                          tracer_cup,tracer_down,tracer_up,up_massentro, &
                          up_massdetro,dd_massentro,dd_massdetro,edto,zuo,zdo, &
                          k22,jmin,ktop,dellac)
    implicit none
    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte
    integer(ik4), dimension(its:ite), intent(in) :: ierr, k22, ktop, jmin
    real(rkx), dimension(:,:), intent(in) :: tracer_env, tracer_cup, tracer_down
    real(rkx), dimension(:,:), intent(in) :: tracer_up
    real(rkx), dimension(:,:), intent(inout) :: dellac
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: po_cup, zuo, zdo
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: up_massentro
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: up_massdetro
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: dd_massentro
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: dd_massdetro
    real(rkx), dimension(its:ite), intent(in) :: edto
    integer(ik4) :: i, k
    real(rkx) :: dp, entupk, detup, detdo, entup, entdo, entdoj

    dellac(:,:) = 0.0_rkx
    !
    ! no subsidence in dellas
    do i = its,itf
      if ( ierr(i) /= 0 ) cycle
      dp = 100.0_rkx*(po_cup(i,1)-po_cup(i,2))
      dellac(i,1) = dellac(i,1)+(edto(i)*zdo(i,2)*tracer_down(i,2))*egrav/dp
      if ( k22(i) == 2 ) then
        entupk = zuo(i,2)
        dellac(i,1) = dellac(i,1)-entupk*tracer_cup(i,2)*egrav/dp
      end if
      do k = kts+1,ktop(i)-1
        detup = 0.0_rkx
        detdo = 0.0_rkx
        entup = 0.0_rkx
        entdo = 0.0_rkx
        entdoj = 0.0_rkx
        dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
        !  entrainment/detrainment for updraft
        entdo = edto(i)*dd_massentro(i,k)*tracer_env(i,k)
        detdo = edto(i)*dd_massdetro(i,k)*0.5_rkx &
            *(tracer_down(i,k+1)+tracer_down(i,k))
        entup = up_massentro(i,k)*tracer_env(i,k)
        detup = up_massdetro(i,k)*0.5_rkx *(tracer_up(i,k+1)+tracer_up(i,k))
        !  special levels
        if ( k == k22(i)-1 ) then
          entup = zuo(i,k+1)*tracer_cup(i,k+1)
          detup = 0.0_rkx
        end if
        if ( k == jmin(i) ) entdoj = edto(i)*zdo(i,k)*tracer_cup(i,k)
        ! mass budget
        dellac(i,k) = dellac(i,k) + (detup+detdo-entdo-entup -entdoj)*egrav/dp
      end do
      dp = 100.0_rkx*(po_cup(i,ktop(i))-po_cup(i,ktop(i)+1))
      dellac(i,ktop(i)) = zuo(i,ktop(i))*tracer_up(i,ktop(i))*egrav/dp
    end do ! i
  end subroutine dellas_nosub

  ! ----------------------------------------------------------------------------



  ! \defgroup cu_gfl_sh_group Grell-Freitas-Li Shallow Convection Module
  !! This module contains Grell-Freitas-Li shallow convection scheme.
  ! \ingroup cu_gfl_group
  ! @{
  ! GF shallow convection as described in Grell and
  !! Freitas (2014) \cite grell_and_freitas_2014. input variables are:
  !!\param    us               x wind updated by physics
  !!\param    vs               y wind updated by physics
  !!\param    zo               height at model levels
  !! \param t,tn temperature without and with forcing at model levels
  !! \param q,qo mixing ratio without and with forcing at model levels
  !!\param    po               pressure at model levels (mb)
  !!\param    psur             surface pressure (mb)
  !!\param    z1               surface height
  !!\param    dhdt             forcing for boundary layer equilibrium
  !!\param    hfx,qfx          in w/m2 (positive, if upward from sfc)
  !!\param    kpbl             level of boundaty layer height
  !!\param    rho              moist air density
  !!\param    xland            land mask (1. for land)
  !!\param    ichoice          which closure to choose
  !!\n                         1: old g
  !!\n                         2: zws
  !!\n                         3: dhdt
  !!\n                         0: average
  !!\param    dtime            physics time step
  !!\param    zuo               normalized mass flux profile
  !!\param    xmb_out           base mass flux
  !!\param    kbcon             convective cloud base
  !!\param    ktop              cloud top
  !!\param    k22               level of updraft originating air
  !!\param    ierr              error flag
  !!\param    ierrc             error description
  !!\param    outt               temperature tendency (k/s)
  !!\param    outq               mixing ratio tendency (kg/kg/s)
  !!\param    outqc              cloud water/ice tendency (kg/kg/s)
  !!\param    outu               x wind tendency
  !!\param    outv               y wind tendency
  !!\param    pre                precip rate (mm/s)
  !! \param cupclw incloud mixing ratio of cloudwater/ice (for radiation)
  !! this needs heavy tuning factors, since cloud fraction is
  !!                             not included (kg/kg)
  !!\param    cnvwt              required for gfs physics
  !!\param    itf,ktf,its,ite, kts,kte are dimensions
  !!\param    ipr               horizontal index of printed column
  ! \section gen_cu_gfl_sh_run Grell-Freitas Shallow Convection General
  ! Algorithm
  ! input variables, must be supplied
  ! output tendencies
  ! kts, kte, ipr: dimesnional variables
  subroutine cu_gfl_sh_run(us,vs,zo,t,q,z1,tn,qo,po,psur,dhdt,kpbl,rho,hfx, &
                           qfx,xland,ichoice,dtime,dx,frhs,zuo,xmb_out, &
                           kbcon,ktop,k22,ierr,ierrc,outt,outq,outqc,outu, &
                           outv,cnvwt,pre,cupclw,itf,ktf,its,ite,kts,kte,ipr)
    !
    ! this module needs some subroutines from gf_deep
    !
    implicit none
    integer(ik4), intent(in) :: itf, ktf, its, ite, kts, kte, ipr, ichoice
    logical :: make_calc_for_xk = .true.
    !
    !
    !
    ! outtem = output temp tendency (per s)
    ! outq   = output q tendency (per s)
    ! outqc  = output qc tendency (per s)
    ! pre    = output precip
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: cnvwt, outt, outq
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: outqc, cupclw, zuo
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: outu, outv
    real(rkx), dimension(its:ite), intent(out) :: xmb_out
    integer(ik4), dimension(its:ite), intent(inout) :: ierr
    integer(ik4), dimension(its:ite), intent(out) :: kbcon, ktop, k22
    integer(ik4), dimension(its:ite), intent(in) :: kpbl
    !
    ! basic environmental input includes a flag (ierr) to turn off
    ! convection for this call only and at that particular gridpoint
    !
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: t, po, tn, dhdt, rho
    real(rkx), dimension(its:ite,kts:kte), intent(in) :: us, vs
    real(rkx), dimension(its:ite,kts:kte), intent(inout) :: q, qo
    real(rkx), dimension(its:ite), intent(in) :: xland, dx, z1, psur, hfx, qfx

    real(rkx), intent(in) :: dtime
    real(rkx), dimension(its:ite), intent(inout) :: frhs
    !
    !***************** the following are your basic environmental
    !                  variables. they carry a "_cup" if they are
    !                  on model cloud levels (staggered). they carry
    !                  an "o"-ending (z becomes zo), if they are the forced
    !                  variables.
    !
    ! z           = heights of model levels
    ! q           = environmental mixing ratio
    ! qes         = environmental saturation mixing ratio
    ! t           = environmental temp
    ! p           = environmental pressure
    ! he          = environmental moist static energy
    ! hes         = environmental saturation moist static energy
    ! z_cup       = heights of model cloud levels
    ! q_cup       = environmental q on model cloud levels
    ! qes_cup     = saturation q on model cloud levels
    ! t_cup       = temperature (kelvin) on model cloud levels
    ! p_cup       = environmental pressure
    ! he_cup = moist static energy on model cloud levels
    ! hes_cup = saturation moist static energy on model cloud levels
    ! gamma_cup = gamma on model cloud levels
    ! dby = buoancy term
    ! entr = entrainment rate
    ! bu = buoancy term
    ! gamma_cup = gamma on model cloud levels
    ! qrch = saturation q in cloud
    ! pwev = total normalized integrated evaoprate (i2)
    ! z1 = terrain elevation
    ! psur        = surface pressure
    ! zu      = updraft normalized mass flux
    ! kbcon       = lfc of parcel from k22
    ! k22         = updraft originating level
    ! ichoice       = flag if only want one closure (usually set to zero!)
    ! dby = buoancy term
    ! ktop = cloud top (output)
    ! xmb    = total base mass flux
    ! hc = cloud moist static energy
    ! hkb = moist static energy at originating level

    ! cd  = detrainment function for updraft
    ! dellat = change of temperature per unit mass flux of cloud ensemble
    ! dellaq = change of q per unit mass flux of cloud ensemble
    ! dellaqc = change of qc per unit mass flux of cloud ensemble
    real(rkx), dimension(its:ite,kts:kte) :: entr_rate_2d, he, hes, qes, z, heo
    real(rkx), dimension(its:ite,kts:kte) :: heso, qeso, zo, xhe, xhes, xqes, xz
    real(rkx), dimension(its:ite,kts:kte) :: xt, xq, qes_cup, q_cup, he_cup
    real(rkx), dimension(its:ite,kts:kte) :: hes_cup, z_cup, p_cup, gamma_cup
    real(rkx), dimension(its:ite,kts:kte) :: t_cup, qeso_cup, qo_cup, heo_cup
    real(rkx), dimension(its:ite,kts:kte) :: heso_cup, zo_cup, po_cup
    real(rkx), dimension(its:ite,kts:kte) :: gammao_cup, tn_cup, xqes_cup
    real(rkx), dimension(its:ite,kts:kte) :: xq_cup, xhe_cup, xhes_cup, xz_cup
    real(rkx), dimension(its:ite,kts:kte) :: xt_cup, dby, hc, zu, dbyo, qco, pwo
    real(rkx), dimension(its:ite,kts:kte) :: hco, qrco, dbyt, xdby, xhc, xzu, cd
    real(rkx), dimension(its:ite,kts:kte) :: dellah, dellaq, dellat, dellaqc, uc
    real(rkx), dimension(its:ite,kts:kte) :: vc, dellu, dellv, u_cup, v_cup


    ! aa0 cloud work function for downdraft
    ! aa0     = cloud work function without forcing effects
    ! aa1     = cloud work function with forcing effects
    ! xaa0    = cloud work function with cloud effects (ensemble dependent)

    real(rkx), dimension(its:ite) :: zws, ztexec, zqexec, pre, aa1, aa0, xaa0
    real(rkx), dimension(its:ite) :: hkb, flux_tun, hkbo, xhkb, rand_vmas
    real(rkx), dimension(its:ite) :: xmbmax, xmb, cap_max, entr_rate
    real(rkx), dimension(its:ite) :: cap_max_increment, lambau
    integer(ik4), dimension(its:ite) :: kstabi, xland1, kbmax, ktopx

    integer(ik4) :: kstart, i, k, ki
    real(rkx) :: dz, mbdt, zkbmax, cap_maxs, trash, trash2, frh

    real(rkx) :: buo_flux, pgeoh, dp, entup, detup, totmas

    real(rkx), dimension(3) :: xff_shal
    real(rkx) :: blqe, xkshal, radius, c_up, x_add, qaver, dts, fp, fpi
    character(len=50), dimension(its:ite) :: ierrc
    real(rkx), dimension(its:ite,kts:kte) :: up_massentr, up_massdetr
    real(rkx), dimension(its:ite,kts:kte) :: up_massentro, up_massdetro
    real(rkx), dimension(its:ite,kts:kte) :: up_massentru, up_massdetru, c1d
    real(rkx), dimension(its:ite,kts:kte) :: dtempdz
    integer(ik4), dimension(its:ite,kts:kte) :: k_inv_layers
    integer(ik4), dimension(its:ite) :: start_level, pmin_lev

    real(rkx), parameter :: zero = 0

    start_level(:) = 0
    rand_vmas(:) = 0.0_rkx
    flux_tun(:) = fluxtune
    lambau(:) = 2.0_rkx
    c1d(:,:) = 0.0_rkx

    do i = its,itf
      xland1(i) = int(xland(i)+0.001_rkx) ! 1.
      ktopx(i) = 0
      if ( xland(i) > 1.5_rkx .or. xland(i) < 0.5_rkx ) then
        xland1(i) = 0
        !            ierr(i)=100
      end if
      pre(i) = 0.0_rkx
      xmb_out(i) = 0.0_rkx
      cap_max_increment(i) = 25.0_rkx
      entr_rate(i) = grell_entr_shal
      radius = 0.2_rkx/entr_rate(i)
      frhs(i) = min(1.0_rkx,mathpi*radius*radius/dx(i)/dx(i))

    end do

    do i = its,itf
      ierrc(i) = " "
    end do
    !
    !--- initial entrainment rate (these may be changed later on in the
    !--- program
    !

    !
    ! - Initial detrainmentrates
    !
    do k = kts,ktf
      do i = its,itf
        up_massentro(i,k) = 0.0_rkx
        up_massdetro(i,k) = 0.0_rkx
        up_massentru(i,k) = 0.0_rkx
        up_massdetru(i,k) = 0.0_rkx
        z(i,k) = zo(i,k)
        xz(i,k) = zo(i,k)
        qrco(i,k) = 0.0_rkx
        pwo(i,k) = 0.0_rkx
        cd(i,k) = 0.75_rkx*entr_rate(i)
        dellaqc(i,k) = 0.0_rkx
        cupclw(i,k) = 0.0_rkx
      end do
    end do
    !
    ! --- max/min allowed value for epsilon (ratio downdraft base mass
    ! flux/updraft
    !
    !--- minimum depth (m), clouds must have
    !
    !
    !--- maximum depth (mb) of capping
    !--- inversion (larger cap = no convection)
    !
    cap_maxs = 175.0_rkx
    do i = its,itf
      kbmax(i) = 1
      aa0(i) = 0.0_rkx
      aa1(i) = 0.0_rkx
    end do
    do i = its,itf
      cap_max(i) = cap_maxs
      ztexec(i) = 0.0_rkx
      zqexec(i) = 0.0_rkx
      zws(i) = 0.0_rkx
    end do
    do i = its,itf
      !- buoyancy flux (h+le)
      buo_flux = (hfx(i)/cpd+ep1*t(i,1)*qfx(i)/wlhv)/rho(i,1)
      pgeoh = zo(i,2)*egrav
      !-convective-scale velocity w*
      zws(i) = max(0.0_rkx,flux_tun(i)*0.41_rkx*buo_flux*zo(i,2)*egrav /t(i,1))
      if ( zws(i) > tiny(pgeoh) ) then
        !-convective-scale velocity w*
        zws(i) = 1.2_rkx*zws(i)**0.3333_rkx
        !- temperature excess
        ztexec(i) = max(flux_tun(i)*hfx(i)/(rho(i,1)*zws(i)*cpd),0.0_rkx)
        !- moisture  excess
        zqexec(i) = max(flux_tun(i)*qfx(i)/wlhv/(rho(i,1)*zws(i)),0.0_rkx)
      end if
      ! - Calculate zws for shallow convection closure (grant 2001)
      !- height of the pbl
      zws(i) = max(0.0_rkx,flux_tun(i)*0.41_rkx*buo_flux*zo(i,kpbl(i))*egrav &
          /t(i,kpbl(i)))
      zws(i) = 1.2_rkx*zws(i)**0.3333_rkx
      zws(i) = zws(i)*rho(i,kpbl(i)) !check if zrho is correct

    end do
    !
    ! - Determin max height(m) above ground where updraft air can originate
    !
    zkbmax = 3000.0_rkx
    !
    ! - Call cup_env() to calculate moist static energy, heights, qes
    !
    call cup_env(z,qes,he,hes,t,q,po,z1,psur,ierr,-1,itf,ktf,its,ite, &
                 kts,kte)
    call cup_env(zo,qeso,heo,heso,tn,qo,po,z1,psur,ierr,-1,itf,ktf,its, &
                 ite,kts,kte)

    !
    ! - Call cup_env_clev() to calculate environmental values on cloud levels
    !
    call cup_env_clev(t,qes,q,he,hes,z,po,qes_cup,q_cup,he_cup,hes_cup,z_cup, &
                      p_cup,gamma_cup,t_cup,psur,ierr,z1,itf,ktf,its,ite,kts, &
                      kte)
    call cup_env_clev(tn,qeso,qo,heo,heso,zo,po,qeso_cup,qo_cup,heo_cup, &
                      heso_cup,zo_cup,po_cup,gammao_cup,tn_cup,psur,ierr,z1, &
                      itf,ktf,its,ite,kts,kte)

    do i = its,itf
      if ( ierr(i) == 0 ) then
        u_cup(i,kts) = us(i,kts)
        v_cup(i,kts) = vs(i,kts)
        do k = kts+1,ktf
          u_cup(i,k) = 0.5_rkx*(us(i,k-1)+us(i,k))
          v_cup(i,k) = 0.5_rkx*(vs(i,k-1)+vs(i,k))
        end do
      end if
    end do

    do i = its,itf
      if ( ierr(i) == 0 ) then
        !
        do k = kts,ktf
          if ( zo_cup(i,k) > zkbmax+z1(i) ) then
            kbmax(i) = k
            exit
          end if
        end do
        !
        kbmax(i) = min(kbmax(i),ktf/2)
      end if
    end do

    !
    !
    !
    ! - Determine level with highest moist static energy content (\p k22)
    !
    do i = its,itf
      if ( kpbl(i) > 3 ) cap_max(i) = po_cup(i,kpbl(i))
      if ( ierr(i) == 0 ) then
        k22(i) = maxloc(heo_cup(i,2:kbmax(i)),1)
        k22(i) = max(2,k22(i))
        if ( k22(i) > kbmax(i) ) then
          ierr(i) = 2
#ifndef _OPENACC
          ierrc(i) = "could not find k22"
#endif
          ktop(i) = 0
          k22(i) = 0
          kbcon(i) = 0
        end if
      end if
    end do
    !
    ! - Call get_cloud_bc() and cup_kbcon() to determine the level of
    !! convective cloud base (\p kbcon)
    !
    do i = its,itf
      if ( ierr(i) == 0 ) then
        x_add = wlhv*zqexec(i)+cpd*ztexec(i)
        call get_cloud_bc(kte,he_cup(i,1:kte),hkb(i),k22(i),x_add)
        call get_cloud_bc(kte,heo_cup(i,1:kte),hkbo(i),k22(i),x_add)
      end if ! ierr
    end do

    !joe-georg and saulo's new idea:

    do i = its,itf
      do k = kts,ktf
        dbyo(i,k) = 0.0_rkx !hkbo(i)-heso_cup(i,k)
      end do
    end do


    call cup_kbcon(ierrc,cap_max_increment,5,k22,kbcon,heo_cup,heso_cup,hkbo, &
                   ierr,kbmax,po_cup,cap_max,ztexec,zqexec,0,itf,ktf,its,ite, &
                   kts,kte,z_cup,entr_rate,heo,0)

    ! > - Call cup_minimi() and get_inversion_layers() to get inversion layers
    ! for
    ! cloud tops
    call cup_minimi(heso_cup,kbcon,kbmax,kstabi,ierr,itf,ktf,its,ite,kts,kte)
    !
    call get_inversion_layers(ierr,p_cup,t_cup,z_cup,q_cup,qes_cup, &
                              k_inv_layers,kbcon,kstabi,dtempdz,itf,ktf,its, &
                              ite,kts,kte)
    !
    !
    do i = its,itf
      entr_rate_2d(i,:) = entr_rate(i)
      if ( ierr(i) == 0 ) then
        start_level(i) = k22(i)
        x_add = wlhv*zqexec(i)+cpd*ztexec(i)
        call get_cloud_bc(kte,he_cup(i,1:kte),hkb(i),k22(i),x_add)
        if ( kbcon(i) > ktf-4 ) then
          ierr(i) = 231
        end if
        do k = kts,ktf
          frh = 2.0_rkx*min(qo_cup(i,k)/qeso_cup(i,k),1.0_rkx)
          entr_rate_2d(i,k) = entr_rate(i) !*(2.3-frh)
          cd(i,k) = 0.75_rkx*entr_rate_2d(i,k)
        end do
        !
        ! first estimate for shallow convection
        !
        ktop(i) = 1
        kstart = kpbl(i)
        if ( kpbl(i) < 5 ) kstart = kbcon(i)
        !            if(k_inv_layers(i,1).gt.0)then
        !!               ktop(i)=min(k_inv_layers(i,1),k_inv_layers(i,2))
        if ( k_inv_layers(i,1) > 0 .and. &
            (po_cup(i,kstart)-po_cup(i,k_inv_layers(i,1))) < 200.0_rkx ) then
          ktop(i) = k_inv_layers(i,1)
        else
          do k = kbcon(i)+1,ktf
            if ( (po_cup(i,kstart)-po_cup(i,k)) > 200.0_rkx ) then
              ktop(i) = k
              exit
            end if
          end do
        end if
      end if
    end do
    ! - Call rates_up_pdf() to get normalized mass flux profile
    call rates_up_pdf(rand_vmas,ipr,'shallow',ktop,ierr,po_cup,entr_rate_2d, &
                      hkbo,heo,heso_cup,zo_cup,xland1,kstabi,k22,kbcon,its, &
                      ite,itf,kts,kte,ktf,zuo,kpbl,ktopx,kbcon,pmin_lev)
    do i = its,itf
      if ( ierr(i) == 0 ) then
        !           do k=maxloc(zuo(i,:),1),1,-1 ! ktop(i)-1,1,-1
        !             if(zuo(i,k).lt.1.e-6)then
        !               k22(i)=k+1
        !               start_level(i)=k22(i)
        !               exit
        !             endif
        !           enddo
        if ( k22(i) > 1 ) then
          do k = 1,k22(i)-1
            zuo(i,k) = 0.0_rkx
            zu(i,k) = 0.0_rkx
            xzu(i,k) = 0.0_rkx
          end do
        end if
        do k = maxloc(zuo(i,:),1),ktop(i)
          if ( zuo(i,k) < 1.0e-6_rkx ) then
            ktop(i) = k-1
            exit
          end if
        end do
        do k = k22(i),ktop(i)
          xzu(i,k) = zuo(i,k)
          zu(i,k) = zuo(i,k)
        end do
        do k = ktop(i)+1,ktf
          zuo(i,k) = 0.0_rkx
          zu(i,k) = 0.0_rkx
          xzu(i,k) = 0.0_rkx
        end do
        k22(i) = max(2,k22(i))
      end if
    end do
    !
    ! - Call get_lateral_massflux() to calculate mass entrainment and
    ! detrainment
    !
    call get_lateral_massflux(itf,ktf,its,ite,kts,kte,ierr,ktop,zo_cup,zuo,cd, &
                              entr_rate_2d,up_massentro,up_massdetro, &
                              up_massentr,up_massdetr,2,kbcon,k22, &
                              up_massentru,up_massdetru,lambau)
    do k = kts,ktf
      do i = its,itf
        hc(i,k) = 0.0_rkx
        qco(i,k) = 0.0_rkx
        qrco(i,k) = 0.0_rkx
        dby(i,k) = 0.0_rkx
        hco(i,k) = 0.0_rkx
        dbyo(i,k) = 0.0_rkx
      end do
    end do
    do i = its,itf
      if ( ierr(i) /= 0 ) cycle
      do k = 1,start_level(i)
        uc(i,k) = u_cup(i,k)
        vc(i,k) = v_cup(i,k)
      end do
      do k = 1,start_level(i)-1
        hc(i,k) = he_cup(i,k)
        hco(i,k) = heo_cup(i,k)
      end do
      k = start_level(i)
      hc(i,k) = hkb(i)
      hco(i,k) = hkbo(i)
    end do
    !
    !

    do i = its,itf
      dbyt(i,:) = 0.0_rkx
      if ( ierr(i) /= 0 ) cycle
      do k = start_level(i)+1,ktop(i)
        hc(i,k) = (hc(i,k-1)*zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1)*hc(i,k-1)+ &
                       up_massentr(i,k-1)*he(i,k-1))   / &
                       (zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
                           +up_massentr(i,k-1))
        uc(i,k) = (uc(i,k-1)*zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1)*uc(i,k-1)+ &
                                        up_massentr(i,k-1)*us(i,k-1)) / &
                         (zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
                             +up_massentr(i,k-1))
        vc(i,k) = (vc(i,k-1)*zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1)*vc(i,k-1)+ &
                                        up_massentr(i,k-1)*vs(i,k-1))/ &
                       (zu(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
                           +up_massentr(i,k-1))
        dby(i,k) = max(0.0_rkx,hc(i,k)-hes_cup(i,k))
        hco(i,k) = (hco(i,k-1)*zuo(i,k-1)-0.5_rkx*up_massdetro(i,k-1) &
            *hco(i,k-1)+ &
                       up_massentro(i,k-1)*heo(i,k-1))   / &
                       (zuo(i,k-1)-0.5_rkx*up_massdetro(i,k-1) &
                           +up_massentro(i,k-1))
        dbyo(i,k) = hco(i,k)-heso_cup(i,k)
        dz = zo_cup(i,k+1)-zo_cup(i,k)
        if ( k >= kbcon(i) ) dbyt(i,k) = dbyt(i,k-1)+dbyo(i,k)*dz
      end do
      ki = maxloc(dbyt(i,:),1)
      if ( ktop(i) > ki+1 ) then
        ktop(i) = ki+1
        zuo(i,ktop(i)+1:ktf) = 0.0_rkx
        zu(i,ktop(i)+1:ktf) = 0.0_rkx
        cd(i,ktop(i)+1:ktf) = 0.0_rkx
        up_massdetro(i,ktop(i)) = zuo(i,ktop(i))
        !         up_massentro(i,ktop(i))=0.
        up_massentro(i,ktop(i):ktf) = 0.0_rkx
        up_massdetro(i,ktop(i)+1:ktf) = 0.0_rkx
        entr_rate_2d(i,ktop(i)+1:ktf) = 0.0_rkx

        !         ierr(i)=423
      end if

      if ( ktop(i) < kbcon(i)+1 ) then
        ierr(i) = 5
#ifndef _OPENACC
        ierrc(i) = 'ktop is less than kbcon+1'
#endif
        cycle
      end if
      if ( ktop(i) > ktf-2 ) then
        ierr(i) = 5
#ifndef _OPENACC
        ierrc(i) = "ktop is larger than ktf-2"
#endif
        cycle
      end if
      !
      call get_cloud_bc(kte,qo_cup(i,1:kte),qaver,k22(i),zero)
      qaver = qaver + zqexec(i)
      do k = 1,start_level(i)-1
        qco(i,k) = qo_cup(i,k)
      end do
      k = start_level(i)
      qco(i,k) = qaver
      !
      do k = start_level(i)+1,ktop(i)
        trash = qeso_cup(i,k)+(1.0_rkx/wlhv)*(gammao_cup(i,k) &
              /(1.0_rkx+gammao_cup(i,k)))*dbyo(i,k)
        !- total water liq+vapour
        trash2 = qco(i,k-1) ! +qrco(i,k-1)
        qco(i,k) = (trash2* (zuo(i,k-1)-0.5_rkx*up_massdetr(i,k-1)) + &
                     up_massentr(i,k-1)*qo(i,k-1))   / &
                     (zuo(i,k-1)-0.5_rkx*up_massdetr(i,k-1) &
                         +up_massentr(i,k-1))

        if ( qco(i,k) >= trash ) then
          dz = z_cup(i,k)-z_cup(i,k-1)
          ! cloud liquid water
          c1d(i,k) = grell_clwdet_shal*up_massdetr(i,k-1)
          qrco(i,k) = (qco(i,k)-trash)/(1.0_rkx+(grell_c0_shal+c1d(i,k))*dz)
          if ( qrco(i,k) < 0.0_rkx ) then ! hli new test 02/12/19
            qrco(i,k) = 0.0_rkx
            c1d(i,k) = 0.0_rkx
          end if
          pwo(i,k) = grell_c0_shal*dz*qrco(i,k)*zuo(i,k)
          ! cloud water vapor
          qco(i,k) = trash+qrco(i,k)

        else
          qrco(i,k) = 0.0_rkx
        end if
        cupclw(i,k) = qrco(i,k)
      end do
      trash = 0.0_rkx
      trash2 = 0.0_rkx
      do k = k22(i)+1,ktop(i)
        dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
        cnvwt(i,k) = zuo(i,k)*cupclw(i,k)*egrav/dp
        trash2 = trash2+entr_rate_2d(i,k)
        qco(i,k) = qco(i,k)-qrco(i,k)
      end do
      do k = k22(i)+1,max(kbcon(i),k22(i)+1)
        trash = trash+entr_rate_2d(i,k)
      end do
      do k = ktop(i)+1,ktf-1
        hc(i,k) = hes_cup(i,k)
        hco(i,k) = heso_cup(i,k)
        qco(i,k) = qeso_cup(i,k)
        uc(i,k) = u_cup(i,k)
        vc(i,k) = v_cup(i,k)
        qrco(i,k) = 0.0_rkx
        dby(i,k) = 0.0_rkx
        dbyo(i,k) = 0.0_rkx
        zu(i,k) = 0.0_rkx
        xzu(i,k) = 0.0_rkx
        zuo(i,k) = 0.0_rkx
      end do
    end do
    !
    !--- calculate workfunctions for updrafts
    !
    if ( make_calc_for_xk ) then
      call cup_up_aa0(aa0,z,zu,dby,gamma_cup,t_cup,kbcon,ktop,ierr,itf,ktf, &
                      its,ite,kts,kte)
      call cup_up_aa0(aa1,zo,zuo,dbyo,gammao_cup,tn_cup,kbcon,ktop,ierr,itf, &
                      ktf,its,ite,kts,kte)
      do i = its,itf
        if ( ierr(i) == 0 ) then
          if ( aa1(i) <= 0.0_rkx ) then
            ierr(i) = 17
#ifndef _OPENACC
            ierrc(i) = "cloud work function zero"
#endif
          end if
        end if
      end do
    end if
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    !
    !--- change per unit mass that a model cloud would modify the environment
    !
    !--- 1. in bottom layer
    !
    do k = kts,kte
      do i = its,itf
        dellah(i,k) = 0.0_rkx
        dellaq(i,k) = 0.0_rkx
        dellaqc(i,k) = 0.0_rkx
        dellu(i,k) = 0.0_rkx
        dellv(i,k) = 0.0_rkx
      end do
    end do
    !
    !----------------------------------------------  cloud level ktop
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - model level ktop-1
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !
    !----------------------------------------------  cloud level k+2
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - model level k+1
    !
    !----------------------------------------------  cloud level k+1
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - model level k
    !
    !----------------------------------------------  cloud level k
    !
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !      .               .                 .
    !
    !----------------------------------------------  cloud level 3
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - model level 2
    !
    !----------------------------------------------  cloud level 2
    !
    !- - - - - - - - - - - - - - - - - - - - - - - - model level 1
    trash2 = 0.0_rkx
    do i = its,itf
      if ( ierr(i) == 0 ) then
        dp = 100.0_rkx*(po_cup(i,1)-po_cup(i,2))
        dellu(i,1) = -zuo(i,2)*(uc(i,2)-u_cup(i,2)) *egrav/dp
        dellv(i,1) = -zuo(i,2)*(vc(i,2)-v_cup(i,2)) *egrav/dp
        dellah(i,1) = -zuo(i,2)*(hco(i,2)-heo_cup(i,2))*egrav/dp

        dellaq(i,1) = -zuo(i,2)*(qco(i,2)-qo_cup(i,2))*egrav/dp

        do k = k22(i),ktop(i)
          ! entrainment/detrainment for updraft
          entup = up_massentro(i,k)
          detup = up_massdetro(i,k)
          totmas = detup-entup+zuo(i,k+1)-zuo(i,k)
#ifndef _OPENACC
          if ( abs(totmas) > 1.0e-6_rkx ) then
            write(0,*)'*********************',i,k,totmas
            write(0,*)k22(i),kbcon(i),ktop(i)
          end if
#endif
          dp = 100.0_rkx*(po_cup(i,k)-po_cup(i,k+1))
          dellah(i,k) = -(zuo(i,k+1)*(hco(i,k+1)-heo_cup(i,k+1))- &
                         zuo(i,k)*(hco(i,k)-heo_cup(i,k)))*egrav/dp

          !-- take out cloud liquid water for detrainment
          dz = zo_cup(i,k+1)-zo_cup(i,k)
          if ( k < ktop(i) .and. c1d(i,k) > 0 ) then
            ! detup*0.5*(qrco(i,k+1)+qrco(i,k)) *g/dp
            dellaqc(i,k) = zuo(i,k)*c1d(i,k)*qrco(i,k)*dz/dp*egrav
          else
            dellaqc(i,k) = detup*0.5_rkx*(qrco(i,k+1)+qrco(i,k)) *egrav/dp
            !             dellaqc(i,k)=   detup*qrco(i,k) *g/dp
          end if

          !-- condensation source term = detrained + flux divergence of
          !-- cloud liquid water (qrco)
          c_up = dellaqc(i,k)+(zuo(i,k+1)* qrco(i,k+1) - &
                                zuo(i,k)* qrco(i,k))*egrav/dp
          !            c_up = dellaqc(i,k)
          !-- water vapor budget (flux divergence of q_up-q_env - condensation
          !term)
          dellaq(i,k) = -(zuo(i,k+1)*(qco(i,k+1)-qo_cup(i,k+1)) - &
                         zuo(i,k)*(qco(i,k)-qo_cup(i,k)))*egrav/dp &
                         - c_up - 0.5_rkx*(pwo(i,k)+pwo(i,k+1))*egrav/dp
          dellu(i,k) = -(zuo(i,k+1)*(uc(i,k+1)-u_cup(i,k+1)) - &
                        zuo(i,k)*(uc(i,k)-u_cup(i,k)))*egrav/dp
          dellv(i,k) = -(zuo(i,k+1)*(vc(i,k+1)-v_cup(i,k+1)) - &
                        zuo(i,k)*(vc(i,k)-v_cup(i,k)))*egrav/dp

        end do
      end if
    end do

    !
    !--- using dellas, calculate changed environmental profiles
    !
    mbdt = 0.5_rkx !3.e-4
    do k = kts,ktf
      do i = its,itf
        dellat(i,k) = 0.0_rkx
        if ( ierr(i) /= 0 ) cycle
        xhe(i,k) = dellah(i,k)*mbdt+heo(i,k)
        xq(i,k) = max(1.0e-16_rkx,(dellaq(i,k)+dellaqc(i,k))*mbdt+qo(i,k))
        dellat(i,k) = (1.0_rkx/cpd)*(dellah(i,k)-wlhv*(dellaq(i,k)))
        xt(i,k) = (-dellaqc(i,k)*wlhv/cpd+dellat(i,k))*mbdt+tn(i,k)
        xt(i,k) = max(190.0_rkx,xt(i,k))

      end do
    end do
    do i = its,itf
      if ( ierr(i) == 0 ) then
        !        xhkb(i)=hkbo(i)+(dellah(i,k22(i)))*mbdt
        xhe(i,ktf) = heo(i,ktf)
        xq(i,ktf) = qo(i,ktf)
        xt(i,ktf) = tn(i,ktf)
      end if
    end do
    !
    !
    if ( make_calc_for_xk ) then
      !
      !--- calculate moist static energy, heights, qes
      !
      call cup_env(xz,xqes,xhe,xhes,xt,xq,po,z1,psur,ierr,-1,itf,ktf, &
                   its,ite,kts,kte)
      !
      !--- environmental values on cloud levels
      !
      call cup_env_clev(xt,xqes,xq,xhe,xhes,xz,po,xqes_cup,xq_cup,xhe_cup, &
                        xhes_cup,xz_cup,po_cup,gamma_cup,xt_cup,psur,ierr,z1, &
                        itf,ktf,its,ite,kts,kte)
      !
      !
      !**************************** static control
      do k = kts,ktf
        do i = its,itf
          xhc(i,k) = 0.0_rkx
          xdby(i,k) = 0.0_rkx
        end do
      end do

      do i = its,itf
        if ( ierr(i) == 0 ) then
          x_add = wlhv*zqexec(i)+cpd*ztexec(i)
          call get_cloud_bc(kte,xhe_cup(i,1:kte),xhkb(i),k22(i),x_add)
          do k = 1,start_level(i)-1
            xhc(i,k) = xhe_cup(i,k)
          end do
          k = start_level(i)
          xhc(i,k) = xhkb(i)
        end if !ierr
      end do
      !
      !
      do i = its,itf
        if ( ierr(i) == 0 ) then
          xzu(i,1:ktf) = zuo(i,1:ktf)
          do k = start_level(i)+1,ktop(i)
            xhc(i,k) = (xhc(i,k-1)*xzu(i,k-1)-0.5_rkx*up_massdetro(i,k-1) &
                *xhc(i,k-1)+ &
                             up_massentro(i,k-1)*xhe(i,k-1))   / &
                             (xzu(i,k-1)-0.5_rkx*up_massdetro(i,k-1) &
                                 +up_massentro(i,k-1))
            xdby(i,k) = xhc(i,k)-xhes_cup(i,k)
          end do
          do k = ktop(i)+1,ktf
            xhc(i,k) = xhes_cup(i,k)
            xdby(i,k) = 0.0_rkx
            xzu(i,k) = 0.0_rkx
          end do
        end if
      end do

      !
      !--- workfunctions for updraft
      !
      call cup_up_aa0(xaa0,xz,xzu,xdby,gamma_cup,xt_cup,kbcon,ktop,ierr,itf, &
                      ktf,its,ite,kts,kte)
      !
    end if
    !
    !
    ! now for shallow forcing
    !
    do i = its,itf
      xmb(i) = 0.0_rkx
      xff_shal(1:3) = 0.0_rkx
      if ( ierr(i) == 0 ) then
        xmbmax(i) = 1.0_rkx
        !         xmbmax(i)=100.*(p(i,kbcon(i))-p(i,kbcon(i)+1))/(g*dtime)
        !
        !-stabilization closure
        xkshal = (xaa0(i)-aa1(i))/mbdt
        if ( xkshal <= 0 .and. xkshal > -0.01_rkx*mbdt ) xkshal = -0.01_rkx*mbdt
        if ( xkshal > 0 .and. xkshal < 1.0e-2_rkx ) xkshal = 1.0e-2_rkx

        xff_shal(1) = max(0.0_rkx,-(aa1(i)-aa0(i))/(xkshal*dtime))
        !
        !- closure from grant (2001)
        xff_shal(2) = 0.03_rkx*zws(i)
        !- boundary layer qe closure
        blqe = 0.0_rkx
        trash = 0.0_rkx
        do k = 1,kbcon(i)
          blqe = blqe+100.0_rkx*dhdt(i,k)*(po_cup(i,k)-po_cup(i,k+1)) /egrav
        end do
        trash = max((hc(i,kbcon(i))-he_cup(i,kbcon(i))),1.0e1_rkx)
        xff_shal(3) = max(0.0_rkx,blqe/trash)
        xff_shal(3) = min(xmbmax(i),xff_shal(3))
        !- average
        xmb(i) = (xff_shal(1)+xff_shal(2)+xff_shal(3))/3.0_rkx
        xmb(i) = min(xmbmax(i),xmb(i))
        if ( ichoice > 0 ) xmb(i) = min(xmbmax(i),xff_shal(ichoice))
        if ( xmb(i) <= 0.0_rkx ) then
          ierr(i) = 21
#ifndef _OPENACC
          ierrc(i) = "21"
#endif
        end if
      end if
      if ( ierr(i) /= 0 ) then
        k22(i) = 0
        kbcon(i) = 0
        ktop(i) = 0
        xmb(i) = 0.0_rkx
        outt(i,:) = 0.0_rkx
        outu(i,:) = 0.0_rkx
        outv(i,:) = 0.0_rkx
        outq(i,:) = 0.0_rkx
        outqc(i,:) = 0.0_rkx
      else if ( ierr(i) == 0 ) then
        xmb_out(i) = xmb(i)
        !
        ! final tendencies
        !
        pre(i) = 0.0_rkx
        do k = 2,ktop(i)
          outt(i,k) = dellat(i,k)*xmb(i)
          outq(i,k) = dellaq(i,k)*xmb(i)
          outqc(i,k) = dellaqc(i,k)*xmb(i)
          pre(i) = pre(i)+pwo(i,k)*xmb(i)
        end do
        outt(i,1) = dellat(i,1)*xmb(i)
        outq(i,1) = dellaq(i,1)*xmb(i)
        outu(i,1) = dellu(i,1)*xmb(i)
        outv(i,1) = dellv(i,1)*xmb(i)
        do k = kts+1,ktop(i)
          outu(i,k) = 0.25_rkx*(dellu(i,k-1)+2.0_rkx*dellu(i,k) &
              +dellu(i,k+1))*xmb(i)
          outv(i,k) = 0.25_rkx*(dellv(i,k-1)+2.0_rkx*dellv(i,k) &
              +dellv(i,k+1))*xmb(i)
        end do

      end if
    end do
    !
    ! since kinetic energy is being dissipated, add heating accordingly (from
    ! ecmwf)
    !
    do i = its,itf
      if ( ierr(i) == 0 ) then
        dts = 0.0_rkx
        fpi = 0.0_rkx
        do k = kts,ktop(i)
          dp = (po_cup(i,k)-po_cup(i,k+1))*100.0_rkx
          !total ke dissiptaion estimate
          dts = dts -(outu(i,k)*us(i,k)+outv(i,k)*vs(i,k))*dp/egrav
          ! fpi needed for calcualtion of conversion to pot.
          ! energyintegrated
          fpi = fpi  +sqrt(outu(i,k)*outu(i,k) + outv(i,k)*outv(i,k))*dp
        end do
        if ( fpi > 0.0_rkx ) then
          do k = kts,ktop(i)
            fp = sqrt((outu(i,k)*outu(i,k)+outv(i,k)*outv(i,k)))/fpi
            outt(i,k) = outt(i,k)+fp*dts*egrav/cpd
          end do
        end if
      end if
    end do
    !
    ! done shallow
    !--------------------------done------------------------------
  end subroutine cu_gfl_sh_run

#include <saturation.inc>

end module mod_cu_grell
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
