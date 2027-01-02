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

module mod_cu_kf

  use mod_realkinds, only : rk8, rkx
  use mod_intkinds, only : ik4
  use mod_constants, only : egrav, regrav, rdry, gdry, tzero
  use mod_constants, only : ep1
  use mod_constants, only : cpd, rcpd, wlhv, wlhf, p00, cpw, cpv
  use mod_constants, only : d_zero, d_one, d_half, d_two
  use mod_constants, only : d_10, d_100, d_1000, dlowval
  use mod_constants, only : mathpi
  use mod_memutil, only : getmem
  use mod_dynparam, only : ici1, ici2, jci1, jci2, kz, kzp1
  use mod_stdio, only : stderr, stdout
  use mod_regcm_types, only : mod_2_cum
  use mod_mpmessage, only : fatal
  use mod_cu_common, only : avg_ww, cu_cldfrc, cu_cldlwc, cu_cloud_fraction, &
    cu_cloud_water, cu_convpr, cu_kbot, cu_ktop, cu_prate, cu_qten, cu_tten, &
    cu_rrate, cu_srate, cuscheme, total_precip_points, cu_qdetr, cu_adetr, &
    cu_qdetrl
  use mod_runparams, only : dx, dxsq, ipptls, ibltyp, dt
  use mod_runparams, only : iqv, iqr, iqi, iqs, iqc
  use mod_runparams, only : kf_entrate, kf_convrate, kf_dpp, kf_max_dtcape
  use mod_runparams, only : kf_rhtrig
  use mod_runparams, only : kf_rad_min, kf_rad_max, kf_trigger
  use mod_runparams, only : kf_radlcl, kf_cldrad, kf_cldwfac
  use mod_runparams, only : k2_const, kfac_shal, kfac_deep, iconvcf
  use mod_runparams, only : istochastic, rad_sigma
  use mod_runparams, only : ichem, icldfrac
#ifdef DEBUG
  use mod_service, only : dbgslen, time_begin, time_end
#endif

  implicit none

  private
  !
  !  RegCM KF code
  !
  ! The code below is adapted from kfeta code from WRF 3.6.1 codebase.
  ! Of the WRF trigger functions, kf_trigger = 1 (Kain 2004) and 3 (with
  ! the relative humidity perturbation of Narita and Ohmori 2007) are
  ! available; 2 (Ma and Tan 2009) is not.
  !
  ! Trieste, August 2014
  !
  !             Graziano Giuliani
  !
  !
  ! Sub-cloud TKE (m2/s2) of the shallow closure: cap of the TKE of the
  ! PBL, or the value with a PBL without TKE (2.5 overclouds the trades,
  ! the response saturates above 5)
  real(rkx), parameter :: kf_tkemax = 5.0_rkx
  ! Vertical velocity threshold of the trigger (m/s), Kain (2004)
  real(rkx), parameter :: kf_wthreshold = 0.02_rkx
  !
  public :: allocate_mod_cu_kf, kfdrv, kf_lutab
  !
  !  V3.3: A new trigger function is added based Ma and Tan (2009):
  !   Ma, L.-M. and Z.-M. Tan, 2009: Improving the behavior of
  !   the cumulus parameterization for tropical cyclone prediction:
  !   Convection trigger. Atmospheric Research, 92, 190 - 211.
  !
  !  WRF v3.5 with diagnosed deep and shallow KF cloud fraction using
  !  CAM3-CAM5 methodology, along with captured liquid and ice condensates.
  !    JAH & KA (U.S. EPA) -- May 2013
  !
  integer(ik4), parameter :: kfnt = 250
  integer(ik4), parameter :: kfnp = 220
  real(rkx), dimension(kfnt,kfnp), private, save :: ttab, qstab
  real(rkx), dimension(kfnp), private, save :: the0k
  real(rkx), private, save :: rdpr, rdthk, plutop

  integer(ik4) :: nipoi

  integer(ik4), dimension(:), pointer, contiguous :: imap, jmap
  real(rkx), dimension(:,:), pointer, contiguous :: u0, v0, z0, t0, q0, p0
  real(rkx), dimension(:,:), pointer, contiguous :: qes, ql0, qi0, qr0, qs0
  real(rkx), dimension(:,:), pointer, contiguous :: rho, dzq, w0avg, tke
  real(rkx), dimension(:), pointer, contiguous :: pratec
  ! Frozen part of pratec
  real(rkx), dimension(:), pointer, contiguous :: psolid
  real(rkx), dimension(:,:), pointer, contiguous :: qc_kf, qi_kf
  integer(ik4), dimension(:), pointer, contiguous :: ktop, kbot
  real(rkx), dimension(:,:), pointer, contiguous :: cldfra_dp_kf, cldfra_sh_kf
  real(rkx), dimension(:,:), pointer, contiguous :: cldlwc_kf
  ! Detrained condensate (kg/kg/s) and detrained mass (1/s) of the updraft
  real(rkx), dimension(:,:), pointer, contiguous :: qdetr_kf, adetr_kf
  ! liquid part of the detrained condensate (updraft glaciation)
  real(rkx), dimension(:,:), pointer, contiguous :: qdetrl_kf
  real(rkx), dimension(:,:), pointer, contiguous :: pptliq, pptice

  real(rkx), dimension(:,:), pointer, contiguous :: dqdt, dtdt, dqcdt

  ! IPPTLS == 2
  real(rkx), dimension(:,:), pointer, contiguous :: dqidt, dqrdt, dqsdt

  real(rkx), parameter :: atoler = 0.001_rkx

  real(rkx), parameter :: c1 = 3374.6525_rkx
  real(rkx), parameter :: c2 = 2.5403_rkx
  real(rkx), parameter :: c3 = 0.810_rkx
  real(rkx), parameter :: dpmin = 3.0e3_rkx
  real(rkx), parameter :: ttfrz = tzero - 5.0_rkx
  real(rkx), parameter :: tbfrz = tzero - 25.0_rkx
  real(rkx), parameter :: lv1 = cpw-cpv

  ! Relative humidity above which the trigger perturbation is the
  ! temperature deficit to saturation
  real(rkx), parameter :: u01 = 0.95_rkx
  ! Limits of the precipitation efficiency (Kain 2004)
  real(rkx), parameter :: pef_min = 0.2_rkx
  real(rkx), parameter :: pef_max = 0.9_rkx
  ! Lower limit of the CAPE consumption time (s)
  real(rkx), parameter :: dtcape_min = 1800.0_rkx

  contains

  subroutine allocate_mod_cu_kf
    implicit none
    integer(ik4) :: ii, i, j

    nipoi = 0
    do i = ici1, ici2
      do j = jci1, jci2
        if ( cuscheme(j,i) == 6 ) then
          nipoi = nipoi + 1
        end if
      end do
    end do
    if ( nipoi == 0 ) then
      return
    end if
    call getmem(imap,1,nipoi,'mod_cu_kf:imap')
    call getmem(jmap,1,nipoi,'mod_cu_kf:jmap')
    ii = 1
    do i = ici1, ici2
      do j = jci1, jci2
        if ( cuscheme(j,i) == 6 ) then
          imap(ii) = i
          jmap(ii) = j
          ii = ii + 1
        end if
      end do
    end do
    call getmem(u0,1,kz,1,nipoi,'mod_cu_kf:u0')
    call getmem(v0,1,kz,1,nipoi,'mod_cu_kf:v0')
    call getmem(t0,1,kz,1,nipoi,'mod_cu_kf:t0')
    call getmem(z0,1,kz,1,nipoi,'mod_cu_kf:z0')
    call getmem(q0,1,kz,1,nipoi,'mod_cu_kf:q0')
    call getmem(qes,1,kz,1,nipoi,'mod_cu_kf:qes')
    call getmem(ql0,1,kz,1,nipoi,'mod_cu_kf:ql0')
    call getmem(qi0,1,kz,1,nipoi,'mod_cu_kf:qi0')
    call getmem(qr0,1,kz,1,nipoi,'mod_cu_kf:qr0')
    call getmem(qs0,1,kz,1,nipoi,'mod_cu_kf:qs0')
    call getmem(p0,1,kz,1,nipoi,'mod_cu_kf:p0')
    call getmem(rho,1,kz,1,nipoi,'mod_cu_kf:rho')
    call getmem(tke,1,kz,1,nipoi,'mod_cu_kf:tke')
    call getmem(dzq,1,kz,1,nipoi,'mod_cu_kf:dzq')
    call getmem(w0avg,1,kz,1,nipoi,'mod_cu_kf:w0avg')
    call getmem(dqdt,1,kz,1,nipoi,'mod_cu_kf:dqdt')
    call getmem(dqidt,1,kz,1,nipoi,'mod_cu_kf:dqidt')
    call getmem(dqcdt,1,kz,1,nipoi,'mod_cu_kf:dqcdt')
    call getmem(dqrdt,1,kz,1,nipoi,'mod_cu_kf:dqrdt')
    call getmem(dqsdt,1,kz,1,nipoi,'mod_cu_kf:dqsdt')
    call getmem(dtdt,1,kz,1,nipoi,'mod_cu_kf:dtdt')
    call getmem(cldfra_dp_kf,1,kz,1,nipoi,'mod_cu_kf:cldfra_dp_kf')
    call getmem(pptliq,1,kz,1,nipoi,'mod_cu_kf:pptliq')
    call getmem(pptice,1,kz,1,nipoi,'mod_cu_kf:pptice')
    call getmem(cldfra_sh_kf,1,kz,1,nipoi,'mod_cu_kf:cldfra_sh_kf')
    call getmem(cldlwc_kf,1,kz,1,nipoi,'mod_cu_kf:cldlwc_kf')
    call getmem(qdetr_kf,1,kz,1,nipoi,'mod_cu_kf:qdetr_kf')
    call getmem(qdetrl_kf,1,kz,1,nipoi,'mod_cu_kf:qdetrl_kf')
    call getmem(adetr_kf,1,kz,1,nipoi,'mod_cu_kf:adetr_kf')
    call getmem(qc_kf,1,kz,1,nipoi,'mod_cu_kf:qc_kf')
    call getmem(qi_kf,1,kz,1,nipoi,'mod_cu_kf:qi_kf')
    call getmem(pratec,1,nipoi,'mod_cu_kf:pratec')
    call getmem(psolid,1,nipoi,'mod_cu_kf:psolid')
    call getmem(ktop,1,nipoi,'mod_cu_kf:ktop')
    call getmem(kbot,1,nipoi,'mod_cu_kf:kbot')

  end subroutine allocate_mod_cu_kf

  subroutine kfdrv(m2c)
    implicit none
    type(mod_2_cum), intent(in) :: m2c
    integer(ik4) :: i, j,  k, kk, np
    real(rkx) :: es
#ifdef DEBUG
    character(len=dbgslen) :: subroutine_name = 'kfdrv'
    integer(ik4), save :: idindx = 0
    call time_begin(subroutine_name,idindx)
#endif

    if ( nipoi == 0 ) then
#ifdef DEBUG
      call time_end(subroutine_name,idindx)
#endif
      return
    end if

    do k = 1, kz
      kk = kzp1 - k
      do np = 1, nipoi
        i = imap(np)
        j = jmap(np)
        u0(k,np) = m2c%uas(j,i,kk)
        v0(k,np) = m2c%vas(j,i,kk)
        t0(k,np) = m2c%tas(j,i,kk)
        z0(k,np) = m2c%zas(j,i,kk)
        q0(k,np) = m2c%qxas(j,i,kk,iqv)
        p0(k,np) = m2c%pas(j,i,kk)
        rho(k,np) = m2c%rhoas(j,i,kk)
        dzq(k,np) = m2c%dzq(j,i,kk)
        w0avg(k,np) = avg_ww(j,i,kk)
      end do
    end do

    do k = 1, kz
      do np = 1, nipoi
        !
        ! Saturation vapor pressure (ES) is calculated following Buck (1981)
        ! If q0 is above saturation value, reduce it to saturation level.
        !
        es = esatliq(t0(k,np))
        qes(k,np) = 0.622_rkx * es/(p0(k,np)-es)
        q0(k,np) = min(qes(k,np),q0(k,np))
        q0(k,np) = max(1.0e-6_rkx,q0(k,np))
      end do
    end do

    ! WRF does not push input hydrometeors
    do k = 1, kz
      kk = kzp1 - k
      do np = 1, nipoi
        i = imap(np)
        j = jmap(np)
        ql0(k,np) = m2c%qxas(j,i,kk,iqc)
        qi0(k,np) = m2c%qxas(j,i,kk,iqi)
        qr0(k,np) = m2c%qxas(j,i,kk,iqr)
        qs0(k,np) = m2c%qxas(j,i,kk,iqs)
      end do
    end do

    if ( ibltyp == 2 ) then
      do k = 1, kz
        kk = kzp1 - k
        do np = 1, nipoi
          i = imap(np)
          j = jmap(np)
          tke(k,np) = min(d_half*(m2c%tkeas(j,i,kk) + &
                                  m2c%tkeas(j,i,kk+1)),kf_tkemax)
        end do
      end do
    else
      tke(:,:) = kf_tkemax
    end if

    dtdt(:,:) = d_zero
    dqdt(:,:) = d_zero
    dqidt(:,:) = d_zero
    dqcdt(:,:) = d_zero
    dqrdt(:,:) = d_zero
    dqsdt(:,:) = d_zero
    pratec(:) = d_zero
    psolid(:) = d_zero
    pptliq(:,:) = d_zero
    pptice(:,:) = d_zero
    cldfra_sh_kf(:,:) = d_zero
    cldfra_dp_kf(:,:) = d_zero
    cldlwc_kf(:,:) = d_zero
    qdetr_kf(:,:) = d_zero
    qdetrl_kf(:,:) = d_zero
    adetr_kf(:,:) = d_zero
    ktop(:) = 0
    kbot(:) = 0

    call kfpara(1,kz,1,nipoi,.true.,.true.,.false.)

    do k = 1, kz
      kk = kz - k + 1
      do np = 1, nipoi
        i = imap(np)
        j = jmap(np)
        cu_tten(j,i,kk) = dtdt(k,np)
        cu_qten(j,i,kk,iqv) = dqdt(k,np)
        cu_cldfrc(j,i,kk) = max(cldfra_sh_kf(k,np),cldfra_dp_kf(k,np))
        cu_cldlwc(j,i,kk) = cldlwc_kf(k,np)
      end do
    end do

    do k = 1, kz
      kk = kz - k + 1
      do np = 1, nipoi
        i = imap(np)
        j = jmap(np)
        cu_qten(j,i,kk,iqc) = dqcdt(k,np)
        cu_qten(j,i,kk,iqr) = dqrdt(k,np)
        cu_qten(j,i,kk,iqi) = dqidt(k,np)
        cu_qten(j,i,kk,iqs) = dqsdt(k,np)
      end do
    end do

    ! With NoTo the detrained condensate is a source of the microphysics
    ! (as for Tiedtke and Grell), not a tendency of the cloud water and ice
    if ( ipptls == 2 ) then
      do k = 1, kz
        kk = kz - k + 1
        do np = 1, nipoi
          i = imap(np)
          j = jmap(np)
          cu_qten(j,i,kk,iqc) = d_zero
          cu_qten(j,i,kk,iqi) = d_zero
          cu_qdetr(j,i,kk) = qdetr_kf(k,np)
        end do
      end do
      do k = 1, kz
        kk = kz - k + 1
        do np = 1, nipoi
          i = imap(np)
          j = jmap(np)
          cu_qdetrl(j,i,kk) = qdetrl_kf(k,np)
        end do
      end do
      if ( icldfrac == 8 ) then
        do k = 1, kz
          kk = kz - k + 1
          do np = 1, nipoi
            i = imap(np)
            j = jmap(np)
            cu_adetr(j,i,kk) = adetr_kf(k,np)
          end do
        end do
      end if
    end if

    ! Build for chemistry 3d table of constant precipitation rate
    ! from the surface to the top of the convection
    if ( ichem == 1 ) then
      do k = 1, kz
        kk = kz - k + 1
        do np = 1, nipoi
          i = imap(np)
          j = jmap(np)
          cu_convpr(j,i,kk) = pptliq(k,np) + pptice(k,np)
        end do
      end do
    end if
    do np = 1, nipoi
      i = imap(np)
      j = jmap(np)
      if ( pratec(np) > dlowval ) then
        cu_ktop(j,i) = kz-ktop(np)+1
        cu_kbot(j,i) = kz-kbot(np)+1
        cu_prate(j,i)= cu_prate(j,i) + pratec(np)
        cu_rrate(j,i)= cu_rrate(j,i) + pratec(np) - psolid(np)
        cu_srate(j,i)= cu_srate(j,i) + psolid(np)
        total_precip_points = total_precip_points + 1
      end if
    end do

#ifdef DEBUG
    call time_end(subroutine_name,idindx)
#endif
  end subroutine kfdrv
  !
  ! The KF scheme that is currently used in experimental runs of EMCs
  ! Eta model  jsk 8/00
  !
  subroutine kfpara(kts,kte,its,ite,f_qi,f_qs,warm_rain)
    implicit none
    integer(ik4), intent(in) :: kts, kte, its, ite
    logical, intent(in) :: f_qi, f_qs
    logical, intent(in) :: warm_rain

    real(rkx), dimension(kts:kte) :: tv0, tu, tvu, qu, tz, tvd,  &
            qd, tg, tvg, qg, ems, emsd, umf, uer, udr, dmf, der, &
            ddr, umf2, uer2, udr2, dmf2, der2, ddr2, dza, thta0, &
            thetee, thtau, theteu, thtad, theted, qliq, qice,    &
            qlqout, qicout, detlq, detic, detlq2, detic2, ratio2, wu
    real(rkx), dimension(kts:kte) :: domgdp, exn, tvqu, dp, rh, &
            eqfrc, wspd, qdt, fxm, thtag, thpa, thfxout,        &
            thfxin, qpa, qfxout, qfxin, qlpa, qlfxin, qlfxout,  &
            qipa, qifxin, qifxout, qrpa, qrfxin, qrfxout,       &
            qspa, qsfxin, qsfxout, qlg, qig, qrg, qsg

    real(rkx), dimension(kts:kte+1) :: omg
    real(rkx), dimension(kts:kte) :: rainfb, snowfb
    real(rkx), dimension(kts:kte) :: cldhgt, qsd, dilfrc, ddilfrc, &
            tgu, qgu, thteeg

    real(rkx) :: fbfrc, p300, dpthmx, qmix, zmix, pmix, tmix, emix, &
            tdpt, tlcl, tvlcl, plcl, es, dlp, tenv, qenv,     &
            tven, zlcl, wkl, trppt, dtlcl, gdt, wlcl, wtw,          &
            rholcl, au0, vmflcl, upold, upnew, abe, wklcl, ttemp,   &
            frc1, qnewic, rl, be, boterm, enterm, dzz, rei, ee2,    &
            ud2, ttmp, f1, f2, thttmp, qtmp, tmpliq, tmpice,        &
            tu95, tu10, ee1, ud1, dptt, qnewlq, dumfdp, vconv,      &
            timec, shsign, vws, pef, cbh, rcbh, pefcbh, peff,       &
            tder, dpdd, rdd, a1, dssdt, dtmp, t1rh,          &
            qsrh, pptflx, cpr, ddinc, aincmx, aincm1, ainc, &
            tder2, pptfl2, fabe, stab, dtt, dtt1, dtime, tma, tmb,  &
            tmm, bcoeff, acoeff, topomg, cpm, dq, abeg, dabe, dfda, &
            frc2, dr, udfrc, tuc, qgs, rh0, rhg, qinit, qfnl, err2, &
            relerr, fabeold, aincold, uefrc, ddfrc, tdc, defrc,     &
            rhbar, dmffrc, dilbe
    real(rkx) :: tp, qfrz, qss, pptmlt, dtmelt, &
            rhh, evac, pptfrz, ppttot, rmelt
    integer(ik4) :: nu, nuchm, nnn, klfs
    real(rkx) :: chmin, pm15, chmax, dtrh, rad, dppp
    real(rkx) :: tvdiff, dttot, absomg, absomgtc, frdp
    real(rkx) :: xcldfra, umf_new
    integer(ik4) :: kx, k, kl
    integer(ik4) :: ncheck
    integer(ik4), dimension(kts:kte) :: kcheck
    integer(ik4) :: istop, ml, l5, kmix, low, lc, llfc, nlayrs, &
            nk, kpbl, klcl, lcl, let, iflag, nk1, ltop, nj,    &
            ltop1, ltopm1, kstart, lfs, nd, nic, ldb, ldt,      &
            nd1, ndk, lmax, ncount, noitr, nstep, ntc, ishall, np
    logical :: iprnt
    ! True if the downdraft takes the latent heat to melt the frozen
    ! precipitation
    logical :: lmelt
    real(rkx) :: qslcl, rhlcl, dqssdt    !jfb
    integer(ik4), parameter :: maxiter = 10
    real(rkx) :: u1, u2, zdev

    kl = kte
    kx = kte

    modelpoints: &
    do np = its, ite
      iprnt = .false.
      !                                                    ! PPT FB MODS
      ! OPTION TO FEED CONVECTIVELY GENERATED RAINWATER    ! PPT FB MODS
      ! INTO GRID-RESOLVED RAINWATER (OR SNOW/GRAUPEL)     ! PPT FB MODS
      ! FIELD.  "FBFRC" IS THE FRACTION OF AVAILABLE       ! PPT FB MODS
      ! PRECIPITATION TO BE FED BACK (0.0 - 1.0)...        ! PPT FB MODS
      fbfrc = d_zero                                       ! PPT FB MODS
      pptflx = d_zero
      lmelt = .false.
      umf(:) = d_zero
      ! mods to allow shallow convection...
      ishall = 0
      llfc = 1
      l5 = 1
      p300 = p0(1,np) - 30000.0_rkx
      !
      ! Pressure perturbation term is only defined at mid-point of
      ! vertical layers. Since total pressure is needed at the top and
      ! bottom of layers below, do an interpolation.
      !
      ! Input a vertical sounding. Note that model layers are numbered
      ! from bottom-up in the kf scheme.
      !
      ml = 0
      do k = 1, kx
        rh(k) = max(min(d_one,q0(k,np)/qes(k,np)),d_zero)
        dilfrc(k) = d_one
        tv0(k) = t0(k,np) * (d_one + ep1*q0(k,np))
        ! dp is the pressure interval between full sigma levels
        dp(k) = rho(k,np)*egrav*dzq(k,np)
        wspd(k) = sqrt(u0(k,np)*u0(k,np) + v0(k,np)*v0(k,np))
        cldhgt(k) = d_zero
        if ( p0(k,np) >= d_half*p0(1,np) ) l5 = k
        if ( p0(k,np) >= p300) llfc = k
      end do
      ! dzq is dz between sigma surfaces, dza is dz between model half level
      do k = 2, kl
        dza(k-1) = z0(k,np)-z0(k-1,np)
      end do
      dza(kl) = dza(kl-1) ! extend with previous layer thickness
      !
      !
      ! To save time, specify a pressure interval to move up in sequential
      ! check of different ~50 mb deep groups of adjacent model layers in
      ! the process of identifying updraft source layer (USL).  Note that
      ! this search is terminated as soon as a buoyant parcel is found and
      ! this parcel can produce a cloud greater than specifed minimum depth
      ! (CHMIN)...For now, set interval at 15 mb...
      !
      kcheck(:) = 0
      kcheck(1) = 1
      ncheck = 1
      pm15 = p0(1,np) - 15.0e2_rkx
      do k = 2, llfc
        if ( p0(k,np) < pm15 ) then
          ncheck = ncheck+1
          kcheck(ncheck) = k
          pm15 = pm15 - 15.0e2_rkx
        end if
      end do

      nu = 0
      nuchm = 0
      usl: &
      do
        nu = nu+1
        if ( nu > ncheck ) then
          if ( ishall == 1 ) then
            chmax = d_zero
            do nk = 1, ncheck
              nnn = kcheck(nk)
              if ( cldhgt(nnn) > chmax ) then
                nuchm = nk
                chmax = cldhgt(nnn)
              end if
            end do
            nu = nuchm-1
            fbfrc = d_one
            cycle usl
          else
            cycle modelpoints
          end if
        end if
        kmix = kcheck(nu)
        low = kmix
        lc = low
        !
        ! Assume that in order to support a deep updraft you need a layer of
        ! unstable air at least 50 mb deep. To approximate this, isolate a
        ! group of adjacent individual model layers, with the base at level
        ! lc, such that the combined depth of these layers is at least 50 mb.
        !
        nlayrs = 0
        dpthmx = d_zero
        nk = lc-1
        if ( nk+1 < kts ) then
          write(stderr,*) 'WOULD GO OFF BOTTOM: KF_ETA_PARA NK', NK
          write(stderr,*) 'AT I = ',imap(np), ', J = ', jmap(np)
          call fatal(__FILE__,__LINE__,'KF FATAL ERROR')
        else
          calcdpth: &
          do
            nk = nk + 1
            if ( nk > kte ) then
              write(stderr,*) 'WOULD GO OFF TOP: KF_ETA_PARA.'
              write(stderr,*) 'AT I = ',imap(np), ', J = ', jmap(np)
              write(stderr,*) 'DPTHMX = ', dpthmx
              write(stderr,*) 'DPMIN  = ', dpmin
              call fatal(__FILE__,__LINE__,'KF FATAL ERROR')
            end if
            dpthmx = dpthmx+dp(nk)
            nlayrs = nlayrs+1
            if ( dpthmx > dpmin ) then
              exit calcdpth
            end if
          end do calcdpth
        end if
        if ( dpthmx < dpmin ) then
          cycle modelpoints
        end if
        kpbl = lc+nlayrs-1
        !
        ! For computational simplicity without much loss in accuracy,
        ! mix temperature instead of theta for evaluating convective
        ! initiation (triggering) potential.
        !
        tmix = d_zero
        qmix = d_zero
        zmix = d_zero
        pmix = d_zero
        !
        ! Find the thermodynamic characteristics of the layer by
        ! mass-weighting the characteristics of the individual model
        ! layers.
        !
        do nk = lc, kpbl
          tmix = tmix + dp(nk)*t0(nk,np)
          qmix = qmix + dp(nk)*q0(nk,np)
          zmix = zmix + dp(nk)*z0(nk,np)
          pmix = pmix + dp(nk)*p0(nk,np)
        end do
        tmix = tmix/dpthmx
        qmix = qmix/dpthmx
        zmix = zmix/dpthmx
        pmix = pmix/dpthmx
        emix = qmix*pmix/(0.622_rkx+qmix)
        !
        ! Find the temperature of the mixture at its lcl.
        ! Calculate dewpoint using lookup table.
        !
        tdpt = tdewliq(emix)
        tlcl = tdpt - (0.212_rkx + 1.571e-3_rkx*(tdpt-tzero) - &
                       4.36e-4_rkx*(tmix-tzero))*(tmix-tdpt)
        tlcl = min(tlcl,tmix)
        tvlcl = tlcl*(d_one + ep1*qmix)
        zlcl = zmix + (tlcl-tmix)/gdry
        findklcl1: &
        do nk = lc, kl
          klcl = nk
          if ( zlcl <= z0(nk,np) ) exit findklcl1
        end do findklcl1
        if ( zlcl > z0(kl,np) ) cycle modelpoints
        k = max(1,klcl-1)

        ! Calculate DLP using Z instead of log(P)
        dlp = (zlcl-z0(k,np)) / (z0(klcl,np)-z0(k,np))
        !
        ! Estimate environmental temperature and mixing ratio at the lcl.
        !
        tenv = t0(k,np) + (t0(klcl,np)-t0(k,np))*dlp
        qenv = q0(k,np) + (q0(klcl,np)-q0(k,np))*dlp
        tven = tenv*(d_one + ep1*qenv)
        !
        ! Check to see if cloud is buoyant using fritsch-chappell trigger
        ! function described in kain and fritsch (1992). w0 is an
        ! aproximate value for the running-mean grid-scale vertical
        ! velocity, which gives smoother fields of convective initiation
        ! than the instantaneous value. Formula relating temperature
        ! perturbation to vertical velocity has been used with the most
        ! success at grid lengths near 25 km. For different grid-lengths,
        ! adjust vertical velocity to equivalent value for 25 km grid
        ! length, assuming linear dependence of w on grid length.
        !
        if ( zlcl < 2.0e3_rkx ) then  ! Kain (2004) Eq. 2
          wklcl = kf_wthreshold * zlcl/2.0e3_rkx
        else
          wklcl = kf_wthreshold       ! units of m/s
        end if
        if ( dx > 25.0e3_rkx ) then
          wkl = (w0avg(k,np) + &
                (w0avg(klcl,np)-w0avg(k,np))*dlp) * dx/25.0e3_rkx - wklcl
        else
          wkl = (w0avg(k,np) + (w0avg(klcl,np)-w0avg(k,np))*dlp) - wklcl
        end if
        if ( wkl < 0.0001_rkx ) then
          dtlcl = 0.0_rkx
        else
          dtlcl = 4.64_rkx*wkl**0.33_rkx  ! Kain (2004) Eq. 1
        end if

        if ( kf_trigger == 3 ) then
          !
          ! Extra temperature perturbation of the parcel from the
          ! relative humidity at the LCL (Narita and Ohmori 2007): above
          ! u01 the temperature deficit to saturation, ramped linearly to
          ! zero at kf_rhtrig (with kf_rhtrig = 0.75 the WRF formula).
          qslcl = qes(k,np) + (qes(klcl,np)-qes(k,np))*dlp
          rhlcl = max(min(qenv/qslcl,d_one),d_zero)
          dqssdt = qmix*dlnesliq(tlcl)
          if ( rhlcl >= kf_rhtrig .and. rhlcl <= u01 ) then
            dtrh = (d_one/u01-d_one)*(rhlcl-kf_rhtrig)/(u01-kf_rhtrig) * &
                   qmix/dqssdt
          else if ( rhlcl > u01 ) then
            dtrh = (d_one/rhlcl-d_one)*qmix/dqssdt
          else
            dtrh = d_zero
          end if
        else
          dtrh = d_zero
        end if   ! kf_trigger 3

        triggering: &
        if ( tlcl+dtlcl+dtrh < tenv ) then
          !
          ! Parcel not buoyant, CYCLE back to start of trigger and
          ! evaluate next potential USL...
          !
          cycle usl
        else  ! Parcel is buoyant, determine updraft
          !
          ! Convective triggering criteria has been satisfied. Compute
          ! equivalent potential temperature
          ! (theteu) and vertical velocity of the rising parcel at the lcl.
          !
          theteu(k) = envirtht(pmix,tmix,qmix)
          !
          ! Modify calculation of initial parcel vertical velocity. jsk 11/26/97
          !
          dttot = dtlcl + dtrh
          if ( dttot > 1.0e-4_rkx ) then
            gdt = d_two*egrav*dttot*500.0_rkx/tven ! Kain (2004) Eq. 3 (sort of)
            wlcl = d_one + d_half*sqrt(gdt)
            wlcl = min(wlcl,3.0_rkx)
          else
            wlcl = d_one
          end if
          plcl = p0(k,np) + (p0(klcl,np)-p0(k,np))*dlp
          wtw = wlcl*wlcl
          wu(:) = d_zero
          wu(k) = wlcl
          tvlcl = tlcl*(d_one + ep1*qmix)
          rholcl = plcl/(rdry*tvlcl)
          lcl = klcl
          let = lcl
          if ( kf_radlcl ) then
            ! RAD from the height of the LCL, at least the top of the
            ! source layer (multiscale KF, Zheng et al. (2016)).
            rad = max(zlcl,z0(kpbl,np))
            rad = min(max(rad,kf_rad_min),kf_rad_max)
          else
            ! make RAD a function of background vertical velocity.
            ! (Kain (2004) Eq. 6)
            if ( wkl < d_zero ) then
              rad = kf_rad_min
            else if ( wkl > 0.1_rkx ) then
              rad = kf_rad_max
            else
              rad = kf_rad_min + (kf_rad_max-kf_rad_min) * wkl/0.1_rkx
            end if
          end if

          ! For istochastic = 1, the radius above becomes the median of a
          ! lognormal distribution from which rad is drawn, truncated to
          ! kf_rad_min, kf_rad_max

          if ( istochastic == 1 ) then
            call random_number(u1)
            call random_number(u2)
            u1 = max(u1, dlowval)
            zdev = sqrt(-2.0_rkx*log(u1))*cos(d_two*mathpi*u2)
            rad = rad * exp(rad_sigma*zdev)
            rad = min(max(rad, kf_rad_min), kf_rad_max)
          end if

          !
          ! Compute updraft properties
          !
          ! Estimate initial updraft mass flux (umf(k)).
          !
          au0 = 0.01_rkx*dxsq
          umf(k) = rholcl*au0
          vmflcl = umf(k)
          upold = vmflcl
          upnew = upold
          !
          ! Ratio2 is the degree of glaciation in the cloud (0 to 1),
          ! uer is the envir entrainment rate, abe is available
          ! buoyant energy, trppt is the total rate of precipitation
          ! production.
          !
          ratio2(k) = d_zero
          uer(k) = d_zero
          abe = d_zero
          trppt = d_zero
          tu(k) = tlcl
          tvu(k) = tvlcl
          qu(k) = qmix
          eqfrc(k) = d_one
          qliq(k) = d_zero
          qice(k) = d_zero
          qlqout(k) = d_zero
          qicout(k) = d_zero
          detlq(k) = d_zero
          detic(k) = d_zero
          pptliq(k,np) = d_zero
          pptice(k,np) = d_zero
          iflag = 0
          !
          ! ttemp is used during calculation of the linear glaciation
          ! process; it is initially set to the temperature at which
          ! freezing is specified to begin.  Within the glaciation
          ! interval, it is set equal to the updraft temp at the
          ! previous model level.
          !
          ttemp = ttfrz
          !
          ! Enter the loop for updraft calculations. Calculate updraft temp,
          ! mixing ratio, vertical mass flux, lateral detrainment of mass and
          ! moisture, precipitation rates at each model level.
          !
          ! **1 variables indicate the bottom of a model layer
          ! **2 variables indicate the top of a model layer
          !
          ee1 = d_one
          ud1 = d_zero
          rei = d_zero
          dilbe = d_zero
          updraft: &
          do nk = k, kl-1
            nk1 = nk + 1
            ratio2(nk1) = ratio2(nk)
            frc1 = d_zero
            tu(nk1) = t0(nk1,np)
            theteu(nk1) = theteu(nk)
            qu(nk1) = qu(nk)
            qliq(nk1) = qliq(nk)
            qice(nk1) = qice(nk)
            call tpmix2(p0(nk1,np),theteu(nk1),tu(nk1),qu(nk1),qliq(nk1), &
                        qice(nk1),qnewlq,qnewic)
            !
            ! Check to see if updraft temp is above the temperature at which
            ! glaciation is assumed to initiate; if it is, calculate the
            ! fraction of remaining liquid water to freeze. ttfrz is the
            ! temp at which freezing begins, tbfrz the temp below which all
            ! liquid water is frozen at each level.
            !
            if ( tu(nk1) <= ttfrz ) then
              if ( tu(nk1) > tbfrz ) then
                if ( ttemp > ttfrz ) ttemp = ttfrz
                frc1 = (ttemp-tu(nk1))/(ttemp-tbfrz)
              else
                frc1 = d_one
                iflag = 1
              end if
              ttemp = tu(nk1)
              !
              ! Determine the effects of liquid water freezing when temperature
              ! is below ttfrz.
              !
              qfrz = (qliq(nk1)+qnewlq)*frc1
              qnewic = qnewic + qnewlq*frc1
              qnewlq = qnewlq - qnewlq*frc1
              qice(nk1) = qice(nk1) + qliq(nk1)*frc1
              qliq(nk1) = qliq(nk1) - qliq(nk1)*frc1
              call dtfrznew(tu(nk1),p0(nk1,np),theteu(nk1), &
                            qu(nk1),qfrz,qice(nk1))
            end if
            tvu(nk1) = tu(nk1)*(d_one + ep1*qu(nk1))
            !
            ! Calculate updraft vertical velocity and precipitation fallout.
            !
            if ( nk == k ) then
              be = (tvlcl+tvu(nk1))/(tven+tv0(nk1)) - d_one
              boterm = d_two*(z0(nk1,np)-zlcl)*egrav*be/1.5_rkx
              dzz = z0(nk1,np)-zlcl
            else
              be = (tvu(nk)+tvu(nk1))/(tv0(nk)+tv0(nk1)) - d_one
              boterm = d_two*dza(nk)*egrav*be/1.5_rkx
              dzz = dza(nk)
            end if
            enterm = d_two*rei*wtw/upold

            call condload(qliq(nk1),qice(nk1),wtw,dzz,boterm,enterm, &
                          qnewlq,qnewic,qlqout(nk1),qicout(nk1))
            ! Updraft vertical velocity, for the cloud water to radiation
            wu(nk1) = sqrt(max(wtw,d_zero))
            !
            ! If vert velocity is less than zero, exit the updraft loop and,
            ! if cloud is tall enough, finalize updraft calculations.
            !
            if ( wtw < 1.0e-3_rkx ) then
              exit updraft
            end if
            !
            ! Calculate value of theta-e in environment to entrain into updraft
            !
            thetee(nk1) = envirtht(p0(nk1,np),t0(nk1,np),q0(nk1,np))
            !
            ! rei is the rate of environmental inflow.
            !
            ! KF (1990) Eq. 1; Kain (2004) Eq. 5
            rei = vmflcl*dp(nk1)*kf_entrate/rad
            tvqu(nk1) = tu(nk1)*(d_one + ep1*qu(nk1)-qliq(nk1)-qice(nk1))
            if ( nk == k ) then
              dilbe = ((tvlcl+tvqu(nk1))/(tven+tv0(nk1)) - d_one)*dzz
            else
              dilbe = ((tvqu(nk)+tvqu(nk1))/(tv0(nk)+tv0(nk1)) - d_one)*dzz
            end if
            if ( dilbe > d_zero ) abe = abe + dilbe*egrav
            !
            ! If cloud parcels are virtually colder than the environment,
            ! minimal entrainment (0.5*rei) is imposed.
            !
            if ( tvqu(nk1) <= tv0(nk1) ) then    ! Entrain/Detrain if block
              ee2 = d_half   ! Kain (2004)  Eq. 4
              ud2 = d_one
              eqfrc(nk1) = d_zero
            else
              let = nk1
              ttmp = tvqu(nk1)
              !
              ! Determine the critical mixed fraction of updraft and
              ! environmental air.
              !
              f1 = 0.95_rkx
              f2 = d_one - f1
              thttmp = f1*thetee(nk1) + f2*theteu(nk1)
              qtmp = f1*q0(nk1,np) + f2*qu(nk1)
              tmpliq = f2*qliq(nk1)
              tmpice = f2*qice(nk1)
              call tpmix2(p0(nk1,np),thttmp,ttmp,qtmp, &
                          tmpliq,tmpice,qnewlq,qnewic)
              tu95 = ttmp*(d_one + ep1*qtmp-tmpliq-tmpice)
              if ( tu95 > tv0(nk1) ) then
                ee2 = d_one
                ud2 = d_zero
                eqfrc(nk1) = d_one
              else
                f1 = 0.10_rkx
                f2 = d_one - f1
                thttmp = f1*thetee(nk1) + f2*theteu(nk1)
                qtmp = f1*q0(nk1,np) + f2*qu(nk1)
                tmpliq = f2*qliq(nk1)
                tmpice = f2*qice(nk1)
                call tpmix2(p0(nk1,np),thttmp,ttmp,qtmp, &
                            tmpliq,tmpice,qnewlq,qnewic)
                tu10 = ttmp*(d_one + ep1*qtmp-tmpliq-tmpice)
                tvdiff = abs(tu10-tvqu(nk1))
                if ( tvdiff < 1.0e-3_rkx ) then
                  ee2 = d_one
                  ud2 = d_zero
                  eqfrc(nk1) = d_one
                else
                  eqfrc(nk1) = (tv0(nk1)-tvqu(nk1))*f1/(tu10-tvqu(nk1))
                  eqfrc(nk1) = max(d_zero,eqfrc(nk1))
                  eqfrc(nk1) = min(d_one,eqfrc(nk1))
                  if ( eqfrc(nk1)-d_one < dlowval ) then
                    ee2 = d_one
                    ud2 = d_zero
                  else if ( eqfrc(nk1) < dlowval ) then
                    ee2 = d_zero
                    ud2 = d_one
                  else
                    !
                    ! Subroutine prof5 integrates over the gaussian dist to
                    ! determine the fractional entrainment and detrainment rates
                    !
                    call prof5(eqfrc(nk1),ee2,ud2)
                  end if
                end if
              end if
            end if  ! End of Entrain/Detrain if BLOCK
            !
            ! Net entrainment and detrainment rates are given by the average
            ! fractional values in the layer.
            !
            ee2 = max(ee2,d_half)
            ud2 = 1.5_rkx*ud2
            uer(nk1) = d_half*rei*(ee1+ee2)
            udr(nk1) = d_half*rei*(ud1+ud2)
            !
            ! If the calculated updraft detrainment rate is greater than the
            ! total updraft mass flux, all cloud mass detrains, exit updraft
            ! calculations.
            !
            if ( umf(nk)-udr(nk1) < d_10 ) then
              !
              ! If the calculated detrained mass flux is greater than the
              ! total upd mass flux, impose total detrainment of updraft
              ! mass at the previous model lvl.
              ! First, correct abe calculation if needed.
              !
              if ( dilbe > d_zero ) then
                abe = abe - dilbe*egrav
              end if
              let = nk
              exit updraft
            else
              ee1 = ee2
              ud1 = ud2
              upold = umf(nk) - udr(nk1)
              upnew = upold + uer(nk1)
              umf(nk1) = upnew
              dilfrc(nk1) = upnew/upold
              !
              ! detlq and detic are the rates of detrainment of liquid and
              ! ice in the detraining updraft mass.
              !
              detlq(nk1) = qliq(nk1)*udr(nk1)
              detic(nk1) = qice(nk1)*udr(nk1)
              qdt(nk1) = qu(nk1)
              qu(nk1) = (upold*qu(nk1) + uer(nk1)*q0(nk1,np)) / upnew
              theteu(nk1) = (theteu(nk1)*upold + thetee(nk1)*uer(nk1)) / upnew
              qliq(nk1) = qliq(nk1)*upold/upnew
              qice(nk1) = qice(nk1)*upold/upnew
              !
              ! pptliq is the rate of generation (fallout) of
              ! liquid precip at a given model lvl, pptice the same for ice,
              ! trppt is the total rate of production of precip up to the
              ! current model level.
              !
              pptliq(nk1,np) = qlqout(nk1)*umf(nk)
              pptice(nk1,np) = qicout(nk1)*umf(nk)
              trppt = trppt + pptliq(nk1,np) + pptice(nk1,np)
              if ( nk1 <= kpbl ) uer(nk1) = uer(nk1) + vmflcl*dp(nk1)/dpthmx
            end if
          end do updraft
          !
          ! Check cloud depth. If cloud is tall enough, estimate the equilibrium
          ! temperature level (let) and adjust mass flux profile at cloud top so
          ! that mass flux decreases to zero as a linear function of pressure
          ! between the let and cloud top.
          !
          ! ltop is the model level just below the level at which vertical
          ! velocity first becomes negative.
          !
          ltop = nk
          cldhgt(lc) = z0(ltop,np) - zlcl
          !
          ! Instead of using the same minimum cloud height (for deep convection)
          ! everywhere, try specifying minimum cloud depth as a function of tlcl
          !
          ! Kain (2004)  Eq. 7
          !
          if ( tlcl > 293.0_rkx ) then
            chmin = 4.0e3_rkx
          else if ( tlcl <= 293.0_rkx .and. tlcl >= 273.0_rkx ) then
            chmin = 2.0e3_rkx + d_100 * (tlcl - 273.0_rkx)
          else
            chmin = 2.0e3_rkx
          end if
          do nk = k, ltop
            qc_kf(nk,np) = qliq(nk)
            qi_kf(nk,np) = qice(nk)
          end do
          !
          ! If cloud top height is less than the specified minimum for deep
          ! convection, save value to consider this level as source for
          ! shallow convection, go back up to check next level.
          !
          ! Try specifying minimum cloud depth as a function of TLCL
          !
          ! Do not allow any cloud from this layer if:
          !
          !  1.) if there is no CAPE, or
          !  2.) cloud top is at model level just above LCL, or
          !  3.) cloud top is within updraft source layer, or
          !  4.) cloud-top detrainment layer begins within
          !      updraft source layer.
          !
          if ( ltop <= klcl .or. &
               ltop <= kpbl .or. &
               let+1 <= kpbl ) then  ! No Convection Allowed
            cldhgt(lc) = d_zero
            do nk = k, ltop
              umf(nk) = d_zero
              udr(nk) = d_zero
              uer(nk) = d_zero
              detlq(nk) = d_zero
              detic(nk) = d_zero
              pptliq(nk,np) = d_zero
              pptice(nk,np) = d_zero
              cldfra_dp_kf(nk,np) = d_zero
              cldfra_sh_kf(nk,np) = d_zero
              qc_kf(nk,np) = d_zero
              qi_kf(nk,np) = d_zero
            end do
          else if ( cldhgt(lc) > chmin .and. abe > d_one ) then
            ! Deep Convection allowed
            ishall = 0
            do nk = k, ltop
              cldfra_sh_kf(nk,np) = d_zero
            end do
            exit usl
          else
            !
            ! To disallow shallow convection, comment out next line !!!!!!!!
            !
            ishall = 1
            do nk = k, ltop
              cldfra_dp_kf(nk,np) = d_zero
            end do
            if ( nu == nuchm ) then
              exit usl ! Shallow Convection from this layer
            else
              ! Remember this layer (by virtue of non-zero cldhgt) as potential
              ! shallow-cloud layer
              do nk = k, ltop
                umf(nk) = d_zero
                udr(nk) = d_zero
                uer(nk) = d_zero
                detlq(nk) = d_zero
                detic(nk) = d_zero
                pptliq(nk,np) = d_zero
                pptice(nk,np) = d_zero
                cldfra_dp_kf(nk,np) = d_zero
                cldfra_sh_kf(nk,np) = d_zero
                qc_kf(nk,np) = d_zero
                qi_kf(nk,np) = d_zero
              end do
            end if
          end if
        end if triggering
      end do usl

      if ( ishall == 1 ) then
        kstart = max(kpbl,klcl)
        let = kstart
      end if
      !
      ! If the let and ltop are the same, detrain all of the updraft mass fl
      ! this level.
      !
      if ( let == ltop ) then
        udr(ltop) = umf(ltop)+udr(ltop)-uer(ltop)
        detlq(ltop) = qliq(ltop)*udr(ltop)*upnew/upold
        detic(ltop) = qice(ltop)*udr(ltop)*upnew/upold
        uer(ltop) = d_zero
        umf(ltop) = d_zero
      else
        !
        ! Begin total detrainment at the level above the let.
        !
        dptt = d_zero
        do nj = let+1, ltop
          dptt = dptt + dp(nj)
        end do
        dumfdp = umf(let)/dptt
        !
        ! Adjust mass flux profiles, detrainment rates, and precipitation fall
        ! rates to reflect the linear decrease in mass flx between the let and
        !
        do nk = let+1, ltop
          !
          ! Entrainment is allowed at every level except for LTOP, so disallow
          ! entrainment at LTOP and adjust entrainment rates between
          ! LET and LTOP so the the dilution factor due to entrainment is
          ! not changed but the actual entrainment rate will change due to
          ! forced total detrainment in this layer.
          !
          if ( nk == ltop ) then
            udr(nk) = umf(nk-1)
            uer(nk) = d_zero
            detlq(nk) = udr(nk)*qliq(nk)*dilfrc(nk)
            detic(nk) = udr(nk)*qice(nk)*dilfrc(nk)
          else
            umf(nk) = umf(nk-1)-dp(nk)*dumfdp
            uer(nk) = umf(nk)*(d_one - d_one/dilfrc(nk))
            udr(nk) = umf(nk-1) - umf(nk) + uer(nk)
            detlq(nk) = udr(nk)*qliq(nk)*dilfrc(nk)
            detic(nk) = udr(nk)*qice(nk)*dilfrc(nk)
          end if
          if ( nk >= let+2 ) then
            trppt = trppt - pptliq(nk,np) - pptice(nk,np)
            pptliq(nk,np) = umf(nk-1)*qlqout(nk)
            pptice(nk,np) = umf(nk-1)*qicout(nk)
            trppt = trppt + pptliq(nk,np) + pptice(nk,np)
          end if
        end do
      end if
      !
      ! Initialize some arrays below cloud base and above cloud top.
      !
      do nk = 1, ltop
        if ( t0(nk,np) > tzero ) ml = nk
      end do
      do nk = 1, k
        if ( nk >= lc ) then
          if ( nk == lc ) then
            umf(nk) = vmflcl*dp(nk)/dpthmx
            uer(nk) = vmflcl*dp(nk)/dpthmx
          else if ( nk <= kpbl ) then
            uer(nk) = vmflcl*dp(nk)/dpthmx
            umf(nk) = umf(nk-1)+uer(nk)
          else
            umf(nk) = vmflcl
            uer(nk) = d_zero
          end if
          tu(nk) = tmix + (z0(nk,np)-zmix)*gdry
          qu(nk) = qmix
        else
          tu(nk) = d_zero
          qu(nk) = d_zero
          umf(nk) = d_zero
          uer(nk) = d_zero
          cldfra_dp_kf(nk,np) = d_zero
          cldfra_sh_kf(nk,np) = d_zero
          qc_kf(nk,np) = d_zero
          qi_kf(nk,np) = d_zero
        end if
        udr(nk) = d_zero
        qdt(nk) = d_zero
        qliq(nk) = d_zero
        qice(nk) = d_zero
        qlqout(nk) = d_zero
        qicout(nk) = d_zero
        pptliq(nk,np) = d_zero
        pptice(nk,np) = d_zero
        detlq(nk) = d_zero
        detic(nk) = d_zero
        ratio2(nk) = d_zero
        thetee(nk) = envirtht(p0(nk,np),t0(nk,np),q0(nk,np))
        eqfrc(nk) = d_one
      end do
      ltop1 = min(kx,ltop+1)
      ltopm1 = max(1,ltop-1)
      !
      ! Define variables above cloud top
      !
      do nk = ltop1, kx
        umf(nk) = d_zero
        udr(nk) = d_zero
        uer(nk) = d_zero
        qdt(nk) = d_zero
        qliq(nk) = d_zero
        qice(nk) = d_zero
        qlqout(nk) = d_zero
        qicout(nk) = d_zero
        detlq(nk) = d_zero
        detic(nk) = d_zero
        pptliq(nk,np) = d_zero
        pptice(nk,np) = d_zero
        if ( nk > ltop1 ) then
          tu(nk) = d_zero
          qu(nk) = d_zero
          cldfra_dp_kf(nk,np) = d_zero
          cldfra_sh_kf(nk,np) = d_zero
          qc_kf(nk,np) = d_zero
          qi_kf(nk,np) = d_zero
        end if
        thta0(nk) = d_zero
        thtau(nk) = d_zero
        ems(nk) = d_zero
        emsd(nk) = d_zero
        tg(nk) = t0(nk,np)
        qg(nk) = q0(nk,np)
        qlg(nk) = d_zero
        qig(nk) = d_zero
        qrg(nk) = d_zero
        qsg(nk) = d_zero
        omg(nk) = d_zero
      end do
      omg(kx+1) = d_zero
      do nk = 1, ltop
        ems(nk) = dp(nk)*dxsq*regrav
        emsd(nk) = d_one/ems(nk)
        !
        ! Initialize some variables to be used later
        ! in the vert advection scheme
        !
        exn(nk) = (p00/p0(nk,np))**(0.2854_rkx*(d_one-0.28_rkx*qdt(nk)))
        thtau(nk) = tu(nk)*exn(nk)
        exn(nk) = (p00/p0(nk,np))**(0.2854_rkx*(d_one-0.28_rkx*q0(nk,np)))
        thta0(nk) = t0(nk,np)*exn(nk)
        ddilfrc(nk) = d_one/dilfrc(nk)
        omg(nk) = d_zero
      end do
      !
      ! Compute convective time scale(timec). the mean wind at the lcl
      ! and midtroposphere is used.
      !
      vconv = d_half*(wspd(klcl)+wspd(l5))
      timec = dx/vconv
      ! dtcape_min <= TIMEC <= kf_max_dtcape
      timec = max(dtcape_min,timec)
      timec = min(kf_max_dtcape,timec)
      ! shallow convection TIMEC
      if ( ishall == 1 ) then
        timec = 2400.0_rkx
      end if
      nic = max(nint(timec/dt),1)
      timec = real(nic,rkx)*dt
      !
      ! Compute wind shear and precipitation efficiency.
      !
      if ( wspd(ltop) > wspd(klcl) ) then
        shsign = d_one
      else
        shsign = -d_one
      end if
      vws = (u0(ltop,np)-u0(klcl,np))*(u0(ltop,np)-u0(klcl,np)) + &
            (v0(ltop,np)-v0(klcl,np))*(v0(ltop,np)-v0(klcl,np))
      vws = 1.0e3_rkx*shsign*sqrt(vws)/(z0(ltop,np)-z0(lcl,np))
      pef = 1.591_rkx + vws*(-0.639_rkx + vws*(9.53e-2_rkx - vws*4.96e-3_rkx))
      pef = max(pef,pef_min)
      pef = min(pef,pef_max)
      !
      ! Precipitation efficiency is a function of the height of cloud base.
      !
      cbh = (zlcl-z0(1,np))*3.281e-3_rkx
      if ( cbh < 3.0_rkx ) then
        rcbh = 0.02_rkx
      else
        rcbh = 0.96729352_rkx + cbh*(-0.70034167_rkx + cbh*(0.162179896_rkx + &
                              cbh*(-1.2569798e-2_rkx + cbh*(4.2772e-4_rkx - &
                              cbh*5.44e-6_rkx))))
      end if
      if ( cbh > 25.0_rkx ) rcbh = 2.4_rkx
      pefcbh = d_one/(d_one+rcbh)
      pefcbh = max(pefcbh,pef_min)
      pefcbh = min(pefcbh,pef_max)
      !
      ! mean pef. is used to compute rainfall.
      !
      peff = d_half*(pef+pefcbh)
      if ( iprnt ) then
        write(stdout,1035) pef,pefcbh,lc,let,wkl,vwS
      end if
      !
      ! Compute downdraft properties
      !
      tder = d_zero
      devap: &
      if ( ishall == 1 ) then
        lfs = 1
      else
        !
        ! Start downdraft about above cloud base.
        !
        kstart = kpbl+1
        klfs = let-1
        findklfs: &
        do nk = kstart+1, kl
          dppp = p0(kstart,np) - p0(nk,np)
          if ( dppp > kf_dpp * d_100 ) then
            klfs = nk
            exit findklfs
          end if
        end do findklfs
        klfs = min(klfs,let-1)
        lfs = klfs
        !
        ! If lfs is not at least 50 mb above cloud base (implying that the
        ! level of equil temp, let, is just above cloud base) do not allow a
        ! downdraft.
        !
        if ( (p0(kstart,np)-p0(lfs,np)) > 50.0e2_rkx ) then
          theted(lfs) = thetee(lfs)
          qd(lfs) = q0(lfs,np)
          !
          ! Call tpmix2dd to find wet-bulb temp, qv
          !
          call tpmix2dd(p0(lfs,np),theted(lfs),tz(lfs),qss)
          thtad(lfs) = tz(lfs) * &
            (p00/p0(lfs,np))**(0.2854_rkx*(d_one-0.28_rkx*qss))
          !
          ! Take a first guess at the initial downdraft mass flux
          !
          tvd(lfs) = tz(lfs)*(d_one + ep1*qss)
          rdd = p0(lfs,np)/(rdry*tvd(lfs))
          a1 = (d_one-peff)*au0
          dmf(lfs) = -a1*rdd
          der(lfs) = dmf(lfs)
          ddr(lfs) = d_zero
          rhbar = rh(lfs)*dp(lfs)
          dptt = dp(lfs)
          do nd = lfs-1, kstart, -1
            nd1 = nd+1
            der(nd) = der(lfs)*ems(nd)/ems(lfs)
            ddr(nd) = d_zero
            dmf(nd) = dmf(nd1) + der(nd)
            theted(nd) = (theted(nd1)*dmf(nd1) + thetee(nd)*der(nd))/dmf(nd)
            qd(nd) = (qd(nd1)*dmf(nd1) + q0(nd,np)*der(nd))/dmf(nd)
            dptt = dptt + dp(nd)
            rhbar = rhbar + rh(nd)*dp(nd)
          end do
          rhbar = rhbar/dptt
          dmffrc = d_two*(d_one-rhbar) ! Kain (2004) eq. 11
          dpdd = d_zero
          ! Calculate melting effect
          ! first, compute total frozen precipitation generated.
          !
          pptmlt = d_zero
          do nk = klcl, ltop
            pptmlt = pptmlt + pptice(nk,np)
          end do
          if ( lc < ml ) then
            ! For now, calculate melting effect as if dmf = -umf at klcl,
            ! i.e., as if dmffrc=1.
            ! Otherwise, for small dmffrc, dtmelt gets too large!
            ! 12/14/98 jsk...
            dtmelt = wlhf*pptmlt/(cpd*umf(klcl))
            lmelt = .true.
          else
            dtmelt = d_zero
          end if
          ldt = min(lfs-1,kstart-1)
          call tpmix2dd(p0(kstart,np),theted(kstart),tz(kstart),qss)
          tz(kstart) = tz(kstart) - dtmelt
          es = esatliq(tz(kstart))
          qss = 0.622_rkx*es/(p0(kstart,np)-es)
          theted(kstart) = tz(kstart) * &
               (p00/p0(kstart,np))**(0.2854_rkx*(d_one-0.28_rkx*qss))*    &
                exp((c1/tz(kstart)-c2)*qss*(d_one+c3*qss))
          ldt = min(lfs-1,kstart-1)
          findldb: &
          do nd = ldt, 1, -1
            dpdd = dpdd + dp(nd)
            theted(nd) = theted(kstart)
            qd(nd) = qd(kstart)
            !
            ! Call tpmix2dd to find wet bulb temp, saturation mixing ratio
            !
            call tpmix2dd(p0(nd,np),theted(nd),tz(nd),qss)
            qsd(nd) = qss
            !
            ! Specify RH decrease of 20%/km in downdraft...
            !
            rhh = d_one-0.2_rkx/d_1000*(z0(kstart,np)-z0(nd,np))
            !
            ! Adjust downdraft TEMP, Q to specified RH:
            !
            if ( rhh < d_one ) then
              dssdt = dlnesliq(tz(nd))
              rl = wlhv - lv1 * tz(nd)
              dtmp = rl*qss*(d_one-rhh)/(cpd+rl*rhh*qss*dssdt)
              t1rh = tz(nd) + dtmp
              es = rhh*esatliq(t1rh)
              qsrh = 0.622_rkx*es/(p0(nd,np)-es)
              !
              ! Check to see if mixing ratio at specified rh is less than actual
              ! mixing ratio. If so, adjust to give zero evaporation.
              !
              if ( qsrh < qd(nd) ) then
                qsrh = qd(nd)
                t1rh = tz(nd) + (qss-qsrh)*rl*rcpd
              end if
              tz(nd) = t1rh
              qss = qsrh
              qsd(nd) = qss
            end if
            tvd(nd) = tz(nd)*(d_one + ep1*qsd(nd))
            if ( tvd(nd) > tv0(nd) .or. nd == 1 ) then
              ldb = nd
              exit findldb
            end if
          end do findldb
          if ( (p0(ldb,np)-p0(lfs,np)) > 50.0e2_rkx ) then
            ! minimum Downdraft depth!
            do nd = ldt, ldb, -1
              nd1 = nd+1
              ddr(nd) = -dmf(kstart)*dp(nd)/dpdd
              der(nd) = d_zero
              dmf(nd) = dmf(nd1)+ddr(nd)
              tder = tder + (qsd(nd)-qd(nd))*ddr(nd)
              qd(nd) = qsd(nd)
              thtad(nd) = tz(nd) * &
                      (p00/p0(nd,np))**(0.2854_rkx*(d_one-0.28_rkx*qd(nd)))
            end do
          end if
        end if
      end if devap
      !
      ! If downdraft does not evaporate any water for specified relative
      ! humidity, no downdraft is allowed.
      !
      d_mf: &
      if ( tder < d_one ) then
        pptflx = trppt
        cpr = trppt
        tder = d_zero
        ! No downdraft, so no melting
        lmelt = .false.
        ldb = lfs
        do ndk = 1, ltop
          dmf(ndk) = d_zero
          der(ndk) = d_zero
          ddr(ndk) = d_zero
          thtad(ndk) = d_zero
          tz(ndk) = d_zero
          qd(ndk) = d_zero
        end do
      else
        ddinc = -dmffrc*umf(klcl)/dmf(kstart)
        if ( tder*ddinc > trppt ) then
          ddinc = trppt/tder
        end if
        tder = tder*ddinc
        do nk = ldb, lfs
          dmf(nk) = dmf(nk)*ddinc
          der(nk) = der(nk)*ddinc
          ddr(nk) = ddr(nk)*ddinc
        end do
        cpr = trppt
        pptflx = trppt-tder
        peff = pptflx/trppt
        !
        ! Adjust updraft mass flux, mass detrainment rate, and liquid water an
        ! detrainment rates to be consistent with the transfer of the estimate
        ! from the updraft to the downdraft at the lfs.
        !
        ! Zero out the arrays for downdraft data at levels above and below the
        ! downdraft.
        !
        if ( ldb > 1 ) then
          do nk = 1, ldb-1
            dmf(nk) = d_zero
            der(nk) = d_zero
            ddr(nk) = d_zero
            tz(nk) = d_zero
            qd(nk) = d_zero
            thtad(nk) = d_zero
          end do
        end if
        do nk = lfs+1, kx
          dmf(nk) = d_zero
          der(nk) = d_zero
          ddr(nk) = d_zero
          tz(nk) = d_zero
          qd(nk) = d_zero
          thtad(nk) = d_zero
        end do
        do nk = ldt+1, lfs-1
          tz(nk) = d_zero
          qd(nk) = d_zero
          thtad(nk) = d_zero
        end do
      end if d_mf
      !
      ! Set limits on the updraft and downdraft mass fluxes so that the inflow
      ! into convective drafts from a given layer is no more than is available
      ! in that layer initially
      !
      lmax = max(klcl,lfs)
      ainc = d_one
      aincmx = d_1000
      do nk = lc, lmax
        if ( (uer(nk)-der(nk)) > 1.0e-3_rkx ) then
          aincm1 = ems(nk)/((uer(nk)-der(nk))*timec)
          aincmx = min(aincmx,aincm1)
        end if
      end do
      if ( aincmx < ainc ) then
        ainc = aincmx
      end if
      !
      ! Save the relevent variables for a unit updraft and downdraft. They will
      ! be iteratively adjusted by the factor ainc to satisfy the stabilization
      ! closure.
      !
      tder2 = tder
      pptfl2 = pptflx
      do nk = 1, ltop
        detlq2(nk) = detlq(nk)
        detic2(nk) = detic(nk)
        udr2(nk) = udr(nk)
        uer2(nk) = uer(nk)
        ddr2(nk) = ddr(nk)
        der2(nk) = der(nk)
        umf2(nk) = umf(nk)
        dmf2(nk) = dmf(nk)
      end do
      fabe = d_one
      fabeold = fabe
      aincold = ainc
      stab = 0.95_rkx
      noitr = 0
      istop = 0
      if ( ishall == 1 ) then  ! First for shallow convection
        !
        ! No iteration for shallow convection; if turbulent kinetic energy
        ! (TKE) is available from a turbulence parameterization, scale
        ! cloud-base updraft mass flux as a function of TKE, but for now,
        ! just specify shallow-cloud mass flux using TKEMAX = 5...
        !
        ! find the maximum TKE value between LC and KLCL...
        evac = d_half*maxval(tke(lc:klcl,np))*0.1_rkx
        ainc = evac*dpthmx*dxsq/(vmflcl*egrav*timec)
        tder = tder2*ainc
        pptflx = pptfl2*ainc
        do nk = 1, ltop
          umf(nk) = umf2(nk)*ainc
          dmf(nk) = dmf2(nk)*ainc
          detlq(nk) = detlq2(nk)*ainc
          detic(nk) = detic2(nk)*ainc
          udr(nk) = udr2(nk)*ainc
          uer(nk) = uer2(nk)*ainc
          der(nk) = der2(nk)*ainc
          ddr(nk) = ddr2(nk)*ainc
        end do
      end if
      ! Otherwise for deep convection
      ! use iterative procedure to find mass fluxes...
      iter: &
      do ncount = 1, maxiter
        !
        ! Compute properties for compensational subsidence
        !
        ! Determine omega value necessary at top and bottom of each layer to
        ! satisfy mass continuity.
        !
        dtt = timec/d_two
        do nk = 1, ltop
          domgdp(nk) = -(uer(nk)-der(nk)-udr(nk)-ddr(nk))*emsd(nk)
          if ( nk > 1 ) then
            omg(nk) = omg(nk-1) - dp(nk-1)*domgdp(nk-1)
            absomg = abs(omg(nk))
            absomgtc = absomg*timec/d_two
            frdp = 0.75_rkx*dp(nk-1)
            if ( absomgtc > frdp ) then
              dtt1 = frdp/absomg
              dtt = min(dtt,dtt1)
            end if
          end if
        end do
        nstep = nint(timec/dtt+1)
        dtime = timec/real(nstep,rkx)
        do nk = 1, ltop
          thpa(nk) = thta0(nk)
          qpa(nk) = q0(nk,np)
          fxm(nk) = omg(nk)*dxsq*regrav
        end do
        !
        ! Do an upstream/forward-in-time advection of theta, qv
        !
        advection: &
        do ntc = 1, nstep
          !
          ! Assign theta and q values at the top and bottom of each layer
          ! based on sign of omega
          !
          do nk = 1, ltop
            thfxin(nk) = d_zero
            thfxout(nk) = d_zero
            qfxin(nk) = d_zero
            qfxout(nk) = d_zero
          end do
          do nk = 2, ltop
            if ( omg(nk) <= d_zero ) then
              thfxin(nk) = -fxm(nk)*thpa(nk-1)
              qfxin(nk) = -fxm(nk)*qpa(nk-1)
              thfxout(nk-1) = thfxout(nk-1) + thfxin(nk)
              qfxout(nk-1) = qfxout(nk-1) + qfxin(nk)
            else
              thfxout(nk) = fxm(nk)*thpa(nk)
              qfxout(nk) = fxm(nk)*qpa(nk)
              thfxin(nk-1) = thfxin(nk-1) + thfxout(nk)
              qfxin(nk-1) = qfxin(nk-1) + qfxout(nk)
            end if
          end do
          !
          ! Update the theta and qv values at each level
          !
          do nk = 1, ltop
            thpa(nk) = thpa(nk)+(thfxin(nk)+udr(nk)*thtau(nk)+ddr(nk)*      &
                       thtad(nk)-thfxout(nk)-(uer(nk)-der(nk))*thta0(nk))*  &
                       dtime*emsd(nk)
            qpa(nk) = qpa(nk)+(qfxin(nk)+udr(nk)*qdt(nk)+ddr(nk)*qd(nk)-    &
                      qfxout(nk)-(uer(nk)-der(nk))*q0(nk,np))*dtime*emsd(nk)
          end do
        end do advection
        do nk = 1, ltop
          thtag(nk) = thpa(nk)
          qg(nk) = qpa(nk)
        end do
        !
        ! Check to see if mixing ratio dips below zero anywhere; if so, borrow
        ! moisture from adjacent layers to bring it back up above zero
        !
        do nk = 2, ltop
          if ( qg(nk) < d_zero ) then
            write(stderr,*) 'AT I = ',imap(np), ', J = ', jmap(np)
            write(stderr,*) 'KF: QG, QG(NK) < 0'
            nk1 = nk + 1
            if ( nk == ltop ) then
              nk1 = klcl
            end if
            tma = qg(nk1)*ems(nk1)
            tmb = qg(nk-1)*ems(nk-1)
            tmm = (qg(nk)-1.0e-9_rkx)*ems(nk)
            bcoeff = -tmm/((tma*tma)/tmb+tmb)
            acoeff = bcoeff*tma/tmb
            tmb = tmb*(d_one-bcoeff)
            tma = tma*(d_one-acoeff)
            qg(nk) = 1.0e-9_rkx
            qg(nk1) = tma*emsd(nk1)
            qg(nk-1) = tmb*emsd(nk-1)
          end if
        end do
        !
        ! Convert theta to t
        !
        do nk = 1, ltop
          exn(nk) = (p00/p0(nk,np))**(0.2854_rkx*(d_one-0.28_rkx*qg(nk)))
          tg(nk) = thtag(nk)/exn(nk)
          tvg(nk) = tg(nk)*(d_one + ep1*qg(nk))
        end do
        if ( ishall == 1 ) then
          exit iter
        end if
        !
        ! Compute new cloud and change in available buoyant energy.
        !
        ! The following computations are similar to that for updraft
        !
        tmix = d_zero
        qmix = d_zero
        !
        ! Find the thermodynamic characteristics of the layer by
        ! mass-weighting the characteristics of the individual model
        ! layers.
        !
        do nk = lc, kpbl
          tmix = tmix + dp(nk)*tg(nk)
          qmix = qmix + dp(nk)*qg(nk)
        end do
        tmix = tmix/dpthmx
        qmix = qmix/dpthmx
        es = esatliq(tmix)
        qss = 0.622_rkx*es/(pmix-es)
        !
        ! Remove supersaturation for diagnostic purposes, if necessary
        !
        if ( qmix > qss ) then
          rl = wlhv - lv1*tmix
          cpm = cpd*(d_one+0.887_rkx*qmix)
          dssdt = qss*dlnesliq(tmix)
          dq = (qmix-qss)/(d_one+rl*dssdt/cpm)
          tmix = tmix + rl*rcpd*dq
          qmix = qmix - dq
          tlcl = tmix
        else
          qmix = max(qmix,d_zero)
          emix = qmix*pmix/(0.622_rkx+qmix)
          tdpt = tdewliq(emix)
          tlcl = tdpt - (0.212_rkx+1.571e-3_rkx*(tdpt-tzero) - &
                         4.36e-4_rkx*(tmix-tzero))*(tmix-tdpt)
          tlcl = min(tlcl,tmix)
        end if
        tvlcl = tlcl*(d_one + ep1*qmix)
        zlcl = zmix + (tlcl-tmix)/gdry
        findklcl2: &
        do nk = lc, kl
          klcl = nk
          if ( zlcl <= z0(nk,np) ) then
            exit findklcl2
          end if
        end do findklcl2
        klcl = max(2,klcl)
        k = klcl - 1
        dlp = (zlcl-z0(k,np))/(z0(klcl,np)-z0(k,np))
        !
        ! Estimate environmental temperature and mixing ratio at the lcl
        !
        tenv = tg(k) + (tg(klcl)-tg(k))*dlp
        qenv = qg(k) + (qg(klcl)-qg(k))*dlp
        tven = tenv*(d_one + ep1*qenv)
        plcl = p0(k,np) + (p0(klcl,np)-p0(k,np))*dlp
        theteu(k) = tmix*(p00/pmix)**(0.2854_rkx*(d_one-0.28_rkx*qmix))* &
               exp((c1/tlcl-c2)*qmix*(d_one+c3*qmix))
        !
        ! Compute adjusted abe(abeg).
        !
        abeg = d_zero
        do nk = k, ltopm1
          nk1 = nk + 1
          theteu(nk1) = theteu(nk)
          call tpmix2dd(p0(nk1,np),theteu(nk1),tgu(nk1),qgu(nk1))
          tvqu(nk1) = tgu(nk1)*(d_one + ep1*qgu(nk1)-qliq(nk1)-qice(nk1))
          if ( nk == k ) then
            dzz = z0(klcl,np) - zlcl
            dilbe = ((tvlcl+tvqu(nk1))/(tven+tvg(nk1))-d_one)*dzz
          else
            dzz = dza(nk)
            dilbe = ((tvqu(nk)+tvqu(nk1))/(tvg(nk)+tvg(nk1))-d_one)*dzz
          end if
          if ( dilbe > d_zero ) abeg = abeg + dilbe*egrav
          !
          ! Dilute by entrainment by the rate as original updraft
          !
          thteeg(nk1) = envirtht(p0(nk1,np),tg(nk1),qg(nk1))
          theteu(nk1) = theteu(nk1)*ddilfrc(nk1) + &
                        thteeg(nk1)*(d_one-ddilfrc(nk1))
        end do
        !
        ! Assume at least 90% of cape (abe) is removed by convection during
        ! the period timec
        !
        if ( noitr == 1 ) then
          exit iter
        end if
        dabe = max(abe-abeg, 0.1_rkx*abe)
        fabe = abeg/abe
        if ( fabe > d_one .and. ishall == 0 ) then
          ishall = 2
          cycle modelpoints
        end if
        if ( ncount /= 1 ) then
          if ( abs(ainc-aincold) < 0.0001_rkx ) then
            noitr = 1
            ainc = aincold
            cycle iter
          end if
          dfda = (fabe-fabeold)/(ainc-aincold)
          if ( dfda > d_zero ) then
            noitr = 1
            ainc = aincold
            cycle iter
          end if
        end if
        aincold = ainc
        fabeold = fabe
        topomg = (udr(ltop)-uer(ltop))*dp(ltop)*emsd(ltop)
        if ( abs(topomg-omg(ltop)) > 1.0e-3_rkx .and. ncount > 2 ) then
          write (stderr, *) 'POSSIBLE INSTABILITY IN KF CODE'
          write (stderr, *) 'MASS DOES NOT BALANCE IN KF SCHEME'
          write (stderr, *) 'NCOUNT = ', ncount
          if ( ncount == maxiter ) istop = 1
          iprnt = .true.
        else
          iprnt = .false.
        end if
        if ( ainc/aincmx > 0.999_rkx .and. fabe > 1.05_rkx-stab ) then
          exit iter
        end if
        if ( fabe <= 1.05_rkx-stab .and. fabe >= 0.95_rkx-stab ) then
          exit iter
        else
          if ( ncount == maxiter ) exit iter
          !
          ! If more than 10% of the original cape remains, increase the
          ! convective mass flux by the factor ainc:
          !
          if ( abs(fabe) < dlowval ) then
            ainc = ainc*d_half
          else
            if ( dabe < 1.0e-4_rkx ) then
              noitr = 1
              ainc = aincold
              cycle iter
            else
              ainc = ainc*stab*abe/dabe
            end if
          end if
          ainc = min(aincmx,ainc)
          ! If ainc becomes very small, effects of convection ! jsk mods
          ! will be minimal so just ignore it                 ! jsk mods
          if ( ainc < 0.05_rkx ) then
            ishall = 2
            cycle modelpoints
          end if
          tder = tder2*ainc
          pptflx = pptfl2*ainc
          do nk = 1, ltop
            umf(nk) = umf2(nk)*ainc
            dmf(nk) = dmf2(nk)*ainc
            detlq(nk) = detlq2(nk)*ainc
            detic(nk) = detic2(nk)*ainc
            udr(nk) = udr2(nk)*ainc
            uer(nk) = uer2(nk)*ainc
            der(nk) = der2(nk)*ainc
            ddr(nk) = ddr2(nk)*ainc
          end do
          !
          ! Go back up for another iteration.
          !
        end if
      end do iter
      ! Get the cloud fraction for layer NK+1=NK1
      !
      ! Xu, K.-M., and S. K. Krueger:
      !   Evaluation of cloudiness parameterizations using a cumulus
      !   ensemble model, Mon. Wea. Rev., 119, 342-367, 1991.
      !
      if ( kf_cldrad ) then
        !
        ! Multiscale KF (Alapaty et al. (2012), Herwehe et al. (2014)):
        ! cover 0.14 (deep) or 0.07 (shallow) times log(1+500 mfu), at
        ! least 0.01 where the updraft has mass flux, and kf_cldwfac
        ! times the condensate of the undiluted updraft as in-cloud
        ! water (g m-3).
        !
        do nk = klcl-1, ltop1
          umf_new = umf(nk)/dxsq
          if ( umf_new > d_zero ) then
            if ( ishall == 1 ) then
              xcldfra = 0.07_rkx*log(d_one+500.0_rkx*umf_new)
              xcldfra = min(max(xcldfra,0.01_rkx),0.2_rkx)
              cldfra_sh_kf(nk,np) = xcldfra
            else
              xcldfra = 0.14_rkx*log(d_one+500.0_rkx*umf_new)
              xcldfra = min(max(xcldfra,0.01_rkx),0.6_rkx)
              cldfra_dp_kf(nk,np) = xcldfra
            end if
            cldlwc_kf(nk,np) = kf_cldwfac*d_1000*p0(nk,np) / &
              (rdry*t0(nk,np))*max(qliq(nk)+qice(nk),d_zero)
          end if
        end do
      else if ( ishall == 1 )  then
        do nk = klcl-1, ltop1
          umf_new = umf(nk)/dxsq
          xcldfra = cu_cloud_fraction(iconvcf,2,umf_new,z0(nk,np), &
            abs(z0(min(nk+1,kz),np)-z0(nk,np)),kfac_deep,kfac_shal,k2_const)
          cldfra_sh_kf(nk,np) = xcldfra
          cldlwc_kf(nk,np) = cu_cloud_water(umf_new,qliq(nk)+qice(nk), &
            wu(nk),xcldfra)
        end do
      else
        do nk = klcl-1, ltop1
          umf_new = umf(nk)/dxsq
          xcldfra = cu_cloud_fraction(iconvcf,1,umf_new,z0(nk,np), &
            abs(z0(min(nk+1,kz),np)-z0(nk,np)),kfac_deep,kfac_shal,k2_const)
          cldfra_dp_kf(nk,np) = xcldfra
          cldlwc_kf(nk,np) = cu_cloud_water(umf_new,qliq(nk)+qice(nk), &
            wu(nk),xcldfra)
        end do
      end if
      !
      ! Detrained condensate and mass per unit mass of the layer
      !
      do nk = 1, ltop
        qdetr_kf(nk,np) = (detlq(nk)+detic(nk))*emsd(nk)
        qdetrl_kf(nk,np) = detlq(nk)*emsd(nk)
        adetr_kf(nk,np) = udr(nk)*emsd(nk)
      end do
      !
      ! Compute hydrometeor tendencies as is done for t, qv
      !
      ! frc2 is the fraction of total condensate      !  ppt fb mods
      ! generated that goes into precipitiation       !  ppt fb mods
      !
      ! Redistribute hydormeteors according to the final mass-flux values:
      !
      if ( cpr > d_zero ) then
        frc2 = pptflx/(cpr*ainc) !  ppt fb mods
      else
        frc2 = d_zero
      end if
      do nk = 1, ltop
        qlpa(nk) = ql0(nk,np)
        qipa(nk) = qi0(nk,np)
        qrpa(nk) = qr0(nk,np)
        qspa(nk) = qs0(nk,np)
        rainfb(nk) = pptliq(nk,np)*ainc*fbfrc*frc2   !  ppt fb mods
        snowfb(nk) = pptice(nk,np)*ainc*fbfrc*frc2   !  ppt fb mods
      end do
      do ntc = 1, nstep
        !
        ! Assign hydrometeors concentrations at the top and bottom of each layer
        ! based on the sign of omega
        !
        do nk = 1, ltop
          qlfxin(nk) = d_zero
          qlfxout(nk) = d_zero
          qifxin(nk) = d_zero
          qifxout(nk) = d_zero
          qrfxin(nk) = d_zero
          qrfxout(nk) = d_zero
          qsfxin(nk) = d_zero
          qsfxout(nk) = d_zero
        end do
        do nk = 2, ltop
          if ( omg(nk) <= d_zero ) then
            qlfxin(nk) = -fxm(nk)*qlpa(nk-1)
            qifxin(nk) = -fxm(nk)*qipa(nk-1)
            qrfxin(nk) = -fxm(nk)*qrpa(nk-1)
            qsfxin(nk) = -fxm(nk)*qspa(nk-1)
            qlfxout(nk-1) = qlfxout(nk-1) + qlfxin(nk)
            qifxout(nk-1) = qifxout(nk-1) + qifxin(nk)
            qrfxout(nk-1) = qrfxout(nk-1) + qrfxin(nk)
            qsfxout(nk-1) = qsfxout(nk-1) + qsfxin(nk)
          else
            qlfxout(nk) = fxm(nk)*qlpa(nk)
            qifxout(nk) = fxm(nk)*qipa(nk)
            qrfxout(nk) = fxm(nk)*qrpa(nk)
            qsfxout(nk) = fxm(nk)*qspa(nk)
            qlfxin(nk-1) = qlfxin(nk-1) + qlfxout(nk)
            qifxin(nk-1) = qifxin(nk-1) + qifxout(nk)
            qrfxin(nk-1) = qrfxin(nk-1) + qrfxout(nk)
            qsfxin(nk-1) = qsfxin(nk-1) + qsfxout(nk)
          end if
        end do
        !
        ! Update the hydrometeor concentration values at each level
        !
        do nk = 1, ltop
          qlpa(nk) = qlpa(nk)+(qlfxin(nk)+detlq(nk)-qlfxout(nk))*dtime*emsd(nk)
          qipa(nk) = qipa(nk)+(qifxin(nk)+detic(nk)-qifxout(nk))*dtime*emsd(nk)
          qrpa(nk) = qrpa(nk)+(qrfxin(nk)-qrfxout(nk)+rainfb(nk))*dtime*emsd(nk)
          qspa(nk) = qspa(nk)+(qsfxin(nk)-qsfxout(nk)+snowfb(nk))*dtime*emsd(nk)
        end do
      end do
      do nk = 1, ltop
        qlg(nk) = qlpa(nk)
        qig(nk) = qipa(nk)
        qrg(nk) = qrpa(nk)
        qsg(nk) = qspa(nk)
      end do
      !
      ! Clean things up, calculate convective feedback tendencies for this
      ! grid point
      !
      if ( iprnt ) then
        write(stderr,1080) lfs,ldb,ldt,timec,timec,nstep,ncount,fabe,ainc
      end if
      !
      ! Send final parameterized values to output files
      !
      if ( iprnt .or. istop == 1 ) then
        write(stdout,*)
        write(stdout,*) 'P(LC), DTP, WKL, WKLCL =',p0(lc,np)/d_100, &
            tlcl+dtlcl+dtrh-tenv,wkl,wklcl
        write(stdout,*) 'TLCL, DTLCL, DTRH, TENV =',tlcl,dtlcl,    &
            dtrh,tenv
        write(stdout,1025) klcl,zlcl,dtlcl,ltop,p0(ltop,np),iflag,    &
            tmix-tzero,pmix,qmix,abe
1025  format(5X,' KLCL=',I2,' ZLCL=',F7.1,'M',                            &
          ' DTLCL=',F5.2,' LTOP=',I2,' P0(LTOP)=',-2PF5.1,'MB FRZ LV=',   &
          I2,' TMIX=',0PF4.1,1X,'PMIX=',-2PF6.1,' QMIX=',3PF5.1,          &
          ' CAPE=',0PF7.1)
        write(stdout,1030) p0(let,np)/d_100,p0(ltop,np)/d_100, &
            vmflcl,plcl/d_100,wlcl,cldhgt(lc)
1030  format(' ',' P0(LET) = ',F6.1,' P0(LTOP) = ',F6.1,' VMFLCL =',    &
        E12.3,' PLCL =',F6.1,' WLCL =',F6.3,' CLDHGT =',F8.1)
        write(stdout,1035) pef,pefcbh,lc,let,wkl,vws
        write(stdout,*) 'PRECIP EFFICIENCY =', peff
        write(stdout,1080) lfs,ldb,ldt,timec,timec,nstep,ncount,fabe,ainc
        write(stdout,'(16a8)') '  P  ','   DP ',' DT K/D ',' DR K/D ',   &
                '   OMG  ', ' DOMGDP ','   UMF  ','   UER  ','   UDR  ', &
                '   DMF  ','   DER  ','   DDR  ','   EMS  ','    W0  ',  &
                '  DETLQ ',' DETIC '
        do nk = 1, ltop
          k = ltop - nk + 1
          dtt = (tg(k)-t0(k,np))*86400.0_rkx/timec
          rl = wlhv - lv1*tg(k)
          dr = -(qg(k)-q0(k,np))*rl*86400.0_rkx/(timec*cpd)
          udfrc = udr(k)*timec*emsd(k)
          uefrc = uer(k)*timec*emsd(k)
          ddfrc = ddr(k)*timec*emsd(k)
          defrc = -der(k)*timec*emsd(k)
          write(stdout,1075) p0(k,np)/d_100,dp(k)/d_100,dtt,dr,omg(k),     &
           domgdp(k)*1.0e4_rkx, umf(k)/1.0e6_rkx,uefrc,udfrc,dmf(k)/1.0e6_rkx, &
           defrc,ddfrc,ems(k)/1.0e11_rkx,w0avg(k,np)*1.0e2_rkx,             &
           detlq(k)*timec*emsd(K)*1.0e3_rkx,detic(k)*timec*emsd(k)*1.0e3_rkx
   1075   format(F8.2,3(F8.2),2(F8.3),F8.2,2F8.3,F8.2,6F8.3)
        end do
        write(stdout,1085) 'K','P','Z','T0','TG','DT','TU','TD','Q0','QG', &
                    'DQ','QU','QD','QLG','QIG','QRG','QSG','RH0','RHG'
        do nk = 1, kl
          k = kx - nk + 1
          dtt = tg(k) - t0(k,np)
          tuc = tu(k) - tzero
          if ( k < lc .or. k > ltop ) tuc = d_zero
          tdc = tz(k)-tzero
          if ( (k < ldb .or. k > ldt) .and. k /= lfs ) tdc = d_zero
          if ( t0(k,np) < tzero ) then
            es = esatliq(tg(k))
          else
            es = esatliq(tg(k))
          end if
          qgs = es*0.622_rkx/(p0(k,np)-es)
          rh0 = min(q0(k,np)/qes(k,np),d_one)
          rhg = min(qg(k)/qgs,d_one)
          write(stdout,1090) k,p0(k,np)/d_100,z0(k,np),t0(k,np)-tzero, &
                  tg(k)-tzero,dtt,tuc,tdc,q0(k,np)*d_1000,qg(k)*d_1000,   &
                  (qg(k)-q0(k,np))*d_1000,qu(k)*d_1000,QD(K)*d_1000,    &
                  qlg(k)*d_1000,qig(k)*d_1000,qrg(k)*d_1000,         &
                  qsg(k)*d_1000,rh0,rhg
   1090   format(I3,F7.2,F7.0,10F7.2,4F7.3,2F8.3)
        end do
        !
        ! If calculations above show an error in the mass budget, print out a
        ! to be used later for diagnostic purposes, THEN abort run.
        !
        do nk = 1, kl
          k = kl - nk + 1
          write(stdout,'(8f11.3)') p0(k,np)/d_100,t0(k,np)-tzero, &
                  q0(k,np)*d_1000,u0(k,np),v0(k,np),w0avg(k,np)*d_100, &
                  dp(k),tke(k,np)
        end do
        if ( istop == 1 ) then
          write(stderr,*) 'AT I = ', imap(np), ', J = ', jmap(np)
          call fatal(__FILE__,__LINE__,'KAIN-FRITSCH, istop=1, diags')
        end if
      end if
      !
      ! Evaluate moisture budget
      !
      qinit = d_zero
      qfnl = d_zero
      do nk = 1, ltop
        qinit = qinit + (q0(nk,np)+ql0(nk,np)+qi0(nk,np)+ &
                         qr0(nk,np)+qs0(nk,np))*ems(nk)/dxsq
        qfnl = qfnl + (qg(nk)+qlg(nk)+qig(nk)+qrg(nk)+qsg(nk))*ems(nk)/dxsq
      end do
      qfnl = qfnl + pptflx*(d_one-fbfrc)*timec/dxsq  !  ppt fb mods
      err2 = (qfnl-qinit)*d_100/qinit
      if ( abs(err2) > 0.10_rkx .and. istop == 0 ) then
        istop = 1
        iprnt = .true.
        write(stdout,1110) qinit, qfnl, err2
        write(stdout,'(a,2f12.3)') 'FBFRC, PPTFLX = ',fbfrc,(pptflx*timec)/dxsq
        write(stdout,'(a,i6,a,i2)') 'LEVELS = ', kl,', ISHALLOW = ',ishall
        write(stdout,'(a,i2)') 'NCOUNT : ',ncount
        do nk = 1, kl
          k = kl - nk + 1
          write(stdout,'(7f12.3)') p0(k,np)/d_100,t0(k,np)-tzero, &
                  u0(k,np),v0(k,np),w0avg(k,np),dp(k)/d_100,tke(k,np)
          write(stdout,'(a,5f12.3)') 'INITIAL : ', &
                  q0(k,np)*d_1000,ql0(k,np)*d_1000, &
                  qi0(k,np)*d_1000,qr0(k,np)*d_1000,qs0(k,np)*d_1000
          write(stdout,'(a,5f12.3)') 'FINAL   : ', &
                  qg(k)*d_1000,qlg(k)*d_1000, &
                  qig(k)*d_1000,qrg(k)*d_1000,qsg(k)*d_1000
        end do
      end if
      if ( pptflx > d_zero ) then
        relerr = err2*qinit/(pptflx*timec)
      else
        relerr = d_zero
      end if
      if ( iprnt .and. relerr > dlowval ) then
        write(stdout,'(a,f9.3,a)') &
                ' MOISTURE ERROR AS FUNCTION OF TOTAL PPT = ', relerr, '%'
        write(stdout,*) 'TDER, CPR, TRPPT = ', tder, cpr*ainc, trppt*ainc
      end if
      pratec(np) = pptflx*(d_one-fbfrc)/dxsq
      ! The precipitation reaches the ground liquid if the downdraft has
      ! taken the latent heat to melt it. Else the frozen part of the
      ! precipitation generated in the updraft melts falling through the
      ! layers above freezing, which give the latent heat and cool at most
      ! to the freezing point: what is left reaches the ground frozen.
      if ( .not. lmelt ) then
        pptfrz = d_zero
        ppttot = d_zero
        do nk = klcl, ltop
          pptfrz = pptfrz + pptice(nk,np)
          ppttot = ppttot + pptliq(nk,np) + pptice(nk,np)
        end do
        if ( ppttot > d_zero ) then
          psolid(np) = pratec(np)*min(pptfrz/ppttot,d_one)
        end if
        do nk = min(ml,kx), 1, -1
          if ( psolid(np) <= d_zero ) exit
          if ( tg(nk) <= tzero ) cycle
          cpm = cpd*(d_one + 0.887_rkx*qg(nk))
          ! Melting rate, kg/m2/s
          rmelt = min(psolid(np), &
                      cpm*(tg(nk)-tzero)*ems(nk)/(dxsq*wlhf*timec))
          tg(nk) = tg(nk) - rmelt*wlhf*timec*dxsq/(cpm*ems(nk))
          psolid(np) = psolid(np) - rmelt
        end do
      end if
      !
      ! Feedback to resolvable scale tendencies.
      !
      ! If the advective time period (timec) is less than specified minimum
      ! timec, allow feedback to occur only during timec.
      !
      do k = 1, kx
        !
        ! If hydrometeors are not allowed, they must be evaporated or sublimated
        ! and fed back as vapor, along with associated changes in temperature.
        ! Note:  this will introduce changes in the convective temperature and
        ! water vapor feedback tendencies and may lead to supersaturated value
        ! of qg.
        !
        ! If ice phase is not allowed, melt all frozen hydrometeors.
        !
        if ( .not. f_qi .and. warm_rain ) then
          cpm = cpd*(d_one + 0.887_rkx*qg(k))
          tg(k) = tg(k) - (qig(k)+qsg(k))*wlhf/cpm
          dqcdt(k,np) = (qlg(k)+qig(k)-ql0(k,np)-qi0(k,np))/timec
          dqidt(k,np) = d_zero
          dqrdt(k,np) = (qrg(k)+qsg(k)-qr0(k,np)-qs0(k,np))/timec
          dqsdt(k,np) = d_zero
        else if ( .not. f_qi .and. .not. warm_rain ) then
          !
          ! If ice phase is allowed, but mixed phase is not, melt frozen
          ! hydrometeors below the melting level, freeze liquid water above
          ! the melting level
          !
          cpm = cpd*(d_one + 0.887_rkx*qg(k))
          if ( k <= ml ) then
            tg(k) = tg(k) - (qig(k)+qsg(k))*wlhf/cpm
          else if ( k > ml ) then
            tg(k) = tg(k) + (qlg(k)+qrg(k))*wlhf/cpm
          end if
          dqcdt(k,np) = (qlg(k)+qig(k)-ql0(k,np)-qi0(k,np))/timec
          dqidt(k,np) = d_zero
          dqrdt(k,np) = (qrg(k)+qsg(k)-qr0(k,np)-qs0(k,np))/timec
          dqsdt(k,np) = d_zero
        else if ( f_qi ) then
          !
          ! If mixed phase hydrometeors are allowed, feed back convective
          ! tendencies of hydrometeors directly.
          !
          dqcdt(k,np) = (qlg(k)-ql0(k,np))/timec
          dqidt(k,np) = (qig(k)-qi0(k,np))/timec
          dqrdt(k,np) = (qrg(k)-qr0(k,np))/timec
          if ( f_qs ) then
            dqsdt(k,np) = (qsg(k)-qs0(k,np))/timec
          else
            dqidt(k,np) = dqidt(k,np) + (qsg(k)-qs0(k,np))/timec
          end if
        else
          call fatal(__FILE__,__LINE__, &
              'KAIN-FRITSCH, THIS COMBINATION OF IMOIST,&
             & IEXICE, IICE NOT ALLOWED')
        end if
        dtdt(k,np) = (tg(k)-t0(k,np))/timec
        dqdt(k,np) = (qg(k)-q0(k,np))/timec
      end do
      ktop(np) = ltop
      kbot(np) = lcl
      if ( istop == 1 ) then
        call fatal(__FILE__,__LINE__,'MODEL STOPS')
      end if
    end do modelpoints

1035 format(1X,'PEF(WS)=',F5.2,'(CB)=',F5.2,'LC,LET=',2I3,'WKL=', &
            F6.3,'VWS=',F5.2)
1080 format(2X,'LFS,LDB,LDT =',3I3,' TIMEC, TADVEC, NSTEP=',      &
            2(1X,F8.2),I3,' NCOUNT, FABE, AINC=',I2,1X,F6.3,F6.2)
1085 format(A3,16A7,2A8)
1110 format(' ','INITIAL WATER =',E12.5,' FINAL WATER =',E12.5,   &
            ' TOTAL WATER CHANGE =',F8.2,'%')

    contains

    pure integer(ik4) function inrange(iv,f,l) result(ind)
      implicit none
      integer(ik4), intent(in) :: iv, f, l
      ind = max(f, min(l,int(iv)))
    end function inrange

    subroutine tpmix2(p,thes,tu,qu,qliq,qice,qnewlq,qnewic)
      implicit none
      real(rkx), intent(in) :: p, thes
      real(rkx), intent(out) :: qnewlq, qnewic
      real(rkx), intent(inout) :: tu, qu, qliq, qice
      real(rkx) :: tp, qq, bth, tth, pp
      real(rkx) :: t00, t10, t01, t11
      real(rkx) :: q00, q10, q01, q11
      real(rkx) :: temp, qs, qnew, dq, qtot, rll, cpp
      integer(ik4) :: iptb, ithtb
      !
      !*************************************
      ! scaling pressure and tt table index
      !*************************************
      !
      tp = max((p-plutop),d_zero) * rdpr
      qq = tp - int(tp)
      iptb = inrange(int(tp)+1,1,kfnp-1)
      !
      !*********************************
      ! base and scaling factor for the
      ! scaling the and tt table index
      !*********************************
      !
      bth = (the0k(iptb+1) - the0k(iptb))*qq+the0k(iptb)
      tth = (thes-bth) * rdthk
      pp = tth - aint(tth)
      ithtb = inrange(int(tth)+1,1,kfnt-1)

      t00 = ttab(ithtb  ,iptb  )
      t10 = ttab(ithtb+1,iptb  )
      t01 = ttab(ithtb  ,iptb+1)
      t11 = ttab(ithtb+1,iptb+1)

      q00 = qstab(ithtb  ,iptb  )
      q10 = qstab(ithtb+1,iptb  )
      q01 = qstab(ithtb  ,iptb+1)
      q11 = qstab(ithtb+1,iptb+1)
      !
      !********************
      ! parcel temperature
      !********************
      !
      temp = (t00 + (t10-t00)*pp + (t01-t00)*qq + (t00-t10-t01+t11)*pp*qq)
      qs = (q00 + (q10-q00)*pp + (q01-q00)*qq + (q00-q10-q01+q11)*pp*qq)
      dq = qs-qu
      if ( dq <= d_zero ) then
        qnew = qu-qs
        qu = qs
      else
        !
        ! If the parcel is subsaturated, temperature and mixing ratio must be
        ! adjusted.  If liquid water is present, it is allowed to evaporate
        !
        qnew = d_zero
        qtot = qliq + qice
        !
        ! if there is enough liquid or ice to saturate the parcel, temp stays
        ! at its wet bulb value, vapor mixing ratio is at saturated level, and
        ! the mixing ratios of liquid and ice are adjusted to make up the
        ! original saturation deficit
        ! Otherwise, any available liq or ice vaporizes and appropriate
        ! adjustments to parcel temp; vapor, liquid, and ice mixing ratios
        ! are made.
        !
        ! Subsaturated values only occur in calculations involving various
        ! mixtures of updraft and environmental air for estimation of
        ! entrainment and detrainment.
        ! For these purposes, assume that reasonable estimates can be given
        ! using liquid water saturation calculations only - i.e., ignore the
        ! effect of the ice phase in this process only
        ! will not affect conservative properties
        !
        if ( qtot >= dq ) then
          qliq = qliq - dq*qliq/(qtot+1.0e-10_rkx)
          qice = qice - dq*qice/(qtot+1.0e-10_rkx)
          qu = qs
        else
          rll = wlhv - lv1*temp
          cpp = cpd*(d_one+0.89_rkx*qu)
          if ( qtot < 1.0e-10_rkx ) then
            ! If no liquid water or ice is available, temperature is given by:
            temp = temp + rll*(dq/(d_one+dq))/cpp
          else
            !
            ! If some liq water/ice is available, but not enough to achieve
            ! saturation, the temperature is given by:
            !
            temp = temp + rll*((dq-qtot)/(d_one+dq-qtot))/cpp
            qu = qu + qtot
            qtot = d_zero
            qliq = d_zero
            qice = d_zero
          end if
        end if
      end if
      tu = temp
      qnewlq = qnew
      qnewic = d_zero
    end subroutine tpmix2

    subroutine dtfrznew(tu,p,thteu,qu,qfrz,qice)
      implicit none
      real(rkx), intent(in) :: p, qfrz
      real(rkx), intent(inout) :: tu, thteu, qu, qice
      real(rkx) :: rlc, rls, rlf, cpp, a, dtfrz, es, qs, dqevap, pii
      !
      ! Allow the freezing of liquid water in the updraft to proceed as an
      ! approximately linear function of temperature in the temperature range
      ! ttfrz to tbfrz
      ! For colder temperatures, freeze all liquid water
      ! Thermodynamic properties are still calculated with respect to liquid
      ! water to allow the use of lookup table to extract tmp from thetae
      !
      rlc = 2.5e6_rkx - 2369.276_rkx*(tu-tzero)
      rls = 2833922.0_rkx - 259.532_rkx*(tu-tzero)
      rlf = rls - rlc
      cpp = cpd*(d_one + 0.89_rkx*qu)
      !
      ! a = d(es)/dt is that calculated from Buck (1981) emperical formulas
      ! for saturation vapor pressure
      !
      a = dlnesliq(tu)
      dtfrz = rlf*qfrz/(cpp+rls*qu*a)
      tu = tu + dtfrz

      es = esatliq(tu)
      qs = es*0.622_rkx/(p-es)
      !
      ! Freezing warms the air and it becomes unsaturated
      ! Assume that some of the liquid water that is available for freezing
      ! evaporates to maintain saturation
      ! Since this water has already been transferred to the ice category,
      ! subtract it from ice concentration, THEN set updraft mixing ratio
      ! at the new temperature to the saturation value
      !
      dqevap = qs - qu
      if ( dqevap > d_zero ) dqevap = min(qice,dqevap)
      if ( dqevap < d_zero ) dqevap = max(-qu,dqevap)
      qice = qice - dqevap
      qu = qu + dqevap
      pii = (p00/p)**(0.2854_rkx*(d_one-0.28_rkx*qu))
      thteu = tu*pii*exp((c1/tu-c2)*qu*(d_one+c3*qu))
    end subroutine dtfrznew
    !
    ! 9/18/88...this precipitation fallout scheme is based on the scheme us
    ! by Ogura and Cho (1973).  Liquid water fallout from a parcel is cal-
    ! culated using the equation dq=-rate*q*dt, but to simulate a quasi-
    ! continuous process, and to eliminate a dependency on vertical
    ! resolution this is expressed as q=q*exp(-rate*dz).
    !
    subroutine condload(qliq,qice,wtw,dz,boterm,enterm,qnewlq, &
                        qnewic,qlqout,qicout)
      implicit none
      real(rkx), intent(in) :: dz, boterm, enterm
      real(rkx), intent(inout) :: qlqout, qicout, wtw
      real(rkx), intent(inout) :: qliq, qice, qnewlq, qnewic
      real(rkx) :: qtot, qnew, qest, g1, wavg, conv, ratio3
      real(rkx) :: oldq, ratio4, dq, pptdrg
      !
      ! - note that only 60% of the fresh condensate is is allowed to
      !   participate in the conversion process...
      !
      real(rkx), parameter :: convfac = 0.4_rkx

      qtot = qliq + qice
      qnew = qnewlq + qnewic
      !
      ! Estimate the vertical velocity so that an average vertical velocity
      ! be calculated to estimate the time required for ascent between model
      ! levels...
      !
      qest = d_half*(qtot+qnew)
      g1 = wtw + boterm - enterm - d_two*egrav*dz*qest/1.5_rkx
      if ( g1 < d_zero ) g1 = d_zero
      wavg = d_half * (sqrt(wtw) + sqrt(g1))
      conv = kf_convrate * dz/wavg ! KF90  Eq. 9
      !
      ! ratio3 is the fraction of liquid water in fresh condensate, ratio4 is
      ! the fraction of liquid water in the total amount of condensate involv
      ! in the precipitation process
      !
      ratio3 = qnewlq / (qnew+1.0e-8_rkx)
      qtot = qtot + (d_one-convfac)*qnew
      oldq = qtot
      ratio4 = ((d_one-convfac)*qnewlq + qliq) / (qtot+1.0e-8_rkx)
      if ( conv > 25.0_rkx ) then
        qtot = 0.0_rkx
      else
        qtot = qtot * exp(-conv) ! KF90  Eq. 9
      end if
      !
      ! Determine the amount of precipitation that falls out of the updraft
      ! parcel at this level...
      !
      dq = oldq - qtot
      qlqout = ratio4 * dq
      qicout = (d_one-ratio4) * dq
      !
      ! Estimate the mean load of condensate on the updraft in the layer, cal
      ! late vertical velocity
      !
      pptdrg = d_half * (oldq + qtot - 0.2_rkx*qnew)
      wtw = wtw + boterm - enterm - d_two*egrav*dz*pptdrg/1.5_rkx
      if ( abs(wtw) < 1.0e-4_rkx) wtw = 1.0e-4_rkx
      !
      ! Determine the new liquid water and ice concentrations including losses
      ! due to precipitation and gains from condensation...
      !
      qliq = ratio4*qtot + ratio3*convfac*qnew
      qice = (d_one-ratio4)*qtot + (d_one-ratio3)*convfac*qnew
      qnewlq = d_zero
      qnewic = d_zero
    end subroutine condload
    !
    ! GAUSSIAN TYPE MIXING PROFILE
    !
    ! THIS SUBROUTINE INTEGRATES THE AREA UNDER THE CURVE IN THE GAUSSIAN
    ! DISTRIBUTION...THE NUMERICAL APPROXIMATION TO THE INTEGRAL IS TAKEN FROM
    ! "HANDBOOK OF MATHEMATICAL FUNCTIONS WITH FORMULAS, GRAPHS AND
    !  MATHEMATICS TABLES"
    ! ED. BY ABRAMOWITZ AND STEGUN, NATL BUREAU OF STANDARDS APPLIED
    ! MATHEMATICS SERIES.  JUNE, 1964., MAY, 1968.
    !                        JACK KAIN
    !                          7/6/89
    ! Solves for KF90 Eq. 2
    !
    subroutine prof5(eq,ee,ud)
      implicit none
      real(rkx), intent(in) :: eq
      real(rkx), intent(inout) :: ee, ud
      real(rkx) :: y, ey, e45, t1, t2, c1, c2

      real(rkx), parameter :: sqrt2p = 2.506628_rkx
      real(rkx), parameter :: a1 = 0.4361836_rkx
      real(rkx), parameter :: a2 = -0.1201676_rkx
      real(rkx), parameter :: a3 = 0.9372980_rkx
      real(rkx), parameter :: p = 0.33267_rkx
      real(rkx), parameter :: sigma = 0.166666667_rkx
      real(rkx), parameter :: fe = 0.202765151_rkx
      y = 6.0_rkx*eq - 3.0_rkx
      ey = exp(y*y/(-d_two))
      e45 = exp(-4.5_rkx)
      t2 = d_one / (d_one + p*abs(y))
      t1 = 0.500498_rkx
      c1 = a1*t1 + a2*t1*t1 + a3*t1*t1*t1
      c2 = a1*t2 + a2*t2*t2 + a3*t2*t2*t2
      if ( y >= d_zero ) then
        ee = sigma * (d_half*(sqrt2p-e45*c1-ey*c2) + &
                sigma*(e45-ey))-e45*eq*eq*d_half
        ud = sigma * (d_half*(ey*c2-e45*c1) + &
                sigma*(e45-ey)) - e45*(d_half+eq*eq*d_half - eq)
      else
        ee = sigma * (d_half*(ey*c2-e45*c1) + sigma*(e45-ey)) - e45*eq*eq*d_half
        ud = sigma * (d_half*(sqrt2p-e45*c1-ey*c2) + &
                sigma*(e45-ey)) - e45*(d_half+eq*eq*d_half - eq)
      end if
      ee = ee/fe
      ud = ud/fe
    end subroutine prof5

    subroutine tpmix2dd(p,thes,ts,qs)
      implicit none
      real(rkx), intent(in) :: p, thes
      real(rkx), intent(inout) :: ts, qs
      real(rkx) :: tp, qq, bth, tth, pp
      real(rkx) :: t00, t10, t01, t11
      real(rkx) :: q00, q10, q01, q11
      integer(ik4) :: iptb, ithtb
      !***************************************************************
      !
      !*************************************
      ! scaling pressure and tt table index
      !*************************************
      !
      tp = max((p-plutop),d_zero) * rdpr
      qq = tp - aint(tp)
      iptb = inrange(int(tp)+1,1,kfnp-1)
      !
      !**********************************
      ! base and scaling factor for the
      !**********************************
      !
      ! scaling the and tt table index
      !
      bth = (the0k(iptb+1)-the0k(iptb)) * qq + the0k(iptb)
      tth = (thes-bth) * rdthk
      pp = tth - aint(tth)
      ithtb = inrange(int(tth)+1,1,kfnt-1)

      t00 = ttab(ithtb  ,iptb  )
      t10 = ttab(ithtb+1,iptb  )
      t01 = ttab(ithtb  ,iptb+1)
      t11 = ttab(ithtb+1,iptb+1)

      q00 = qstab(ithtb  ,iptb  )
      q10 = qstab(ithtb+1,iptb  )
      q01 = qstab(ithtb  ,iptb+1)
      q11 = qstab(ithtb+1,iptb+1)
      !
      !************************************************
      ! parcel temperature and saturation mixing ratio
      !************************************************
      !
      ts = (t00 + (t10-t00)*pp + (t01-t00)*qq + (t00-t10-t01+t11)*pp*qq)
      qs = (q00 + (q10-q00)*pp + (q01-q00)*qq + (q00-q10-q01+q11)*pp*qq)
    end subroutine tpmix2dd

    pure real(rkx) function envirtht(p1,t1,q1) result(tht1)
      implicit none
      real(rkx), intent(in) :: p1, t1, q1
      real(rkx) :: ee
      real(rkx) :: tdpt, tsat, tht
      !
      !  Calculate environmental equivalent potential temperature
      !
      ! NOTE: Calculations for mixed/ice phase no longer used. jsk 8/00
      !        For example, KF90 Eq. 10 no longer used
      !
      ee = q1*p1 / (0.622_rkx+q1)
      tdpt = tdewliq(ee)
      tsat = tdpt - (0.212_rkx+1.571e-3_rkx*(tdpt-tzero) - &
                     4.36e-4_rkx*(t1-tzero))*(t1-tdpt)
      tht = t1*(p00/p1)**(0.2854_rkx*(d_one-0.28_rkx*q1))
      tht1 = tht*exp((c1/tsat-c2)*q1*(d_one+c3*q1))
    end function envirtht

  end subroutine kfpara
  !
  ! This subroutine is a lookup table.
  ! Given a series of series of saturation equivalent potential
  ! temperatures, the temperature is calculated.
  !
  subroutine kf_lutab
    implicit none
    integer(ik4) :: kp, it, itcnt
    real(rkx) :: dpr, temp, p, es, qs, pi, thes, tgues, &
            thgues, f0, t1, t0, f1, dtx, thtgs

    ! minimum starting temp
    real(rkx), parameter :: tmin = 150.0_rkx
    ! maximum bottom pressure (pascals)
    real(rkx), parameter :: pbot = 1.1e5_rkx
    ! equivalent potential temperature increment
    real(rkx), parameter :: dth = 1.0_rkx
    integer(ik4), parameter :: maxiter = 25

    ! top pressure (pascals)
    plutop = 5000.0 ! 50 mb
    ! pressure increment
    dpr = (pbot-plutop) / real(kfnp-1,rkx)
    !
    ! compute parameters
    !
    ! 1._over_(sat. equiv. theta increment)
    rdthk = d_one / dth
    ! 1._over_(pressure increment)
    rdpr = d_one / dpr
    !
    ! calculate the starting sat. equiv. theta
    !
    temp = tmin
    p = plutop - dpr
    do kp = 1, kfnp
      p = p + dpr
      es = esatliq(temp)
      qs = 0.622_rkx*es/(p-es)
      pi = (p00/p)**(0.2854_rkx*(d_one-0.28_rkx*qs))
      the0k(kp) = temp * pi * exp((c1/temp-c2)*qs*(d_one+c3*qs))
    end do
    !
    ! compute temperatures for each sat. equiv. potential temp.
    !
    p = plutop - dpr
    do kp = 1, kfnp
      thes = the0k(kp) - dth
      p = p + dpr
      do it = 1, kfnt
        ! define sat. equiv. pot. temp.
        thes = thes + dth
        ! iterate to find temperature
        ! find initial guess
        if ( it == 1 ) then
          tgues = tmin
        else
          tgues = ttab(it-1,kp)
        end if
        es = esatliq(tgues)
        qs = 0.622_rkx*es/(p-es)
        pi = (p00/p)**(0.2854_rkx*(d_one-0.28_rkx*qs))
        thgues = tgues * pi * exp((c1/tgues-c2)*qs*(d_one+c3*qs))
        f0 = thgues - thes
        t1 = tgues - d_half*f0
        t0 = tgues
        iter1: &
        do itcnt = 1, maxiter
          es = esatliq(t1)
          qs = 0.622_rkx*es/(p-es)
          pi = (p00/p)**(0.2854_rkx*(d_one-0.28_rkx*qs))
          thtgs = t1 * pi * exp((c1/t1-c2)*qs*(d_one+c3*qs))
          f1 = thtgs - thes
          if ( abs(f1) < atoler ) then
            exit iter1
          end if
          dtx = f1 * (t1-t0)/(f1-f0)
          t0 = t1
          f0 = f1
          t1 = t1 - dtx
          if ( itcnt == maxiter ) then
            write(stderr,*) 'CONVERGENCE NOT REACHED.'
            call fatal(__FILE__,__LINE__, &
              'CONVERGENCE NOT REACHED IN BUILDING LUTAB IN KF')
          end if
        end do iter1
        ttab(it,kp) = t1
        qstab(it,kp) = qs
      end do
    end do
  end subroutine kf_lutab

#include <saturation.inc>

end module mod_cu_kf
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
