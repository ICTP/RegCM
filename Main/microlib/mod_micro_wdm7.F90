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

module mod_micro_wdm7

  use mod_realkinds, only : rk8, rkx
  use mod_intkinds, only : ik4
  use mod_constants, only : cpd, cpi, cpv, cpw, d_half, d_zero, dlowval, &
    egrav, ep2, fourt, halfpi, m_euler, mathpi, onet, pisqr, rhoh2o, rhosnow, &
    rtice, rtwat, rtwat_rtice_r, rwat, secph, stdrho, tzero, wattp, wlhf, &
    wlhs, wlhv
  use mod_dynparam, only : ici1, ici2, idynamic, jci1, jci2, kz, kzm1, kzp1
  use mod_memutil, only : getmem
  use mod_runparams, only : ichem, dt, rdt, dtsec
  use mod_runparams, only : iqi, iqc, iqr, iqg, iqh, iqs, iqv
  use mod_runparams, only : cqn, cqc, cqr
  use mod_regcm_types, only : micro_2_mod, mod_2_micro
  implicit none

  private


  ! maximum time step for minor loops
  real(rkx), parameter :: dtcldcr = 120.0_rkx
  ! intercept parameter rain
  real(rkx), parameter :: n0r = 8.e6_rkx
  ! intercept parameter graupel
  real(rkx), parameter :: n0g = 4.e6_rkx
  ! intercept parameter hail
  real(rkx), parameter :: n0h = 4.e4_rkx
  ! a constant for terminal velocity of rain
  real(rkx), parameter :: avtr = 841.9_rkx
  ! a constant for terminal velocity of rain
  real(rkx), parameter :: bvtr = 0.8_rkx
  ! a constant for terminal velocity of graupel
  real(rkx), parameter :: avtg = 330.0_rkx
  ! a constant for terminal velocity of graupel
  real(rkx), parameter :: bvtg = 0.8_rkx
  ! a constant for terminal velocity of hail
  real(rkx), parameter :: avth = 285.0_rkx
  ! a constant for terminal velocity of hail
  real(rkx), parameter :: bvth = 0.8_rkx
  ! Air reference density
  real(rkx), parameter :: den0 = stdrho
  ! density of water
  real(rkx), parameter :: denr = rhoh2o
  ! Density of snow
  real(rkx), parameter :: dens = 100.0_rkx
  ! density of graupel
  real(rkx), parameter :: deng = 500.0_rkx
  ! density of hail
  real(rkx), parameter :: denh = 912.0_rkx
  ! 8 microm  in contrast to 10 micro m
  real(rkx), parameter :: r0 = 0.8e-5_rkx
  ! collection efficiency
  real(rkx), parameter :: peaut = 0.55_rkx
  ! maritime cloud in contrast to 3.e8 in tc80
  real(rkx), parameter :: xncr0 = 5.e7_rkx
  real(rkx), parameter :: xncr1 = 5.e8_rkx
  ! the dynamic viscosity kgm-1s-1
  real(rkx), parameter :: xmyu = 1.718e-5_rkx
  ! a constant for terminal velocity of snow
  real(rkx), parameter :: avts = 11.72_rkx
  ! a constant for terminal velocity of snow
  real(rkx), parameter :: bvts = 0.41_rkx
  ! maximum n0s (t=-90c unlimited)
  real(rkx), parameter :: n0smax = 1.e11_rkx
  ! limited maximum value for slope parameter of cloud water
  real(rkx), parameter :: lamdacmax = 5.0e5_rkx
  ! limited minimum value for slope parameter of cloud water
  real(rkx), parameter :: lamdacmin = 2.0e4_rkx
  ! limited maximum value for slope parameter of rain
  real(rkx), parameter :: lamdarmax = 5.e4_rkx
  ! limited minimum value for slope parameter of rain
  real(rkx), parameter :: lamdarmin = 2.e3_rkx
  ! limited maximum value for slope parameter of snow
  real(rkx), parameter :: lamdasmax = 1.e5_rkx
  ! limited maximum value for slope parameter of graupel
  real(rkx), parameter :: lamdagmax = 6.e4_rkx
  ! limited maximum value for slope parameter of hail
  real(rkx), parameter :: lamdahmax = 2.e4_rkx
  ! constant for the cloud-ice diamter
  real(rkx), parameter :: dicon = 11.9_rkx
  ! limited maximum value for the cloud-ice diamter
  real(rkx), parameter :: dimax = 500.e-6_rkx
  ! temperature dependent intercept parameter snow
  real(rkx), parameter :: n0s = 2.e6_rkx
  real(rkx), parameter :: nfacmax = n0smax/n0s
  ! .122 exponen factor for n0s
  real(rkx), parameter :: alpha = 0.12_rkx
  ! constant in biggs freezing
  real(rkx), parameter :: pfrz1 = 100.0_rkx
  ! constant in biggs freezing
  real(rkx), parameter :: pfrz2 = 0.66_rkx
  ! minimun values for qv, qr, qs, and qg
  real(rkx), parameter :: qmin = 1.0e-8_rkx
  real(rkx), parameter :: qcimin = 1.0e-10_rkx
  real(rkx), parameter :: qrsmin = 1.e-15_rkx
  ! minimum value for Nc
  real(rkx), parameter :: ncmin = 10.0_rkx
  ! minimum value for Nr
  real(rkx), parameter :: nrmin = 0.01_rkx
  ! Ice bound for ice particles
  real(rkx), parameter :: minni = 1.0e3_rkx
  real(rkx), parameter :: maxni = 1.0e6_rkx
  ! snow/cloud-water collection efficiency
  real(rkx), parameter :: eacrc = 1.0_rkx
  ! Hail/snow collection efficiency
  real(rkx), parameter :: eachs = 1.0_rkx
  ! Hail/graupel collection efficiency
  real(rkx), parameter :: eachg = 0.5_rkx
  ! threshold amount for aggretion to occur
  real(rkx), parameter :: qs0   =  6.e-4_rkx
  real(rkx), parameter :: t00  = 238.16_rkx
  real(rkx), parameter :: t01  = 273.16_rkx
  ! drag coefficient for hailsone
  real(rkx), parameter :: cd = 0.6_rkx
  ! maximum saturation value for CCN activation
  ! 1.008 for maritime /1.0048 for conti
  real(rkx), parameter :: satmax = 1.0048_rkx
  ! parameter for the CCN activation
  real(rkx), parameter :: actk = 0.6_rkx
  ! radius of activated CCN drops
  real(rkx), parameter :: actr = 1.5_rkx
  ! Long's collection kernel coefficient
  real(rkx), parameter :: ncrk1 = 3.03e3_rkx
  ! Long's collection kernel coefficient
  real(rkx), parameter :: ncrk2 = 2.59e15_rkx
  ! parameter related with accretion and collection of cloud drops
  real(rkx), parameter :: di100 = 1.e-4_rkx
  ! parameter related with accretion and collection of cloud drops
  real(rkx), parameter :: di600 = 6.e-4_rkx
  ! parameter related with accretion and collection of cloud drops
  real(rkx), parameter :: di2000 = 2000.e-6_rkx
  ! dimater related with raindrops evaporation
  real(rkx), parameter :: di82    = 82.e-6_rkx
  ! auto conversion takes place beyond this diameter
  real(rkx), parameter :: di15    = 15.e-6_rkx
  real(rkx), parameter :: lv1 = cpw-cpv
  real(rkx), parameter :: diafac = 24.0_rkx**onet

  real(rkx),  save :: qc0, qc1, qck1, pidnc, bvtr2, bvtr4, bvtr5,  &
             bvtr7, bvtr3o5, g2pbr, g4pbr, g5pbr, g7pbr, g7pbro2,  &
             pvtr, pvtrn, pidnr, precr1, precr2, roqimax, bvts2,   &
             bvts3, bvts4, g3pbs, g4pbs, g5pbso2, pvts, precs1,    &
             precs2, pidn0s, pacrc, bvtg2, bvtg3, bvtg4, g3pbg,    &
             g4pbg, g5pbgo2, g6pbgh, pvtg, pacrg, precg1, precg2,  &
             precg3, pidn0g, bvth2, bvth3, bvth4, g3pbh, g4pbh,    &
             g5pbho2, pvth, pacrh, prech1, prech2, prech3, pidn0h, &
             rslopecmax, rslopec2max, rslopec3max, rslopermax,     &
             rslopesmax, rslopegmax, rslopehmax, rsloperbmax,      &
             rslopesbmax, rslopegbmax, rslopehbmax, rsloper2max,   &
             rslopes2max, rslopeg2max, rslopeh2max, rsloper3max,   &
             rslopes3max, rslopeg3max, rslopeh3max
  !$acc declare create(pidnc, pidnr, pidn0s, pidn0g, pidn0h, rslopermax, rsloperbmax, rsloper2max, &
  !$acc   rsloper3max, pvtr, pvtrn, rslopesmax, rslopesbmax, rslopes2max, rslopes3max, pvts, rslopegmax, &
  !$acc   rslopegbmax, rslopeg2max, rslopeg3max, pvtg, rslopehmax, rslopehbmax, rslopeh2max, rslopeh3max, &
  !$acc   pvth)

  public :: allocate_mod_wdm7, init_wdm7, wdm7

  integer(ik4) :: is, ie

  real(rkx), dimension(:,:), pointer, contiguous :: t
  real(rkx), dimension(:,:), pointer, contiguous :: qv
  real(rkx), dimension(:,:,:), pointer, contiguous :: qs
  real(rkx), dimension(:,:,:), pointer, contiguous :: rh
  real(rkx), dimension(:,:,:), pointer, contiguous :: qci
  real(rkx), dimension(:,:,:), pointer, contiguous :: qrs
  real(rkx), dimension(:,:,:), pointer, contiguous :: ncr
  real(rkx), dimension(:,:,:), pointer, contiguous :: fall
  ! cloud water converted to precipitation in the step (chemistry)
  real(rkx), dimension(:,:), pointer, contiguous :: pccw
  real(rkx), dimension(:,:), pointer, contiguous :: den
  real(rkx), dimension(:,:), pointer, contiguous :: delz
  real(rkx), dimension(:,:), pointer, contiguous :: p
  ! real(rkx), dimension(:,:), pointer, contiguous :: cloud_er
  ! real(rkx), dimension(:,:), pointer, contiguous :: ice_er
  ! real(rkx), dimension(:,:), pointer, contiguous :: snow_er
  real(rkx), dimension(:), pointer, contiguous :: ptfac
  real(rkx), dimension(:), pointer, contiguous :: rain
  real(rkx), dimension(:), pointer, contiguous :: snow
  ! Liquid part of rain at the ground
  real(rkx), dimension(:), pointer, contiguous :: rainl
  real(rkx), dimension(:), pointer, contiguous :: grpl
  real(rkx), dimension(:), pointer, contiguous :: hail
  real(rkx), dimension(:), pointer, contiguous :: qcm

  contains

  subroutine allocate_mod_wdm7
    implicit none
    is = 1
    ie = ((ici2-ici1) + 1) * ((jci2-jci1) + 1)
    call getmem(t,is,ie,1,kz,'wdm7::t')
    call getmem(p,is,ie,1,kz,'wdm7::p')
    call getmem(qv,is,ie,1,kz,'wdm7::qv')
    call getmem(den,is,ie,1,kz,'wdm7::den')
    call getmem(pccw,is,ie,1,kz,'wdm7::pccw')
    call getmem(delz,is,ie,1,kz,'wdm7::delz')
    call getmem(qci,is,ie,1,kz,1,2,'wdm7::qci')
    call getmem(qrs,is,ie,1,kz,1,4,'wdm7::qrs')
    call getmem(ncr,is,ie,1,kz,1,3,'wdm7::ncr')
    call getmem(qs,is,ie,1,kz,1,2,'wdm7::qs')
    call getmem(rh,is,ie,1,kz,1,2,'wdm7::rh')
    call getmem(fall,is,ie,1,kz,1,4,'wdm7::fall')
    call getmem(ptfac,is,ie,'wdm7::ptfac')
    call getmem(rain,is,ie,'wdm7::rain')
    call getmem(snow,is,ie,'wdm7::snow')
    call getmem(rainl,is,ie,'wdm7::rainl')
    call getmem(grpl,is,ie,'wdm7::grpl')
    call getmem(hail,is,ie,'wdm7::hail')
    call getmem(qcm,is,ie,'wdm7::qcm')
    !call getmem(cloud_er,is,ie,1,kz,'wdm7::cloud_er')
    !call getmem(ice_er,is,ie,1,kz,'wdm7::ice_er')
    !call getmem(snow_er,is,ie,1,kz,'wdm7::snow_er')
  end subroutine allocate_mod_wdm7

  subroutine init_wdm7
    implicit none
    qc0  = fourt*mathpi*denr*r0**3*xncr0/den0  ! 0.419e-3 -- .61e-3
    qc1  = fourt*mathpi*denr*r0**3*xncr1/den0  ! 0.419e-3 -- .61e-3
    qck1 = 0.104_rkx*egrav*peaut/(denr**onet)/xmyu*(den0**fourt) ! 4706.08203
    pidnc = mathpi*denr/6.0_rkx        ! syb
    !cpv = 1885.0       ! specific heat of water vapor
    !n
    bvtr2 = 2.0_rkx+bvtr
    bvtr4 = 4.0_rkx+bvtr
    bvtr5 = 5.0_rkx+bvtr
    bvtr7 = 7.0_rkx+bvtr
    bvtr3o5 = 3.5_rkx+0.5_rkx*bvtr
    g2pbr = rgmma(bvtr2)
    g4pbr = rgmma(bvtr4)            ! 17.837825
    g5pbr = rgmma(bvtr5)
    g7pbr = rgmma(bvtr7)
    g7pbro2 = rgmma(bvtr3o5)
    pvtr = avtr*g5pbr/24.0_rkx
    pvtrn = avtr*g2pbr
    precr1 = 2.0_rkx*mathpi*1.56_rkx
    precr2 = 2.0_rkx*mathpi*0.31_rkx*avtr**0.5_rkx*g7pbro2
    pidnr = 4.0_rkx*mathpi*denr
    roqimax = 2.08e22_rkx*dimax**8
    bvts2 = 2.5_rkx+0.5_rkx*bvts
    bvts3 = 3.0_rkx+bvts
    bvts4 = 4.0_rkx+bvts
    g3pbs = rgmma(bvts3)
    g4pbs = rgmma(bvts4)    ! 12.0786
    g5pbso2 = rgmma(bvts2)
    pvts = avts*g4pbs/6.0_rkx
    precs1 = 4.0_rkx*n0s*0.65_rkx
    precs2 = 4.0_rkx*n0s*0.44_rkx*avts**0.5*g5pbso2
    pidn0s =  mathpi*rhosnow*n0s
    !
    pacrc = mathpi*n0s*avts*g3pbs*0.25_rkx*eacrc
    !
    bvtg2 = 2.5_rkx+0.5_rkx*bvtg
    bvtg3 = 3.0_rkx+bvtg
    bvtg4 = 4.0_rkx+bvtg
    g3pbg = rgmma(bvtg3)
    g4pbg = rgmma(bvtg4)
    g5pbgo2 = rgmma(bvtg2)
    g6pbgh = rgmma(2.75_rkx)
    pacrg = mathpi*n0g*avtg*g3pbg*0.25_rkx
    pvtg = avtg*g4pbg/6.0_rkx
    precg1 = 2.0_rkx*mathpi*n0g*0.78_rkx
    precg2 = 2.0_rkx*mathpi*n0g*0.31_rkx*avtg**0.5_rkx*g5pbgo2
    precg3 = 2.0_rkx*mathpi*n0g*0.31_rkx*g6pbgh * &
      sqrt(sqrt(4.0_rkx*deng/3.0_rkx/cd))
    pidn0g =  mathpi*deng*n0g
    !
    bvth2 = 2.5_rkx+0.5_rkx*bvth
    bvth3 = 3.0_rkx+bvth
    bvth4 = 4.0_rkx+bvth
    g3pbh = rgmma(bvth3)
    g4pbh = rgmma(bvth4)
    g5pbho2 = rgmma(bvth2)
    pacrh = mathpi*n0h*avth*g3pbh*0.25_rkx
    pvth = avth*g4pbh/6.0_rkx
    prech1 = 2.0_rkx*mathpi*n0h*0.78_rkx
    prech2 = 2.0_rkx*mathpi*n0h*0.31_rkx*avth**0.5_rkx*g5pbho2
    prech3 = 2.0_rkx*mathpi*n0h*0.31_rkx*g6pbgh * &
      sqrt(sqrt(4.0_rkx*denh/3.0_rkx/cd))
    pidn0h = mathpi*denh*n0h
    rslopecmax = 1.0_rkx/lamdacmax
    rslopermax = 1.0_rkx/lamdarmax
    rslopesmax = 1.0_rkx/lamdasmax
    rslopegmax = 1.0_rkx/lamdagmax
    rslopehmax = 1.0_rkx/lamdahmax
    rsloperbmax = rslopermax ** bvtr
    rslopesbmax = rslopesmax ** bvts
    rslopegbmax = rslopegmax ** bvtg
    rslopehbmax = rslopehmax ** bvth
    rslopec2max = rslopecmax * rslopecmax
    rsloper2max = rslopermax * rslopermax
    rslopes2max = rslopesmax * rslopesmax
    rslopeg2max = rslopegmax * rslopegmax
    rslopeh2max = rslopehmax * rslopehmax
    rslopec3max = rslopec2max * rslopecmax
    rsloper3max = rsloper2max * rslopermax
    rslopes3max = rslopes2max * rslopesmax
    rslopeg3max = rslopeg2max * rslopegmax
    rslopeh3max = rslopeh2max * rslopehmax
    !$acc update device(pidnc, pidnr, pidn0s, pidn0g, pidn0h, rslopermax, rsloperbmax, rsloper2max, &
    !$acc   rsloper3max, pvtr, pvtrn, rslopesmax, rslopesbmax, rslopes2max, rslopes3max, pvts, rslopegmax, &
    !$acc   rslopegbmax, rslopeg2max, rslopeg3max, pvtg, rslopehmax, rslopehbmax, rslopeh2max, rslopeh3max, &
    !$acc   pvth)
  end subroutine init_wdm7

  subroutine wdm7(mo2mc,mc2mo)
    implicit none
    type(mod_2_micro), intent(in) :: mo2mc
    type(micro_2_mod), intent(inout) :: mc2mo

    integer(ik4) :: i, j, k, kk, n
    real(rkx) :: qcw, totp

    ! to calculate effective radius for radiation
    !real(rkx), dimension(kz) :: qv1d, t1d, p1d, qr1d, qs1d
    !real(rkx), dimension(kz) :: den1d
    !real(rkx), dimension(kz) :: qc1d
    !real(rkx), dimension(kz) :: qi1d
    !real(rkx), dimension(kz) :: re_qc, re_qi, re_qs

    if ( idynamic /= 3 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        n = (i-ici1)*(jci2-jci1+1)+(j-jci1+1)
        ptfac(n) = mo2mc%psb(j,i)*rdt
      end do
    else
      do concurrent ( n = is:ie )
        ptfac(n) = rdt
      end do
    end if

    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      n = (i-ici1)*(jci2-jci1+1)+(j-jci1+1)
      if ( mo2mc%ldmsk(j,i) > 0 ) then
        qcm(n) = qc1
      else
        qcm(n) = qc0
      end if
    end do

    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      kk = kzp1-k
      n = (i-ici1)*(jci2-jci1+1)+(j-jci1+1)
      t(n,kk)     = mo2mc%t(j,i,k)
      p(n,kk)     = mo2mc%phs(j,i,k)
      delz(n,kk)  = mo2mc%delz(j,i,k)
      den(n,kk)   = mo2mc%rho(j,i,k)
      qv(n,kk)    = max(mo2mc%qxx(j,i,k,iqv),1.0E-8_rkx)
      qci(n,kk,1) = max(mo2mc%qxx(j,i,k,iqc),0.0_rkx)
      qci(n,kk,2) = max(mo2mc%qxx(j,i,k,iqi),0.0_rkx)
      qrs(n,kk,1) = max(mo2mc%qxx(j,i,k,iqr),0.0_rkx)
      qrs(n,kk,2) = max(mo2mc%qxx(j,i,k,iqs),0.0_rkx)
      qrs(n,kk,3) = max(mo2mc%qxx(j,i,k,iqg),0.0_rkx)
      qrs(n,kk,4) = max(mo2mc%qxx(j,i,k,iqh),0.0_rkx)
      ncr(n,kk,1) = min(max(mo2mc%qxx(j,i,k,cqn),1.0e8_rkx),2.0e10_rkx)
      ncr(n,kk,2) = max(mo2mc%qxx(j,i,k,cqc),0.0_rkx)
      ncr(n,kk,3) = max(mo2mc%qxx(j,i,k,cqr),0.0_rkx)
    end do

    if ( ichem == 1 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        mc2mo%remrat(j,i,k) = 0.0_rkx
      end do
    end if

    do concurrent ( n = is:ie, k = 1:kz )
      pccw(n,k) = 0.0_rkx
    end do
    call wdm72d(dt,is,ie)

    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      kk = kzp1-k
      n = (i-ici1)*(jci2-jci1+1)+(j-jci1+1)
      mc2mo%tten(j,i,k) = mc2mo%tten(j,i,k) + &
         (t(n,kk)-mo2mc%t(j,i,k))*ptfac(n)
      mc2mo%qxten(j,i,k,iqv) = mc2mo%qxten(j,i,k,iqv) + &
         (qv(n,kk)-mo2mc%qxx(j,i,k,iqv))*ptfac(n)
      mc2mo%qxten(j,i,k,iqc) = mc2mo%qxten(j,i,k,iqc) + &
         (qci(n,kk,1)-mo2mc%qxx(j,i,k,iqc))*ptfac(n)
      mc2mo%qxten(j,i,k,iqi) = mc2mo%qxten(j,i,k,iqi) + &
         (qci(n,kk,2)-mo2mc%qxx(j,i,k,iqi))*ptfac(n)
      mc2mo%qxten(j,i,k,iqr) = mc2mo%qxten(j,i,k,iqr) + &
         (qrs(n,kk,1)-mo2mc%qxx(j,i,k,iqr))*ptfac(n)
      mc2mo%qxten(j,i,k,iqs) = mc2mo%qxten(j,i,k,iqs) + &
         (qrs(n,kk,2)-mo2mc%qxx(j,i,k,iqs))*ptfac(n)
      mc2mo%qxten(j,i,k,iqg) = mc2mo%qxten(j,i,k,iqg) + &
         (qrs(n,kk,3)-mo2mc%qxx(j,i,k,iqg))*ptfac(n)
      mc2mo%qxten(j,i,k,iqh) = mc2mo%qxten(j,i,k,iqh) + &
         (qrs(n,kk,4)-mo2mc%qxx(j,i,k,iqh))*ptfac(n)
      mc2mo%qxten(j,i,k,cqn) = mc2mo%qxten(j,i,k,cqn) + &
         (ncr(n,kk,1)-mo2mc%qxx(j,i,k,cqn))*ptfac(n)
      mc2mo%qxten(j,i,k,cqc) = mc2mo%qxten(j,i,k,cqc) + &
         (ncr(n,kk,2)-mo2mc%qxx(j,i,k,cqc))*ptfac(n)
      mc2mo%qxten(j,i,k,cqr) = mc2mo%qxten(j,i,k,cqr) + &
         (ncr(n,kk,3)-mo2mc%qxx(j,i,k,cqr))*ptfac(n)
    end do

    if ( ichem == 1 ) then
      ! Cloud removal rate [1/s] for the chemistry: cloud water converted to
      ! precipitation over the step, divided by the cloud water.
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        kk = kzp1-k
        n = (i-ici1)*(jci2-jci1+1)+(j-jci1+1)
        qcw = mo2mc%qcn(j,i,k)
        if ( qcw > dlowval ) then
          mc2mo%remrat(j,i,k) = pccw(n,kk)*rdt/qcw
        end if
      end do
      ! Rain flux at the bottom of the layer for the below cloud
      ! scavenging in chemistry [mm/hr], as in nogtom.
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        kk = kzp1-k
        n = (i-ici1)*(jci2-jci1+1)+(j-jci1+1)
        mc2mo%rembc(j,i,k) = fall(n,kk,1)*delz(n,kk)*secph
      end do
    end if

    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      n = (i-ici1)*(jci2-jci1+1)+(j-jci1+1)
      ! rain is the total surface precipitation, the others its parts
      totp = rain(n)
      mc2mo%rainnc(j,i) = mc2mo%rainnc(j,i) + totp*rdt*dtsec
      mc2mo%snownc(j,i) = mc2mo%snownc(j,i) + snow(n)*rdt
      mc2mo%grplnc(j,i) = mc2mo%grplnc(j,i) + grpl(n)*rdt
      mc2mo%hailnc(j,i) = mc2mo%hailnc(j,i) + hail(n)*rdt
      mc2mo%trrate(j,i) = totp*rdt
      mc2mo%lsrain(j,i) = mc2mo%lsrain(j,i) + rainl(n)*rdt
    end do

!    do n = is, ie
!      do k = 1, kz
!        re_qc(k) = 2.51e-6_rkx
!        re_qi(k) = 10.01e-6_rkx
!        re_qs(k) = 25.e-6_rkx
!        t1d(k)  = t(n,k)
!        den1d(k)= den(n,k)
!        qc1d(k) = qci(n,k,1)
!        qi1d(k) = qci(n,k,2)
!        qs1d(k) = qrs(n,k,2)
!      end do
!      call effectrad_wdm7(t1d, qc1d, qi1d, qs1d, den1d,   &
!                          re_qc, re_qi, re_qs)
!      do k = 1, kz
!        cloud_er(n,k) = max(2.51e-6_rkx,  min(re_qc(k),  50.e-6_rkx))
!        ice_er(n,k)   = max(10.01e-6_rkx, min(re_qi(k), 125.e-6_rkx))
!        snow_er(n,k)  = max(25.e-6_rkx,   min(re_qs(k), 999.e-6_rkx))
!      end do
!    end do
  end subroutine wdm7
  !
  !  This code is a WRF double-moment 7-class mixed ice microphyiscs scheme
  !  (WDM7) of the single-moment microphyiscs (WSMMP,  Bae et al. 2018).
  !  The wdm microphysics scheme predicts number concentrations for warm
  !  rain species including clouds and rain. cloud condensation nuclei (ccn)
  !  is also predicted. The cold rain species including ice, snow, graupel,
  !  hail follow the WRF single-moment 7-class microphysics
  !  (WSM7, Bae et al. 2018) in which theoretical background for WSM ice
  !  phase microphysics is based on Hong et al. (2004).
  !  A new mixed-phase terminal velocity for precipitating ice is introduced
  !  in WSM6 (Dudhia et al. 2008).
  !  The WDM scheme is described in Lim and Hong (2010).
  !  All units are in m.k.s. and source/sink terms in kgkg-1s-1.
  !
  !  WDM7 cloud scheme
  !
  !  Coded and implemented by Soo Ya Bae (KIAPS) Fall 2015
  !
  !  Implemented by Soo Ya Bae (KIAPS) Winter 2018
  !
  !  further modifications :
  !        semi-lagrangian sedimentation (JH,2010),hong, aug 2009
  !        ==> higher accuracy and efficient at lower resolutions
  !        reflectivity computation from greg thompson, lim, jun 2011
  !        ==> only diagnostic, but with removal of too large drops
  !        add hail option from afwa, aug 2014
  !        ==> switch graupel or hail by changing no, den, fall vel.
  !        effective radius of hydrometeors, bae from kiaps, jan 2015
  !        ==> consistency in solar insolation of rrtmg radiation
  !
  !  References:
  !        Bae, Hong and Tao (BHT, 2018) Asia-Pacific J. Atmos. Sci.
  !        Lim and Hong (LH, 2010) Mon. Wea. Rev.
  !        Juang and Hong (JH, 2010) Mon. Wea. Rev.
  !        Hong, Dudhia, Chen (HDC, 2004) Mon. Wea. Rev.
  !        Hong and Lim (HL, 2006) J. Korean Meteor. Soc.
  !        Cohard and Pinty (CP, 2000) Quart. J. Roy. Meteor. Soc.
  !        Khairoutdinov and Kogan (KK, 2000) Mon. Wea. Rev.
  !        Dudhia, Hong and Lim (DHL, 2008) J. Meteor. Soc. Japan
  !
  !        Lin, Farley, Orville (LFO, 1983) J. Appl. Meteor.
  !        Rutledge, Hobbs (RH83, 1983) J. Atmos. Sci.
  !        Rutledge, Hobbs (RH84, 1984) J. Atmos. Sci.
  !
  subroutine wdm72d(delt,ims,ime)
    implicit none
    real(rkx), intent(in) :: delt
    integer(ik4), intent(in) :: ims, ime

    real(rkx), dimension(ims:ime,kz,4) :: falk, work1
    real(rkx), dimension(ims:ime,kz,4) :: rslope2, rslopeb, rslope, rslope3
    real(rkx), dimension(ims:ime,kz) :: rslopec, rslopec2, rslopec3
    real(rkx), dimension(ims:ime,kz) :: fallc, xl, cpm
    real(rkx), dimension(ims:ime,kz,2) :: avedia
    real(rkx), dimension(ims:ime,kz) :: denfac, xni, denqrs2
    real(rkx), dimension(ims:ime,kz) :: denqci
    real(rkx), dimension(ims:ime,kz) :: work1c, workh, worka
    real(rkx), dimension(ims:ime,kz) :: work2, workn, falln, falkn
    real(rkx), dimension(ims:ime,kz) :: nraut, nracw, nccol, &
      nrcol, nsacw, ngacw, nhacw, niacr, nsacr, ngacr,  &
      nhacr, naacw, nseml, ngeml, nheml, ncact
    real(rkx), dimension(ims:ime) :: delqrs2, delqrs3, &
      delqrs4, delqi
    real(rkx), dimension(ims:ime,kz,4) :: qrs_tmp
    real(rkx), dimension(ims:ime,kz) :: ncr_tmp
    integer(ik4), dimension(ims:ime) :: mstep
    real(rkx), dimension(ims:ime,kz) :: pigen, pidep, psdep, praut
    real(rkx), dimension(ims:ime,kz) :: psaut, prevp, psevp, pracw
    real(rkx), dimension(ims:ime,kz) :: psacw, psaci, pcond
    real(rkx), dimension(ims:ime,kz) :: pgevp, phevp, pgdep, pvapg, &
      pvaph, phdep, pgaut, phaut, piacr, praci, &
      pracs, pracg, psacr, pgacw, pgaci, pgacr, &
      pgacs, paacw, phacw, phaci, phacr, phacs, &
      phacg, pgwet, phwet, primh, psmlt, pgmlt, &
      phmlt, pseml, pgeml, pheml, pcact
    real(rkx), dimension(ims:ime,kz) :: pgaci_w, phaci_w, qsum,   &
                                         denqrs3, denqrs4
    real(rkx) :: supcol, supcolt, coeres, n0sfac, rdtcld, sfac,   &
      supsat, dtcld, xmi, eacrs, satdt, vt2i, vt2r, vt2s, vt2g,   &
      vt2h, acrfac, egi, ehi, qimax, diameter, xni0, roqi0,       &
      fallsum, fallsum_qsi, fallsum_qg, fallsum_qh, xlwork2,      &
      factor, source, qval, xlf, pfrzdtc, pfrzdtr, supice, gfac,  &
      alpha2, delta2, delta3, lencon, lenconcr, nfrzdtc, nfrzdtr, &
      coecol, vt2ave, rs0, ghw1, ghw2, ghw3, ghw4, temp,      &
      rceff, lamdax
    integer(ik4) :: mstepmax, i, k, loop, loops, ifsat, n, numdt
    !
    ! latent heat for phase changes and heat capacity. neglect the
    ! changes during microphysical process calculation
    ! emanuel(1994)
    !
    do concurrent ( i = ims:ime, k = 1:kz )
      cpm(i,k) = cpmcal(qv(i,k))
      xl(i,k) = wlhv-lv1*(t(i,k)-tzero)
      denfac(i,k) = sqrt(den0/den(i,k))
    end do
    !
    ! initialize the surface rain, snow, graupel, hail
    !
    do concurrent ( i = ims:ime )
      rain(i) = 0.0_rkx
      rainl(i) = 0.0_rkx
      snow(i) = 0.0_rkx
      grpl(i) = 0.0_rkx
      hail(i) = 0.0_rkx
    end do
    !
    ! compute the minor time steps.
    !
    if ( delt <= dtcldcr ) then
      loops = 1
      dtcld = delt
    else
      loops = max(nint(delt/dtcldcr),1)
      dtcld = delt/real(loops,rkx)
    end if
    rdtcld = 1.0_rkx/dtcld

    bigloop: &
    do loop = 1, loops
      ! WRF code has formula for water and ice.
      do concurrent ( i = ims:ime, k = 1:kz )
        qs(i,k,1) = esatliq(t(i,k))
        qs(i,k,1) = min(qs(i,k,1),0.99_rkx*p(i,k))
        qs(i,k,1) = ep2 * qs(i,k,1) / (p(i,k) - qs(i,k,1))
        qs(i,k,1) = max(qs(i,k,1),qmin)
        rh(i,k,1) = max(qv(i,k) / qs(i,k,1),qmin)
        if ( t(i,k) < wattp ) then
          qs(i,k,2) = esatice(t(i,k))
          qs(i,k,2) = min(qs(i,k,2),0.99_rkx*p(i,k))
          qs(i,k,2) = ep2 * qs(i,k,2) / (p(i,k) - qs(i,k,2))
          qs(i,k,2) = max(qs(i,k,2),qmin)
          rh(i,k,2) = max(qv(i,k) / qs(i,k,2),qmin)
        else
          qs(i,k,2) = qs(i,k,1)
          rh(i,k,2) = rh(i,k,1)
        endif
      end do
      !
      ! initialize the variables for microphysical physics
      !
      do concurrent ( i = ims:ime, k = 1:kz )
        prevp(i,k) = 0.0_rkx
        psdep(i,k) = 0.0_rkx
        pgdep(i,k) = 0.0_rkx
        phdep(i,k) = 0.0_rkx
        pvapg(i,k) = 0.0_rkx
        pvaph(i,k) = 0.0_rkx
        praut(i,k) = 0.0_rkx
        psaut(i,k) = 0.0_rkx
        pgaut(i,k) = 0.0_rkx
        phaut(i,k) = 0.0_rkx
        pracw(i,k) = 0.0_rkx
        praci(i,k) = 0.0_rkx
        piacr(i,k) = 0.0_rkx
        psaci(i,k) = 0.0_rkx
        psacw(i,k) = 0.0_rkx
        pracs(i,k) = 0.0_rkx
        pracg(i,k) = 0.0_rkx
        psacr(i,k) = 0.0_rkx
        pgacw(i,k) = 0.0_rkx
        paacw(i,k) = 0.0_rkx
        pgaci(i,k) = 0.0_rkx
        pgacr(i,k) = 0.0_rkx
        pgacs(i,k) = 0.0_rkx
        phacw(i,k) = 0.0_rkx
        phaci(i,k) = 0.0_rkx
        phacr(i,k) = 0.0_rkx
        phacs(i,k) = 0.0_rkx
        phacg(i,k) = 0.0_rkx
        pgwet(i,k) = 0.0_rkx
        phwet(i,k) = 0.0_rkx
        primh(i,k) = 0.0_rkx
        pigen(i,k) = 0.0_rkx
        pidep(i,k) = 0.0_rkx
        pcond(i,k) = 0.0_rkx
        psmlt(i,k) = 0.0_rkx
        pgmlt(i,k) = 0.0_rkx
        phmlt(i,k) = 0.0_rkx
        pseml(i,k) = 0.0_rkx
        pgeml(i,k) = 0.0_rkx
        pheml(i,k) = 0.0_rkx
        psevp(i,k) = 0.0_rkx
        pgevp(i,k) = 0.0_rkx
        phevp(i,k) = 0.0_rkx
        pcact(i,k) = 0.0_rkx
        pgaci_w(i,k) = 0.0_rkx
        phaci_w(i,k) = 0.0_rkx
        falk(i,k,1) = 0.0_rkx
        falk(i,k,2) = 0.0_rkx
        falk(i,k,3) = 0.0_rkx
        falk(i,k,4) = 0.0_rkx
        fall(i,k,1) = 0.0_rkx
        fall(i,k,2) = 0.0_rkx
        fall(i,k,3) = 0.0_rkx
        fall(i,k,4) = 0.0_rkx
        fallc(i,k) = 0.0_rkx
        falln(i,k) = 0.0_rkx
        falkn(i,k) = 0.0_rkx
        nsacw(i,k) = 0.0_rkx
        ngacw(i,k) = 0.0_rkx
        nhacw(i,k) = 0.0_rkx
        naacw(i,k) = 0.0_rkx
        niacr(i,k) = 0.0_rkx
        nsacr(i,k) = 0.0_rkx
        ngacr(i,k) = 0.0_rkx
        nhacr(i,k) = 0.0_rkx
        nseml(i,k) = 0.0_rkx
        ngeml(i,k) = 0.0_rkx
        nheml(i,k) = 0.0_rkx
        nracw(i,k) = 0.0_rkx
        nccol(i,k) = 0.0_rkx
        nrcol(i,k) = 0.0_rkx
        ncact(i,k) = 0.0_rkx
        nraut(i,k) = 0.0_rkx
        delqrs2(i) = 0.0_rkx
        delqrs3(i) = 0.0_rkx
        delqrs4(i) = 0.0_rkx
      end do
      do concurrent ( i = ims:ime, k = 1:kz )
        if ( qci(i,k,1) <= qcimin .or. ncr(i,k,2) <= ncmin ) then
          rslopec(i,k) = rslopecmax
          rslopec2(i,k) = rslopec2max
          rslopec3(i,k) = rslopec3max
        else
          rslopec(i,k) = 1.0_rkx/lamdac(qci(i,k,1),den(i,k),ncr(i,k,2))
          rslopec2(i,k) = rslopec(i,k)*rslopec(i,k)
          rslopec3(i,k) = rslopec2(i,k)*rslopec(i,k)
        end if
        !
        ! ni: ice crystal number concentraiton   [hdc 5c]
        !
        temp = den(i,k)*max(qci(i,k,2),qcimin)
        temp = sqrt(sqrt(temp*temp*temp))
        xni(i,k) = min(max(5.38e7_rkx*temp,minni),maxni)
      end do
      !
      ! compute the fallout term:
      ! first, vertical terminal velocity for minor loops
      !
      do concurrent ( i = ims:ime, k = 1:kz )
        qrs_tmp(i,k,1) = qrs(i,k,1)
        qrs_tmp(i,k,2) = qrs(i,k,2)
        qrs_tmp(i,k,3) = qrs(i,k,3)
        qrs_tmp(i,k,4) = qrs(i,k,4)
        ncr_tmp(i,k) = ncr(i,k,3)
      end do
      call slope_wdm7(ims,ime,qrs_tmp,ncr_tmp,den,denfac,t, &
                      rslope,rslopeb,rslope2,rslope3,work1,workn)
      mstepmax = 1
      ! Number of rain sedimentation substeps, reset every minor loop.
      ! The maximum over the column is a reduction: sequential in k.
      do concurrent ( i = ims:ime )
        mstep(i) = 1
        !$acc loop seq
        do k = kz, 1, -1
          work1(i,k,1) = work1(i,k,1)/delz(i,k)
          workn(i,k) = workn(i,k)/delz(i,k)
          numdt = max(nint(max(work1(i,k,1),workn(i,k))*dtcld+0.5_rkx),1)
          mstep(i) = max(mstep(i),numdt)
        end do
      end do
#ifdef OPENACC
      mstepmax = -huge(mstepmax)
      !$acc parallel loop reduction(max:mstepmax)
      do i = ims, ime
        mstepmax = max(mstepmax,mstep(i))
      end do
#else
      mstepmax = maxval(mstep)
#endif
      do n = 1, mstepmax
        ! The fluxes use the values at the start of the substep, then
        ! every level is updated with its own and the incoming flux.
        ! Two loops: no dependency between the iterations of each.
        ! The fall speed is updated every substep while mstep is not:
        ! the outflow of a level is limited to its content, otherwise
        ! the clipping at zero creates mass in the level below.
        do concurrent ( i = ims:ime, k = 1:kz )
          if ( n <= mstep(i) ) then
            falk(i,k,1) = den(i,k)*qrs(i,k,1) * &
                          min(work1(i,k,1)/mstep(i),rdtcld)
            falkn(i,k) = ncr(i,k,3)*min(workn(i,k)/mstep(i),rdtcld)
            fall(i,k,1) = fall(i,k,1) + falk(i,k,1)
            falln(i,k) = falln(i,k) + falkn(i,k)
          end if
        end do
        do concurrent ( i = ims:ime, k = 1:kz )
          if ( n <= mstep(i) ) then
            if ( k == kz ) then
              qrs(i,k,1) = max(0.0_rkx, &
                   qrs(i,k,1)-dtcld*falk(i,k,1)/den(i,k))
              ncr(i,k,3) = max(0.0_rkx,ncr(i,k,3)-dtcld*falkn(i,k))
            else
              qrs(i,k,1) = max(0.0_rkx, qrs(i,k,1) - dtcld * &
                (falk(i,k,1)-falk(i,k+1,1)*(delz(i,k+1)/delz(i,k)))/den(i,k))
              ncr(i,k,3) = max(0.0_rkx, ncr(i,k,3) - dtcld * &
                (falkn(i,k)-falkn(i,k+1)*(delz(i,k+1)/delz(i,k))))
            end if
          end if
        end do
        do concurrent ( i = ims:ime, k = 1:kz )
          qrs_tmp(i,k,1) = qrs(i,k,1)
          ncr_tmp(i,k) = ncr(i,k,3)
        end do
        call slope_rain2d(ims,ime,qrs_tmp,ncr_tmp,den,denfac, &
              rslope,rslopeb,rslope2,rslope3,work1,workn)
        do concurrent ( i = ims:ime, k = kz:1:-1 )
          work1(i,k,1) = work1(i,k,1)/delz(i,k)
          workn(i,k) = workn(i,k)/delz(i,k)
        end do
      end do
      !
      ! for semi
      !
      do concurrent ( i = ims:ime, k = kz:1:-1 )
        workh(i,k) = work1(i,k,4)
        qsum(i,k) = max((qrs(i,k,2)+qrs(i,k,3)), 1.e-15_rkx)
        if ( qsum(i,k) > 1.1e-15_rkx ) then
          worka(i,k) = (work1(i,k,2)*qrs(i,k,2) + &
                        work1(i,k,3)*qrs(i,k,3)) / qsum(i,k)
        else
          worka(i,k) = 0.0_rkx
        end if
        denqrs2(i,k) = den(i,k)*qrs(i,k,2)
        denqrs3(i,k) = den(i,k)*qrs(i,k,3)
        denqrs4(i,k) = den(i,k)*qrs(i,k,4)
        if( qrs(i,k,4) <= 0.0_rkx ) workh(i,k) = 0.0_rkx
      end do
      call nislfv_rain_plm6(ims,ime,den,denfac,t,delz,worka, &
                            denqrs2,denqrs3,delqrs2,delqrs3,dtcld,1)
      call nislfv_rain_plmr(ims,ime,den,denfac,delz,workh, &
                            denqrs4,denqrs4,delqrs4,dtcld,2,1)
      do concurrent ( i = ims:ime, k = 1:kz )
        qrs(i,k,2) = max(denqrs2(i,k)/den(i,k),0.0_rkx)
        qrs(i,k,3) = max(denqrs3(i,k)/den(i,k),0.0_rkx)
        qrs(i,k,4) = max(denqrs4(i,k)/den(i,k),0.0_rkx)
        fall(i,k,2) = denqrs2(i,k)*worka(i,k)/delz(i,k)
        fall(i,k,3) = denqrs3(i,k)*worka(i,k)/delz(i,k)
        fall(i,k,4) = denqrs4(i,k)*workh(i,k)/delz(i,k)
      end do
      do concurrent ( i = ims:ime )
        fall(i,1,2) = delqrs2(i)/delz(i,1)*rdtcld
        fall(i,1,3) = delqrs3(i)/delz(i,1)*rdtcld
        fall(i,1,4) = delqrs4(i)/delz(i,1)*rdtcld
      end do
      do concurrent ( i = ims:ime, k = 1:kz )
        qrs_tmp(i,k,1) = qrs(i,k,1)
        qrs_tmp(i,k,2) = qrs(i,k,2)
        qrs_tmp(i,k,3) = qrs(i,k,3)
        qrs_tmp(i,k,4) = qrs(i,k,4)
        ncr_tmp(i,k) = ncr(i,k,3)
      end do
      call slope_wdm7(ims,ime,qrs_tmp,ncr_tmp,den,denfac,t, &
                      rslope,rslopeb,rslope2,rslope3,work1,workn)
      do concurrent ( i = ims:ime, k = kz:1:-1 )
        supcol = tzero - t(i,k)
        n0sfac = max(min(exp(alpha*supcol),nfacmax),1.0_rkx)
        if ( t(i,k) > tzero ) then
          !
          ! psmlt: melting of snow [hl a33] [rh83 a25]
          !       (t>t0: s->r)
          !
          xlf = wlhf
          work2(i,k) = venfac(p(i,k),t(i,k),den(i,k))
          if ( qrs(i,k,2) > 0.0_rkx ) then
            coeres = rslope2(i,k,2)*sqrt(rslope(i,k,2)*rslopeb(i,k,2))
            psmlt(i,k) = xka(t(i,k),den(i,k))/xlf * &
              (tzero-t(i,k))*halfpi*n0sfac * &
              (precs1*rslope2(i,k,2) + precs2*work2(i,k)*coeres)/den(i,k)
            psmlt(i,k) = min(max(psmlt(i,k)*dtcld,-qrs(i,k,2)),0.0_rkx)
            !
            ! nsmlt: melting of snow [LH A27]
            !       (T>T0: ->NR)
            !
            if ( qrs(i,k,2) > qrsmin ) then
              sfac = rslope(i,k,2)*n0s*n0sfac/qrs(i,k,2)
              ncr(i,k,3) = ncr(i,k,3) - sfac*psmlt(i,k)
            end if
            qrs(i,k,2) = qrs(i,k,2) + psmlt(i,k)
            qrs(i,k,1) = qrs(i,k,1) - psmlt(i,k)
            t(i,k) = t(i,k) + xlf/cpm(i,k)*psmlt(i,k)
          end if
          if ( qrs(i,k,3) > 0.0_rkx ) then
            !
            ! pgmlt: melting of graupel [HL A23]  [LFO 47]
            !       (T>T0: G->R)
            !
            coeres = rslope2(i,k,3)*sqrt(rslope(i,k,3)*rslopeb(i,k,3))
            pgmlt(i,k) = xka(t(i,k),den(i,k))/xlf *   &
              (tzero-t(i,k))*(precg1*rslope2(i,k,3) + &
               precg2*work2(i,k)*coeres)/den(i,k)
            pgmlt(i,k) = min(max(pgmlt(i,k)*dtcld,-qrs(i,k,3)),0.0_rkx)
            !
            ! ngmlt: melting of graupel [LH A28]
            !       (T>T0: ->NR)
            !
            if ( qrs(i,k,3) > qrsmin ) then
              gfac = rslope(i,k,3)*n0g/qrs(i,k,3)
              ncr(i,k,3) = ncr(i,k,3) - gfac*pgmlt(i,k)
            end if
            qrs(i,k,3) = qrs(i,k,3) + pgmlt(i,k)
            qrs(i,k,1) = qrs(i,k,1) - pgmlt(i,k)
            t(i,k) = t(i,k) + xlf/cpm(i,k)*pgmlt(i,k)
          end if
          if ( qrs(i,k,4) > 0.0_rkx ) then
            !
            ! phmlt: melting of hail [BHT A22]
            !       (T>T0: H->R)
            !
            coeres = rslope2(i,k,4)*sqrt(rslope(i,k,4)*rslopeb(i,k,4))
            phmlt(i,k) = xka(t(i,k),den(i,k))/xlf*(tzero-t(i,k)) * &
              (prech1*rslope2(i,k,4) + prech2*work2(i,k)*coeres)/den(i,k)
            phmlt(i,k) = min(max(phmlt(i,k)*dtcld,-qrs(i,k,4)),0.0_rkx)
            qrs(i,k,4) = qrs(i,k,4) + phmlt(i,k)
            qrs(i,k,1) = qrs(i,k,1) - phmlt(i,k)
            !
            ! nhmlt: melting of hail
            !       (T>T0: ->NR)
            !
            if ( qrs(i,k,4) > qrsmin ) then
              gfac = rslope(i,k,4)*n0h/qrs(i,k,4)
              ncr(i,k,3) = ncr(i,k,3) - gfac*phmlt(i,k)
            end if
            t(i,k) = t(i,k) + xlf/cpm(i,k)*phmlt(i,k)
          end if
        end if
      end do
      !
      ! vice [ms-1] : fallout of ice crystal [hdc 5a]
      !
      do concurrent ( i = ims:ime, k = kz:1:-1 )
        if ( qci(i,k,2) > 0.0_rkx ) then
          xmi = den(i,k)*qci(i,k,2)/xni(i,k)
          diameter  = max(min(dicon*sqrt(xmi),dimax), 1.e-25_rkx)
          work1c(i,k) = 1.49e4_rkx*exp(log(diameter)*(1.31_rkx))
        else
          work1c(i,k) = 0.0_rkx
        end if
      end do
      !
      ! forward semi-laglangian scheme (jh), pcm (piecewise constant), (linear)
      !
      do concurrent ( i = ims:ime, k = kz:1:-1 )
        denqci(i,k) = den(i,k)*qci(i,k,2)
      end do
      call nislfv_rain_plmr(ims,ime,den,denfac,delz, &
                            work1c,denqci,denqci,delqi,dtcld,1,0)
      do concurrent ( i = ims:ime, k = 1:kz )
        qci(i,k,2) = max(denqci(i,k)/den(i,k),0.0_rkx)
      end do
      do concurrent ( i = ims:ime )
        fallc(i,1) = delqi(i)/delz(i,1)*rdtcld
      end do
      !
      ! rain (unit is mm/sec;kgm-2s-1: /1000*delt ===> m)==> mm for wrf
      !
      do concurrent ( i = ims:ime )
        fallsum = fall(i,1,1) + fall(i,1,2) + fall(i,1,3) + &
                  fall(i,1,4) + fallc(i,1)
        fallsum_qsi = fall(i,1,2) + fallc(i,1)
        fallsum_qg = fall(i,1,3)
        fallsum_qh = fall(i,1,4)
        if ( fallsum > 0.0_rkx ) then
          rain(i) = fallsum*delz(i,1)/denr*dtcld*1000.0_rkx + rain(i)
        end if
        if ( fall(i,1,1) > 0.0_rkx ) then
          rainl(i) = fall(i,1,1)*delz(i,1)/denr*dtcld*1000.0_rkx + &
                     rainl(i)
        end if
        if ( fallsum_qsi > 0.0_rkx ) then
          snow(i) = fallsum_qsi*delz(i,1)/denr*dtcld*1000.0_rkx + snow(i)
        end if
        if ( fallsum_qg > 0.0_rkx ) then
          grpl(i) = fallsum_qg*delz(i,1)/denr*dtcld*1000.0_rkx + grpl(i)
        end if
        if ( fallsum_qh > 0.0_rkx ) then
          hail(i) = fallsum_qh*delz(i,1)/denr*dtcld*1000.0_rkx + hail(i)
        end if
      end do
      !
      ! pimlt: instantaneous melting of cloud ice [hl a47] [rh83 a28]
      !       (t>t0: i->c)
      !
      do concurrent ( i = ims:ime, k = 1:kz )
        supcol = tzero-t(i,k)
        xlf = wlhs-xl(i,k)
        if ( supcol < 0.0_rkx ) xlf = wlhf
        if ( supcol < 0.0_rkx .and. qci(i,k,2) > 0.0_rkx ) then
          qci(i,k,1) = qci(i,k,1) + qci(i,k,2)
          !
          ! nimlt: instantaneous melting of cloud ice  [LH A18]
          !        (T>T0: ->NC)
          !
          ncr(i,k,2) = ncr(i,k,2) + xni(i,k)
          t(i,k) = t(i,k) - xlf/cpm(i,k)*qci(i,k,2)
          qci(i,k,2) = 0.0_rkx
        end if
        !
        ! pihmf: homogeneous freezing of cloud water below -40c [hl a45]
        !        (t<-40c: c->i)
        !
        if ( supcol > 40.0_rkx .and. qci(i,k,1) > 0.0_rkx ) then
          qci(i,k,2) = qci(i,k,2) + qci(i,k,1)
          !
          ! nihmf: homogeneous  of cloud water below -40c [LH A17]
          !        (T<-40C: NC->)
          !
          if ( ncr(i,k,2) > 0.0_rkx ) ncr(i,k,2) = 0.0_rkx
          t(i,k) = t(i,k) + xlf/cpm(i,k)*qci(i,k,1)
          qci(i,k,1) = 0.0_rkx
        end if
        !
        ! pihtf: heterogeneous freezing of cloud water [hl a44]
        !        (t0>t>-40c: c->i)
        !
        if ( supcol > 0.0_rkx .and. qci(i,k,1) > qcimin ) then
          supcolt = min(supcol,70.0_rkx)
          pfrzdtc = min(pisqr*pfrz1*(exp(pfrz2*supcolt)-1.0_rkx) * &
                    denr/den(i,k)*ncr(i,k,2)*rslopec3(i,k)   * &
                    rslopec3(i,k)/18.0_rkx*dtcld,qci(i,k,1))
          !
          ! nihtf: heterogeneous  of cloud water [LH A16]
          !         (T0>T>-40C: NC->)
          !
          if ( ncr(i,k,2) > ncmin ) then
            nfrzdtc = min(mathpi*pfrz1*(exp(pfrz2*supcolt)-1.0_rkx) * &
               ncr(i,k,2)*rslopec3(i,k)/6.0_rkx*dtcld,ncr(i,k,2))
            ncr(i,k,2) = ncr(i,k,2) - nfrzdtc
          end if
          qci(i,k,1) = qci(i,k,1) - pfrzdtc
          qci(i,k,2) = qci(i,k,2) + pfrzdtc
          t(i,k) = t(i,k) + xlf/cpm(i,k)*pfrzdtc
        end if
        !
        ! pgfrz: freezing of rain water [hl a20] [lfo 45]
        !        (t<t0, r->g)
        !
        if ( supcol > 0.0_rkx .and. qrs(i,k,1) > 0.0_rkx ) then
          supcolt = min(supcol,70.0_rkx)
          pfrzdtr = min(140.0_rkx*pisqr*pfrz1*ncr(i,k,3)*denr/den(i,k) * &
                (exp(pfrz2*supcolt)-1.0_rkx)*rslope3(i,k,1) * &
                rslope3(i,k,1)*dtcld,qrs(i,k,1))
          !
          ! ngfrz: freezing of rain water [LH A26]
          !        (T<T0, NR-> )
          !
          if ( ncr(i,k,3) > nrmin ) then
            nfrzdtr = min(4.0_rkx*mathpi*pfrz1*ncr(i,k,3) * &
               (exp(pfrz2*supcolt)-1.0_rkx)*rslope3(i,k,1)*dtcld, ncr(i,k,3))
            ncr(i,k,3) = ncr(i,k,3) - nfrzdtr
          end if
          qrs(i,k,3) = qrs(i,k,3) + pfrzdtr
          qrs(i,k,1) = qrs(i,k,1) - pfrzdtr
          t(i,k) = t(i,k) + xlf/cpm(i,k)*pfrzdtr
        end if
      end do
      do concurrent ( i = ims:ime, k = 1:kz )
        ncr(i,k,2) = max(ncr(i,k,2),0.0_rkx)
        ncr(i,k,3) = max(ncr(i,k,3),0.0_rkx)
      end do
      !
      ! update the slope parameters for microphysics computation
      !
      do concurrent ( i = ims:ime, k = 1:kz )
        qrs_tmp(i,k,1) = qrs(i,k,1)
        qrs_tmp(i,k,2) = qrs(i,k,2)
        qrs_tmp(i,k,3) = qrs(i,k,3)
        qrs_tmp(i,k,4) = qrs(i,k,4)
        ncr_tmp(i,k) = ncr(i,k,3)
      end do
      call slope_wdm7(ims,ime,qrs_tmp,ncr_tmp,den,denfac,t, &
                      rslope,rslopeb,rslope2,rslope3,work1,workn)
      do concurrent ( i = ims:ime, k = 1:kz )
        !
        ! compute the mean-volume drop diameter                  [LH A10]
        ! for raindrop distribution
        !
        avedia(i,k,2) = rslope(i,k,1)*diafac
        !
        if ( qci(i,k,1) <= qcimin .or. ncr(i,k,2) <= ncmin ) then
          rslopec(i,k) = rslopecmax
          rslopec2(i,k) = rslopec2max
          rslopec3(i,k) = rslopec3max
        else
          rslopec(i,k) = 1.0_rkx/lamdac(qci(i,k,1),den(i,k),ncr(i,k,2))
          rslopec2(i,k) = rslopec(i,k)*rslopec(i,k)
          rslopec3(i,k) = rslopec2(i,k)*rslopec(i,k)
        end if
        !
        ! compute the mean-volume drop diameter                   [LH A7]
        ! for cloud-droplet distribution
        !
        avedia(i,k,1) = rslopec(i,k)
      end do
      do concurrent ( i = ims:ime, k = 1:kz )
        work1(i,k,1) = diffac(xl(i,k),p(i,k),t(i,k),den(i,k),qs(i,k,1))
        work1(i,k,2) = diffac(wlhs,p(i,k),t(i,k),den(i,k),qs(i,k,2))
        work2(i,k) = venfac(p(i,k),t(i,k),den(i,k))
      end do
      !===============================================================
      !
      ! warm rain processes
      !
      ! - follows the double-moment processes in Lim and Hong
      !===============================================================
      !
      do concurrent ( i = ims:ime, k = 1:kz )
        supsat = max(qv(i,k),qmin)-qs(i,k,1)
        satdt = supsat*rdtcld
        !
        ! praut: auto conversion rate from cloud to rain  [LH 9] [CP 17]
        !        (QC->QR)
        !
        lencon  = 2.7e-2_rkx*den(i,k)*qci(i,k,1) * &
          (1.e20_rkx*0.0625_rkx*rslopec2(i,k)*rslopec2(i,k)-0.4_rkx)
        lenconcr = max(1.2_rkx*lencon, qrsmin)
        if ( qci(i,k,1) > qcm(i) .and. ncr(i,k,2) > ncmin ) then
          praut(i,k) = qck1 * &
                       (qci(i,k,1)**(7.0_rkx/3.0_rkx)) / &
                       (ncr(i,k,2)**onet)
          praut(i,k) = min(praut(i,k),qci(i,k,1)*rdtcld)
          !
          ! nraut: auto conv. rate from cloud to rain [LH A6] [CP 18 & 19]
          !        (NC->NR)
          !
          nraut(i,k) = 3.5e9_rkx*den(i,k)*praut(i,k)
          if ( qrs(i,k,1) > lenconcr ) then
            nraut(i,k) = ncr(i,k,3)/qrs(i,k,1)*praut(i,k)
          end if
          nraut(i,k) = min(nraut(i,k),ncr(i,k,2)*rdtcld)
        end if
        !
        ! pracw: accretion of cloud water by rain     [LH 10] [CP 22 & 23]
        !        (QC->QR)
        ! nracw: accretion of cloud water by rain     [LH A9]
        !        (NC->)
        !
        if ( qrs(i,k,1) >= lenconcr ) then
          if ( avedia(i,k,2) >= di100 ) then
            nracw(i,k) = min(ncrk1*ncr(i,k,2)*ncr(i,k,3)*(rslopec3(i,k) + &
                         24.0_rkx*rslope3(i,k,1)),ncr(i,k,2)*rdtcld)
            pracw(i,k) = min(mathpi/6.0_rkx*(denr/den(i,k)) * &
              ncrk1*ncr(i,k,2)*ncr(i,k,3)*rslopec3(i,k) * &
              (2.0_rkx*rslopec3(i,k)+24.0_rkx*rslope3(i,k,1)), &
              qci(i,k,1)*rdtcld)
          else
            nracw(i,k) = min(ncrk2*ncr(i,k,2)*ncr(i,k,3)        * &
                        (2.0_rkx*rslopec3(i,k)                  * &
                        rslopec3(i,k)+5040.0_rkx*rslope3(i,k,1) * &
                        rslope3(i,k,1)),ncr(i,k,2)*rdtcld)
            pracw(i,k) = min(mathpi/6.0_rkx*(denr/den(i,k))     * &
                        ncrk2*ncr(i,k,2)*ncr(i,k,3)*rslopec3(i,k) * &
                        (6.0_rkx*rslopec3(i,k)*rslopec3(i,k)      + &
                        5040.0_rkx*rslope3(i,k,1)*rslope3(i,k,1)),   &
                        qci(i,k,1)*rdtcld)
          end if
        end if
        !
        ! nccol: self collection of cloud water         [LH A8] [CP 24 & 25]
        !        (NC->)
        !
        if ( avedia(i,k,1) >= di100 ) then
          nccol(i,k) = ncrk1*ncr(i,k,2)*ncr(i,k,2)*rslopec3(i,k)
        else
          nccol(i,k) = 2.0_rkx*ncrk2*ncr(i,k,2)*ncr(i,k,2) * &
                       rslopec3(i,k)*rslopec3(i,k)
        end if
        !
        ! nrcol: self collect of rain-drops and break-up [LH A21] [CP 24 & 25]
        !        (NR->)
        !
        if ( qrs(i,k,1) >= lenconcr ) then
          if ( avedia(i,k,2) < di100 ) then
            nrcol(i,k) = 5040.0_rkx*ncrk2*ncr(i,k,3)*ncr(i,k,3) * &
               rslope3(i,k,1)*rslope3(i,k,1)
          else if ( avedia(i,k,2) >= di100 .and. avedia(i,k,2) < di600 ) then
            nrcol(i,k) = 24.0_rkx*ncrk1*ncr(i,k,3)*ncr(i,k,3)*rslope3(i,k,1)
          else if ( avedia(i,k,2) >= di600 .and. avedia(i,k,2) < di2000) then
            coecol = -2.5e3_rkx*(avedia(i,k,2)-di600)
            nrcol(i,k) = 24.0_rkx*exp(coecol)*ncrk1*ncr(i,k,3) * &
               ncr(i,k,3)*rslope3(i,k,1)
          else
            nrcol(i,k) = 0.0_rkx
          end if
        end if
        !
        ! prevp: evaporation/condensation rate of rain   [HL A41]
        !        (QV->QR or QR->QV)
        !
        if ( qrs(i,k,1) > 0.0_rkx ) then
          coeres = rslope(i,k,1)*sqrt(rslope(i,k,1)*rslopeb(i,k,1))
          prevp(i,k) = (rh(i,k,1)-1.0_rkx)*ncr(i,k,3)*(precr1*rslope(i,k,1) + &
                       precr2*work2(i,k)*coeres)/work1(i,k,1)
          if ( prevp(i,k) < 0.0_rkx ) then
            prevp(i,k) = max(prevp(i,k),satdt*0.5_rkx)
            prevp(i,k) = max(prevp(i,k),-qrs(i,k,1)*rdtcld)
            !
            ! Nrevp: evaporation/condensation rate of rain   [LH A14]
            !        (NR->NCCN)
            !
            if ( prevp(i,k) == -qrs(i,k,1)*rdtcld ) then
              ncr(i,k,1) = ncr(i,k,1)+ncr(i,k,3)
              ncr(i,k,3) = 0.0_rkx
            end if
          else
            prevp(i,k) = min(prevp(i,k),satdt*0.5_rkx)
          end if
        end if
      end do
      !===============================================================
      !
      ! cold rain processes
      !
      ! - follows the revised ice microphysics processes in hdc
      ! - the processes same as in rh83 and rh84  and lfo behave
      !   following ice crystal hapits defined in hdc, inclduing
      !   intercept parameter for snow (n0s), ice crystal number
      !   concentration (ni), ice nuclei number concentration
      !   (n0i), ice diameter (d)
      !
      do concurrent ( i = ims:ime, k = 1:kz )
        supcol = tzero-t(i,k)
        n0sfac = max(min(exp(alpha*supcol),nfacmax),1.0_rkx)
        supsat = max(qv(i,k),qmin)-qs(i,k,2)
        satdt = supsat*rdtcld
        ifsat = 0
        !
        ! ni: ice crystal number concentraiton   [hdc 5c]
        !
        temp = den(i,k)*max(qci(i,k,2),qcimin)
        temp = sqrt(sqrt(temp*temp*temp))
        xni(i,k) = min(max(5.38e7_rkx*temp,minni),maxni)
        eacrs = exp(0.07_rkx*(-supcol))
        xmi = den(i,k)*qci(i,k,2)/xni(i,k)
        diameter  = min(dicon * sqrt(xmi),dimax)
        vt2i = 1.49e4_rkx*diameter**1.31_rkx
        vt2r = pvtr*rslopeb(i,k,1)*denfac(i,k)
        vt2s = pvts*rslopeb(i,k,2)*denfac(i,k)
        vt2g = pvtg*rslopeb(i,k,3)*denfac(i,k)
        vt2h = pvth*rslopeb(i,k,4)*denfac(i,k)
        qsum(i,k) = max( (qrs(i,k,2) + qrs(i,k,3)), 1.e-15_rkx)
        if ( qsum(i,k) > 1.1e-15_rkx ) then
          vt2ave = (vt2s*qrs(i,k,2) + vt2g*qrs(i,k,3))/(qsum(i,k))
        else
          vt2ave = 0.0_rkx
        end if
        if ( supcol > 0.0_rkx .and. qci(i,k,2) > qcimin ) then
          if ( qrs(i,k,1) > qrsmin ) then
            !
            ! praci: accretion of cloud ice by rain [LF0 25]
            !        (t<t0: i->r)
            ! reduce collection efficiency (suggested by B. Wilt)
            !
            acrfac = 6.0_rkx*rslope2(i,k,1) + &
                     4.0_rkx*diameter*rslope(i,k,1) + diameter**2
            rceff = min(max(0.0_rkx,qrs(i,k,1)/qci(i,k,2)),1.0_rkx)**2
            praci(i,k) = min(mathpi*qci(i,k,2)*ncr(i,k,3) * &
              abs(vt2r-vt2i)*acrfac*0.25_rkx*rceff, qci(i,k,2)*rdtcld)
            !
            ! piacr: Accretion of rain by cloud ice [HL A19] [LFO 26]
            !        (t<t0: r->s or r->g)
            ! reduce collection efficiency (suggested by B. Wilt)
            !
            rceff = min(max(0.0_rkx, qci(i,k,2)/qrs(i,k,1)), 1.0_rkx)**2
            piacr(i,k) = min(pisqr*avtr*ncr(i,k,3)*denr*xni(i,k) * &
              denfac(i,k)*g7pbr*rslope3(i,k,1)*rslope2(i,k,1) * &
              rslopeb(i,k,1)/24.0_rkx/den(i,k)*rceff, qrs(i,k,1)*rdtcld)
          end if
          !
          ! niacr: Accretion of rain by cloud ice  [LH A25]
          !        (T<T0: NR->)
          ! reduce collection efficiency (suggested by B. Wilt)
          !
          if ( ncr(i,k,3) > nrmin .and. qrs(i,k,1) > 0.0_rkx ) then
            rceff = min(max(0.0_rkx, qci(i,k,2)/qrs(i,k,1)), 1.0_rkx)**2
            niacr(i,k) = min(mathpi*avtr*ncr(i,k,3)*xni(i,k) * &
              denfac(i,k)*g4pbr*rslope2(i,k,1) * &
              rslopeb(i,k,1)*0.25_rkx*rceff, ncr(i,k,3)*rdtcld)
          end if
          !
          ! psaci: Accretion of cloud ice by snow [HDC 10]
          !        (t<t0: i->s)
          !
          if( qrs(i,k,2) > qrsmin ) then
            acrfac = 2.0_rkx*rslope3(i,k,2) + &
                     2.0_rkx*diameter*rslope2(i,k,2) + &
                     diameter**2*rslope(i,k,2)
            psaci(i,k) = mathpi*qci(i,k,2)*eacrs*n0s*n0sfac * &
                         abs(vt2ave-vt2i)*acrfac*0.25_rkx
            psaci(i,k) = min(psaci(i,k), qci(i,k,2)*rdtcld)
          end if
          !
          ! pgaci: Accretion of cloud ice by graupel [HL A17] [LFO 41]
          !        (t<t0: i->g)
          !
          if( qrs(i,k,3) > qrsmin ) then
            egi = exp(0.07_rkx*(-supcol))
            acrfac = 2.0_rkx*rslope3(i,k,3) + &
                     2.0_rkx*diameter*rslope2(i,k,3) + &
                     diameter**2*rslope(i,k,3)
            pgaci(i,k) = mathpi*egi*qci(i,k,2)*n0g * &
              abs(vt2ave-vt2i)*acrfac*0.25_rkx
            pgaci(i,k) = min(pgaci(i,k), qci(i,k,2)*rdtcld)
          end if
          !
          ! phaci: Accretion of cloud ice by hail [BHT ]
          !        (T<T0: I->H)
          !
          if( qrs(i,k,4) > qrsmin ) then
            ehi = exp(0.07_rkx*(-supcol))
            acrfac = 2.0_rkx*rslope3(i,k,4) + &
                     2.0_rkx*diameter*rslope2(i,k,4) + &
                     diameter**2*rslope(i,k,4)
            phaci(i,k) = mathpi*ehi*qci(i,k,2)*n0h * &
              abs(vt2h-vt2i)*acrfac*0.25_rkx
            phaci(i,k) = min(phaci(i,k), qci(i,k,2)*rdtcld)
          end if
        end if
        !
        ! psacw: accretion of cloud water by snow  [HL A7] [LFO 24]
        !        (t<t0: c->s, and t>=t0: c->r)
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,2) > qrsmin .and. qci(i,k,1) > qcimin ) then
          rceff = min(max(qrs(i,k,2)/qci(i,k,1),0.0_rkx),1.0_rkx)**2
          psacw(i,k) = min(pacrc*n0sfac*rslope3(i,k,2) * &
            rslopeb(i,k,2)*rceff*qci(i,k,1)*denfac(i,k), qci(i,k,1)*rdtcld)
        end if
        !
        ! nsacw: Accretion of cloud water by snow  [LH A12]
        !        (NC ->)
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,2) > qrsmin .and. ncr(i,k,2) > ncmin .and. &
             qci(i,k,1) > qcimin ) then
          rceff = min(max(qrs(i,k,2)/qci(i,k,1),0.0_rkx),1.0_rkx)**2
          nsacw(i,k) = min(pacrc*n0sfac*rslope3(i,k,2) * &
            rslopeb(i,k,2)*rceff*ncr(i,k,2)*denfac(i,k), ncr(i,k,2)*rdtcld)
        end if
        !
        ! pgacw: Accretion of cloud water by graupel [HL A6] [LFO 40]
        !        (T<T0: C->G, and T>=T0: C->R)
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,3) > qrsmin .and. qci(i,k,1) > qcimin ) then
          rceff = min(max(qrs(i,k,3)/qci(i,k,1),0.0_rkx),1.0_rkx)**2
          pgacw(i,k) = min(pacrg*rslope3(i,k,3)*rslopeb(i,k,3) * &
            qci(i,k,1)*rceff*denfac(i,k), qci(i,k,1)*rdtcld)
        end if
        !
        ! ngacw: Accretion of cloud water by graupel [LH A13]
        !        (NC->
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,3) > qrsmin .and. ncr(i,k,2) > ncmin .and. &
             qci(i,k,1) > qcimin ) then
          rceff = min(max(qrs(i,k,3)/qci(i,k,1),0.0_rkx),1.0_rkx)**2
          ngacw(i,k) = min(pacrg*rslope3(i,k,3)*rslopeb(i,k,3) * &
            ncr(i,k,2)*rceff*denfac(i,k), ncr(i,k,2)*rdtcld)
        end if
        !
        ! paacw: Accretion of cloud water by averaged snow/graupel
        !        (T<T0: C->G or S, and T>=T0: C->R)
        !
        if( qsum(i,k) > 1.e-15_rkx ) then
          paacw(i,k) = (qrs(i,k,2)*psacw(i,k) + &
            qrs(i,k,3)*pgacw(i,k))/(qsum(i,k))
          !
          ! naacw: Accretion of cloud water by averaged snow/graupel
          !        (Nc->)
          !
          naacw(i,k) = (qrs(i,k,2)*nsacw(i,k) + &
            qrs(i,k,3)*ngacw(i,k))/(qsum(i,k))
        end if
        !
        ! phacw: Accretion of cloud water by hail [BHT A08]
        !        (T<T0: C->H, and T>=T0: C->R)
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,4) > qrsmin .and. qci(i,k,1) > qcimin ) then
          rceff = min(max(qrs(i,k,4)/qci(i,k,1),0.0_rkx),1.0_rkx)**2
          phacw(i,k) = min(pacrh*rslope3(i,k,4)*rslopeb(i,k,4) * &
            qci(i,k,1)*rceff*denfac(i,k), qci(i,k,1)*rdtcld)
        end if
        !
        ! nhacw: Accretion of cloud water by hail
        !        (NC->)
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,4) > qrsmin .and. ncr(i,k,2) > ncmin .and. &
             qci(i,k,1) > qcimin ) then
          rceff = min(max(qrs(i,k,4)/qci(i,k,1),0.0_rkx),1.0_rkx)**2
          nhacw(i,k) = min(pacrh*rslope3(i,k,4)*rslopeb(i,k,4) * &
              ncr(i,k,2)*rceff*denfac(i,k), ncr(i,k,2)*rdtcld)
        end if
        !
        ! pracs: Accretion of snow by rain [HL A11] [LFO 27]
        !         (T<T0: S->G)
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,2) > qrsmin .and. qrs(i,k,1) > qrsmin ) then
          if ( supcol > 0.0_rkx ) then
            acrfac = 5.0_rkx*rslope3(i,k,2)*rslope3(i,k,2) + &
                     4.0_rkx*rslope3(i,k,2)*rslope2(i,k,2)*rslope(i,k,1) + &
                     1.5_rkx*rslope2(i,k,2)*rslope2(i,k,2)*rslope2(i,k,1)
            rceff = min(max(qrs(i,k,1)/qrs(i,k,2),0.0_rkx),1.0_rkx)**2
            pracs(i,k) = min(pisqr*ncr(i,k,3)*n0s*n0sfac*acrfac*rceff* &
              abs(vt2r-vt2ave)*(dens/den(i,k)), qrs(i,k,2)*rdtcld)
          end if
          !
          ! psacr: Accretion of rain by snow [HL A10] [LFO 28]
          !         (T<T0:R->S or R->G) (T>=T0: enhance melting of snow)
          ! reduce collection efficiency (suggested by B. Wilt)
          !
          acrfac = 30.0_rkx*rslope3(i,k,1)*rslope2(i,k,1)*rslope(i,k,2)  + &
                   10.0_rkx*rslope2(i,k,1)*rslope2(i,k,1)*rslope2(i,k,2) + &
                   2.0_rkx*rslope3(i,k,1)*rslope3(i,k,2)
          rceff = min(max(qrs(i,k,2)/qrs(i,k,1),0.0_rkx),1.0_rkx)**2
          psacr(i,k) = min(pisqr*ncr(i,k,3)*n0s*n0sfac*acrfac*rceff* &
            abs(vt2ave-vt2r)*(denr/den(i,k)), qrs(i,k,1)*rdtcld)
        end if
        if ( qrs(i,k,2) > qrsmin .and. &
             qrs(i,k,1) > qrsmin .and. &
             ncr(i,k,3) > nrmin ) then
          !
          ! nsacr: Accretion of rain by snow  [LH A23]
          !       (T<T0:NR->)
          ! reduce collection efficiency (suggested by B. Wilt)
          !
          acrfac = 1.5_rkx*rslope2(i,k,1)*rslope(i,k,2) + &
                   1.0_rkx*rslope(i,k,1)*rslope2(i,k,2) + &
                   0.5_rkx*rslope3(i,k,2)
          rceff = min(max(0.0_rkx,qrs(i,k,2)/qrs(i,k,1)),1.0_rkx)**2
          nsacr(i,k) = min(mathpi*ncr(i,k,3)*n0s*n0sfac*acrfac*rceff * &
            abs(vt2ave-vt2r), ncr(i,k,3)*rdtcld)
        end if
        !
        ! pracg: Accretion of graupel by rain [BHT A17]
        !         (T<T0: G->H)
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,3) > qrsmin .and. qrs(i,k,1) > qrsmin ) then
          if( supcol > 0.0_rkx ) then
            acrfac = 5.0_rkx*rslope3(i,k,3)*rslope3(i,k,3) +        &
                     4.0_rkx*rslope3(i,k,3)*rslope2(i,k,3)*rslope(i,k,1) + &
                     1.5_rkx*rslope2(i,k,3)*rslope2(i,k,3)*rslope2(i,k,1)
            rceff = min(max(0.0_rkx,qrs(i,k,1)/qrs(i,k,3)),1.0_rkx)**2
            pracg(i,k) = min(pisqr*ncr(i,k,3)*n0g*acrfac*rceff * &
              abs(vt2r-vt2ave)*(deng/den(i,k)),qrs(i,k,3)*rdtcld)
          end if
          !
          ! pgacr: Accretion of rain by graupel [HL A12] [LFO 42]
          !         (T<T0: R->G) (T>=T0: enhance melting of graupel)
          ! reduce collection efficiency (suggested by B. Wilt)
          !
          acrfac = 30.0_rkx*rslope3(i,k,1)*rslope2(i,k,1)*rslope(i,k,3) + &
                   10.0_rkx*rslope2(i,k,1)*rslope2(i,k,1)*rslope2(i,k,3) + &
                   2.0_rkx*rslope3(i,k,1)*rslope3(i,k,3)
          rceff = min(max(0.0_rkx,qrs(i,k,3)/qrs(i,k,1)),1.0_rkx)**2
          pgacr(i,k) = min(pisqr*ncr(i,k,3)*n0g*acrfac*rceff * &
            abs(vt2ave-vt2r)*(denr/den(i,k)), qrs(i,k,1)*rdtcld)
        end if
        !
        ! ngacr: Accretion of rain by graupel  [LH A24]
        !        (T<T0: NR->)
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,3) > qrsmin .and. &
             qrs(i,k,1) > qrsmin .and. &
             ncr(i,k,3) > nrmin ) then
          acrfac = 1.5_rkx*rslope2(i,k,1)*rslope(i,k,3) + &
                   1.0_rkx*rslope(i,k,1)*rslope2(i,k,3) + &
                   0.5_rkx*rslope3(i,k,3)
          rceff = min(max(0.0_rkx,qrs(i,k,3)/qrs(i,k,1)),1.0_rkx)**2
          ngacr(i,k) = min(mathpi*ncr(i,k,3)*n0g*acrfac*rceff * &
            abs(vt2ave-vt2r), ncr(i,k,3)*rdtcld)
        end if
        ! pgacs: Accretion of snow by graupel [HL A13] [LFO 29]
        !        (S->G): This process is eliminated in V3.0 with the
        !        new combined snow/graupel fall speeds
        !
        if ( qrs(i,k,3) > qrsmin .and. qrs(i,k,2) > qrsmin ) then
          pgacs(i,k) = 0.0_rkx
        end if
        !
        ! phacr: Accretion of rain by hail [BHT A13]
        !         (T<T0: R->H) (T>=T0: enhance melting of hail)
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,4) > qrsmin .and. qrs(i,k,1) > qrsmin ) then
          acrfac = 30.0_rkx*rslope3(i,k,1)*rslope2(i,k,1)*rslope(i,k,4) + &
                   10.0_rkx*rslope3(i,k,1)*rslope(i,k,1)*rslope2(i,k,4) + &
                   2.0_rkx*rslope3(i,k,1)*rslope3(i,k,4)
          rceff = min(max(0.0_rkx,qrs(i,k,4)/qrs(i,k,1)),1.0_rkx)**2
          phacr(i,k) = min(pisqr*ncr(i,k,3)*n0h*acrfac*rceff * &
            abs(vt2h-vt2r)*(denr/den(i,k)), qrs(i,k,1)*rdtcld)
        end if
        !
        ! nhacr: Accretion of rain by hail
        !        (T<T0: NR->)
        ! reduce collection efficiency (suggested by B. Wilt)
        !
        if ( qrs(i,k,4) > qrsmin .and. &
             qrs(i,k,1) > qrsmin .and. &
             ncr(i,k,3) > nrmin ) then
          acrfac = 1.5_rkx*rslope2(i,k,1)*rslope(i,k,4) + &
                   1.0_rkx*rslope(i,k,1)*rslope2(i,k,4) + &
                   0.5_rkx*rslope3(i,k,4)
          rceff = min(max(0.0_rkx,qrs(i,k,4)/qrs(i,k,1)),1.0_rkx)**2
          nhacr(i,k) = min(mathpi*ncr(i,k,3)*n0h*acrfac*rceff * &
             abs(vt2h-vt2r), ncr(i,k,3)*rdtcld)
        end if
        !
        ! phacs: Accretion of snow by hail [BHT A14]
        !         (T<T0: S->H)
        !
        if ( qrs(i,k,4) > qrsmin .and. qrs(i,k,2) > qrsmin ) then
          acrfac = 5.0_rkx*rslope3(i,k,2)*rslope3(i,k,2)*rslope(i,k,4) + &
                   2.0_rkx*rslope3(i,k,2)*rslope2(i,k,2)*rslope2(i,k,4) + &
                   0.5_rkx*rslope2(i,k,2)*rslope2(i,k,2)*rslope3(i,k,4)
          phacs(i,k) = min(pisqr*eachs*n0s*n0sfac*n0h*abs(vt2h-vt2ave) * &
                       (dens/den(i,k))*acrfac, qrs(i,k,2)*rdtcld)
        end if
        !
        ! phacg: Accretion of snow by hail [BHT A15]
        !         (T<T0: G->H)
        !
        if ( qrs(i,k,4) > qrsmin .and. qrs(i,k,3) > qrsmin ) then
          acrfac = 5.0_rkx*rslope3(i,k,3)*rslope3(i,k,3)*rslope(i,k,4) + &
                   2.0_rkx*rslope3(i,k,3)*rslope2(i,k,3)*rslope2(i,k,4) + &
                   0.5_rkx*rslope2(i,k,3)*rslope2(i,k,3)*rslope3(i,k,4)
          phacg(i,k) = min(pisqr*eachg*n0g*n0h*abs(vt2h-vt2ave) * &
                       (deng/den(i,k))*acrfac, qrs(i,k,3)*rdtcld)
        end if
        !
        ! pgwet: wet growth of graupel [LFO 43]
        !
        rs0 = min(esatliq(tzero),0.99_rkx*p(i,k))
        rs0 = ep2*rs0/(p(i,k)-rs0)
        rs0 = max(rs0,qmin)
        ghw1 = den(i,k)*wlhv*diffus(t(i,k),p(i,k))*(rs0-qv(i,k)) - &
               xka(t(i,k),den(i,k))*(-supcol)
        ghw2 = den(i,k)*(wlhf+cpw*(-supcol))
        ghw3 = venfac(p(i,k),t(i,k),den(i,k)) * &
               sqrt(sqrt(egrav*den(i,k)/den0))
        ghw4 = den(i,k)*(wlhf-cpw*supcol+cpi*supcol)
        if ( qrs(i,k,3) > qrsmin ) then
          if( pgaci(i,k) > 0.0_rkx ) then
            egi = exp(0.07_rkx*(-supcol))
            pgaci_w(i,k) = pgaci(i,k)/egi
          else
            pgaci_w(i,k) = 0.0_rkx
          end if
          ! ghw2 vanishes about 79 K below freezing (latent heat of
          ! fusion against the heat of the colder water): dry growth
          if ( ghw2 > 0.0_rkx ) then
            pgwet(i,k) = ghw1/ghw2*(precg1*rslope2(i,k,3)      + &
                         precg3*ghw3*(rslope(i,k,3)**2.75_rkx) + &
                         ghw4*(pgaci_w(i,k)+pgacs(i,k)))
            pgwet(i,k) = max(pgwet(i,k), 0.0_rkx)
          else
            pgwet(i,k) = 0.0_rkx
          end if
        end if
        !
        ! Graupel collects ice and snow only once it reaches wet growth
        ! (it is assumed to increase in density then): in dry growth the
        ! collection of cloud water and rain is below 95% of the wet
        ! growth rate (WRF 4.8.1)
        !
        if ( pgacw(i,k)+pgacr(i,k) < 0.95_rkx*pgwet(i,k) ) then
          pgaci(i,k) = 0.0_rkx
          pgacs(i,k) = 0.0_rkx
        end if
        !
        ! phwet: wet growth of hail [LFO 43]
        !
        if ( qrs(i,k,4) > qrsmin ) then
          if ( phaci(i,k) > 0.0_rkx ) then
            ehi = exp(0.07_rkx*(-supcol))
            phaci_w(i,k) = phaci(i,k)/ehi
          else
            phaci_w(i,k) = 0.0_rkx
          end if
          ! ghw2 vanishes about 79 K below freezing (latent heat of
          ! fusion against the heat of the colder water): dry growth
          if ( ghw2 > 0.0_rkx ) then
            phwet(i,k) = ghw1/ghw2*(prech1*rslope2(i,k,4)      + &
                         prech3*ghw3*(rslope(i,k,4)**2.75_rkx) + &
                         ghw4*(phaci_w(i,k)+phacs(i,k)))
            phwet(i,k) = max(phwet(i,k), 0.0_rkx)
          else
            phwet(i,k) = 0.0_rkx
          end if
        end if
        !
        ! Same for hail, which collects ice, snow and graupel only once it
        ! reaches wet growth (WRF 4.8.1)
        !
        if ( phacw(i,k)+phacr(i,k) < 0.95_rkx*phwet(i,k) ) then
          phaci(i,k) = 0.0_rkx
          phacs(i,k) = 0.0_rkx
          phacg(i,k) = 0.0_rkx
        end if
        if ( supcol <= 0.0_rkx ) then
          xlf = wlhf
          !
          ! pseml: Enhanced melting of snow by accretion of water [HL A34]
          !        (T>=T0: S->R)
          !
          if ( qrs(i,k,2) > 0.0_rkx ) then
            pseml(i,k) = min(max(cpw*supcol*(paacw(i,k)+psacr(i,k))/xlf, &
                             -qrs(i,k,2)*rdtcld),0.0_rkx)
          end if
          !
          ! nseml: Enhanced melt of snow by accretion of water    [LH A29]
          !        (T>=T0: ->NR)
          !
          if ( qrs(i,k,2) > qrsmin ) then
            sfac = rslope(i,k,2)*n0s*n0sfac/qrs(i,k,2)
            nseml(i,k) = -sfac*pseml(i,k)
          end if
          !
          ! pgeml: Enhanced melting of graupel by accr of water [HL A24] [RH84
          ! A21-A22]
          !        (T>=T0: QG->QR)
          !
          if ( qrs(i,k,3) > 0.0_rkx ) then
            pgeml(i,k) = min(max(cpw*supcol*(paacw(i,k)+pgacr(i,k))/xlf, &
                        -qrs(i,k,3)*rdtcld),0.0_rkx)
          end if
          !
          ! ngeml: Enhanced melting of graupel by accretion of water [LH A30]
          !         (T>=T0: -> NR)
          !
          if ( qrs(i,k,3) > qrsmin ) then
            gfac = rslope(i,k,3)*n0g/qrs(i,k,3)
            ngeml(i,k) = -gfac*pgeml(i,k)
          end if
          !
          ! pheml: Enhanced melting of hail by accretion of water [BHT A23]
          !        (T>=T0: H->R)
          !
          if ( qrs(i,k,4) > 0.0_rkx ) then
            pheml(i,k) = min(max(cpw*supcol*(phacw(i,k)+phacr(i,k))/xlf,&
                             -qrs(i,k,4)*rdtcld),0.0_rkx)
          end if
          !
          ! nheml: Enhanced melting of hail by accretion of water [LH A30]
          !         (T>=T0: -> NR)
          !
          if ( qrs(i,k,4) > qrsmin ) then
            gfac = rslope(i,k,4)*n0h/qrs(i,k,4)
            nheml(i,k) = -gfac*pheml(i,k)
          end if
        end if
        !
        if ( supcol > 0.0_rkx ) then
          !
          ! pidep: deposition/sublimation rate of ice [hdc 9]
          !       (t<t0: v->i or i->v)
          !
          if ( qci(i,k,2) > 0.0_rkx .and. ifsat /= 1 ) then
            pidep(i,k) = 4.0_rkx*diameter*xni(i,k) * &
                        (rh(i,k,2)-1.0_rkx)/work1(i,k,2)
            supice = satdt-prevp(i,k)
            if ( pidep(i,k) < 0.0_rkx ) then
              pidep(i,k) = max(max(pidep(i,k),satdt*d_half),supice)
              pidep(i,k) = max(pidep(i,k),-qci(i,k,2)*rdtcld)
            else
              pidep(i,k) = min(min(pidep(i,k),satdt*d_half),supice)
            end if
            if ( abs(prevp(i,k)+pidep(i,k)) >= abs(satdt) ) ifsat = 1
          end if
          !
          ! psdep: deposition/sublimation rate of snow [hdc 14]
          !        (v->s or s->v)
          !
          if ( qrs(i,k,2) > 0.0_rkx .and. ifsat /= 1 ) then
            coeres = rslope2(i,k,2)*sqrt(rslope(i,k,2)*rslopeb(i,k,2))
            psdep(i,k) = (rh(i,k,2)-1.0_rkx)*n0sfac * &
                         (precs1*rslope2(i,k,2) + &
                          precs2*work2(i,k)*coeres)/work1(i,k,2)
            supice = satdt-prevp(i,k)-pidep(i,k)
            if ( psdep(i,k) < 0.0_rkx ) then
              psdep(i,k) = max(psdep(i,k),-qrs(i,k,2)*rdtcld)
              psdep(i,k) = max(max(psdep(i,k),satdt*d_half),supice)
            else
              psdep(i,k) = min(min(psdep(i,k),satdt*d_half),supice)
            end if
            if ( abs(prevp(i,k)+pidep(i,k)+psdep(i,k)) >= abs(satdt) ) then
              ifsat = 1
            end if
          end if
          !
          ! pgdep: deposition/sublimation rate of graupel [HL A21] [LFO 46]
          !        (T<T0: V->G or G->V)
          !
          if ( qrs(i,k,3) > 0.0_rkx .and. ifsat /= 1 ) then
            coeres = rslope2(i,k,3)*sqrt(rslope(i,k,3)*rslopeb(i,k,3))
            pgdep(i,k) = (rh(i,k,2)-1.0_rkx)*(precg1*rslope2(i,k,3) + &
                         precg2*work2(i,k)*coeres)/work1(i,k,2)
            supice = satdt-prevp(i,k)-pidep(i,k)-psdep(i,k)
            if( pgdep(i,k) < 0.0_rkx ) then
              pgdep(i,k) = max(pgdep(i,k),-qrs(i,k,3)*rdtcld)
              pgdep(i,k) = max(max(pgdep(i,k),satdt*d_half),supice)
            else
              pgdep(i,k) = min(min(pgdep(i,k),satdt*d_half),supice)
            end if
            if ( abs(prevp(i,k)+pidep(i,k) + &
                     psdep(i,k)+pgdep(i,k)) >= abs(satdt)) ifsat = 1
          end if
          !
          ! phdep: deposition/sublimation rate of hail [BHT A19]
          !        (T<T0: V->H or H->V)
          !
          if ( qrs(i,k,4) > 0.0_rkx .and. ifsat /= 1 ) then
            coeres = rslope2(i,k,4)*sqrt(rslope(i,k,4)*rslopeb(i,k,4))
            phdep(i,k) = (rh(i,k,2)-1.0_rkx)*(prech1*rslope2(i,k,4) + &
                         prech2*work2(i,k)*coeres)/work1(i,k,2)
            supice = satdt-prevp(i,k)-pidep(i,k)-psdep(i,k)-pgdep(i,k)
            if ( phdep(i,k) < 0.0_rkx ) then
              phdep(i,k) = max(phdep(i,k),-qrs(i,k,4)*rdtcld)
              phdep(i,k) = max(max(phdep(i,k),satdt*d_half),supice)
            else
              phdep(i,k) = min(min(phdep(i,k),satdt*d_half),supice)
            end if
            if ( abs(prevp(i,k)+pidep(i,k)+psdep(i,k) + &
                     pgdep(i,k)+phdep(i,k)) >= abs(satdt)) ifsat = 1
          end if
          !
          ! pigen: generation(nucleation) of ice from vapor [hl a50] [hdc 7-8]
          !       (t<t0: v->i)
          !
          if ( supsat > 0.0_rkx .and. ifsat /= 1 ) then
            supice = satdt-prevp(i,k)-pidep(i,k)-psdep(i,k) - &
                     pgdep(i,k)-phdep(i,k)
            xni0 = minni*exp(0.1_rkx*supcol)
            roqi0 = 4.92e-11_rkx*xni0**1.33_rkx
            pigen(i,k) = max(0.0_rkx, &
                         (roqi0/den(i,k)-max(qci(i,k,2),0.0_rkx))*rdtcld)
            pigen(i,k) = min(min(pigen(i,k),satdt),supice)
          end if
          !
          ! psaut: conversion(aggregation) of ice to snow [hdc 12]
          !       (t<t0: i->s)
          !
          if ( qci(i,k,2) > 0.0_rkx ) then
            qimax = roqimax/den(i,k)
            psaut(i,k) = max(0.0_rkx,(qci(i,k,2)-qimax)*rdtcld)
          end if
          !
          ! pgaut: conversion(aggregation) of snow to graupel [HL A4] [LFO 37]
          !        (T<T0: QS->QG)
          !
          if ( qrs(i,k,2) > 0.0_rkx ) then
            alpha2 = 1.e-3_rkx*exp(0.09_rkx*(-supcol))
            pgaut(i,k) = min(max(0.0_rkx,alpha2*(qrs(i,k,2)-qs0)), &
              qrs(i,k,2)*rdtcld)
          end if
        end if
        !
        ! phaut: conversion(aggregation) of grauple to hail [BHT A18]
        !        (T<T0: QG->QH)
        !
        if ( qrs(i,k,3) > 0.0_rkx ) then
          alpha2 = 1.e-3_rkx*exp(0.09_rkx*(-supcol))
          phaut(i,k) = min(max(0.0_rkx,alpha2*(qrs(i,k,3)-qs0)), &
            qrs(i,k,3)*rdtcld)
        end if
        !
        ! psevp: evaporation of melting snow [hl a35] [rh83 a27]
        !       (t>t0: s->v)
        !
        if ( supcol < 0.0_rkx ) then
          if ( qrs(i,k,2) > 0.0_rkx .and. rh(i,k,1) < 1.0_rkx ) then
            coeres = rslope2(i,k,2)*sqrt(rslope(i,k,2)*rslopeb(i,k,2))
            psevp(i,k) = (rh(i,k,1)-1.0_rkx)*n0sfac * &
                         (precs1*rslope2(i,k,2)+precs2*work2(i,k) * &
                         coeres)/work1(i,k,1)
            psevp(i,k) = min(max(psevp(i,k),-qrs(i,k,2)*rdtcld),0.0_rkx)
          end if
          !
          ! pgevp: Evaporation of melting graupel [HL A25] [RH84 A19]
          !       (T>=T0: QG->QV)
          !
          if ( qrs(i,k,3) > 0.0_rkx .and. rh(i,k,1) < 1.0_rkx ) then
            coeres = rslope2(i,k,3)*sqrt(rslope(i,k,3)*rslopeb(i,k,3))
            pgevp(i,k) = (rh(i,k,1)-1.0_rkx)*(precg1*rslope2(i,k,3) + &
                         precg2*work2(i,k)*coeres)/work1(i,k,1)
            pgevp(i,k) = min(max(pgevp(i,k),-qrs(i,k,3)*rdtcld),0.0_rkx)
          end if
          !
          ! phevp: Evaporation of melting hail [BHT A20]
          !       (T>=T0: QH->QV)
          !
          if ( qrs(i,k,4) > 0.0_rkx .and. rh(i,k,1) < 1.0_rkx ) then
            coeres = rslope2(i,k,4)*sqrt(rslope(i,k,4)*rslopeb(i,k,4))
            phevp(i,k) = (rh(i,k,1)-1.0_rkx)*(prech1*rslope2(i,k,4) + &
                         prech2*work2(i,k)*coeres)/work1(i,k,1)
            phevp(i,k) = min(max(phevp(i,k),-qrs(i,k,4)*rdtcld),0.0_rkx)
          end if
        end if
      end do
      !
      ! check mass conservation of generation terms and feedback to the
      ! large scale
      !
      do concurrent ( i = ims:ime, k = 1:kz )
        delta2 = 0.0_rkx
        delta3 = 0.0_rkx
        if ( qrs(i,k,1) < 1.e-4_rkx .and. &
             qrs(i,k,2) < 1.e-4_rkx) delta2 = 1.0_rkx
        if ( qrs(i,k,1) < 1.e-4_rkx) delta3 = 1.0_rkx
        if ( t(i,k) <= tzero ) then
          !
          ! cloud water
          !
          qval = max(qci(i,k,1),qcimin)
          source = (praut(i,k)+pracw(i,k)+paacw(i,k) + &
                    paacw(i,k)+phacw(i,k))*dtcld
          if ( source > qval ) then
            factor = qval/source
            praut(i,k) = praut(i,k)*factor
            pracw(i,k) = pracw(i,k)*factor
            paacw(i,k) = paacw(i,k)*factor
            phacw(i,k) = phacw(i,k)*factor
          end if
          !
          ! cloud ice
          !
          qval = max(qci(i,k,2),qcimin)
          source = (psaut(i,k)-pigen(i,k)-pidep(i,k)+praci(i,k) + &
                    psaci(i,k)+pgaci(i,k)+phaci(i,k))*dtcld
          if ( source > qval ) then
            factor = qval/source
            psaut(i,k) = psaut(i,k)*factor
            pigen(i,k) = pigen(i,k)*factor
            pidep(i,k) = pidep(i,k)*factor
            praci(i,k) = praci(i,k)*factor
            psaci(i,k) = psaci(i,k)*factor
            pgaci(i,k) = pgaci(i,k)*factor
            phaci(i,k) = phaci(i,k)*factor
          end if
          !
          ! rain
          !
          qval = max(qrs(i,k,1),qrsmin)
          source = (-praut(i,k)-prevp(i,k)-pracw(i,k)+piacr(i,k) + &
                     psacr(i,k)+pgacr(i,k)+phacr(i,k))*dtcld
          if (source > qval) then
            factor = qval/source
            praut(i,k) = praut(i,k)*factor
            prevp(i,k) = prevp(i,k)*factor
            pracw(i,k) = pracw(i,k)*factor
            piacr(i,k) = piacr(i,k)*factor
            psacr(i,k) = psacr(i,k)*factor
            pgacr(i,k) = pgacr(i,k)*factor
            phacr(i,k) = phacr(i,k)*factor
          end if
          !
          ! snow
          !
          qval = max(qrs(i,k,2),qrsmin)
          source = -(psdep(i,k)+psaut(i,k)-pgaut(i,k)+paacw(i,k)  + &
                    piacr(i,k)*delta3+praci(i,k)*delta3           + &
                    pvapg(i,k)+pvaph(i,k)                         - &
                    pracs(i,k)*(1.0_rkx-delta2)+psacr(i,k)*delta2 + &
                    psaci(i,k)-pgacs(i,k)-phacs(i,k) )*dtcld
          if ( source > qval ) then
            factor = qval/source
            psdep(i,k) = psdep(i,k)*factor
            psaut(i,k) = psaut(i,k)*factor
            pgaut(i,k) = pgaut(i,k)*factor
            paacw(i,k) = paacw(i,k)*factor
            pvapg(i,k) = pvapg(i,k)*factor
            pvaph(i,k) = pvaph(i,k)*factor
            psaci(i,k) = psaci(i,k)*factor
            piacr(i,k) = piacr(i,k)*factor
            praci(i,k) = praci(i,k)*factor
            psacr(i,k) = psacr(i,k)*factor
            pracs(i,k) = pracs(i,k)*factor
            pgacs(i,k) = pgacs(i,k)*factor
            phacs(i,k) = phacs(i,k)*factor
          end if
          !
          ! graupel
          !
          qval = max(qrs(i,k,3),qrsmin)
          source = -(pgdep(i,k)+pgaut(i,k)+pgaci(i,k)+paacw(i,k)         + &
                     pgacs(i,k)+piacr(i,k)*(1.0_rkx-delta3)              + &
                     praci(i,k)*(1.0_rkx-delta3)                         + &
                     psacr(i,k)*(1.0_rkx-delta2)                         + &
                     pgacr(i,k)*delta2                                   + &
                     pracs(i,k)*(1.0_rkx-delta2)                         - &
                     pracg(i,k)*(1.0_rkx-delta2)                         - &
                     phaut(i,k)-pvapg(i,k)-phacg(i,k)+primh(i,k))*dtcld
          if ( source > qval ) then
            factor = qval/source
            pgdep(i,k) = pgdep(i,k)*factor
            pgaut(i,k) = pgaut(i,k)*factor
            phaut(i,k) = phaut(i,k)*factor
            piacr(i,k) = piacr(i,k)*factor
            praci(i,k) = praci(i,k)*factor
            pracs(i,k) = pracs(i,k)*factor
            pracg(i,k) = pracg(i,k)*factor
            psacr(i,k) = psacr(i,k)*factor
            paacw(i,k) = paacw(i,k)*factor
            pgaci(i,k) = pgaci(i,k)*factor
            pgacr(i,k) = pgacr(i,k)*factor
            pgacs(i,k) = pgacs(i,k)*factor
            pvapg(i,k) = pvapg(i,k)*factor
            phacg(i,k) = phacg(i,k)*factor
            primh(i,k) = primh(i,k)*factor
          end if
          !
          ! hail
          !
          qval = max(qrs(i,k,4),qrsmin)
          source = -(phdep(i,k)+phaut(i,k)       + &
                     pgacr(i,k)*(1.0_rkx-delta2) + &
                     pracg(i,k)*(1.0_rkx-delta2) + &
                     phacw(i,k)+phacr(i,k)       + &
                     phaci(i,k)+phacs(i,k)       + &
                     phacg(i,k)-pvaph(i,k)       - &
                     primh(i,k))*dtcld
          if (source > qval) then
            factor = qval/source
            phdep(i,k) = phdep(i,k)*factor
            phaut(i,k) = phaut(i,k)*factor
            pracg(i,k) = pracg(i,k)*factor
            pgacr(i,k) = pgacr(i,k)*factor
            phacw(i,k) = phacw(i,k)*factor
            phaci(i,k) = phaci(i,k)*factor
            phacr(i,k) = phacr(i,k)*factor
            phacs(i,k) = phacs(i,k)*factor
            phacg(i,k) = phacg(i,k)*factor
            pvaph(i,k) = pvaph(i,k)*factor
            primh(i,k) = primh(i,k)*factor
          end if
          !
          !     cloud
          !
          qval = max(ncr(i,k,2),ncmin)
          source = (nraut(i,k)+nccol(i,k)+nracw(i,k) + &
                    naacw(i,k)+naacw(i,k)+nhacw(i,k))*dtcld
          if (source > qval) then
            factor = qval/source
            nraut(i,k) = nraut(i,k)*factor
            nccol(i,k) = nccol(i,k)*factor
            nracw(i,k) = nracw(i,k)*factor
            naacw(i,k) = naacw(i,k)*factor
            nhacw(i,k) = nhacw(i,k)*factor
          end if
          !
          !     rain
          !
          qval = max(ncr(i,k,3),nrmin)
          source = (-nraut(i,k)+nrcol(i,k)+niacr(i,k) + &
                     nsacr(i,k)+ngacr(i,k)+nhacr(i,k))*dtcld
          if (source > qval) then
            factor = qval/source
            nraut(i,k) = nraut(i,k)*factor
            nrcol(i,k) = nrcol(i,k)*factor
            niacr(i,k) = niacr(i,k)*factor
            nsacr(i,k) = nsacr(i,k)*factor
            ngacr(i,k) = ngacr(i,k)*factor
            nhacr(i,k) = nhacr(i,k)*factor
          end if
          !
          work2(i,k)=-(prevp(i,k)+psdep(i,k)+pgdep(i,k)+phdep(i,k) + &
                       pigen(i,k)+pidep(i,k))
          ! update
          qv(i,k) = qv(i,k)+work2(i,k)*dtcld
          pccw(i,k) = pccw(i,k) + min(qci(i,k,1),(praut(i,k) + &
                    pracw(i,k)+paacw(i,k)+paacw(i,k)+phacw(i,k))*dtcld)
          qci(i,k,1) = max(qci(i,k,1)-(praut(i,k)+pracw(i,k) + &
                           paacw(i,k)+paacw(i,k)+phacw(i,k))*dtcld,0.0_rkx)
          qrs(i,k,1) = max(qrs(i,k,1)+(praut(i,k)+pracw(i,k)          + &
                          prevp(i,k)-piacr(i,k)-pgacr(i,k)            - &
                          psacr(i,k)-phacr(i,k))*dtcld,0.0_rkx)
          qci(i,k,2) = max(qci(i,k,2)-(psaut(i,k)+praci(i,k)+psaci(i,k) + &
                          pgaci(i,k)+phaci(i,k)-pigen(i,k)-pidep(i,k))  * &
                          dtcld,0.0_rkx)
          qrs(i,k,2) = max(qrs(i,k,2)+(psdep(i,k)+psaut(i,k)+paacw(i,k) + &
                          pvapg(i,k)+pvaph(i,k)-pgaut(i,k)              + &
                          psaci(i,k)-pgacs(i,k)-phacs(i,k)              + &
                          piacr(i,k)*delta3+praci(i,k)*delta3           + &
                          psacr(i,k)*delta2                             - &
                          pracs(i,k)*(1.0_rkx-delta2))*dtcld,0.0_rkx)
          qrs(i,k,3) = max(qrs(i,k,3)+(pgdep(i,k)+pgaut(i,k)          + &
                          piacr(i,k)*(1.0_rkx-delta3)                 + &
                          praci(i,k)*(1.0_rkx-delta3)                 + &
                          psacr(i,k)*(1.0_rkx-delta2)                 + &
                          pgacr(i,k)*delta2                           + &
                          pgaci(i,k)+paacw(i,k)+pgacs(i,k)+primh(i,k) + &
                          pracs(i,k)*(1.0_rkx-delta2)                 - &
                          pracg(i,k)*(1.0_rkx-delta2)                 - &
                          phaut(i,k)-pvapg(i,k)-phacg(i,k))*dtcld,0.0_rkx)
          qrs(i,k,4) = max(qrs(i,k,4)+(phdep(i,k)+phaut(i,k)          + &
                          pgacr(i,k)*(1.0_rkx-delta2)                 + &
                          pracg(i,k)*(1.0_rkx-delta2)                 + &
                          phacw(i,k)+phacr(i,k)+phaci(i,k)+phacs(i,k) + &
                          phacg(i,k)-pvaph(i,k)-primh(i,k))*dtcld,0.0_rkx)
          ncr(i,k,2) = max(ncr(i,k,2)+(-nraut(i,k)-nccol(i,k) - &
                           nracw(i,k)-naacw(i,k)-naacw(i,k) -   &
                           nhacw(i,k))*dtcld,0.0_rkx)
          ncr(i,k,3) = max(ncr(i,k,3)+(nraut(i,k)-nrcol(i,k) - &
                           niacr(i,k)-nsacr(i,k)-ngacr(i,k) -  &
                           nhacr(i,k))*dtcld,0.0_rkx)
          xlf = wlhs-xl(i,k)
          xlwork2 = -wlhs*(psdep(i,k)+pgdep(i,k)+phdep(i,k)+pidep(i,k) + &
                     pigen(i,k))-xl(i,k)*prevp(i,k)                    - &
                     xlf*(piacr(i,k)+paacw(i,k)+paacw(i,k)+phacw(i,k)  + &
                     phacr(i,k)+pgacr(i,k)+psacr(i,k))
          t(i,k) = t(i,k)-xlwork2/cpm(i,k)*dtcld
        else   ! T > tzero
          !
          ! cloud water
          !
          qval = max(qci(i,k,1),qcimin)
          source = (praut(i,k)+pracw(i,k)+paacw(i,k) + &
                    paacw(i,k)+phacw(i,k))*dtcld
          if ( source > qval ) then
            factor = qval/source
            praut(i,k) = praut(i,k)*factor
            pracw(i,k) = pracw(i,k)*factor
            paacw(i,k) = paacw(i,k)*factor
            phacw(i,k) = phacw(i,k)*factor
          end if
          !
          ! rain
          !
          qval = max(qrs(i,k,1),qrsmin)
          source = (-prevp(i,k)-praut(i,k)+pseml(i,k)+pgeml(i,k) + &
                    pheml(i,k)-pracw(i,k)-paacw(i,k)-paacw(i,k) -  &
                    phacw(i,k))*dtcld
          if ( source > qval ) then
            factor = qval/source
            praut(i,k) = praut(i,k)*factor
            prevp(i,k) = prevp(i,k)*factor
            pracw(i,k) = pracw(i,k)*factor
            paacw(i,k) = paacw(i,k)*factor
            phacw(i,k) = phacw(i,k)*factor
            pseml(i,k) = pseml(i,k)*factor
            pgeml(i,k) = pgeml(i,k)*factor
            pheml(i,k) = pheml(i,k)*factor
          end if
          !
          ! snow
          !
          qval = max(qrs(i,k,2),qrsmin)
          source = (pgacs(i,k)+phacs(i,k)-pseml(i,k)-psevp(i,k))*dtcld
          if ( source > qval ) then
            factor = qval/source
            pgacs(i,k) = pgacs(i,k)*factor
            phacs(i,k) = phacs(i,k)*factor
            psevp(i,k) = psevp(i,k)*factor
            pseml(i,k) = pseml(i,k)*factor
          end if
          !
          ! graupel
          !
          qval = max(qrs(i,k,3),qrsmin)
          source = -(pgacs(i,k)+pgevp(i,k)+pgeml(i,k)-phacg(i,k))*dtcld
          if ( source > qval ) then
            factor = qval/source
            pgacs(i,k) = pgacs(i,k)*factor
            pgevp(i,k) = pgevp(i,k)*factor
            pgeml(i,k) = pgeml(i,k)*factor
            phacg(i,k) = phacg(i,k)*factor
          end if
          !
          ! hail
          !
          qval = max(qrs(i,k,4),qrsmin)
          source = -(phacs(i,k)+phacg(i,k)+phevp(i,k)+pheml(i,k))*dtcld
          if ( source > qval ) then
            factor = qval/source
            phacs(i,k) = phacs(i,k)*factor
            phacg(i,k) = phacg(i,k)*factor
            phevp(i,k) = phevp(i,k)*factor
            pheml(i,k) = pheml(i,k)*factor
          end if
          !
          !     cloud
          !
          qval = max(ncr(i,k,2),ncmin)
          source = (nraut(i,k)+nccol(i,k)+nracw(i,k)+naacw(i,k) + &
                    naacw(i,k)+nhacw(i,k))*dtcld
          if ( source > qval ) then
            factor = qval/source
            nraut(i,k) = nraut(i,k)*factor
            nccol(i,k) = nccol(i,k)*factor
            nracw(i,k) = nracw(i,k)*factor
            naacw(i,k) = naacw(i,k)*factor
            nhacw(i,k) = nhacw(i,k)*factor
          end if
          !
          !     rain
          !
          qval = max(ncr(i,k,3),nrmin)
          source = (-nraut(i,k)+nrcol(i,k)-nseml(i,k)-ngeml(i,k) - &
                     nheml(i,k))*dtcld
          if ( source > qval ) then
            factor = qval/source
            nraut(i,k) = nraut(i,k)*factor
            nrcol(i,k) = nrcol(i,k)*factor
            nseml(i,k) = nseml(i,k)*factor
            ngeml(i,k) = ngeml(i,k)*factor
            nheml(i,k) = nheml(i,k)*factor
          end if

          work2(i,k) = -(prevp(i,k)+psevp(i,k)+pgevp(i,k)+phevp(i,k))
          ! update
          qv(i,k) = qv(i,k) + work2(i,k)*dtcld
          pccw(i,k) = pccw(i,k) + min(qci(i,k,1),(praut(i,k) + &
             pracw(i,k)+paacw(i,k)+paacw(i,k)+phacw(i,k))*dtcld)
          qci(i,k,1) = max(qci(i,k,1)-(praut(i,k)+pracw(i,k) + &
             paacw(i,k)+paacw(i,k)+phacw(i,k))*dtcld,0.0_rkx)
          qrs(i,k,1) = max(qrs(i,k,1)+(praut(i,k)+pracw(i,k) + &
             prevp(i,k)+paacw(i,k)+paacw(i,k)+phacw(i,k) - &
             pseml(i,k)-pgeml(i,k)-pheml(i,k))*dtcld,0.0_rkx)
          qrs(i,k,2) = max(qrs(i,k,2)+(psevp(i,k)+pseml(i,k) - &
             pgacs(i,k)-phacs(i,k))*dtcld,0.0_rkx)
          qrs(i,k,3) = max(qrs(i,k,3)+(pgacs(i,k)+pgevp(i,k) + &
             pgeml(i,k)-phacg(i,k))*dtcld,0.0_rkx)
          qrs(i,k,4) = max(qrs(i,k,4)+(phacs(i,k)+phacg(i,k) + &
             phevp(i,k)+pheml(i,k))*dtcld,0.0_rkx)
          ncr(i,k,2) = max(ncr(i,k,2)+(-nraut(i,k)-nccol(i,k) - &
             nracw(i,k)-naacw(i,k)-naacw(i,k)-nhacw(i,k))*dtcld,0.0_rkx)
          ncr(i,k,3) = max(ncr(i,k,3)+(nraut(i,k)-nrcol(i,k)+ &
             nseml(i,k)+ngeml(i,k)+nheml(i,k))*dtcld,0.0_rkx)
          xlf = wlhs-xl(i,k)
          xlwork2 = -xl(i,k)*(prevp(i,k)+psevp(i,k)+pgevp(i,k) + &
            phevp(i,k))-xlf*(pseml(i,k)+pgeml(i,k)+pheml(i,k))
          t(i,k) = t(i,k)-xlwork2/cpm(i,k)*dtcld
        end if
      end do

      do concurrent ( i = ims:ime, k = 1:kz )
        qs(i,k,1) = esatliq(t(i,k))
        qs(i,k,1) = min(qs(i,k,1),0.99_rkx*p(i,k))
        qs(i,k,1) = ep2 * qs(i,k,1) / (p(i,k) - qs(i,k,1))
        qs(i,k,1) = max(qs(i,k,1),qmin)
        rh(i,k,1) = max(qv(i,k)/qs(i,k,1),qmin)
      end do

      do concurrent ( i = ims:ime, k = 1:kz )
        qrs_tmp(i,k,1) = qrs(i,k,1)
        ncr_tmp(i,k) = ncr(i,k,3)
      end do
      call slope_wdm7(ims,ime,qrs_tmp,ncr_tmp,den,denfac,t, &
                      rslope,rslopeb,rslope2,rslope3,work1,workn)

      do concurrent ( i = ims:ime, k = 1:kz )
        !
        ! re-compute the mean-volume drop diameter       [LH A10]
        ! for raindrop distribution
        !
        avedia(i,k,2) = rslope(i,k,1)*diafac
        !
        ! Nrevp_s: evaporation/condensation rate of rain   [LH A14]
        !        (NR->NC)
        !
        if ( avedia(i,k,2) <= di82 ) then
          ncr(i,k,2) = ncr(i,k,2)+ncr(i,k,3)
          ncr(i,k,3) = 0.0_rkx
          !
          ! Prevp_s: evaporation/condensation rate of rain [LH A15] [KK 23]
          !        (QR->QC)
          !
          qci(i,k,1) = qci(i,k,1)+qrs(i,k,1)
          qrs(i,k,1) = 0.0_rkx
        end if
      end do

      do concurrent ( i = ims:ime, k = 1:kz )
        !
        ! rate of change of cloud drop concentration due to CCN activation
        ! pcact: QV -> QC                                 [LH 8]  [KK 14]
        ! ncact: NCCN -> NC                               [LH A2] [KK 12]
        !
        if ( rh(i,k,1) > 1.0_rkx ) then
          ncact(i,k) = max(0.0_rkx,((ncr(i,k,1)+ncr(i,k,2)) * &
             min(1.0_rkx,(rh(i,k,1)/satmax)**actk) - ncr(i,k,2)))*rdtcld
          ncact(i,k) = min(ncact(i,k), ncr(i,k,1)*rdtcld)
          pcact(i,k) = min(4.0_rkx*mathpi*denr * &
            (actr*1.e-6_rkx)**3*ncact(i,k)/(3.0_rkx*den(i,k)), &
            max(qv(i,k),0.0_rkx)*rdtcld)
          qv(i,k) = max(qv(i,k)-pcact(i,k)*dtcld,0.0_rkx)
          qci(i,k,1) = max(qci(i,k,1)+pcact(i,k)*dtcld,0.0_rkx)
          ncr(i,k,1) = max(ncr(i,k,1)-ncact(i,k)*dtcld,0.0_rkx)
          ncr(i,k,2) = max(ncr(i,k,2)+ncact(i,k)*dtcld,0.0_rkx)
          t(i,k) = t(i,k)+pcact(i,k)*xl(i,k)/cpm(i,k)*dtcld
        end if
        !
        !  pcond:condensational/evaporational rate of cloud water
        !  [HL A46] [RH83 A6]
        !     if there exists additional water vapor condensated/if
        !     evaporation of cloud water is not enough to remove subsaturation
        !  (QV->QC or QC->QV)
        !
        qs(i,k,1) = esatliq(t(i,k))
        qs(i,k,1) = min(qs(i,k,1),0.99_rkx*p(i,k))
        qs(i,k,1) = ep2 * qs(i,k,1) / (p(i,k) - qs(i,k,1))
        qs(i,k,1) = max(qs(i,k,1),qmin)
        work1(i,k,1) = conden(t(i,k),qv(i,k),qs(i,k,1),xl(i,k),cpm(i,k))
        work2(i,k) = qci(i,k,1)+work1(i,k,1)
        pcond(i,k) = min(max(work1(i,k,1)*rdtcld,0.0_rkx), &
                         max(qv(i,k),0.0_rkx)*rdtcld)
        if ( qci(i,k,1) > 0.0_rkx .and. work1(i,k,1) < 0.0_rkx ) then
          pcond(i,k) = max(work1(i,k,1),-qci(i,k,1))*rdtcld
        end if
        !
        ! evaporation of Cloud number concentration  [LH A3]
        ! (NC->NCCN)
        !
        if ( pcond(i,k) == -qci(i,k,1)*rdtcld ) then
          ncr(i,k,1) = ncr(i,k,1)+ncr(i,k,2)
          ncr(i,k,2) = 0.0_rkx
        end if
        qv(i,k) = qv(i,k)-pcond(i,k)*dtcld
        qci(i,k,1) = max(qci(i,k,1)+pcond(i,k)*dtcld,0.0_rkx)
        t(i,k) = t(i,k)+pcond(i,k)*xl(i,k)/cpm(i,k)*dtcld
      end do
      !----------------------------------------------------------------
      !     padding for small values
      !
      do concurrent ( i = ims:ime, k = 1:kz )
        if ( qci(i,k,1) <= qcimin ) qci(i,k,1) = 0.0_rkx
        if ( qci(i,k,2) <= qcimin ) qci(i,k,2) = 0.0_rkx
        if ( qrs(i,k,1) >= qrsmin .and. ncr(i,k,3) > nrmin ) then
          lamdax = lamdar(qrs(i,k,1),den(i,k),ncr(i,k,3))
          if ( lamdax <= lamdarmin ) then
            lamdax = lamdarmin
            ncr(i,k,3) = den(i,k)*qrs(i,k,1)*(lamdax**3)/pidnr
          else if ( lamdax >= lamdarmax ) then
            lamdax = lamdarmax
            ncr(i,k,3) = den(i,k)*qrs(i,k,1)*(lamdax**3)/pidnr
          end if
        end if
        if ( qci(i,k,1) >= qcimin .and. ncr(i,k,2) > ncmin ) then
          lamdax = lamdac(qci(i,k,1),den(i,k),ncr(i,k,2))
          if ( lamdax <= lamdacmin ) then
            lamdax = lamdacmin
            ncr(i,k,2) = den(i,k)*qci(i,k,1)*(lamdax**3)/pidnc
          else if ( lamdax >= lamdacmax ) then
            lamdax = lamdacmax
            ncr(i,k,2) = den(i,k)*qci(i,k,1)*(lamdax**3)/pidnc
          end if
        end if
      end do
    end do bigloop  ! big loops
  end subroutine wdm72d

  subroutine slope_wdm7(ims,ime,qrs,ncr,den,denfac,t,rslope, &
                        rslopeb,rslope2,rslope3,vt,vtn)
    implicit none
    integer(ik4), intent(in) :: ims, ime
    real(rkx), dimension(ims:ime,kz,4), intent(in) :: qrs
    real(rkx), dimension(ims:ime,kz), intent(in) :: ncr, den, denfac, t
    real(rkx), dimension(ims:ime,kz,4), intent(out) :: rslope, rslopeb
    real(rkx), dimension(ims:ime,kz,4), intent(out) :: rslope2, rslope3, vt
    real(rkx), dimension(ims:ime,kz), intent(out) :: vtn
    real(rkx) :: supcol, n0sfac, olr
    integer(ik4) :: i, k

    do concurrent ( i = ims:ime, k = 1:kz )
      !
      ! n0s: intercept parameter for snow [m-4] [hdc 6]
      !
      if ( qrs(i,k,1) <= qrsmin .or. ncr(i,k) <= nrmin ) then
        rslope(i,k,1) = rslopermax
        rslopeb(i,k,1) = rsloperbmax
        rslope2(i,k,1) = rsloper2max
        rslope3(i,k,1) = rsloper3max
      else
        olr = 1.0_rkx/lamdar(qrs(i,k,1),den(i,k),ncr(i,k))
        rslope(i,k,1) = min(olr,1.e-3_rkx)
        rslopeb(i,k,1) = rslope(i,k,1)**bvtr
        rslope2(i,k,1) = rslope(i,k,1)*rslope(i,k,1)
        rslope3(i,k,1) = rslope2(i,k,1)*rslope(i,k,1)
      end if
      if ( qrs(i,k,2) <= qrsmin ) then
        rslope(i,k,2) = rslopesmax
        rslopeb(i,k,2) = rslopesbmax
        rslope2(i,k,2) = rslopes2max
        rslope3(i,k,2) = rslopes3max
      else
        supcol = tzero-t(i,k)
        n0sfac = max(min(exp(alpha*supcol),nfacmax),1.0_rkx)
        rslope(i,k,2) = 1.0_rkx/lamdas(qrs(i,k,2),den(i,k),n0sfac)
        rslopeb(i,k,2) = rslope(i,k,2)**bvts
        rslope2(i,k,2) = rslope(i,k,2)*rslope(i,k,2)
        rslope3(i,k,2) = rslope2(i,k,2)*rslope(i,k,2)
      end if
      if ( qrs(i,k,3) <= qrsmin ) then
        rslope(i,k,3) = rslopegmax
        rslopeb(i,k,3) = rslopegbmax
        rslope2(i,k,3) = rslopeg2max
        rslope3(i,k,3) = rslopeg3max
      else
        rslope(i,k,3) = 1.0_rkx/lamdag(qrs(i,k,3),den(i,k))
        rslopeb(i,k,3) = rslope(i,k,3)**bvtg
        rslope2(i,k,3) = rslope(i,k,3)*rslope(i,k,3)
        rslope3(i,k,3) = rslope2(i,k,3)*rslope(i,k,3)
      end if
      if ( qrs(i,k,4) <= qrsmin) then
        rslope(i,k,4) = rslopehmax
        rslopeb(i,k,4) = rslopehbmax
        rslope2(i,k,4) = rslopeh2max
        rslope3(i,k,4) = rslopeh3max
      else
        rslope(i,k,4) = 1.0_rkx/lamdah(qrs(i,k,4),den(i,k))
        rslopeb(i,k,4) = rslope(i,k,4)**bvth
        rslope2(i,k,4) = rslope(i,k,4)*rslope(i,k,4)
        rslope3(i,k,4) = rslope2(i,k,4)*rslope(i,k,4)
      end if
      vt(i,k,1) = pvtr*rslopeb(i,k,1)*denfac(i,k)
      vt(i,k,2) = pvts*rslopeb(i,k,2)*denfac(i,k)
      vt(i,k,3) = pvtg*rslopeb(i,k,3)*denfac(i,k)
      vt(i,k,4) = pvth*rslopeb(i,k,4)*denfac(i,k)
      vtn(i,k) = pvtrn*rslopeb(i,k,1)*denfac(i,k)
      if ( qrs(i,k,1) <= 0.0_rkx ) vt(i,k,1) = 0.0_rkx
      if ( qrs(i,k,2) <= 0.0_rkx ) vt(i,k,2) = 0.0_rkx
      if ( qrs(i,k,3) <= 0.0_rkx ) vt(i,k,3) = 0.0_rkx
      if ( qrs(i,k,4) <= 0.0_rkx ) vt(i,k,4) = 0.0_rkx
      if ( ncr(i,k) <= 0.0_rkx ) vtn(i,k) = 0.0_rkx
    end do
  end subroutine slope_wdm7

  pure subroutine slope_rain(qrs,ncr,den,denfac,vt,vtn)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: qrs, den, denfac, ncr
    real(rkx), intent(out) :: vt, vtn
    real(rkx) :: rslope, rslopeb

    if ( qrs <= qrsmin .or. ncr <= nrmin ) then
      rslope = rslopermax
      rslopeb = rsloperbmax
      ! rslope2 = rsloper2max
      ! rslope3 = rsloper3max
    else
      rslope = min(1.0_rkx/lamdar(qrs,den,ncr),1.e-3_rkx)
      rslopeb = rslope**bvtr
      ! rslope2 = rslope*rslope
      ! rslope3 = rslope2*rslope
    end if
    vt = pvtr*rslopeb*denfac
    vtn = pvtrn*rslopeb*denfac
    if ( qrs <= 0.0_rkx ) vt = 0.0_rkx
    if ( ncr <= 0.0_rkx ) vtn = 0.0_rkx
  end subroutine slope_rain

  subroutine slope_rain2d(ims,ime,qrs,ncr,den,denfac,rslope,rslopeb, &
                          rslope2,rslope3,vt,vtn)
    implicit none
    integer(ik4), intent(in) :: ims, ime
    real(rkx), dimension(ims:ime,kz), intent(in) :: qrs, den, denfac, ncr
    real(rkx), dimension(ims:ime,kz), intent(out) :: rslope, rslopeb
    real(rkx), dimension(ims:ime,kz), intent(out) :: rslope2, rslope3
    real(rkx), dimension(ims:ime,kz), intent(out) :: vt, vtn
    integer(ik4) :: k, i

    do concurrent ( i = ims:ime, k = 1:kz )
      if ( qrs(i,k) <= qrsmin .or. ncr(i,k) <= nrmin ) then
        rslope(i,k) = rslopermax
        rslopeb(i,k) = rsloperbmax
        rslope2(i,k) = rsloper2max
        rslope3(i,k) = rsloper3max
      else
        rslope(i,k) = min(1.0_rkx / &
          lamdar(qrs(i,k),den(i,k),ncr(i,k)),1.e-3_rkx)
        rslopeb(i,k) = rslope(i,k)**bvtr
        rslope2(i,k) = rslope(i,k)*rslope(i,k)
        rslope3(i,k) = rslope2(i,k)*rslope(i,k)
      end if
      vt(i,k) = pvtr*rslopeb(i,k)*denfac(i,k)
      vtn(i,k) = pvtrn*rslopeb(i,k)*denfac(i,k)
      if ( qrs(i,k) <= 0.0_rkx ) vt(i,k) = 0.0_rkx
      if ( ncr(i,k) <= 0.0_rkx ) vtn(i,k) = 0.0_rkx
    end do
  end subroutine slope_rain2d

  pure subroutine slope_snow(qrs,den,denfac,t,vt)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: t, qrs, den, denfac
    real(rkx), intent(out) :: vt
    real(rkx) :: supcol, n0sfac
    real(rkx) :: rslope, rslopeb

    !---------------------------------------------------------------
    ! n0s: Intercept parameter for snow [m-4] [HDC 6]
    !---------------------------------------------------------------
    if ( qrs <= qrsmin ) then
      rslope = rslopesmax
      rslopeb = rslopesbmax
      ! rslope2 = rslopes2max
      ! rslope3 = rslopes3max
    else
      supcol = tzero-t
      n0sfac = max(min(exp(alpha*supcol),nfacmax),1.0_rkx)
      rslope = 1.0_rkx/lamdas(qrs,den,n0sfac)
      rslopeb = rslope**bvts
      ! rslope2 = rslope*rslope
      ! rslope3 = rslope2*rslope
    end if
    vt = pvts*rslopeb*denfac
    if ( qrs <= 0.0_rkx ) vt = 0.0_rkx
  end subroutine slope_snow

  pure subroutine slope_graup(qrs,den,denfac,vt)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: qrs, den, denfac
    real(rkx), intent(out) :: vt
    real(rkx) :: rslope, rslopeb

    !---------------------------------------------------------------
    ! n0s: Intercept parameter for snow [m-4] [HDC 6]
    !---------------------------------------------------------------
    if ( qrs <= qrsmin ) then
      rslope = rslopegmax
      rslopeb = rslopegbmax
      ! rslope2 = rslopeg2max
      ! rslope3 = rslopeg3max
    else
      rslope = 1.0_rkx/lamdag(qrs,den)
      rslopeb = rslope**bvtg
      ! rslope2 = rslope*rslope
      ! rslope3 = rslope2*rslope
    end if
    vt = pvtg*rslopeb*denfac
    if ( qrs <= 0.0_rkx ) vt = 0.0_rkx
  end subroutine slope_graup

  pure subroutine slope_hail(qrs,den,denfac,vt)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: qrs, den, denfac
    real(rkx), intent(out) :: vt
    real(rkx) :: rslope, rslopeb

    if ( qrs <= qrsmin ) then
      rslope = rslopehmax
      rslopeb = rslopehbmax
      ! rslope2 = rslopeh2max
      ! rslope3 = rslopeh3max
    else
      rslope = 1.0_rkx/lamdah(qrs,den)
      rslopeb = rslope**bvth
      ! rslope2 = rslope*rslope
      ! rslope3 = rslope2*rslope
    end if
    vt = pvth*rslopeb*denfac
    if ( qrs <= 0.0_rkx ) vt = 0.0_rkx
  end subroutine slope_hail
  !
  ! For non-iteration semi-lagrangain forward advection for cloud
  ! with mass conservation and positive definite advection
  ! 2nd order interpolation with monotonic piecewise linear method
  ! This routine is under assumption of decfl < 1 for semi_lagrangian
  !
  ! dzl    depth of model layer in meter
  ! wwl    terminal velocity at model layer m/s
  ! rql    cloud density*mixing ration
  ! precip precipitation
  ! dt     time step
  ! id     kind of precip: 0 test case; 1 raindrop  2: snow
  ! iter   how many time to guess mean terminal velocity: 0 pure forward.
  !        0 : use departure wind for advection
  !        1 : use mean wind for advection
  !        > 1 : use mean wind after iter-1 iterations
  !
  ! Author: Hann-Ming Henry Juang <henry.juang@noaa.gov>
  !         implemented by Song-You Hong
  !
  subroutine nislfv_rain_plmr(ims,ime,denl,denfacl,dzl, &
                             wwl,rql,rnl,precip,dt,id,maxiter)
    implicit none
    integer(ik4), intent(in) :: ims, ime, id, maxiter
    real(rkx), dimension(ims:ime,kz), intent(in) :: denl
    real(rkx), dimension(ims:ime,kz), intent(in) :: denfacl
    real(rkx), dimension(ims:ime,kz), intent(in) :: dzl
    real(rkx), dimension(ims:ime,kz), intent(in) :: wwl
    real(rkx), dimension(ims:ime,kz), intent(inout) :: rql, rnl
    real(rkx), dimension(ims:ime), intent(out) :: precip
    real(rkx), intent(in) :: dt

    integer(ik4) :: i, k, n, m, kk, kb, kt
    real(rkx) :: tl, tl2, qql, dql, qqd
    real(rkx) :: th, th2, qqh, dqh
    real(rkx) :: ztop
    logical :: lkt
    real(rkx) :: zsum, qsum, xdim, xdip
    real(rkx) :: allold, decfl
    real(rkx), dimension(ims:ime,kz) :: ww, was
    real(rkx) :: qr, wa, wa2
    real(rkx), dimension(ims:ime,kz+1) :: wi, zi, za, dza, qa, qmi, qpi
    real(rkx), parameter :: fa1 = 9.0_rkx/16.0_rkx
    real(rkx), parameter :: fa2 = 1.0_rkx/16.0_rkx
    real(rkx), parameter :: con1 = 0.05_rkx

    !$acc parallel loop gang vector
    i_loop : &
    do i = ims, ime
      precip(i) = 0.0_rkx
      !$acc loop seq
      do k = 1, kz
        ww(i,k) = wwl(i,k)
      end do
      ! skip for no precipitation for all layers
      allold = 0.0_rkx
      !$acc loop seq
      do k = 1, kz
        allold = allold + rql(i,k)
      end do
      if ( allold <= 0.0_rkx ) then
        cycle i_loop
      end if
      !
      ! compute interface values
      !
      zi(i,1) = 0.0_rkx
      !$acc loop seq
      do k = 1, kz
        zi(i,k+1) = zi(i,k)+dzl(i,k)
      end do
      !
      !
      n = 1
      do
        ! plm is 2nd order, we can use 2nd order wi or 3rd order wi
        ! 2nd order interpolation to get wi
        wi(i,1) = ww(i,1)
        wi(i,kzp1) = ww(i,kz)
        !$acc loop seq
        do k = 2, kz
          wi(i,k) = (ww(i,k)*dzl(i,k-1) + &
                     ww(i,k-1)*dzl(i,k))/(dzl(i,k-1)+dzl(i,k))
        end do
        ! 3rd order interpolation to get wi
        wi(i,1) = ww(i,1)
        wi(i,2) = d_half*(ww(i,2)+ww(i,1))
        !$acc loop seq
        do k = 3, kzm1
          wi(i,k) = fa1*(ww(i,k)+ww(i,k-1))-fa2*(ww(i,k+1)+ww(i,k-2))
        end do
        wi(i,kz) = d_half*(ww(i,kz)+ww(i,kzm1))
        wi(i,kzp1) = ww(i,kz)
        !
        ! terminate of top of raingroup
        !
        !$acc loop seq
        do k = 2, kz
          if ( ww(i,k) == 0.0_rkx ) wi(i,k) = ww(i,k-1)
        end do
        !
        ! diffusivity of wi
        !
        !$acc loop seq
        do k = kz, 1, -1
          decfl = (wi(i,k+1)-wi(i,k))*dt/dzl(i,k)
          if ( decfl > con1 ) then
            wi(i,k) = wi(i,k+1) - con1*dzl(i,k)/dt
          end if
        end do
        ! compute arrival point
        !$acc loop seq
        do k = 1, kzp1
          za(i,k) = zi(i,k) - wi(i,k)*dt
        end do
        !$acc loop seq
        do k = 1, kz
          dza(i,k) = za(i,k+1)-za(i,k)
        end do
        dza(i,kzp1) = zi(i,kzp1) - za(i,kzp1)
        !
        ! compute deformation at arrival point
        !
        !$acc loop seq
        do k = 1, kz
          qa(i,k) = rql(i,k)*dzl(i,k)/dza(i,k)
        end do
        qa(i,kzp1) = 0.0_rkx
        if ( n > maxiter ) exit
        !
        ! compute arrival terminal velocity, and estimate mean
        ! terminal velocity then back to use mean terminal velocity
        !
        !$acc loop seq
        do k = 1, kz
          qr = qa(i,k)/denl(i,k)
          if ( id == 1 ) then
            call slope_rain(qr,rnl(i,k),denl(i,k),denfacl(i,k),wa,wa2)
          else if ( id == 2 ) then
            call slope_hail(qr,denl(i,k),denfacl(i,k),wa)
          end if
          if ( n >= 2 ) wa = d_half*(wa+was(i,k))
          ! mean wind is average of departure and new arrival winds
          ww(i,k) = d_half * ( wwl(i,k)+wa )
          was(i,k) = wa
        end do
        n = n + 1
      end do

      !$acc loop seq
      do k = 2, kz
        xdip = (qa(i,k+1)-qa(i,k)) / (dza(i,k+1)+dza(i,k))
        xdim = (qa(i,k)-qa(i,k-1)) / (dza(i,k-1)+dza(i,k))
        if ( ( xdip <= 0.0_rkx .and. xdim >= 0.0_rkx ) .or. &
             ( xdip >= 0.0_rkx .and. xdim <= 0.0_rkx ) ) then
          qmi(i,k) = qa(i,k)
          qpi(i,k) = qa(i,k)
        else
          qpi(i,k) = qa(i,k) + d_half*(xdip+xdim)*dza(i,k)
          qmi(i,k) = 2.0_rkx*qa(i,k) - qpi(i,k)
          if ( qpi(i,k) < 0.0_rkx .or. qmi(i,k) < 0.0_rkx ) then
            qpi(i,k) = qa(i,k)
            qmi(i,k) = qa(i,k)
          end if
        end if
      end do
      qpi(i,1) = qa(i,1)
      qmi(i,1) = qa(i,1)
      qmi(i,kzp1) = qa(i,kzp1)
      qpi(i,kzp1) = qa(i,kzp1)
      !
      ! interpolation to regular point
      !
      !$acc loop seq
      do k = 1, kz
        rql(i,k) = 0.0_rkx
      end do
      kb = 1
      kt = 1
      !$acc loop seq
      intp : &
      do k = 1, kz
        kb = max(kb-1,1)
        kt = max(kt-1,1)
        ! find kb and kt
        if ( zi(i,k) >= za(i,kzp1) ) then
          exit intp
        else
          !$acc loop seq
          find_kb : &
          do kk = kb, kz
            if ( zi(i,k) <= za(i,kk+1) ) then
              kb = kk
              exit find_kb
            else
              cycle find_kb
            end if
          end do find_kb
          ztop = zi(i,k+1)
          lkt = .false.
          !$acc loop seq
          find_kt : &
          do kk = kt, kzp1
            if ( zi(i,k+1) <= za(i,kk) ) then
              kt = kk
              lkt = .true.
              exit find_kt
            else
              cycle find_kt
            end if
          end do find_kt
          ! Nothing arrives above the top arrival interface za(kzp1)
          if ( .not. lkt ) then
            kt = kzp1
            ztop = za(i,kzp1)
          end if
          kt = kt - 1
          ! compute q with piecewise constant method
          if ( kt == kb ) then
            tl = (zi(i,k)-za(i,kb)) / dza(i,kb)
            th = (ztop-za(i,kb)) / dza(i,kb)
            tl2 = tl*tl
            th2 = th*th
            qqd = d_half*(qpi(i,kb)-qmi(i,kb))
            qqh = qqd*th2+qmi(i,kb)*th
            qql = qqd*tl2+qmi(i,kb)*tl
            rql(i,k) = (qqh-qql)/(th-tl)
          else if ( kt > kb ) then
            tl = (zi(i,k)-za(i,kb))/dza(i,kb)
            tl2 = tl*tl
            qqd = d_half*(qpi(i,kb)-qmi(i,kb))
            qql = qqd*tl2+qmi(i,kb)*tl
            dql = qa(i,kb)-qql
            zsum = (1.0_rkx-tl)*dza(i,kb)
            qsum = dql*dza(i,kb)
            if ( kt-kb > 1 ) then
              !$acc loop seq
              do m = kb+1, kt-1
                zsum = zsum + dza(i,m)
                qsum = qsum + qa(i,m) * dza(i,m)
              end do
            end if
            th = (ztop-za(i,kt))/dza(i,kt)
            th2 = th*th
            qqd = d_half*(qpi(i,kt)-qmi(i,kt))
            dqh = qqd*th2+qmi(i,kt)*th
            zsum = zsum + th*dza(i,kt)
            qsum = qsum + dqh*dza(i,kt)
            rql(i,k) = qsum/zsum
          end if
          ! The means cover zi(k) to ztop only, the rest of the layer is
          ! empty
          if ( ztop < zi(i,k+1) ) then
            rql(i,k) = rql(i,k)*(ztop-zi(i,k))/(zi(i,k+1)-zi(i,k))
          end if
          cycle intp
        end if
      end do intp
      !
      ! rain out
      !
      !$acc loop seq
      sum_precip3: &
      do k = 1, kz
        if ( za(i,k) < 0.0_rkx .and. za(i,k+1) < 0.0_rkx ) then
          precip(i) = precip(i) + qa(i,k)*dza(i,k)
          cycle sum_precip3
        else if ( za(i,k) < 0.0_rkx .and. za(i,k+1) >= 0.0_rkx ) then
          ! below ground part with the PLM integral of the remap
          tl = (d_zero-za(i,k))/dza(i,k)
          qqd = d_half*(qpi(i,k)-qmi(i,k))
          precip(i) = precip(i) + (qqd*tl*tl+qmi(i,k)*tl)*dza(i,k)
          exit sum_precip3
        else
          exit sum_precip3
        end if
      end do sum_precip3
    end do i_loop
  end subroutine nislfv_rain_plmr

  subroutine nislfv_rain_plm6(ims,ime,denl,denfacl,tkl,dzl,wwl,rql, &
                              rql2,precip1,precip2,dt,maxiter)
    implicit none
    integer(ik4), intent(in) :: ims, ime, maxiter
    real(rkx), dimension(ims:ime,kz), intent(in) :: denl
    real(rkx), dimension(ims:ime,kz), intent(in) :: denfacl
    real(rkx), dimension(ims:ime,kz), intent(in) :: tkl
    real(rkx), dimension(ims:ime,kz), intent(in) :: dzl
    real(rkx), dimension(ims:ime,kz), intent(in) :: wwl
    real(rkx), dimension(ims:ime,kz), intent(inout) :: rql, rql2
    real(rkx), dimension(ims:ime), intent(out) :: precip1, precip2
    real(rkx), intent(in) :: dt

    integer(ik4) :: i, k, n, m, kk, kb, kt, ist
    real(rkx) :: tl, tl2, qql, dql, qqd
    real(rkx) :: th, th2, qqh, dqh
    real(rkx) :: ztop
    logical :: lkt
    real(rkx) :: zsum, qsum, xdim, xdip
    real(rkx) :: allold, decfl
    real(rkx) :: precip_col
    real(rkx), dimension(ims:ime,kz) :: ww, was
    real(rkx), dimension(ims:ime,kz+1) :: wi, zi, za
    real(rkx) :: qr, qr2, wa, wa2, qn
    real(rkx), dimension(ims:ime,kz+1) :: dza, qa, qa2, qmi, qpi
    real(rkx), parameter :: fa1 = 9.0_rkx/16.0_rkx
    real(rkx), parameter :: fa2 = 1.0_rkx/16.0_rkx
    real(rkx), parameter :: con1 = 0.05_rkx

    !$acc parallel loop gang vector
    i_loop : &
    do i = ims, ime
      precip_col = 0.0_rkx
      precip1(i) = 0.0_rkx
      precip2(i) = 0.0_rkx
      !$acc loop seq
      do k = 1, kz
        ww(i,k) = wwl(i,k)
      end do
      ! skip for no precipitation for all layers
      allold = 0.0_rkx
      !$acc loop seq
      do k = 1, kz
        allold = allold + rql(i,k) + rql2(i,k)
      end do
      if ( allold <= 0.0_rkx ) then
        cycle i_loop
      end if
      ! compute interface values
      zi(i,1) = 0.0_rkx
      !$acc loop seq
      do k = 1, kz
        zi(i,k+1) = zi(i,k)+dzl(i,k)
      end do
      n = 1
      do
        ! plm is 2nd order, we can use 2nd order wi or 3rd order wi
        ! 2nd order interpolation to get wi
        wi(i,1) = ww(i,1)
        wi(i,kzp1) = ww(i,kz)
        !$acc loop seq
        do k = 2, kz
          wi(i,k) = (ww(i,k)*dzl(i,k-1) + &
                     ww(i,k-1)*dzl(i,k))/(dzl(i,k-1)+dzl(i,k))
        end do
        ! 3rd order interpolation to get wi
        wi(i,1) = ww(i,1)
        wi(i,2) = d_half*(ww(i,2)+ww(i,1))
        !$acc loop seq
        do k = 3, kzm1
          wi(i,k) = fa1*(ww(i,k)+ww(i,k-1))-fa2*(ww(i,k+1)+ww(i,k-2))
        end do
        wi(i,kz) = d_half*(ww(i,kz)+ww(i,kzm1))
        wi(i,kzp1) = ww(i,kz)
        !
        ! terminate of top of raingroup
        !
        !$acc loop seq
        do k = 2, kz
          if ( ww(i,k) == 0.0_rkx ) wi(i,k) = ww(i,k-1)
        end do
        !diffusivity of wi
        !$acc loop seq
        do k = kz, 1, -1
          decfl = (wi(i,k+1)-wi(i,k))*dt/dzl(i,k)
          if ( decfl > con1 ) then
            wi(i,k) = wi(i,k+1) - con1*dzl(i,k)/dt
          end if
        end do
        ! compute arrival point
        !$acc loop seq
        do k = 1, kzp1
          za(i,k) = zi(i,k) - wi(i,k)*dt
        end do
        !$acc loop seq
        do k = 1, kz
          dza(i,k) = za(i,k+1)-za(i,k)
        end do
        dza(i,kzp1) = zi(i,kzp1)-za(i,kzp1)
        ! compute deformation at arrival point
        !$acc loop seq
        do k = 1, kz
          qa(i,k) = max(rql(i,k)*dzl(i,k)/dza(i,k),d_zero)
          qa2(i,k) = max(rql2(i,k)*dzl(i,k)/dza(i,k),d_zero)
        end do
        qa(i,kzp1) = 0.0_rkx
        qa2(i,kzp1) = 0.0_rkx
        !
        ! compute arrival terminal velocity, and estimate mean
        ! terminal velocity then back to use mean terminal velocity
        !
        if ( n > maxiter ) exit
        !$acc loop seq
        do k = 1, kz
          qr = qa(i,k)/denl(i,k)
          qr2 = qa2(i,k)/denl(i,k)
          call slope_snow(qr,denl(i,k),denfacl(i,k),tkl(i,k),wa)
          call slope_graup(qr2,denl(i,k),denfacl(i,k),wa2)
          if ( qr > qrsmin .or. qr2 > qrsmin ) then
            wa = (wa*qr + wa2*qr2)/(qr+qr2)
          else
            wa = 0.0_rkx
          end if
          if ( n >= 2 ) wa = d_half*(wa+was(i,k))
          ! mean wind is average of departure and new arrival winds
          ww(i,k) = d_half * ( wwl(i,k)+wa )
          was(i,k) = wa
        end do
        n = n + 1
      end do
      !$acc loop seq
      do k = 1, kz
        rql(i,k) = d_zero
        rql2(i,k) = d_zero
      end do
      !$acc loop seq
      ist_loop : &
      do ist = 1, 2
        if ( ist == 2 ) then
          !$acc loop seq
          do k = 1, kz
            qa(i,k) = qa2(i,k)
          end do
        end if
        !end do ist_loop
        precip_col = 0.0_rkx
        ! estimate values at arrival cell interface with monotone
        !$acc loop seq
        do k = 2, kz
          xdip = (qa(i,k+1)-qa(i,k)) / (dza(i,k+1)+dza(i,k))
          xdim = (qa(i,k)-qa(i,k-1)) / (dza(i,k-1)+dza(i,k))
          if ( ( xdip <= 0.0_rkx .and. xdim >= 0.0_rkx ) .or. &
               ( xdip >= 0.0_rkx .and. xdim <= 0.0_rkx ) ) then
            qmi(i,k) = qa(i,k)
            qpi(i,k) = qa(i,k)
          else
            qpi(i,k) = qa(i,k) + d_half*(xdip+xdim)*dza(i,k)
            qmi(i,k) = 2.0_rkx*qa(i,k) - qpi(i,k)
            if( qpi(i,k) < 0.0_rkx .or. qmi(i,k) < 0.0_rkx ) then
              qpi(i,k) = qa(i,k)
              qmi(i,k) = qa(i,k)
            end if
          end if
        end do
        qpi(i,1) = qa(i,1)
        qmi(i,1) = qa(i,1)
        qmi(i,kzp1) = qa(i,kzp1)
        qpi(i,kzp1) = qa(i,kzp1)
        ! interpolation to regular point
        !
        kb = 1
        kt = 1
        !$acc loop seq
        intp : &
        do k = 1, kz
          qn = d_zero
          kb = max(kb-1,1)
          kt = max(kt-1,1)
          ! find kb and kt
          if ( zi(i,k) >= za(i,kzp1) ) then
            exit intp
          else
            !$acc loop seq
            find_kb : &
            do kk = kb, kz
              if ( zi(i,k) <= za(i,kk+1) ) then
                kb = kk
                exit find_kb
              else
                cycle find_kb
              end if
            end do find_kb
            ztop = zi(i,k+1)
            lkt = .false.
            !$acc loop seq
            find_kt : &
            do kk = kt, kzp1
              if ( zi(i,k+1) <= za(i,kk) ) then
                kt = kk
                lkt = .true.
                exit find_kt
              else
                cycle find_kt
              end if
            end do find_kt
            ! Nothing arrives above the top arrival interface za(kzp1)
            if ( .not. lkt ) then
              kt = kzp1
              ztop = za(i,kzp1)
            end if
            kt = kt - 1
            ! compute q with piecewise constant method
            if ( kt == kb ) then
              tl = (zi(i,k)-za(i,kb)) / dza(i,kb)
              th = (ztop-za(i,kb)) / dza(i,kb)
              tl2 = tl*tl
              th2 = th*th
              qqd = d_half*(qpi(i,kb)-qmi(i,kb))
              qqh = qqd*th2+qmi(i,kb)*th
              qql = qqd*tl2+qmi(i,kb)*tl
              qn = (qqh-qql)/(th-tl)
            else if ( kt > kb ) then
              tl = (zi(i,k)-za(i,kb))/dza(i,kb)
              tl2 = tl*tl
              qqd = d_half*(qpi(i,kb)-qmi(i,kb))
              qql = qqd*tl2+qmi(i,kb)*tl
              dql = qa(i,kb)-qql
              zsum = (1.0_rkx-tl)*dza(i,kb)
              qsum = dql*dza(i,kb)
              if ( kt-kb > 1 ) then
                !$acc loop seq
                do m = kb+1, kt-1
                  zsum = zsum + dza(i,m)
                  qsum = qsum + qa(i,m) * dza(i,m)
                end do
              end if
              th = (ztop-za(i,kt))/dza(i,kt)
              th2 = th*th
              qqd = d_half*(qpi(i,kt)-qmi(i,kt))
              dqh = qqd*th2+qmi(i,kt)*th
              zsum = zsum + th*dza(i,kt)
              qsum = qsum + dqh*dza(i,kt)
              qn = qsum/zsum
            end if
            ! The means cover zi(k) to ztop only, the rest of the layer is
            ! empty
            if ( ztop < zi(i,k+1) ) then
              qn = qn*(ztop-zi(i,k))/(zi(i,k+1)-zi(i,k))
            end if
            if ( ist == 1 ) then
              rql(i,k) = qn
            else
              rql2(i,k) = qn
            end if
            cycle intp
          end if
        end do intp
        ! rain out
        !
        !$acc loop seq
        sum_precip1: &
        do k = 1, kz
          if ( za(i,k) < 0.0_rkx .and. za(i,k+1) < 0.0_rkx ) then
            precip_col = precip_col + qa(i,k)*dza(i,k)
            cycle sum_precip1
          else if ( za(i,k) < 0.0_rkx .and. za(i,k+1) >= 0.0_rkx ) then
            ! below ground part with the PLM integral of the remap
            tl = (d_zero-za(i,k))/dza(i,k)
            qqd = d_half*(qpi(i,k)-qmi(i,k))
            precip_col = precip_col + (qqd*tl*tl+qmi(i,k)*tl)*dza(i,k)
            exit sum_precip1
          else
            exit sum_precip1
          end if
        end do sum_precip1
        if ( ist == 1 ) then
          precip1(i) = precip_col
        else
          precip2(i) = precip_col
        end if
      end do ist_loop
    end do i_loop
  end subroutine nislfv_rain_plm6
  !
  ! rgmma function:  use infinite product form
  !
  pure real(rkx) function rgmma(x)
    implicit none
    real(rkx), intent(in) :: x
    integer(ik4), parameter :: imax = 10000
    real(rkx) :: y
    integer(ik4) :: i
    if ( x == 1.0_rkx ) then
      rgmma = 0.0_rkx
    else
      rgmma = x * exp(m_euler*x)
      do i = 1, imax
        y = real(i,rkx)
        rgmma = rgmma*(1.0_rkx+x/y)*exp(-x/y)
      end do
      rgmma = 1.0_rkx/rgmma
    end if
  end function rgmma

  pure real(rkx) function cpmcal(q)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: q
    cpmcal = cpd*(1.0_rkx-max(q,qmin)) + cpv*max(q,qmin)
  end function cpmcal

  ! diffus: diffusion coefficient of the water vapor

  pure real(rkx) function diffus(x,y)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: x, y
    diffus = 8.794e-5_rkx * exp(log(x)*(1.81_rkx)) / y
  end function diffus

  ! viscos: kinematic viscosity(m2s-1)

  pure real(rkx) function viscos(x,y)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: x, y
    viscos = 1.496e-6_rkx * (x*sqrt(x)) /(x+120.0_rkx)/y
    ! viscos = 1.496e-6_rkx *x**1.5_rkx / (x+120.0_rkx)/y
  end function viscos

  pure real(rkx) function xka(x,y)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: x, y
    xka = 1.414e3_rkx * viscos(x,y) * y
  end function xka

  pure real(rkx) function diffac(a,b,c,d,e)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: a, b, c, d, e
    diffac = d*a*a/(xka(c,d)*rwat*c*c)+1.0_rkx/(e*diffus(c,b))
  end function diffac

  pure real(rkx) function venfac(a,b,c)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: a, b, c
    venfac = exp(log((viscos(b,c)/diffus(b,a)))*(1.0_rkx/3.0_rkx)) / &
                 sqrt(viscos(b,c))*sqrt(sqrt(den0/c))
  end function venfac

  pure real(rkx) function conden(a,b,c,d,e)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: a, b, c, d, e
    conden = (max(b,qmin)-c)/(1.0_rkx+d*d/(rwat*e)*c/(a*a))
  end function conden
  !
  ! size distributions: (x=mixing ratio, y=air density):
  ! valid for mixing ratio > 1.e-9 kg/kg.
  !
  pure real(rkx) function lamdac(x,y,z)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: x, y, z
    lamdac = exp(log(((pidnc*z)/(x*y)))*(1.0_rkx/3.0_rkx))
  end function lamdac

  pure real(rkx) function lamdar(x,y,z)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: x, y, z
    lamdar = exp(log(((pidnr*z)/(x*y)))*(1.0_rkx/3.0_rkx))
  end function lamdar

  pure real(rkx) function lamdas(x,y,z)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: x, y, z
    lamdas = sqrt(sqrt(pidn0s*z/(x*y)))
  end function lamdas

  pure real(rkx) function lamdag(x,y)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: x, y
    lamdag = sqrt(sqrt(pidn0g/(x*y)))
  end function lamdag

  pure real(rkx) function lamdah(x,y)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: x, y
    lamdah = sqrt(sqrt(pidn0h/(x*y)))
  end function lamdah
  !
  !  Compute radiation effective radii of cloud water, ice, and snow for
  !  single-moment microphysics.
  !  These are entirely consistent with microphysics assumptions, not
  !  constant or otherwise ad hoc as is internal to most radiation
  !  schemes.
  !  Coded and implemented by Soo Ya Bae, KIAPS, January 2015.
  !
!  subroutine effectrad_wdm7(t,qc,qi,qs,rho,re_qc,re_qi,re_qs)
!    implicit none
!    real(rkx), dimension(kz), intent(in) :: t
!    real(rkx), dimension(kz), intent(in) :: qc
!    real(rkx), dimension(kz), intent(in) :: qi
!    real(rkx), dimension(kz), intent(in) :: qs
!    real(rkx), dimension(kz), intent(in) :: rho
!    real(rkx), dimension(kz), intent(inout) :: re_qc
!    real(rkx), dimension(kz), intent(inout) :: re_qi
!    real(rkx), dimension(kz), intent(inout) :: re_qs
!
!    integer(ik4) :: k
!    real(rkx), dimension(kz) :: ni
!    real(rkx), dimension(kz) :: rqc
!    real(rkx), dimension(kz) :: rqi
!    real(rkx), dimension(kz) :: rni
!    real(rkx), dimension(kz) :: rqs
!    real(rkx) :: temp, lamdac, lamdas, supcol, n0sfac
!    ! diameter of ice in m
!    real(rkx) :: diai
!    logical :: has_qc, has_qi, has_qs
!
!    !..minimum microphys values
!    real(rkx), parameter :: r1 = 1.e-12_rkx
!    real(rkx), parameter :: r2 = 1.e-6_rkx
!    !..mass power law relations:  mass = am*d**bm
!    real(rkx), parameter :: bm_r = 3.0_rkx
!    real(rkx), parameter :: obmr = 1.0_rkx/bm_r
!    real(rkx), parameter :: nc0  = 3.e8_rkx
!
!    has_qc = .false.
!    has_qi = .false.
!    has_qs = .false.
!
!    do k = 1, kz
!      ! for cloud
!      rqc(k) = max(r1, qc(k)*rho(k))
!      if ( rqc(k) > r1 ) has_qc = .true.
!      ! for ice
!      rqi(k) = max(r1, qi(k)*rho(k))
!      temp = (rho(k)*qi(k))
!      temp = sqrt(sqrt(temp*temp*temp))
!      ni(k) = min(max(5.38e7_rkx*temp,minni),maxni)
!      rni(k)= max(r2, ni(k)*rho(k))
!      if ( rqi(k) > r1 .and. rni(k) > r2 ) has_qi = .true.
!      ! for snow
!      rqs(k) = max(r1, qs(k)*rho(k))
!      if (rqs(k) > r1) has_qs = .true.
!    end do
!
!    if ( has_qc ) then
!      do k = 1, kz
!        if ( rqc(k) <= r1 ) cycle
!        lamdac   = (pidnc*nc0/rqc(k))**obmr
!        re_qc(k) =  max(2.51e-6_rkx,min(1.5_rkx*(1.0_rkx/lamdac),50.e-6_rkx))
!      end do
!    end if
!
!    if ( has_qi ) then
!      do k = 1, kz
!        if ( rqi(k) <= r1 .or. rni(k) <= r2 ) cycle
!        diai = 11.9_rkx*sqrt(rqi(k)/ni(k))
!        re_qi(k) = max(10.01e-6_rkx,min(0.75_rkx*0.163_rkx*diai,125.e-6_rkx))
!      end do
!    end if
!
!    if ( has_qs ) then
!      do k = 1, kz
!        if ( rqs(k) <= r1 ) cycle
!        supcol = tzero-t(k)
!        n0sfac = max(min(exp(alpha*supcol),nfacmax),1.0_rkx)
!        lamdas = sqrt(sqrt(pidn0s*n0sfac/rqs(k)))
!        re_qs(k) = max(25.e-6_rkx,min(0.5_rkx*(1.0_rkx/lamdas), 999.e-6_rkx))
!      end do
!    end if
!  end subroutine effectrad_wdm7

#include <saturation.inc>

end module mod_micro_wdm7

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
