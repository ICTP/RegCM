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
!    Documentation:
!
!    Authors: code loosely based on toy model developed by Tompkins
!        implemented and further developed by Nogherotto in REGCM in 2013-2015
!
!    Code implements a 5 phase prognostic cloud microphysics scheme with a
!    diagnostic treatment of cloud fraction
!
!    - The cloud cover is parameterized using the diagnostic scheme of
!      Xu and Randall 96
!
!    - Microphysics were originally based on Tiedtke 93 and Tompkins et al. 2007
!      but with a number of modifications to the melting, collection,
!      autoconversion
!
!    - Solver is a simple implicit solver, implemented layer by layer
!      Original tests in REGCM4 published in Nogherotto et al. 2016
!
!    Modifications:
!      201704: Tompkins and Nogherotto
!       a) repetition of code removed for layer k=1 and tidy up of
!          duplicate/redundant arrays
!       b) Bug fixes to autoconversion terms for all parameterization scheme
!          (CCOVER missing)
!       c) Sedimentation term moved before BF-type process and loss sink
!          included in the first guess to improve supercooled liquid water
!          at top of mixed phase clouds (no need for cloud top distance
!          deposition "fudge".
!       d) Factor 2 fudge removed from deposition term
!       e) A number of clean up terms added to remove tiny cloud/precipiation
!          amounts
!       f) Collection fudge factor removed from autoconversion and replaced by
!          explicit parameterization from Khairoutdinov and Kogan [2000].
!
!::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

module mod_micro_nogtom
  use mod_realkinds, only : rk8, rkx
  use mod_dynparam, only : ici1, ici2, idynamic, jci1, jci2, kz, kzp1
  use mod_stdio, only : stderr
  use mod_mpmessage, only : fatal
  use mod_memutil, only : getmem
#ifdef DEBUG
  use mod_service, only : dbgslen, time_begin, time_end
#endif
  use mod_regcm_types, only : ik4, micro_2_mod, mod_2_micro, nogtom_stats
  use mod_constants, only : d_zero, d_one, d_half, d_two, d_1000
  use mod_constants, only : dlowval, mathpi, ep2, secph
  use mod_constants, only : tzero, rtice, rtwat_rtice_r
  use mod_constants, only : rhoh2o, rovcp
  use mod_constants, only : wlhfocp, wlhsocp, wlhvocp
  use mod_constants, only : rwat, wlhs, rep2
  use mod_constants, only : egrav, regrav
  use mod_runparams, only : nqx
  use mod_runparams, only : iqqv => iqv !vapor
  use mod_runparams, only : iqql => iqc !liquid
  use mod_runparams, only : iqqr => iqr !rain
  use mod_runparams, only : iqqi => iqi !ice
  use mod_runparams, only : iqqs => iqs !snow
  use mod_runparams, only : dt, rdt, dtsec
  use mod_runparams, only : ichem, iaerosol, iindirect, rcrit
  use mod_runparams, only : budget_compute
  use mod_runparams, only : rcldiff, rcldiffp
  use mod_runparams, only : rdeptoff, rovlliqice
  use mod_runparams, only : rkconv, rcovpmin, rpecons
  use mod_runparams, only : icldfrac

#ifdef DEBUG
  use mod_runparams, only : stats
#endif

  implicit none

  private

  logical, parameter :: lmicro = .true.
  integer(ik4), parameter :: mxqx = 5

  ! critical autoconversion
  real(rkx), parameter :: rlcritsnow = 4.e-5_rkx
  ! Snow autoconversion rate (1/s) at 0 C
  real(rkx), parameter :: skconv = 1.0e-3_rkx

  real(rkx), parameter :: rldcp = d_one/wlhfocp  ! Cp/Lf
  ! 1/autoconversion time scale (s)
  real(rkx), parameter :: rclcrit_land = 5.e-4_rkx
  real(rkx), parameter :: rclcrit_sea = 3.e-4_rkx
  real(rkx), parameter :: rprc1 = 3.e2_rkx  ! in Sundqvist = 300
  ! Cloud fraction threshold that defines cloud top
  real(rkx), parameter :: cldtopcf = 0.1_rkx
  ! Fraction of deposition rate in cloud top layer
  real(rkx), parameter :: depliqrefrate = 0.1_rkx
  ! Depth of supercooled liquid water layer (m)
  real(rkx), parameter :: depliqrefdepth = 500.0_rkx
  ! max threshold rh for evaporation for a precip coverage of zero
  real(rkx), parameter :: rprecrhmax = 0.7_rkx
  ! evaporation rate coefficient Numerical fit to wet bulb temperature
  !real(rkx), parameter :: tw1 = 1329.31_rkx
  !real(rkx), parameter :: tw2 = 0.0074615_rkx
  !real(rkx), parameter :: tw3 = 0.85e5_rkx
  !real(rkx), parameter :: tw4 = 40.637_rkx
  !real(rkx), parameter :: tw5 = 275.0_rkx
  !real(rkx), parameter :: rtaumel = 1.1880e4_rkx
  ! temperature homogeneous freezing
  real(rkx), parameter :: thomo = 235.16_rkx  ! -38.00 Celsius
  real(rkx), parameter :: rkoop1 = 2.583_rkx
  real(rkx), parameter :: rkoop2 = 0.48116e-2_rkx ! 1/207.8
  !------------------------------------------------
  real(rkx), parameter :: ciden13 = 8.87_rkx      ! ice density 700**0.333
  real(rkx), parameter :: airconduct = 2.4e-2_rkx ! conductivity of air
  real(rkx), parameter :: spherefac = (4.0_rkx/3.0_rkx)*mathpi

  public :: allocate_mod_nogtom, init_nogtom, nogtom


  ! Total water and enthalpy budget diagnostics variables
  ! marker for water phase of each species
  ! 0 = vapour, 1 = liquid, 2 = ice
  integer(ik4), dimension(mxqx) :: iphase
  ! marks melting linkage for ice categories
  ! ice->liquid, snow->rain
  integer(ik4), dimension(mxqx) :: imelt
  logical, dimension(mxqx) :: lfall

  real(rkx), pointer, contiguous, dimension(:,:,:):: sumh0, sumq0
  real(rkx), pointer, contiguous, dimension(:,:,:) :: sumh1, sumq1
  real(rkx), pointer, contiguous, dimension(:,:) :: errorq, errorh
  real(rkx), pointer, contiguous, dimension(:,:,:):: tentkp
  real(rkx), pointer, contiguous, dimension(:,:,:,:) :: tenqkp
  ! distance from the top of the cloud
  real(rkx), pointer, contiguous, dimension(:,:,:) :: cldtopdist
  ! Mass variables
  ! Microphysics
  ! for convection detrainment source and subsidence source/sink terms
  real(rkx), pointer, contiguous, dimension(:,:,:) :: eewmt
  ! fluxes convergence of species
  real(rkx), pointer, contiguous, dimension(:,:,:) :: qliq

  ! ice saturation vapour pressure over pressure (eps*e/p)
  real(rkx), pointer, contiguous, dimension(:,:,:) :: eeicet
  ! ice water saturation
  real(rkx), pointer, contiguous, dimension(:,:,:) :: qsice
  ! diagnostic mixed phase RH
  real(rkx), pointer, contiguous, dimension(:,:,:) :: qsmix
  ! Storage for eeliq, eeice
  real(rkx), pointer, contiguous, dimension(:,:,:) :: eeliq
  real(rkx), pointer, contiguous, dimension(:,:,:) :: eeice
  ! water/ice saturation mixing ratio
  real(rkx), pointer, contiguous, dimension(:,:,:) :: eeliqt
  ! liq+rain sedim flux
  real(rkx), pointer, contiguous, dimension(:,:,:) :: pfplsl
  ! ice+snow sedim flux
  real(rkx), pointer, contiguous, dimension(:,:,:) :: pfplsn
  ! decoupled temperature tendency
  real(rkx), pointer, contiguous, dimension(:,:,:) :: ttendc
  ! critical factors
  real(rkx), pointer, contiguous, dimension(:,:) :: xlcrit
  real(rkx), pointer, contiguous, dimension(:,:,:) :: rhcrit
  ! fall speeds of three categories
  real(rkx), dimension(mxqx) :: vqx
  ! decoupled mixing ratios tendency
  real(rkx), pointer, contiguous, dimension(:,:,:,:) :: qxtendc
  ! j,i,n ! generalized precipitation flux
  real(rkx), pointer, contiguous, dimension(:,:,:,:) :: pfplsx
  real(rkx), pointer, contiguous, dimension(:,:,:,:) :: qx
  real(rkx), pointer, contiguous, dimension(:,:,:) :: tx
  real(rkx), pointer, contiguous, dimension(:,:,:) :: pf
  real(rkx), pointer, contiguous, dimension(:,:,:) :: qdetr
  ! liquid fraction of the detrained condensate
  real(rkx), pointer, contiguous, dimension(:,:,:) :: fdetl
  real(rkx), pointer, contiguous, dimension(:,:,:) :: delz
  real(rkx), pointer, contiguous, dimension(:,:,:) :: ph
  real(rkx), pointer, contiguous, dimension(:,:,:) :: rho
  real(rkx), pointer, contiguous, dimension(:,:,:) :: ccn
  real(rkx), pointer, contiguous, dimension(:,:,:) :: pverv
  real(rkx), pointer, contiguous, dimension(:,:,:) :: heatrt
  real(rkx), pointer, contiguous, dimension(:,:,:) :: fcc
  ! Prognostic cloud fraction: cover detrained over the step, net
  ! convective mass flux at the top of the layer (its compensating
  ! subsidence warms the clouds), cover at the step end
  real(rkx), pointer, contiguous, dimension(:,:,:) :: cfdetr
  real(rkx), pointer, contiguous, dimension(:,:,:) :: cfmfc
  real(rkx), pointer, contiguous, dimension(:,:,:) :: cfnew
  ! erosion factor of the detraining levels of the column
  real(rkx), pointer, contiguous, dimension(:,:) :: cfero
  real(rkx), pointer, contiguous, dimension(:,:,:) :: remrat
  ! saturation mixing ratio with respect to water
  real(rkx), pointer, contiguous, dimension(:,:,:) :: qsliq
  ! koop
  ! se T < 0 la nuvola si forma o quando q e' maggiore della liquid
  ! water saturation minima, oppure se e' maggiore del mixing ratio
  ! wrt ice critica a cui inizia l'homogeneaous ice nucleation
  ! At temperatures below 0 degC new cloud forms in any non-cloudy part
  ! of the grid box where the humidity exceeds either the minimum of
  ! the liquid water saturation specific humidity (qsl), or the
  ! critical vapour saturation mixing ratio with respect to ice at
  ! which homogeneous ice nucleation initiates
  ! empirical fit given by Karcher and Lohmann (2002) which is a
  ! function of temperature and ranges from 45% supersaturation at
  ! T = 235 K to 67% at T = 190 K.
  ! At temperatures warmer than -38 degC the cloud formation over a
  ! timestep results entirely in liquid cloud,
  ! i.e. koop = eeliq/eeice, mentre per T < -38 koop = RHhomo
  ! while below this threshold the liquid water or aqueous sulphate
  ! solutes are assumed to freeze instantaneously and the process is
  ! a source for cloud ice.
  ! koop modifies the ice saturation mixing ratio for homogeneous
  ! nucleation
  real(rkx), pointer, contiguous, dimension(:,:,:) :: koop
  ! Delta pressure
  real(rkx), pointer, contiguous, dimension(:,:,:) :: dpfs

  ! DO NOT MODEIFY. Divisions by zero otherwise in the code.
  real(rkx), parameter :: zerocf = 0.01_rkx
  real(rkx), parameter :: onecf  = 0.99_rkx

#ifdef SINGLE_PRECISION_REAL
  real(rkx), parameter :: activqx = 1.0e-7_rkx
  ! initial mass of ice particle
  real(rkx), parameter :: iceinit = 1.e-9_rkx
#else
  real(rkx), parameter :: activqx = 1.0e-12_rkx
  ! initial mass of ice particle
  real(rkx), parameter :: iceinit = 1.e-12_rkx
#endif
  real(rkx), parameter :: activcf = 2.0_rkx*zerocf
  ! Prognostic cloud fraction (IFS cloudsc): least cover and condensate of
  ! a cloud, and time scale of the cover increase of ice supersaturated
  ! clear air (IFS RAMIN, RLMIN, RKOOPTAU)
  real(rkx), parameter :: ramin = 1.0e-8_rkx
  real(rkx), parameter :: rlmin = 1.0e-8_rkx
  real(rkx), parameter :: rkooptau = 10800.0_rkx
  ! turbulent erosion coefficient (1/s) of the liquid prognostic cloud
  ! (IFS RCLDIFF); the ice cloud uses the namelist rcldiffp
  real(rkx), parameter :: rcldiffl = 6.0e-6_rkx
  real(rkx), parameter :: maxsat  = 0.5_rkx
  ! Detrained ice cloud spreads in anvils over a larger area than the
  ! updraft condensate ratio gives (cover over in-cloud ice, tuned to
  ! MODIS ice cloud fraction and ice water path): factor on the
  ! detrained cover of the ice part of the detrained condensate
  real(rkx), parameter :: rdetrice = 2.0_rkx
  ! Snow fall speed (m/s) and factor on the ice fall speed, both for the
  ! air density at the surface
  real(rkx), parameter :: vfqs = 1.0_rkx
  real(rkx), parameter :: vfqi = 1.0_rkx

  real(rkx), parameter :: dens0 = 1.225_rkx ! kg m-3

  contains

#include <saturation.inc>

  subroutine allocate_mod_nogtom
    implicit none
    call getmem(qliq,1,kz,jci1,jci2,ici1,ici2,'cmicro:qliq')
    call getmem(eewmt,1,kz,jci1,jci2,ici1,ici2,'cmicro:eewmt')
    call getmem(qsmix,1,kz,jci1,jci2,ici1,ici2,'cmicro:qsmix')
    call getmem(ttendc,1,kz,jci1,jci2,ici1,ici2,'cmicro:ttendc')
    call getmem(eeicet,1,kz,jci1,jci2,ici1,ici2,'cmicro:eeicet')
    call getmem(qsice,1,kz,jci1,jci2,ici1,ici2,'cmicro:qsice')
    call getmem(qx,1,nqx,1,kz,jci1,jci2,ici1,ici2,'cmicro:qx')
    call getmem(tx,1,kz,jci1,jci2,ici1,ici2,'cmicro:tx')
    call getmem(qdetr,1,kz,jci1,jci2,ici1,ici2,'cmicro:qdetr')
    call getmem(fdetl,1,kz,jci1,jci2,ici1,ici2,'cmicro:fdetl')
    call getmem(delz,1,kz,jci1,jci2,ici1,ici2,'cmicro:delz')
    call getmem(ph,1,kz,jci1,jci2,ici1,ici2,'cmicro:ph')
    call getmem(rho,1,kz,jci1,jci2,ici1,ici2,'cmicro:rho')
    call getmem(pverv,1,kz,jci1,jci2,ici1,ici2,'cmicro:pverv')
    call getmem(heatrt,1,kz,jci1,jci2,ici1,ici2,'cmicro:heatrt')
    call getmem(fcc,1,kz,jci1,jci2,ici1,ici2,'cmicro:fcc')
    if ( icldfrac == 8 ) then
      call getmem(cfdetr,1,kz,jci1,jci2,ici1,ici2,'cmicro:cfdetr')
      call getmem(cfmfc,1,kz,jci1,jci2,ici1,ici2,'cmicro:cfmfc')
      call getmem(cfnew,1,kz,jci1,jci2,ici1,ici2,'cmicro:cfnew')
      call getmem(cfero,jci1,jci2,ici1,ici2,'cmicro:cfero')
    end if
    if ( ichem == 1 ) then
      call getmem(remrat,1,kz,jci1,jci2,ici1,ici2,'cmicro:remrat')
      if ( iaerosol == 1 .and. iindirect == 2 ) then
        call getmem(ccn,1,kz,jci1,jci2,ici1,ici2,'cmicro:ccn')
      end if
    end if
    call getmem(pf,1,kzp1,jci1,jci2,ici1,ici2,'cmicro:pf')
    call getmem(qsliq,1,kz,jci1,jci2,ici1,ici2,'cmicro:qsliq')
    call getmem(cldtopdist,1,kz,jci1,jci2,ici1,ici2,'cmicro:cldtopdist')
    call getmem(pfplsl,1,kzp1,jci1,jci2,ici1,ici2,'cmicro:pfplsl')
    call getmem(pfplsn,1,kzp1,jci1,jci2,ici1,ici2,'cmicro:pfplsn')
    call getmem(koop,1,kz,jci1,jci2,ici1,ici2,'cmicro:koop')
    call getmem(xlcrit,jci1,jci2,ici1,ici2,'cmicro:xlcrit')
    call getmem(rhcrit,1,kz,jci1,jci2,ici1,ici2,'cmicro:rhcrit')
    call getmem(eeliq,1,kz,jci1,jci2,ici1,ici2,'cmicro:eeliq')
    call getmem(eeice,1,kz,jci1,jci2,ici1,ici2,'cmicro:eeice')
    call getmem(eeliqt,1,kz,jci1,jci2,ici1,ici2,'cmicro:eeliqt')
    call getmem(qxtendc,1,nqx,1,kz,jci1,jci2,ici1,ici2,'cmicro:qxtendc')
    call getmem(pfplsx,1,nqx,1,kzp1,jci1,jci2,ici1,ici2,'cmicro:pfplsx')
    call getmem(dpfs,1,kz,jci1,jci2,ici1,ici2,'cmicro:dpfs')
    if ( budget_compute ) then
      call getmem(sumq0,1,kz,jci1,jci2,ici1,ici2,'cmicro:sumq0')
      call getmem(sumh0,1,kz,jci1,jci2,ici1,ici2,'cmicro:sumh0')
      call getmem(sumq1,1,kz,jci1,jci2,ici1,ici2,'cmicro:sumq1')
      call getmem(sumh1,1,kz,jci1,jci2,ici1,ici2,'cmicro:sumh1')
      call getmem(errorq,jci1,jci2,ici1,ici2,'cmicro:errorq')
      call getmem(errorh,jci1,jci2,ici1,ici2,'cmicro:errorh')
      call getmem(tenqkp,1,nqx,1,kz,jci1,jci2,ici1,ici2,'cmicro:tenqkp')
      call getmem(tentkp,1,kz,jci1,jci2,ici1,ici2,'cmicro:tentkp')
    end if
  end subroutine allocate_mod_nogtom

  subroutine init_nogtom(ldmsk)
    implicit none
    integer(ik4), pointer, contiguous, dimension(:,:), intent(in) :: ldmsk
    integer(ik4) :: i, j, n
    ! Define species phase, 0 = vapour, 1 = liquid, 2 = ice
    iphase(iqqv) = 0
    iphase(iqql) = 1
    iphase(iqqi) = 2
    iphase(iqqr) = 1
    iphase(iqqs) = 2

    ! Set up melting/freezing index,
    ! if an ice category melts/freezes, where does it go?

    imelt(iqqv) = -99
    imelt(iqql) = iqqi
    imelt(iqqi) = iqql
    imelt(iqqr) = iqqs
    imelt(iqqs) = iqqr

    ! Set the fall velocities
    vqx(iqqv) = d_zero ! * sqrt(QX(JL,JK,IQV))
    vqx(iqql) = d_zero ! * sqrt(QX(JL,JK,IQL))
    ! ice, rain and snow: computed at every level (ice_fallspeed,
    ! rain_fallspeed, vfqs with the air density correction)
    vqx(iqqi) = d_zero
    vqx(iqqr) = d_zero
    vqx(iqqs) = d_zero

    ! Set lfall: ice, rain and snow fall
    lfall(:) = .false.
    lfall(iqqi) = .true.
    lfall(iqqr) = .true.
    lfall(iqqs) = .true.

    ! modify autoconversion threshold dependent on:
    ! land (polluted, high ccn, smaller droplets, higher threshold)
    ! sea  (clean, low ccn, larger droplets, lower threshold)
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      if ( ldmsk(j,i) == 1 ) then ! landmask =1 land
        xlcrit(j,i) = rclcrit_land ! landrclcrit_land = 5.e-4
      else
        xlcrit(j,i) = rclcrit_sea  ! oceanrclcrit_sea  = 3.e-4
      end if
    end do
  end subroutine init_nogtom

#ifdef DEBUG
  subroutine nogtom(mo2mc,mc2mo,ngs)
    implicit none
    type(nogtom_stats), intent(inout) :: ngs
#else
  subroutine nogtom(mo2mc,mc2mo)
    implicit none
#endif
    type(mod_2_micro), intent(in) :: mo2mc
    type(micro_2_mod), intent(inout) :: mc2mo

    integer(ik4) :: i, j, k, n, m, jn, jo
    real(rkx) :: tnew, dp, qe, tmpl, tmpi
    real(rkx) :: qprev, hprev, prainx, psnowx
    real(rkx) :: availq, sinksum, sinkrat
    ! for sedimentation source/sink terms
    real(rkx), dimension(mxqx) :: fallsrce, fallsink
    real(rkx), dimension(mxqx) :: convsrce, convsink
    ! n x n matrix storing the LHS of implicit solver
    real(rkx), dimension(mxqx,mxqx) :: qlhs
    ! explicit sources and sinks "q s exp"=q source explicit
    real(rkx), dimension(mxqx,mxqx) :: qsexp
    ! implicit sources and sinks "q s imp"=q source/sink implicit
    real(rkx), dimension(mxqx,mxqx) :: qsimp
    ! Initial values
    real(rkx), dimension(mxqx) :: qx0, qxfg, qxn
    ! array for sorting explicit terms
    ! integer(ik4), dimension(mxqx) :: iorder
    real(rkx) :: tk, tc, dens, pbot, snowp, rainp, supsat, subsat
    real(rkx) :: totcond, qliqfrac, qicefrac, qicetot
    real(rkx) :: gdp, dtgdp, rdtgdp, alpha1, ldefr
    real(rkx) :: facl, faci, facw, corr, acond, zdl, infactor
    ! prognostic cloud fraction: cover, explicit and implicit budget
    ! terms, solution, cover and liquid of the level above, mass fluxes
    real(rkx) :: acov, cfsola, cfsolb, anew, anewm1, qlm1, smfa, smfb
    logical :: lprogcf, ltidy
    real(rkx) :: alfaw, phases, qexc, rhc, preclr, arg
    real(rkx) :: rexplicit, xlcondlim, tmpa, zrh, beta, beta1
    real(rkx) :: cond, dtdp, cdmax, tdiff, cons1, qvnew
    real(rkx) :: lat
    real(rkx), pointer, contiguous :: column_latitude(:,:)
    ! local real constants for evaporation
    real(rkx) :: dpr, denom, dpevap, evapi, evapl, excess
    real(rkx) :: dqsmixdt, dqsicedt, dqsliqdt
    real(rkx) :: corqsliq, corqsice, corqsmix, evaplimmix
    real(rkx) :: ql_incld, qi_incld, qli_incld, ldifdt, sink
    ! Cloud coverage and clearsky portion
    real(rkx) :: covptot, covpclr
    ! real(rkx) :: botm, rm
    real(rkx) :: qold, tcond, dqs, chng, chngmax, icenuclei
    real(rkx) :: qpretot, fluxq, qavail
    ! constants for deposition process
    real(rkx) :: vpice, vpliq, xadd, xbdd, cvds, &
                 qice0, qinew, rainaut, snowaut
    ! constants for condensation and turbulent mixing erosion of clouds
    real(rkx) :: dpmxdt, wtot, dtdiab, dtforc, &
                 qp, qsat, cond1, levap, leros
    real(rkx) :: qsmixv, ccover, lccover, rain, rainh
    real(rkx) :: precip, cfpr, acrit, dfac
    logical :: lccn, lerror, ldetr, lconden, lactiv, locast
    logical :: ltkgt0, ltklt0, ltkgthomo, lcloud

#ifdef DEBUG
    character(len=dbgslen) :: subroutine_name = 'microphys'
    integer(ik4), save :: idindx = 0
    call time_begin(subroutine_name,idindx)
#endif

    lccn = ( ichem == 1 .and. iaerosol == 1 .and. iindirect == 2 )

    if ( idynamic == 3 ) then
      do concurrent ( n = 1:nqx, k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        qxtendc(n,k,j,i) = mc2mo%qxten(j,i,k,n)
      end do
      do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        ttendc(k,j,i) = mc2mo%tten(j,i,k)
      end do
    else
      ! Decouple tendencies
      do concurrent ( n = 1:nqx, k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        qxtendc(n,k,j,i) = mc2mo%qxten(j,i,k,n) / mo2mc%psb(j,i)
      end do
      do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        ttendc(k,j,i) = mc2mo%tten(j,i,k) / mo2mc%psb(j,i)
      end do
    end if

    ! Define the initial array qx and reset total precipitation variables
    do concurrent ( n = 1:nqx, k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
      qx(n,k,j,i) = mo2mc%qxx(j,i,k,n)
      pfplsx(n,k,j,i) = d_zero
    end do

    ! Copy with transpose all the other variables
    do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
      tx(k,j,i) = mo2mc%t(j,i,k)
      ph(k,j,i) = mo2mc%phs(j,i,k)
      qdetr(k,j,i) = mo2mc%qdetr(j,i,k)
      delz(k,j,i) = mo2mc%delz(j,i,k)
      rho(k,j,i) = mo2mc%rho(j,i,k)
      pverv(k,j,i) = mo2mc%pverv(j,i,k)
      heatrt(k,j,i) = mo2mc%heatrt(j,i,k)
      fcc(k,j,i) = mo2mc%cldf(j,i,k)
      rhcrit(k,j,i) = mo2mc%rhcrit(j,i,k)
    end do
    lprogcf = ( icldfrac == 8 )
    if ( lprogcf ) then
      do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        cfdetr(k,j,i) = mo2mc%adetr(j,i,k)
        cfmfc(k,j,i) = mo2mc%mfcon(j,i,k)
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        cfero(j,i) = mo2mc%cfero(j,i)
      end do
    end if

    if ( lccn .and. associated(mo2mc%ccn) ) then
      do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        ccn(k,j,i) = mo2mc%ccn(j,i,k)
      end do
    end if

    do concurrent ( k = 1:kzp1, j = jci1:jci2, i = ici1:ici2 )
      pf(k,j,i) = mo2mc%pfs(j,i,k)
    end do

    ! Delta pressure
    do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
      dpfs(k,j,i) = pf(k+1,j,i)-pf(k,j,i)
    end do

    !-----------------------------------
    ! initialization for cloud variables
    ! -------------------------------------
    ! Define qliq the function for mixed phase
    !     PHASE is calculated to distinguish the three cases:
    !     PHASE = 1            water phase
    !     PHASE = 0            ice phase
    !     0 < PHASE < 1        mixed phase
    ! Define pressure at full levels
    ! pf = Pressure on fuLL levels (Pa)
    ! Define a new array for detrainment
    do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
      qliq(k,j,i) = max(min(d_one,((max(rtice,min(tzero, &
                        tx(k,j,i)))-rtice)*rtwat_rtice_r)**2),d_zero)
      ! Compute supersaturations
      eeliq(k,j,i) = ep2*esatliq(tx(k,j,i))
      eeice(k,j,i) = ep2*esatice(tx(k,j,i))
      koop(k,j,i) = min(rkoop1-rkoop2*tx(k,j,i),eeliq(k,j,i)/eeice(k,j,i))
      fdetl(k,j,i) = qliq(k,j,i)
    end do
    ! Phases of the detrained condensate given by the cumulus scheme
    ! (Tiedtke, Kain-Fritsch and Grell updrafts), negative liquid where
    ! not given (Emanuel)
    do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
      if ( mo2mc%qdetrl(j,i,k) >= d_zero .and. &
           qdetr(k,j,i) > activqx ) then
        fdetl(k,j,i) = max(d_zero,min(d_one, &
                       mo2mc%qdetrl(j,i,k)/qdetr(k,j,i)))
      end if
    end do

    !-------------------------------------
    ! Initial enthalpy and total water diagnostics
    !-------------------------------------
    !
    ! Starting budget if requested
    !
    if ( budget_compute ) then
      ! Record the tendencies
      do concurrent ( n = 1:nqx, k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        tenqkp(n,k,j,i) = qxtendc(n,k,j,i)
      end do
      do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        tentkp(k,j,i) = ttendc(k,j,i)
        sumq0(k,j,i)  = d_zero
        sumh0(k,j,i)  = d_zero
      end do
      ! initialize the flux arrays
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        tnew = tx(1,j,i)
        dp = dpfs(1,j,i)
        qe = qdetr(1,j,i)
        tmpl = qx(iqql,1,j,i)+qx(iqqr,1,j,i)
        tmpi = qx(iqqi,1,j,i)+qx(iqqs,1,j,i)
        tnew = tnew - wlhvocp*tmpl - wlhsocp*tmpi
        sumq0(1,j,i) = sumq0(1,j,i)+(tmpl+tmpi+qx(iqqv,1,j,i))*dp*regrav
        ! Detrained water treated here
        if ( lmicro .and. abs(qe) > activqx ) then
          sumq0(1,j,i) = sumq0(1,j,i) + qe*dp*regrav
          alfaw = fdetl(1,j,i)
          tnew = tnew-(wlhvocp*alfaw+wlhsocp*(d_one-alfaw))*qe
        end if
        sumh0(1,j,i) = sumh0(1,j,i) + dp*tnew
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        qprev = sumq0(1,j,i)
        hprev = sumh0(1,j,i)
        do k = 2, kz
          tnew = tx(k,j,i)
          dp = dpfs(k,j,i)
          qe = qdetr(k,j,i)
          sumq0(k,j,i) = qprev ! total water
          sumh0(k,j,i) = hprev ! liquid water temperature
          tmpl = qx(iqql,k,j,i)+qx(iqqr,k,j,i)
          tmpi = qx(iqqi,k,j,i)+qx(iqqs,k,j,i)
          tnew = tnew - wlhvocp*tmpl - wlhsocp*tmpi
          sumq0(k,j,i) = sumq0(k,j,i)+(tmpl+tmpi+qx(iqqv,k,j,i))*dp*regrav
          ! Detrained water treated here
          if ( lmicro .and. abs(qe) > activqx ) then
            sumq0(k,j,i) = sumq0(k,j,i) + qe*dp*regrav
            alfaw = fdetl(k,j,i)
            tnew = tnew-(wlhvocp*alfaw+wlhsocp*(d_one-alfaw))*qe
          end if
          sumh0(k,j,i) = sumh0(k,j,i) + dp*tnew
          qprev = sumq0(k,j,i)
          hprev = sumh0(k,j,i)
        end do
      end do
      do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        sumh0(k,j,i) = sumh0(k,j,i)/pf(k+1,j,i)
      end do
    end if ! budget_compute

    ! -------------------------------
    ! Define saturation values
    !---------------------------
    do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
      !---------------------------------------------
      ! mixed phase saturation
      !--------------------------------------------
      phases = qliq(k,j,i)
      eewmt(k,j,i) = eeliq(k,j,i)*phases + eeice(k,j,i)*(d_one-phases)
      eewmt(k,j,i) = min(eewmt(k,j,i)/ph(k,j,i),maxsat)
      ! saturation mixing ratio eps*e/(p-e), with eewmt = eps*e/p
      qsmix(k,j,i) = eewmt(k,j,i)/(d_one-rep2*eewmt(k,j,i))
      !--------------------------------------------
      ! ice saturation T < 273K
      ! liquid water saturation for T > 273K
      !--------------------------------------------
      !ice water saturation
      eeicet(k,j,i) = min(eeice(k,j,i)/ph(k,j,i),maxsat)
      qsice(k,j,i) = eeicet(k,j,i)/(d_one-rep2*eeicet(k,j,i))
      !----------------------------------
      ! liquid water saturation
      !----------------------------------
      ! eeliq is eps*es(T): the saturation mixing ratio is
      ! ws = eps*es/(p-es) = eeliqt/(1-eeliqt/eps), eeliqt = eps*es/p
      eeliqt(k,j,i) = min(eeliq(k,j,i)/ph(k,j,i),maxsat)
      qsliq(k,j,i) = eeliqt(k,j,i)/(d_one-rep2*eeliqt(k,j,i))
    end do

    !--------------------------------ADEED BY RITA
    ! Calculate distance from cloud top
    ! defined by cloudy layer below a layer with cloud frac < cldtopcf.
    ! The distance is reset at each cloud top and accumulated below it
    ! (k = 1 is the model top).
    !--------------------------------------------------------------

    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      cldtopdist(1,j,i) = d_zero
      !$acc loop seq
      do k = 2, kz
        if ( fcc(k-1,j,i) < cldtopcf .and. fcc(k,j,i) >= cldtopcf ) then
          cldtopdist(k,j,i) = d_zero
        else
          cldtopdist(k,j,i) = cldtopdist(k-1,j,i) + delz(k,j,i)
        end if
      end do
    end do
    if ( ichem == 1 ) then
      do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        remrat(k,j,i) = d_zero
      end do
    end if

#ifdef DEBUG
    if ( stats ) then
      ngs%statssupw(:,:,:) = d_zero
      ngs%statssupc(:,:,:) = d_zero
      ngs%statserosw(:,:,:) = d_zero
      ngs%statserosc(:,:,:) = d_zero
      ngs%statsdetrw(:,:,:) = d_zero
      ngs%statsdetrc(:,:,:) = d_zero
      ngs%statsevapw(:,:,:) = d_zero
      ngs%statsevapc(:,:,:) = d_zero
      ngs%statscond1w(:,:,:) = d_zero
      ngs%statscond1c(:,:,:) = d_zero
      ngs%statsdepos(:,:,:) = d_zero
      ngs%statsmelt(:,:,:) = d_zero
      ngs%statsfrz(:,:,:) = d_zero
      ngs%statsrainev(:,:,:) = d_zero
      ngs%statssnowev(:,:,:) = d_zero
      ngs%statsautocvw(:,:,:) = d_zero
      ngs%statsautocvc(:,:,:) = d_zero
    end if
#endif
    !
    !----------------------------------------------------------------------
    !                       START OF VERTICAL LOOP
    !----------------------------------------------------------------------
    !
    ! Loop over points
    !
    column_latitude => mo2mc%xlat
#ifdef STDPAR_FIXED
    do concurrent ( j = jci1:jci2, i = ici1:ici2 ) &
      local(fallsrce,fallsink,convsrce,convsink,vqx,qlhs,qsexp,qsimp, &
            qx0,qxfg,qxn)
#else
    !$acc parallel loop collapse(2) gang vector copyin(column_latitude) &
    !$acc     private(fallsrce,fallsink,convsrce,convsink,vqx,qlhs, &
    !$acc             qsexp,qsimp, &
    !$acc             qx0,qxfg,qxn)
    do i = ici1, ici2
    do j = jci1, jci2
#endif
      ! VQX is private to each horizontal column. Seed every private copy
      ! explicitly because PRIVATE does not inherit the module initialization.
      vqx(iqqv) = d_zero
      vqx(iqql) = d_zero
      vqx(iqqi) = d_zero
      vqx(iqqr) = d_zero
      vqx(iqqs) = d_zero
      pbot = pf(kzp1,j,i)
      covptot = d_zero
      covpclr = d_zero
      anewm1 = d_zero
      qlm1 = d_zero

      ! Loop over levels
      !$acc loop seq
      do k = 1, kz

        supsat      = d_zero
        subsat      = d_zero
        ldefr       = d_zero
        !$acc loop seq
        do n = 1, nqx
          fallsrce(n) = d_zero
          fallsink(n) = d_zero
          convsrce(n) = d_zero
          convsink(n) = d_zero
        end do

        !-------------------------------------------------------
        ! SOURCE/SINK array for implicit and explicit terms
        !-------------------------------------------------------
        !
        ! a POSITIVE value entered into the arrays is a...
        !
        !             Source of this variable
        !             |
        !             |   Sink of this variable
        !             |   |
        !             V   V
        ! qsexp/imp:q(iqA,iqB)
        !
        ! Thus if qsexp/imp(iql,iqv) = qk where qk > 0 then this is
        ! a source of iql and a sink of iqv
        !
        ! put 'magic' source terms such as qdetr from
        ! detrainment into explicit source/sink array diagnognal
        ! qsexp(iql,iql) = qdetr
        !--------------------------------------------------------
        ! Define the microphysics
        ! the matrix will be sparse is this a problem ?
        ! (X,Y) means a sink of X and a source of Y
        ! for the implementation I will use flexible pointers
        ! such that it will be written (iqr,iqg) to indicate graupel to rain
        ! and the parametrization can have different variables switched on
        ! and off.
        ! each of these is a parametrization for a microphysical process.
        !--------------------------------------------------------
        !
        !$acc loop seq
        do n = 1, nqx
          !$acc loop seq
          do m = 1, nqx
            qsexp(m,n)  = d_zero
            qsimp(m,n)  = d_zero
          end do
        end do
        !
        !---------------------------------
        ! First guess microphysics
        !---------------------------------
        !$acc loop seq
        do n = 1, nqx
          qx0(n)  = qx(n,k,j,i)
          qxfg(n) = qx0(n)
        end do

        ! Prognostic cloud fraction: cover of the start of the step, no
        ! cloud with too small cover or condensate (the condensate is
        ! evaporated below)
        ltidy = .false.
        acov = d_zero
        cfsola = d_zero
        cfsolb = d_zero
        if ( lprogcf ) then
          acov = fcc(k,j,i)
          ltidy = ( qx0(iqql)+qx0(iqqi) < rlmin .or. acov < ramin )
          if ( ltidy ) acov = d_zero
        end if

        ldetr = ( abs(qdetr(k,j,i)) > activqx )
        totcond = qxfg(iqql)+qxfg(iqqi)
        lconden = ( qxfg(iqql) > activqx .and. qxfg(iqqi) > activqx )
        if ( lconden ) then
          qliqfrac = qxfg(iqql)/totcond
          qicefrac = d_one-qliqfrac
        else
          if ( qxfg(iqql) > activqx ) then
            qliqfrac = d_one
            qicefrac = d_zero
          else if ( qxfg(iqqi) > activqx ) then
            qliqfrac = d_zero
            qicefrac = d_one
          else
            qliqfrac = d_zero
            qicefrac = d_zero
          end if
        end if

        qicetot = d_zero
        !$acc loop seq
        do n = 1, nqx
          if ( iphase(n) == 2 ) then
            qicetot = qicetot + qxfg(n)
          end if
        end do

        dp       = dpfs(k,j,i)
        tk       = tx(k,j,i)
        tc       = tk - tzero
        dens     = rho(k,j,i)
        qsmixv   = qsmix(k,j,i)
        ccover   = fcc(k,j,i)
        ccover   = min(max(ccover,zerocf),onecf)

        if ( k == 1 ) then
          lccover = d_zero
          rainp   = d_zero
          snowp   = d_zero
        else
          lccover = fcc(k-1,j,i)
          lccover = min(max(lccover,zerocf),onecf)
          rainp   = pfplsx(iqqr,k,j,i)
          snowp   = pfplsx(iqqs,k,j,i)
        end if

        ltkgt0    = ( tk > tzero )
        ltklt0    = ( .not. ltkgt0 )
        ltkgthomo = ( tk > thomo )
        lcloud    = ( ccover > activcf )
        locast    = ( ccover >= onecf )

        ! Derived variables needed
        gdp = egrav/dp       ! g/dp  =(1/m)
        dtgdp = dt*gdp       ! (dt*g)/dp =(dt/m)
        rdtgdp = d_one/dtgdp ! dp/(gdt)=m/dt  [Kg/m2/s]
        !------------------------------------
        ! calculate dqs/dT
        !------------------------------------
        ! dws/dT = ws * dln(es)/dT * p/(p-es)
        ! liquid
        facw     = dlnesliq(tk)
        corr     = d_one/(d_one - rep2*eeliqt(k,j,i))
        dqsliqdt = facw*corr*qsliq(k,j,i)
        corqsliq = d_one + wlhvocp*dqsliqdt
        ! ice
        faci     = dlnesice(tk)
        corr     = d_one/(d_one - rep2*eeicet(k,j,i))
        dqsicedt = faci*corr*qsice(k,j,i)
        corqsice = d_one + wlhsocp*dqsicedt
        ! diagnostic mixed
        alfaw    = qliq(k,j,i)
        facl     = alfaw*facw + (d_one - alfaw)*faci
        corr     = d_one/(d_one - rep2*eewmt(k,j,i))
        dqsmixdt = facl*corr*qsmixv
        corqsmix = d_one/(d_one + eldcpm(tk)*dqsmixdt)
        !--------------------------------
        ! evaporation/sublimation limits
        !--------------------------------
        evaplimmix = max((qsmixv-qxfg(iqqv))*corqsmix,d_zero)

        !--------------------------------
        ! in-cloud consensate amount
        !--------------------------------
        tmpa = d_one/ccover
        ql_incld = qxfg(iqql)*tmpa
        qi_incld = qxfg(iqqi)*tmpa
        qli_incld  = ql_incld + qi_incld

        !------------------------------------------------------------------
        !  MICROPHYSICS START HERE
        !------------------------------------------------------------------

        !------------------------------------------------------------------
        ! Turn on/off microphysics
        !------------------------------------------------------------------

        if ( lmicro ) then

          !-------------------------------------------------------
          !  FALL SOURCE
          !-------------------------------------------------------
          qpretot = d_zero
          if ( k > 1 ) then
            !$acc loop seq
            do n = 1, nqx
              if ( lfall(n) ) then
                ! Source from layer above
                fallsrce(n) = pfplsx(n,k,j,i)*dtgdp
                qsexp(n,n) = qsexp(n,n) + fallsrce(n)
                qxfg(n) = qxfg(n) + fallsrce(n)
                qpretot = qpretot + qxfg(n)
              endif
            end do
          else
            !$acc loop seq
            do n = 1, nqx
              if ( lfall(n) ) then
                qpretot = qpretot + qxfg(n)
              end if
            end do
          end if

          !------------------------------------------------
          ! Evaporate very small amounts of liquid and ice
          !------------------------------------------------

          if ( qx0(iqql) < activqx .or. ltidy ) then
            qsexp(iqqv,iqql) = qsexp(iqqv,iqql) + qx0(iqql)
            qsexp(iqql,iqqv) = qsexp(iqql,iqqv) - qx0(iqql)
            qxfg(iqql) = qxfg(iqql) - qx0(iqql)
            qxfg(iqqv) = qxfg(iqqv) + qx0(iqql)
          end if
          if ( qx0(iqqi) < activqx .or. ltidy ) then
            qsexp(iqqv,iqqi) = qsexp(iqqv,iqqi) + qx0(iqqi)
            qsexp(iqqi,iqqv) = qsexp(iqqi,iqqv) - qx0(iqqi)
            qxfg(iqqi) = qxfg(iqqi) - qx0(iqqi)
            qxfg(iqqv) = qxfg(iqqv) + qx0(iqqi)
          end if
          ! Negative rain and snow (advection undershoots) back to vapour,
          ! so that the solver starts from non-negative values.
          if ( qx0(iqqr) < d_zero ) then
            qsexp(iqqv,iqqr) = qsexp(iqqv,iqqr) + qx0(iqqr)
            qsexp(iqqr,iqqv) = qsexp(iqqr,iqqv) - qx0(iqqr)
            qxfg(iqqr) = qxfg(iqqr) - qx0(iqqr)
            qxfg(iqqv) = qxfg(iqqv) + qx0(iqqr)
          end if
          if ( qx0(iqqs) < d_zero ) then
            qsexp(iqqv,iqqs) = qsexp(iqqv,iqqs) + qx0(iqqs)
            qsexp(iqqs,iqqv) = qsexp(iqqs,iqqv) - qx0(iqqs)
            qxfg(iqqs) = qxfg(iqqs) - qx0(iqqs)
            qxfg(iqqv) = qxfg(iqqv) + qx0(iqqs)
          end if

          !------------------------------------------------------------------
          !  SEDIMENTATION/FALLING OF *ALL* MICROPHYSICAL SPECIES
          !
          !     now that rain and snow species are prognostic
          !     the precipitation flux can be defined directly level
          !     by level
          !     There is no vertical memory required from the flux
          !     variable
          !
          !     *AMT* moved sedimentation before the deposition and
          !     included sink in first guess in order to account for
          !     supercooled water enhancement at cloud top
          !
          !------------------------------------------------------------------
          lat = column_latitude(j,i)
          ! Ice and snow speeds hold for air at the surface: the drag is
          ! lower in thinner air, (dens0/dens)**0.4 as for rain
          dfac = (dens0/dens)**0.4_rkx
          vqx(iqqi) = vfqi*ice_fallspeed(tk,lat)*dfac
          vqx(iqqs) = vfqs*dfac
          ! Rain rate (mm/h) inside the precipitation cover of the
          ! level above, where the rain comes from
          precip = max(rainp,d_zero)*3600.0_rkx/max(covptot,rcovpmin)
          vqx(iqqr) = rain_fallspeed(dens,dens0,precip)
          !$acc loop seq
          do n = 1, nqx
            if ( lfall(n) ) then
              sink = vqx(n) * dens * dtgdp
              fallsink(n) = sink
              qxfg(n) = qxfg(n)/(d_one+sink)
            end if  !lfall
          end do ! n

          !-----------------------------------------------------------------
          !  ICE SUPERSATURATION ADJUSTMENT
          !-----------------------------------------------------------------
          ! Note that the supersaturation adjustment is made with respect to
          ! liquid saturation:  when T > 0C
          ! ice saturation:     when T < 0C
          !                     with an adjustment made to allow for ice
          !                     supersaturation in the clear sky
          ! Note also that the KOOP factor automatically clips the
          ! supersaturation to a maximum set by the liquid water saturation
          ! mixing ratio
          ! important for temperatures near to but below 0C
          ! qv_max = qs * (fcc + (1-fcc) *RH_homo ) if T < 0C
          ! qv_max = qs                             if T > 0C
          !-----------------------------------------------------------------
          !-----------------------------------
          ! Supersaturation limit (from Koop)
          !-----------------------------------
          if ( ltkgt0 ) then
            facl = d_one
          else
            facl = ccover + min(koop(k,j,i),qsliq(k,j,i)/qsmixv) * &
                   (d_one-ccover)
          end if

          !-----------------------------------------------------------------
          ! Calculate supersaturation wrt Koop including dqs/dT
          ! correction factor
          !-----------------------------------------------------------------
          ! Here the supersaturation is turned into liquid water
          ! However, if the temperature is below the threshold for homogeneous
          ! freezing then the supersaturation is turned instantly to ice.
          ! Moreover the RH is clipped to the limit of
          ! qv_max = qs * (fcc + (1-fcc) *RH_homo )
          !------------------------------------------------------------------
          supsat = max((qxfg(iqqv)-facl*qsmixv)*corqsmix,d_zero)
          ! e < esi, because for e > esi ice still present
          subsat = min((qxfg(iqqv)-facl*qsmixv)*corqsmix,d_zero)
          if ( supsat > dlowval ) then
            ! Prognostic cloud fraction: the liquid supersaturation is
            ! the condensate of a uniform subgrid total water of half
            ! width (1-rhcrit) qs, which holds condensate c in the cover
            ! sqrt(c/width); the ice clear air on the Koop time scale
            if ( lprogcf .and. acov < d_one-ramin ) then
              tmpa = max((d_one-rhcrit(k,j,i))*qsmixv,activqx)
              tmpa = min(sqrt(supsat/tmpa),d_one)
              cfsola = cfsola + (d_one-acov) * &
                (alfaw*tmpa + (d_one-alfaw)*min(dt/rkooptau,d_one))
            end if
            if ( ltkgthomo ) then
              ! turn supersaturation into liquid water
              qsexp(iqql,iqqv) = qsexp(iqql,iqqv) + supsat
              qsexp(iqqv,iqql) = qsexp(iqqv,iqql) - supsat
              qxfg(iqql) = qxfg(iqql) + supsat
              qxfg(iqqv) = qxfg(iqqv) - supsat
#ifdef DEBUG
              if ( stats ) then
                ngs%statssupw(k,j,i) = ngs%statssupw(k,j,i) + supsat
              end if
#endif
            else if  ( ltklt0 ) then
              ! turn supersaturation into ice water
              qsexp(iqqi,iqqv) = qsexp(iqqi,iqqv) + supsat
              qsexp(iqqv,iqqi) = qsexp(iqqv,iqqi) - supsat
              qxfg(iqqi) = qxfg(iqqi) + supsat
              qxfg(iqqv) = qxfg(iqqv) - supsat
#ifdef DEBUG
              if ( stats ) then
                ngs%statssupc(k,j,i) = ngs%statssupc(k,j,i) - supsat
              end if
#endif
            end if
          else
            if ( subsat < d_zero .and. totcond > activqx .and. &
                 .not. lcloud ) then
              ! turn subsaturation into vapor, where there is no cloud
              excess = totcond + subsat
              if ( excess < d_zero ) then
                if ( ltkgthomo ) then
                  evapl = max(-qxfg(iqql),subsat)
                  qsexp(iqqv,iqql) = qsexp(iqqv,iqql) - evapl
                  qsexp(iqql,iqqv) = qsexp(iqql,iqqv) + evapl
                  qxfg(iqql) = qxfg(iqql) + evapl
                  qxfg(iqqv) = qxfg(iqqv) - evapl
                else if  ( ltklt0 ) then
                  evapi = max(-qxfg(iqqi),subsat)
                  ! turn subsaturation into vapour
                  qsexp(iqqv,iqqi) = qsexp(iqqv,iqqi) - evapi
                  qsexp(iqqi,iqqv) = qsexp(iqqi,iqqv) + evapi
                  qxfg(iqqi) = qxfg(iqqi) + evapi
                  qxfg(iqqv) = qxfg(iqqv) - evapi
                end if
              end if
            end if
          end if
          !
          !call addpath(iqql,iqqv,supsatl,qsexp,qsimp,d_zero,qxfg)
          !call addpath(iqqi,iqqv,supsati,qsexp,qsimp,d_zero,qxfg)
          !
          !-------------------------------------------------------
          ! source/sink array for implicit and explicit terms
          !-------------------------------------------------------
          !
          ! a positive value is:
          !
          !        Source   Sink of this variable
          !             |   |
          !             V   V
          ! QSEXP/IMP:q(IQa,IQb)
          !
          ! Thus if QSEXP/IMP(IQL,IQV) = K where K > 0 then this is
          ! a source of IQL and a sink of IQV
          !
          ! put external source terms in the diagonal entries
          !--------------------------------------------------------

          !------------------------------------------------------------------
          ! convective detrainment
          !------------------------------------------------------------------
          if ( ldetr ) then
            !qice = 1 if T < 250, qice = 0 if T > 273
            qe = qdetr(k,j,i)
            alfaw = fdetl(k,j,i)
            convsrce(iqql) = alfaw*qe
            convsrce(iqqi) = (d_one-alfaw)*qe
            qsexp(iqql,iqql) = qsexp(iqql,iqql) + convsrce(iqql)
            qsexp(iqqi,iqqi) = qsexp(iqqi,iqqi) + convsrce(iqqi)
            qxfg(iqql) = qxfg(iqql) + convsrce(iqql)
            qxfg(iqqi) = qxfg(iqqi) + convsrce(iqqi)
#ifdef DEBUG
            if ( stats ) then
              ngs%statsdetrw(k,j,i) = convsrce(iqql)
              ngs%statsdetrc(k,j,i) = convsrce(iqqi)
            end if
#endif
          end if

          !------------------------------------------------------------------
          ! Prognostic cloud fraction: convective sources and sinks
          !------------------------------------------------------------------
          ! Detrained cover (detrained condensate over the updraft
          ! condensate, IFS cloudsc 3.2, times rdetrice for the ice part).
          ! The subsidence compensating the convective mass flux moves the
          ! cover and the cloud liquid (not the falling species) together:
          ! source from the layer above, implicit sink to the layer below
          ! (IFS cloudsc 3.3).
          if ( lprogcf ) then
            cfsola = cfsola + cfdetr(k,j,i) * &
                     (d_one + (rdetrice-d_one)*(d_one-qliq(k,j,i)))
            if ( k > 1 ) then
              smfa = max(cfmfc(k,j,i),d_zero)*dtgdp
              convsrce(iqql) = convsrce(iqql) + smfa*qlm1
              qsexp(iqql,iqql) = qsexp(iqql,iqql) + smfa*qlm1
              qxfg(iqql) = qxfg(iqql) + smfa*qlm1
              if ( qlm1 > rlmin ) then
                cfsola = cfsola + smfa*anewm1
              end if
            end if
            if ( k < kz ) then
              smfb = max(cfmfc(k+1,j,i),d_zero)*dtgdp
              convsink(iqql) = smfb
              cfsolb = cfsolb + smfb
            end if
          end if

          !---------------------------------------
          ! EROSION OF CLOUDS BY TURBULENT MIXING
          !--------------------------------------
          ! rcldiff  : Diffusion coefficient for evaporation by turbulent
          ! mixing (IBID., EQU. 30) rcldiff = 1.0e-6_rkx
          ldifdt = rcldiff*dt
          if ( totcond > activqx ) then
            if ( lprogcf ) then
              ! Prognostic cloud fraction: IFS cloudsc 3.4 (Morcrette,
              ! 2012), proportional to a(1-a) and to the saturation
              ! deficit of the clear air, enhanced at the detraining
              ! levels of convection; the cover decreases half as fast
              ! as the condensate. The coefficient is rcldiffl for the
              ! liquid and rcldiffp for the ice, weighted by the phase
              ! fractions of the condensate.
              ldifdt = (rcldiffl + qicefrac*(rcldiffp-rcldiffl))*dt
              if ( cfdetr(k,j,i) > d_zero ) ldifdt = ldifdt*cfero(j,i)
              qexc = max((qxfg(iqqv)-acov*qsmixv) / &
                         max(d_one-acov,dlowval),d_zero)
              leros = 0.333_rkx*acov*(d_one-acov)*ldifdt * &
                      max(qsmixv-qexc,d_zero)
            else
              leros = ccover * ldifdt * max(qsmixv-qxfg(iqqv),d_zero)
            end if
            leros = min(leros,evaplimmix)
            leros = min(leros,totcond)
            if ( lprogcf ) then
              cfsola = cfsola - d_half*leros*acov/totcond
            end if
            facl = qliqfrac*leros
            faci = qicefrac*leros
            qsexp(iqql,iqqv) = qsexp(iqql,iqqv) - facl
            qsexp(iqqv,iqql) = qsexp(iqqv,iqql) + facl
            qsexp(iqqi,iqqv) = qsexp(iqqi,iqqv) - faci
            qsexp(iqqv,iqqi) = qsexp(iqqv,iqqi) + faci
            qxfg(iqql) = qxfg(iqql) - facl
            qxfg(iqqi) = qxfg(iqqi) - faci
            qxfg(iqqv) = qxfg(iqqv) + facl + faci
#ifdef DEBUG
            if ( stats ) then
              ngs%statserosw(k,j,i) = qliqfrac*leros
              ngs%statserosc(k,j,i) = qicefrac*leros
            end if
#endif
          end if

          !------------------------------------------------------------------
          ! condensation/evaporation due to dqsat/dt
          !------------------------------------------------------------------
          ! calculate dqs/dt and use to calculate the cloud source
          ! note that old diagnostic mix phased qsat is retained for moment
          !------------------------------------------------------------------
          dtdp   = rovcp*tk/ph(k,j,i)
          dpmxdt = dp*rdt
          wtot   = pverv(k,j,i)
          ! Prognostic cloud fraction: the subsidence compensating the
          ! convective mass flux warms the clouds (IFS cloudsc), zero
          ! mass flux at the surface
          if ( lprogcf ) then
            if ( k < kz ) then
              wtot = wtot + d_half*egrav*(cfmfc(k,j,i)+cfmfc(k+1,j,i))
            else
              wtot = wtot + d_half*egrav*cfmfc(k,j,i)
            end if
          end if
          wtot   = min(dpmxdt,max(-dpmxdt,wtot))
          dtdiab = min(dpmxdt*dtdp, &
                   max(-dpmxdt*dtdp,heatrt(k,j,i)))*dt+wlhfocp*ldefr
          ! ldefr = 0
          ! note: ldefr should be set to the difference between the mixed
          ! phase functions in the convection and cloud scheme, and
          ! for now we set it to zero and the functions are the same.
          ! In RegCM not all convection schemes provide such info.
          dtforc = dtdp*wtot*dt + dtdiab
          qold   = qsmixv
          tcond  = tk + dtforc
          tcond  = max(tcond,160.0_rkx)
          ! the goal is to produce dqs = qsmix - qold, where qsmix is
          ! reduced because of the condensation. so that dqs is negative?
          qp = d_one/ph(k,j,i)
          phases = max(min(d_one,((max(rtice,min(tzero, &
                     tcond))-rtice)*rtwat_rtice_r)**2),d_zero)
          ! saturation mixing ratio ws
          qsat = eewm(tcond,phases) * qp
          qsat = min(qsat,maxsat)
          corr  = d_one/(d_one-rep2*qsat)
          qsat = qsat*corr
          cond = (qsmixv-qsat)/(d_one + qsat*corr*edem(tcond,phases))
          tcond = tcond + eldcpm(tcond)*cond
          phases = max(min(d_one,((max(rtice,min(tzero, &
                     tcond))-rtice)*rtwat_rtice_r)**2),d_zero)
          qsmixv = qsmixv - cond
          qsat = eewm(tcond,phases) * qp
          qsat = min(qsat,maxsat)
          corr = d_one/(d_one-rep2*qsat)
          qsat = qsat*corr
          cond1 = (qsmixv-qsat)/(d_one + qsat*corr*edem(tcond,phases))
          tcond = tcond + eldcpm(tcond)*cond1
          qsmixv = qsmixv - cond1
          dqs = qsmixv - qold
          qsmixv = qold

          !----------------------------------------------------------------
          ! dqs > 0:  evaporation of clouds
          !----------------------------------------------------------------
          ! erosion term is explicit in for cloud liquid
          ! changed to be uniform distribution in cloud region
          ! previous function based on delta distribution in cloud:
          if ( dqs > d_zero ) then
            !levap = C*min( dqs/dt, (qi+ql)/C )
            levap = ccover*min(dqs,qli_incld)
            levap = min(levap,evaplimmix)
            levap = min(levap,max(qsmixv-qxfg(iqqv),d_zero))
            ! Prognostic cloud fraction: as for the erosion, the cover
            ! decreases half as fast as the condensate
            if ( lprogcf ) then
              tmpa = qxfg(iqql)+qxfg(iqqi)
              if ( tmpa > activqx ) then
                cfsola = cfsola - d_half*min(levap,tmpa)*acov/tmpa
              end if
            end if
            facl = qliqfrac*levap
            faci = qicefrac*levap
            qsexp(iqqv,iqql) = qsexp(iqqv,iqql) + facl
            qsexp(iqql,iqqv) = qsexp(iqql,iqqv) - facl
            qsexp(iqqv,iqqi) = qsexp(iqqv,iqqi) + faci
            qsexp(iqqi,iqqv) = qsexp(iqqi,iqqv) - faci
            qxfg(iqql) = qxfg(iqql) - facl
            qxfg(iqqi) = qxfg(iqqi) - faci
#ifdef DEBUG
            if ( stats ) then
              ngs%statsevapw(k,j,i) = qliqfrac*levap
              ngs%statsevapc(k,j,i) = qicefrac*levap
            end if
#endif
          !-----------------------------------------------------------------
          ! dqs < 0: formation of clouds
          !-----------------------------------------------------------------
          else if ( dqs < d_zero ) then
            ! (1) increase of cloud water in existing clouds
            if ( lcloud ) then
              ! new limiter
              chng = -dqs
              ! old limiter
              !  (significantly improves upper tropospheric humidity rms)
              if ( locast ) then
                corr = d_one/(d_one-rep2*eewmt(k,j,i))
                cdmax = (qxfg(iqqv)-qsmixv)/(d_one+corr*qsmixv*edem(tk,alfaw))
              else
                cdmax = (qxfg(iqqv)-ccover*qsmixv)/ccover
              end if
              chng = min(chng,cdmax)
              chng = ccover*chng
              chng = max(chng,d_zero)
              !-------------------------------------------------------------
              ! All increase goes into liquid unless so cold cloud
              ! homogeneously freezes
              ! include new liquid formation in first guess value, otherwise
              ! liquid remains at cold temperatures until next timestep.
              !-------------------------------------------------------------
              if ( ltkgthomo ) then
                qsexp(iqql,iqqv) = qsexp(iqql,iqqv) + chng
                qsexp(iqqv,iqql) = qsexp(iqqv,iqql) - chng
                qxfg(iqql) = qxfg(iqql) + chng
                qxfg(iqqv) = qxfg(iqqv) - chng
#ifdef DEBUG
                if ( stats ) then
                  ngs%statscond1w(k,j,i) = chng
                end if
#endif
              else if ( ltklt0 ) then
                qsexp(iqqi,iqqv) = qsexp(iqqi,iqqv) + chng
                qsexp(iqqv,iqqi) = qsexp(iqqv,iqqi) - chng
                qxfg(iqqi) = qxfg(iqqi) + chng
                qxfg(iqqv) = qxfg(iqqv) - chng
#ifdef DEBUG
                if ( stats ) then
                  ngs%statscond1c(k,j,i) = chng
                end if
#endif
              end if
            else
              ! (2) generation of new clouds (dc/dt>0)
              ! vapour excess in the clear sky part of the cell
              qexc = max((qxfg(iqqv)-ccover*qsmixv) / &
                  (d_one-ccover),d_zero)
              ! critical relative humidity of the cloud fraction
              rhc = rhcrit(k,j,i)
              ! ice supersaturation
              if ( ltkgt0 ) then
                ! no ice supersaturation allowed
                facl = d_one
              else
                ! ice supersaturation, at most liquid saturation
                facl = min(koop(k,j,i),qsliq(k,j,i)/qsmixv)
              end if
              if ( qexc >= rhc*qsmixv*facl .and. qexc < qsmixv*facl ) then
                ! note: not **2 on 1-a term if qe is used.
                ! added correction term fac to numerator 15/03/2010
                acond = -(d_one-ccover)*facl*dqs / &
                        max(d_two*(facl*qsmixv-qexc),dlowval)
                acond = min(acond,d_one-ccover) ! put the limiter back
                ! linear term:
                ! added correction term fac 15/03/2010
                chng = -facl*dqs*d_half*acond !mine linear
                ! new limiter formulation
                ! qsice(k,j,i)-qexc) /
                tmpa = d_one-ccover
                zdl = d_two*(facl*qsmixv-qexc) / tmpa
                ! added correction term fac 15/03/2010
                if ( facl*dqs < -zdl ) then
                  ! qsice(k,j,i)+qvnow
                  xlcondlim = (ccover-d_one)*facl*dqs-facl*qsmixv+qxfg(iqqv)
                  chng = min(chng,xlcondlim)
                end if
                chng = max(chng,d_zero)
                ! Prognostic cloud fraction: new cloud cover
                if ( lprogcf .and. chng >= rlmin ) then
                  cfsola = cfsola + acond
                end if
                !-------------------------------------------------------------
                ! all increase goes into liquid unless so cold cloud
                ! homogeneously freezes
                ! include new liquid formation in first guess value, otherwise
                ! liquid remains at cold temperatures until next timestep.
                !-------------------------------------------------------------
                if ( ltkgthomo ) then
                  chng = min(chng,qxfg(iqqv))
                  qsexp(iqql,iqqv) = qsexp(iqql,iqqv) + chng
                  qsexp(iqqv,iqql) = qsexp(iqqv,iqql) - chng
                  qxfg(iqql) = qxfg(iqql) + chng
                  qxfg(iqqv) = qxfg(iqqv) - chng
                else
                  chng = min(chng,qxfg(iqqv))
                  qsexp(iqqi,iqqv) = qsexp(iqqi,iqqv) + chng
                  qsexp(iqqv,iqqi) = qsexp(iqqv,iqqi) - chng
                  qxfg(iqqi) = qxfg(iqqi) + chng
                  qxfg(iqqv) = qxfg(iqqv) - chng
                end if
#ifdef DEBUG
                if ( stats ) then
                  ngs%statscond1c(k,j,i) = ngs%statscond1c(k,j,i) + chng
                end if
#endif
              end if
            end if
          end if

          !------------------------------------------------------------------
          ! DEPOSITION:
          ! Growth of ice by vapour deposition
          ! and fudged ice contact nucleation included here.
          !
          !------------------------------------------------------------------
          ! Following Rotstayn et al. 2001 and Meyers et al. 1992
          !
          ! clouds are exactly saturated with
          ! respect to liquid water (well mixed), (or koop)
          !
          ! Growth considered as sink of liquid water
          !
          ! Bergeron-Findeisen adjustment not required.
          !
          ! Can not treat if liquid not present as would require
          ! additional variable to model in-cloud vapour mixing ratio
          !
          ! *AMT* 03/2017 removed factor 2, and cloud top reduction
          ! introduce enhancement due to contact nucleation when
          ! collisions occurs between liquid and ice crystals
          ! By considering sedimentation first and including the
          ! implicit loss term in the first guess of ice.
          !--------------------------------------------------------------
          lactiv = qxfg(iqql) > activqx .and. tk < tzero-rdeptoff
          if ( lactiv ) then
            vpice = eeice(k,j,i)/ep2 !saturation vapor pressure wrt ice
            vpliq = eeliq(k,j,i)/ep2 !saturation vapor pressure wrt liq
            ! Meyers et al 1992
            icenuclei = d_1000*exp(12.96_rkx * &
                        ((vpliq-vpice)/vpice)-0.639_rkx)

            !---------------------------------------------------------
            ! *AMT* contact nucleation fudge factor
            ! Note this refers to contact between liquid and ice
            ! crystals
            ! not contact nucleation by contact with heterogeneous
            ! nuclei
            ! process acts as 1/liqfrac, when liqfrac=1, no speed up
            ! this is the max(activqx,qliqfrac) factor...
            !---------------------------------------------------------

            xadd  = wlhs*(wlhs/(rwat*tk)-d_one)/(airconduct*tk)
            xbdd  = rwat*tk*ph(k,j,i)/(2.21_rkx*vpice)
            cvds = 7.8_rkx * (icenuclei/dens)**0.666_rkx * &
                   (vpliq-vpice)/(ciden13*(xadd+xbdd)*vpice)
            cvds = max(cvds,d_zero)

            !---------------------------------------------------
            ! iceinit = 1.e-12 is initial mass of ice particle
            !           used if no ice present to start process
            !---------------------------------------------------
            qice0 = max(qi_incld, icenuclei*iceinit/dens)

            !-----------------------------------------------------
            ! new value of ice mixing ratio
            ! Note: eqn 8 in Rotstayn et al. (2000) is incorrect
            !-----------------------------------------------------
            qinew = (0.666_rkx*cvds*dt+qice0**0.666_rkx)**1.5_rkx
            qinew = max(qinew,d_zero)

            !-------------------------------------------------------
            ! grid-mean deposition rate:
            ! Use of CCOVER assumes that clouds are completely well
            ! mixed
            !-------------------------------------------------------
            chng = rovlliqice*ccover*(qinew-qice0)
            !re-added by Rita 3/2/2022
            infactor = min(icenuclei/15000.0_rkx,d_one)
            chng = chng*min(infactor + (d_one-infactor)* &
                (depliqrefrate+cldtopdist(k,j,i)/depliqrefdepth),d_one)
            chng = min(chng,qxfg(iqql))

            !-------------------------------------------------------------
            ! limit deposition to liquid water amount
            ! can't treat vapour in ice-only cloud without extra
            ! prognostic variable
            !-------------------------------------------------------------
            chng = max(chng,d_zero)

            !--------------
            ! add to matrix
            !--------------
            qsexp(iqqi,iqql) = qsexp(iqqi,iqql) + chng
            qsexp(iqql,iqqi) = qsexp(iqql,iqqi) - chng
            qxfg(iqql) = qxfg(iqql) - chng
            qxfg(iqqi) = qxfg(iqqi) + chng
#ifdef DEBUG
            if ( stats ) then
              ngs%statsdepos(k,j,i) = chng
            end if
#endif
          end if

          tmpa = d_one/ccover
          ql_incld = qxfg(iqql)*tmpa
          qi_incld = qxfg(iqqi)*tmpa

          !---------------------------------------------------------------
          ! Precip cover overlap using MAX-RAN Overlap
          ! Since precipitation is now prognostic we must
          !   1) apply an arbitrary minimum coverage (0.3) if precip>0
          !   2) abandon the 2-flux clr/cld treatment
          !   3) Thus, since we have no memory of the clear sky precip
          !      fraction, we mimic the previous method by reducing
          !      COVPTOT(JL), which has the memory, proportionally with
          !      the precip evaporation rate, taking cloud fraction
          !      into account
          !   #3 above leads to much smoother vertical profiles of
          !   precipitation fraction than the Klein-Jakob scheme which
          !   monotonically increases precip fraction and then resets
          !   it to zero in a step function once clear-sky precip reaches
          !   zero.
          !   Maximum overlap for clouds in adjacent levels and random
          !   overlap for clouds separated by clear levels.
          !---------------------------------------------------------------
          if ( qpretot > d_zero ) then
            covptot = d_one - ((d_one-covptot) * &
                (d_one - max(ccover,lccover))/(d_one-lccover))
            covptot = max(covptot,rcovpmin)
            covpclr = max(covptot-ccover,d_zero)
          else
            covptot = d_zero ! no flux - reset cover
            covpclr = d_zero ! no flux - reset cover
          end if
          ! clear sky proportion

          !---------------------------------------------------------------
          !   WARM PHASE AUTOCONVERSION
          !---------------------------------------------------------------
          rainaut = 0.0_rkx ! Make compiler happy
          if ( ql_incld > d_zero ) then
            ! Sundqvist autoconversion
            !alpha1 = min(rkconv*dt,ql_incld)
            alpha1 = rkconv*dt
            acrit = xlcrit(j,i)
            if ( lccn ) then
              if ( ccn(k,j,i) > 0._rkx ) then
                ! aerosol second indirect effect on autoconversion
                ! threshold, rcrit is a critical cloud radius for cloud
                ! water undergoing autoconversion
                ! ccn = number of ccn /m3
                acrit = ccn(k,j,i)*spherefac * &
                    ((rcrit*1e-6_rkx)**3)*rhoh2o/dens
              end if
            end if
            !-------------------------------------------------------
            ! parameters for cloud collection by rain and snow.
            ! note that with new prognostic variable it is now
            ! possible to replace this with an explicit collection
            ! parametrization to be replaced by
            ! Khairoutdinov and Kogan [2000]:
            !-------------------------------------------------------
            if ( covptot > rcovpmin ) then
              precip = (rainp+snowp)/covptot
              cfpr = d_one + rprc1*sqrt(max(precip,d_zero))
              alpha1 = alpha1*cfpr
              acrit = acrit/cfpr
            end if

            ! security for exp for some compilers
            arg = (ql_incld/acrit)**2
            if ( arg < 25.0_rkx ) then
              rainaut = alpha1*(d_one - exp(-arg))
            else
              rainaut = alpha1
            end if
            ! clean up
            qsimp(iqql,iqqv) = d_zero
            if ( ltkgt0 ) then
              qsimp(iqqr,iqql) = qsimp(iqqr,iqql) + rainaut
            else
              !-----------------------
              ! rain freezes instantly
              !-----------------------
              qsimp(iqqs,iqql) = qsimp(iqqs,iqql) + rainaut
            end if
#ifdef DEBUG
            if ( stats ) then
              if ( ltkgt0 ) then
                ngs%statsautocvw(k,j,i) = ngs%statsautocvw(k,j,i) + rainaut
              else
                ngs%statsautocvc(k,j,i) = ngs%statsautocvc(k,j,i) + rainaut
              end if
            end if
#endif
            ! save the precip production for chem. wet. dep.
            if ( ichem == 1 )  then
              remrat(k,j,i) = rainaut/dt
            end if
          end if ! appreciable liquid cloud

          !------------
          ! Cold clouds
          !------------
          if ( ltklt0 ) then
            ! Snow Autoconversion rate follow Lin et al. 1983
            if ( qi_incld > activqx ) then
              alpha1 = dt*skconv*exp(0.025_rkx*tc)
              arg = (qi_incld/rlcritsnow)**2
              if ( arg < 25.0_rkx ) then
                snowaut = alpha1 * (d_one - exp(-arg))
              else
                snowaut = alpha1
              end if
              qsimp(iqqs,iqqi) = qsimp(iqqs,iqqi) + snowaut
#ifdef DEBUG
              if ( stats ) then
                ngs%statsautocvc(k,j,i) = ngs%statsautocvc(k,j,i) + snowaut
              end if
#endif
            end if
          else
            !---------------------------------------------------------------
            !                         MELTING
            !---------------------------------------------------------------
            ! The melting of ice and snow are treated explicitly.
            ! First water and ice saturation are found
            !---------------------------------------------
            ! ice saturation T < 273K
            ! liquid water saturation for T > 273K
            !---------------------------------------------
            ! The frozen water in the layer or falling across it during
            ! the step, as the solver starts from it: the first guess
            ! without the fall sink.
            qicetot = d_zero
            !$acc loop seq
            do n = 1, nqx
              if ( iphase(n) == 2 ) then
                qavail = qx0(n)
                !$acc loop seq
                do m = 1, nqx
                  qavail = qavail + qsexp(n,m)
                end do
                qicetot = qicetot + max(qavail,d_zero)
              end if
            end do
            if ( qicetot > activqx ) then
              ! Calculate subsaturation
              ! qsice(k,j,i)-qxfg(iqqv),d_zero)
              subsat = max(qsmixv-qxfg(iqqv),d_zero)
              ! Calculate difference between dry-bulb (t)  and the temperature
              ! at which the wet-bulb = 0degC
              ! Melting only occurs if the wet-bulb temperature >0
              ! i.e. warming of ice particle due to melting > cooling
              ! due to evaporation.
              ! The wet-bulb temperature is used in order to account for the
              ! thermal (cooling) ect of evaporation on the melting process
              ! in sub-saturated air. The evaporation counteracts the latent
              ! heating due to melting and allows snow particles to survive
              ! to slightly warmer temperatures when the relative
              ! humidity of the air is low. The wet-bulb temperature is
              ! approximated as in the scheme described by
              ! Wilson and Ballard(1999): Tw = Td-(qs-q)(A+B(p-c)-D(Td-E))
              ! tdiff = tc - subsat * &
              !     (tw1+tw2*(ph(k,j,i)-tw3)-tw4*(tk-tw5))
              tdiff = tc
              ! Ensure CONS1 is positive so that MELTMAX = 0 if TDMTW0 < 0
              ! cons1 = abs(dt*(d_one + d_half*tdiff)/rtaumel)
              ! cons1 = dt/rtaumel
              cons1 = d_one
              chngmax = max(tdiff*cons1*rldcp,d_zero)
              if ( chngmax > d_zero ) then
                ! Loop over frozen hydrometeors (iphase == 2 (ice, snow))
                !$acc loop seq
                do n = 1, nqx
                  if ( iphase(n) == 2 ) then
                    m = imelt(n) ! imelt(iqqi)=iqql, imelt(iqqs)=iqqr
                    if ( m < 0 ) cycle
                    qavail = qx0(n)
                    !$acc loop seq
                    do jn = 1, nqx
                      qavail = qavail + qsexp(n,jn)
                    end do
                    qavail = max(qavail,d_zero)
                    phases = qavail/qicetot
                    chng = min(qavail,phases*chngmax)
                    chng = max(chng,d_zero)
                    ! n = iqqi,iqqs; m = iqql,iqqr
                    qsexp(m,n) =  qsexp(m,n) + chng
                    qsexp(n,m) =  qsexp(n,m) - chng
                    qxfg(n) = (qavail-chng)/(d_one+fallsink(n))
                    qxfg(m) =  qxfg(m) + chng
#ifdef DEBUG
                    if ( stats ) then
                      ngs%statsmelt(k,j,i) = ngs%statsmelt(k,j,i) + chng
                    end if
#endif
                  end if
                end do
              end if
            end if
          end if

          !------------------------------------------------------------!
          !                         FREEZING                           !
          !------------------------------------------------------------!

          ! Freezing of rain.
          ! All rain freezes in a timestep if the temperature is below 0 C
          ! calculate sublimation latent heat

          ! The rain in the layer or falling across it during the step, as
          ! the solver starts from it: the first guess without the fall sink.
          chngmax = max((tzero-tk)*rldcp,d_zero)
          qavail = qx0(iqqr)
          !$acc loop seq
          do jn = 1, nqx
            qavail = qavail + qsexp(iqqr,jn)
          end do
          qavail = max(qavail,d_zero)
          if ( chngmax > d_zero .and. qavail > activqx ) then
            chng = min(qavail,chngmax)
            chng = max(chng,d_zero)
            qsexp(iqqs,iqqr) = qsexp(iqqs,iqqr) + chng
            qsexp(iqqr,iqqs) = qsexp(iqqr,iqqs) - chng
            qxfg(iqqs) = qxfg(iqqs) + chng
            qxfg(iqqr) = (qavail-chng)/(d_one+fallsink(iqqr))
#ifdef DEBUG
            if ( stats ) then
              ngs%statsfrz(k,j,i) = chng
            end if
#endif
          end if

          !-------------------
          ! Freezing of liquid
          !-------------------

          chngmax = max((thomo-tk)*rldcp,d_zero)
          if ( chngmax > d_zero .and. qxfg(iqql) > activqx ) then
            chng = min(qxfg(iqql),chngmax)
            chng = max(chng,d_zero)
            qsexp(iqqi,iqql) = qsexp(iqqi,iqql) + chng
            qsexp(iqql,iqqi) = qsexp(iqql,iqqi) - chng
            qxfg(iqql) = qxfg(iqql) - chng
            qxfg(iqqi) = qxfg(iqqi) + chng
#ifdef DEBUG
            if ( stats ) then
              ngs%statsfrz(k,j,i) = ngs%statsfrz(k,j,i) + chng
            end if
#endif
          end if
          !---------------------------------------------------------------
          ! evaporation - follows Jakob and Klein MWR 2000, with mods from
          !               Tompkins
          !------------------------------------------------------------
          ! recalculate qpretot since melting term may have changed it
          ! rprecrhmax is the threshold for the clear-sky RH that
          ! can be reached by evaporation of precipitation. This assumption
          ! is done to prevent the gridbox saturating due to the evaporation
          ! of precipitation occuring in a portion of the grid
          !------------------------------------------------------------
          qpretot = d_zero
          !$acc loop seq
          do n = 1, nqx
            if ( lfall(n) ) then
              qpretot = qpretot + qxfg(n)
            end if
          end do

          zrh = rprecrhmax + (d_one-rprecrhmax)*covpclr/(d_one-ccover)
          zrh = min(max(zrh,rprecrhmax),d_one)

          ! This is a critical relative humidity that is used to limit
          ! moist environment to prevent the gridbox saturating when
          ! only part of the gridbox has evaporating precipitation
          qe = (qxfg(iqqv) - ccover*qsliq(k,j,i)) / (d_one-ccover)
          !---------------------------------------------
          ! humidity in moistest covpclr part of domain
          !---------------------------------------------
          qe = max(min(qe,qsliq(k,j,i)),d_zero)
          lactiv = covpclr > d_zero .and. &
                   covptot > d_zero .and. &
                   qpretot > d_zero .and.      &
                   qxfg(iqqr) > activqx .and.  &
                   qe < zrh*qsliq(k,j,i)
          if ( lactiv ) then
            ! note: units of preclr and qpretot differ
            !       qpretot is a mixing ratio (hence "q" in name)
            !       preclr is a rain flux
            preclr = qpretot*covpclr/(covptot*dtgdp)
            !--------------------------------------
            ! actual microphysics formula in beta
            !--------------------------------------
            ! sensitivity test showed multiply rain evap rate by 0.5
            beta1 = sqrt(ph(k,j,i)/pbot)/5.09e-3_rkx*preclr/covpclr
            if ( beta1 >= d_zero ) then
              beta = d_half*egrav*rpecons*(beta1)**0.5777_rkx
              denom = d_one + beta*dt*corqsliq
              dpr = covpclr * beta * (qsliq(k,j,i)-qe)/denom*dp*regrav
              dpevap = dpr*dtgdp

              !---------------------------------------------------------
              ! add evaporation term to explicit sink.
              ! this has to be explicit since if treated in the implicit
              ! term evaporation can not reduce rain to zero and model
              ! produces small amounts of rainfall everywhere.
              !---------------------------------------------------------

              ! evaporate rain
              chng = min(dpevap,qxfg(iqqr))
              chng = max(chng,d_zero)
              !-------------------------------------------------------------
              ! reduce the total precip coverage proportional to evaporation
              !-------------------------------------------------------------
              covptot = covptot - max(d_zero, &
                         (covptot-ccover)*dpevap/qpretot)
              covptot = max(covptot,rcovpmin)
            else
              chng = qxfg(iqqr)
            end if
            qsexp(iqqv,iqqr) = qsexp(iqqv,iqqr) + chng
            qsexp(iqqr,iqqv) = qsexp(iqqr,iqqv) - chng
            qxfg(iqqr)       = qxfg(iqqr) - chng
            qxfg(iqqv)       = qxfg(iqqv) + chng
#ifdef DEBUG
            if ( stats ) then
              ngs%statsrainev(k,j,i) = chng
            end if
#endif
          end if

          ! snow
          qe = (qxfg(iqqv) - ccover*qsice(k,j,i)) / (d_one-ccover)
          !---------------------------------------------
          ! humidity in moistest covpclr part of domain
          !---------------------------------------------
          qe = max(min(qe,qsice(k,j,i)),d_zero)
          lactiv = covpclr > d_zero .and. &
                   covptot > d_zero .and. &
                   qpretot > d_zero .and.      &
                   qxfg(iqqs) > activqx .and.  &
                   qe < zrh*qsice(k,j,i)
          if ( lactiv ) then
            ! note: units of preclr and qpretot differ
            !       qpretot is a mixing ratio (hence "q" in name)
            !       preclr is a rain flux
            preclr = qpretot*covpclr/(covptot*dtgdp)
            !--------------------------------------
            ! actual microphysics formula in beta
            !--------------------------------------
            beta1 = sqrt(ph(k,j,i)/pbot)/5.09e-3_rkx*preclr/covpclr
            if ( beta1 >= d_zero ) then
              beta = d_half*egrav*rpecons*(beta1)**0.5777_rkx
              denom = d_one + beta*dt*corqsice
              dpr = covpclr * beta * (qsice(k,j,i)-qe)/denom*dp*regrav
              dpevap = dpr*dtgdp

              ! sublimation of  snow
              ! AMT just evaporate all if snow is very small
              if ( qxfg(iqqs) < activqx ) dpevap = qxfg(iqqs)

              chng = min(dpevap,qxfg(iqqs))
              chng = max(chng,d_zero)
              !-------------------------------------------------------------
              ! reduce the total precip coverage proportional to evaporation
              !-------------------------------------------------------------
              covptot = covptot - &
                   max(d_zero,(covptot-ccover)*dpevap/qpretot)
              covptot = max(covptot,rcovpmin)
            else
              chng = qxfg(iqqs)
            end if
            qsexp(iqqv,iqqs) = qsexp(iqqv,iqqs) + chng
            qsexp(iqqs,iqqv) = qsexp(iqqs,iqqv) - chng
            qxfg(iqqs)       = qxfg(iqqs) - chng
            qxfg(iqqv)       = qxfg(iqqv) + chng
#ifdef DEBUG
            if ( stats ) then
              ngs%statssnowev(k,j,i) = chng
            end if
#endif
          end if

        end if ! lmicro

        !------------------------------------------------------------------
        !  PHISICAL MICROPHYSICS ENDS HERE
        !------------------------------------------------------------------

        !--------------------------------------------------------
        ! Limit the explicit sinks: the processes are computed
        ! one after the other, and together they can remove more
        ! than is available, and the solution would be negative.
        ! A sink
        ! of n towards jn (qsexp(n,jn) < 0) is the source of jn
        ! from n (qsexp(jn,n) = -qsexp(n,jn)): both are scaled.
        ! The second pass handles the sources reduced by the first.
        !--------------------------------------------------------
        !$acc loop seq
        do jo = 1, 2
          !$acc loop seq
          do n = 1, nqx
            availq = qx0(n)
            sinksum = d_zero
            !$acc loop seq
            do jn = 1, nqx
              if ( jn /= n .and. qsexp(n,jn) < d_zero ) then
                sinksum = sinksum - qsexp(n,jn)
              else
                availq = availq + qsexp(n,jn)
              end if
            end do
            if ( sinksum > max(availq,d_zero) ) then
              sinkrat = max(availq,d_zero)/sinksum
              !$acc loop seq
              do jn = 1, nqx
                if ( jn /= n .and. qsexp(n,jn) < d_zero ) then
                  qsexp(n,jn) = qsexp(n,jn)*sinkrat
                  qsexp(jn,n) = -qsexp(n,jn)
                end if
              end do
            end if
          end do
        end do

        !--------------------------------------------------------
        ! Begin solver for the microphysics: linear problem setup
        !--------------------------------------------------------

        ! Set the LHS of equation
        !$acc loop seq
        do n = 1, nqx
          !$acc loop seq
          do jn = 1, nqx
            ! Diagonals: microphysical sink terms+transport
            if ( jn == n ) then
              qlhs(jn,n) = d_one + fallsink(n) + convsink(n)
              !$acc loop seq
              do jo = 1, nqx
                qlhs(jn,n) = qlhs(jn,n) + qsimp(jo,jn)
              end do
              ! Non-diagonals: microphysical source terms
            else
              ! Here is the delta T - missing from doc.
              qlhs(jn,n) = -qsimp(jn,n)
            end if
          end do
        end do

        ! Set the RHS of equation
        !$acc loop seq
        do n = 1, nqx
          ! Sum the explicit source and sink
          rexplicit = d_zero
          !$acc loop seq
          do jn = 1, nqx
            ! Positive, since summed over 2nd index
            rexplicit = rexplicit + qsexp(n,jn)
          end do
          qxn(n) = qx0(n) + rexplicit
        end do

        call gauss_solve(nqx,qlhs,qxn)
        ! Roundoff negative values go back to vapour
        !$acc loop seq
        do n = 1, nqx
          if ( n /= iqqv .and. qxn(n) < d_zero ) then
            qxn(iqqv) = qxn(iqqv) + qxn(n)
            qxn(n) = d_zero
          end if
        end do

        !---------------------------------------------------------
        ! End solver for the microphysics: qxn is now the solution
        !---------------------------------------------------------

        !-------------------------------------------------------------------
        !  Precipitation/sedimentation fluxes to next level
        !  diagnostic precipitation fluxes
        !  It is this scaled flux that must be used for source to next layer
        !-------------------------------------------------------------------
        !$acc loop seq
        do n = 1, nqx
          chng = qxn(n) - qx0(n)
          pfplsx(n,k+1,j,i) = fallsink(n)*qxn(n)*rdtgdp
          ! Generalized precipitation flux
          ! this will be the source for the k
          ! Calculate fluxes in and out of box for conservation of TL
          fluxq = convsrce(n) + fallsrce(n) - &
                  (fallsink(n)+convsink(n))*qxn(n)
          ! Calculate the water variables tendencies
          qxtendc(n,k,j,i) = qxtendc(n,k,j,i) + chng*rdt
          ! Calculate the temperature tendencies
          if ( iphase(n) == 1 ) then
            ttendc(k,j,i) = ttendc(k,j,i)+wlhvocp*(chng-fluxq)*rdt
          else if ( iphase(n) == 2 ) then
            ttendc(k,j,i) = ttendc(k,j,i)+wlhsocp*(chng-fluxq)*rdt
          end if
        end do

        !------------------------------------------------------------------
        ! Prognostic cloud fraction: implicit solution (IFS cloudsc 5.1)
        !------------------------------------------------------------------
        if ( lprogcf ) then
          anew = (acov + cfsola)/(d_one + cfsolb)
          anew = min(anew,d_one)
          if ( anew < ramin ) anew = d_zero
          cfnew(k,j,i) = anew
          anewm1 = anew
          qlm1 = qxn(iqql)
        end if
      end do  ! kz : end of vertical loop
#ifndef STDPAR_FIXED
      end do
#endif
    end do      ! jx, iy : end of latitude-longitude loop

    if ( idynamic == 3 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:nqx )
        mc2mo%qxten(j,i,k,n) = qxtendc(n,k,j,i)
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        mc2mo%tten(j,i,k) = ttendc(k,j,i)
      end do
      if ( lprogcf ) then
        ! Cover tendency from the advected cover of the step start
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          mc2mo%cfpten(j,i,k) = (cfnew(k,j,i) - mo2mc%cfp(j,i,k))*rdt
        end do
      end if
    else
      !
      ! Couple tendencies with pressure
      !
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:nqx )
        mc2mo%qxten(j,i,k,n) = qxtendc(n,k,j,i)*mo2mc%psb(j,i)
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        mc2mo%tten(j,i,k) = ttendc(k,j,i)*mo2mc%psb(j,i)
      end do
    end if

    !
    !-------------------------------------
    ! Final enthalpy and total water diagnostics
    !-------------------------------------
    if ( budget_compute ) then

      ! Initialize the flux arrays
      do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        sumh1(k,j,i) = d_zero
        sumq1(k,j,i) = d_zero
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        errorq(j,i) = d_zero
        errorh(j,i) = d_zero
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        dp = dpfs(1,j,i)
        tnew = tx(1,j,i)+dt*(ttendc(1,j,i)-tentkp(1,j,i))
        qvnew = qx(iqqv,1,j,i)+dt*(qxtendc(iqqv,1,j,i)-tenqkp(iqqv,1,j,i))
        tmpl = qx(iqql,1,j,i)+dt*(qxtendc(iqql,1,j,i)-tenqkp(iqql,1,j,i))+&
               qx(iqqr,1,j,i)+dt*(qxtendc(iqqr,1,j,i)-tenqkp(iqqr,1,j,i))
        tmpi = qx(iqqi,1,j,i)+dt*(qxtendc(iqqi,1,j,i)-tenqkp(iqqi,1,j,i))+&
               qx(iqqs,1,j,i)+dt*(qxtendc(iqqs,1,j,i)-tenqkp(iqqs,1,j,i))
        tnew = tnew - wlhvocp*tmpl - wlhsocp*tmpi
        sumq1(1,j,i) = sumq1(1,j,i) + (tmpl + tmpi + qvnew)*dp*regrav
        sumh1(1,j,i) = sumh1(1,j,i) + dp*tnew
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        do k = 2, kz
          dp = dpfs(k,j,i)
          tnew = tx(k,j,i)+dt*(ttendc(k,j,i)-tentkp(k,j,i))
          qvnew = qx(iqqv,k,j,i)+dt*(qxtendc(iqqv,k,j,i)-tenqkp(iqqv,k,j,i))
          sumq1(k,j,i) = sumq1(k-1,j,i)
          sumh1(k,j,i) = sumh1(k-1,j,i)
          tmpl = qx(iqql,k,j,i)+dt*(qxtendc(iqql,k,j,i)-tenqkp(iqql,k,j,i))+&
                 qx(iqqr,k,j,i)+dt*(qxtendc(iqqr,k,j,i)-tenqkp(iqqr,k,j,i))
          tmpi = qx(iqqi,k,j,i)+dt*(qxtendc(iqqi,k,j,i)-tenqkp(iqqi,k,j,i))+&
                 qx(iqqs,k,j,i)+dt*(qxtendc(iqqs,k,j,i)-tenqkp(iqqs,k,j,i))
          tnew = tnew - wlhvocp*tmpl - wlhsocp*tmpi
          sumq1(k,j,i) = sumq1(k,j,i) + (tmpl + tmpi + qvnew)*dp*regrav
          sumh1(k,j,i) = sumh1(k,j,i) + dp*tnew
        end do
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        do k = 1, kz
          dp = dpfs(k,j,i)
          dtgdp = dt*egrav/dp
          rain = d_zero
          rainh = d_zero
          do n = 1, nqx
            rain = rain + dt*pfplsx(n,k+1,j,i)
            if ( iphase(n) == 1 ) then
              rainh = rainh+wlhvocp*dtgdp*pfplsx(n,k+1,j,i)*dp
            else if ( iphase(n) == 2 ) then
              rainh = rainh+wlhsocp*dtgdp*pfplsx(n,k+1,j,i)*dp
            end if
          end do
          sumq1(k,j,i) = sumq1(k,j,i) + rain
          sumh1(k,j,i) = sumh1(k,j,i) - rainh
        end do
      end do
      do concurrent ( k = 1:kz, j = jci1:jci2, i = ici1:ici2 )
        sumh1(k,j,i) = sumh1(k,j,i) / pf(k+1,j,i)
      end do
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        do k = 1, kz
          errorq(j,i) = errorq(j,i) + (sumq1(k,j,i)-sumq0(k,j,i))
          errorh(j,i) = errorh(j,i) + (sumh1(k,j,i)-sumh0(k,j,i))
        end do
      end do

      lerror = .false.
      do i = ici1, ici2
        do j = jci1, jci2
          if ( abs(errorq(j,i)) > 1.e-10_rkx .or. &
               abs(errorh(j,i)) > 1.e-10_rkx) then
            if ( abs(errorq(j,i)) > 1.e-10_rkx ) then
              write(stderr,*) 'WATER NON CONSERVED AT '
              write(stderr,*) 'J = ',j
              write(stderr,*) 'I = ',i
              write(stderr,*) 'ERROR IS : ',errorq(j,i)
            end if
            if ( abs(errorh(j,i)) > 1.e-10_rkx ) then
              write(stderr,*) 'ENTHALPY NON CONSERVED AT '
              write(stderr,*) 'J = ',j
              write(stderr,*) 'I = ',i
              write(stderr,*) 'ERROR IS : ',errorh(j,i)
            end if
            lerror = .true.
          end if
        end do
      end do
      if ( lerror ) then
        call fatal(__FILE__,__LINE__, &
                'TOTAL WATER OR ENTHALPY NOT CONSERVED')
      end if
    end if ! budget_compute

    ! Sum fluxes over the levels
    ! Initialize fluxes
    do concurrent ( k = 1:kzp1, j = jci1:jci2, i = ici1:ici2 )
      pfplsl(k,j,i) = d_zero
      pfplsn(k,j,i) = d_zero
    end do

    !--------------------------------------------------------------------
    ! Copy general precip arrays back into FP arrays
    ! Add rain and liquid fluxes, ice and snow fluxes
    !--------------------------------------------------------------------

    ! Rain+liquid, snow+ice
    ! for each level k = 1, kzp1, sum of the same phase elements
    do n = 1, nqx
      do concurrent ( k = 1:kzp1, j = jci1:jci2, i = ici1:ici2 )
        if ( iphase(n) == 1 ) then
          pfplsl(k,j,i) = pfplsl(k,j,i) + pfplsx(n,k,j,i)
        else if ( iphase(n) == 2 ) then
          pfplsn(k,j,i) = pfplsn(k,j,i) + pfplsx(n,k,j,i)
        end if
      end do
    end do
    !
    if ( ichem == 1 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        mc2mo%rainls(j,i,k) = pfplsl(k+1,j,i)
        ! save the 3D precip for chemical washout [mm/hr]
        mc2mo%rembc(j,i,k) =  mc2mo%rainls(j,i,k)*secph
        mc2mo%remrat(j,i,k) = remrat(k,j,i)
      end do
    end if
    !--------------------------------------------------------------
    ! Convert the accumlated precipitation to appropriate units for
    ! the surface physics and the output sum up through the levels
    !--------------------------------------------------------------
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      prainx = pfplsl(kzp1,j,i)*dtsec
      psnowx = pfplsn(kzp1,j,i)*dtsec
      mc2mo%trrate(j,i) = pfplsl(kzp1,j,i) + pfplsn(kzp1,j,i)
      if ( prainx > d_zero ) then
        mc2mo%rainnc(j,i) = mc2mo%rainnc(j,i) + prainx
        mc2mo%lsrain(j,i) = mc2mo%lsrain(j,i) + pfplsl(kzp1,j,i)
      end if
      if ( psnowx > d_zero ) then
        mc2mo%rainnc(j,i) = mc2mo%rainnc(j,i) + psnowx
        mc2mo%snownc(j,i) = mc2mo%snownc(j,i) + pfplsn(kzp1,j,i)
      end if
    end do

#ifdef DEBUG
    call time_end(subroutine_name,idindx)
#endif

  end subroutine nogtom

  pure real(rkx) function edem(t,phase)
    !$acc routine seq
    implicit none
    real(rkx), intent(in):: t, phase
    edem = phase * wlhvocp * dlnesliq(t) + &
               (d_one - phase) * wlhsocp * dlnesice(t)
  end function edem

  pure real(rkx) function eldcpm(t)
    !$acc routine seq
    implicit none
    real(rkx), intent(in):: t
    real(rkx) :: phase
    phase = max(min(d_one,((max(rtice,min(tzero,t))-rtice)* &
                            rtwat_rtice_r)**2),d_zero)
    eldcpm = phase*wlhvocp + (d_one-phase)*wlhsocp
  end function eldcpm

  pure real(rkx) function eewm(t,phase)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: t, phase
    eewm = ep2*(phase * esatliq(t) + (d_one-phase) * esatice(t))
  end function eewm
  !
  ! For the temperature dependency of particle diameters:
  !   David L. Mitchell, Anne Garnier, Jacques Pelon, and Ehsan Erfani
  !   CALIPSO (IIR–CALIOP) retrievals of cirrus cloud ice-particle
  !   concentrations
  !   https://doi.org/10.5194/acp-18-17325-2018
  ! For the fallspeed function of diameters:
  !   Thomas Kuhn and Sandra Vázquez-Martín
  !   Microphysical properties and fall speed measurements of snow ice
  !   crystals using the Dual Ice Crystal Imager (D-ICI)
  !   https://doi.org/10.5194/amt-13-1273-2020
  !
  pure real(rkx) function ice_fallspeed(t,lat)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: t, lat
    real(rkx) :: xlat, dsize, w1, fsp1, fsp2

    ! degrees
    xlat = 90.0_rkx - abs(lat)
    ! microns
    dsize = max(10.0_rkx,min(2.0_rkx*(t-190.0_rkx),90.0_rkx))
    dsize = max(10.0_rkx, dsize - 0.5_rkx * max(0.0_rkx,(89.0_rkx-xlat)))
    dsize = max(10.0_rkx, dsize - 0.5_rkx * max(0.0_rkx,(20.0_rkx-xlat)))
    w1 = min(1.0_rkx,max(0.0_rkx,(dsize-50.0_rkx)/20.0_rkx))
    fsp1 = 0.020_rkx * dsize**0.41_rkx
    fsp2 = 0.0013_rkx * dsize**0.98_rkx
    ice_fallspeed = w1*fsp2 + (1.0_rkx-w1)*fsp1
  end function ice_fallspeed
  !
  ! Mass weighted rain fall speed (m/s) for the rain rate r (mm/h) and
  ! the air density d (kg/m3), d0 the reference surface density.
  ! Marshall-Palmer exponential distribution, slope
  !   lambda = 4.1 r**(-0.21) mm-1 (Marshall and Palmer, 1948,
  !   J. Meteor. 5, 165), and terminal velocity of a drop of diameter
  !   D (mm) v(D) = 9.65 - 10.3 exp(-0.6 D) (Atlas, Srivastava and
  !   Sekhon, 1973, Rev. Geophys. 11, 1): the D**3 weighted mean is
  !   9.65 - 10.3 (lambda/(lambda+0.6))**4.
  ! Density correction (d0/d)**0.4 of Foote and du Toit (1969),
  ! J. Appl. Meteor. 8, 249. The rate is bounded below at 0.01 mm/h
  ! (about 1.3 m/s), as the velocity fit fails for very small drops.
  !
  pure real(rkx) function rain_fallspeed(d,d0,r)
    !$acc routine seq
    implicit none
    real(rkx), intent(in) :: d, d0, r
    real(rkx) :: rlam, v0
    rlam = 4.1_rkx * max(r,0.01_rkx)**(-0.21_rkx)
    v0 = 9.65_rkx - 10.3_rkx*(rlam/(rlam+0.6_rkx))**4
    rain_fallspeed = v0 * (d0/max(0.35_rkx,d))**0.4_rkx
  end function rain_fallspeed

 ! subroutine addpath(src,snk,proc,zsqa,zsqb,beta,fg)
 !   implicit none
 !   real(rkx), pointer, contiguous, intent(inout), dimension(:,:) :: zsqa, zsqb
 !   real(rkx), pointer, contiguous, intent(inout), dimension(:) :: fg
 !   real(rkx), intent(in) :: proc
 !   integer(ik4), intent(in) :: src, snk
 !   real(rkx), intent(in) :: beta
 !   zsqa(src,snk) = zsqa(src,snk) + (d_one-beta)*proc
 !   zsqa(snk,src) = zsqa(snk,src) - (d_one-beta)*proc
 !   fg(src) = fg(src) + (d_one-beta)*proc
 !   fg(snk) = fg(snk) - (d_one-beta)*proc
 !   zsqb(src,snk) = zsqb(src,snk) + beta*proc
 ! end subroutine addpath

 ! pure function argsort(a) result(b)
 !   implicit none
 !   real(rk8), intent(in) :: a(:)
 !   integer(ik4), dimension(size(a)) :: b
 !   integer(ik4) :: n, i, imin, temp1
 !   real(rk8) :: temp2
 !   real(rk8), dimension(size(a)) :: a2
 !   a2 = a
 !   n = size(a)
 !   do i = 1, n
 !     b(i) = i
 !   end do
 !   if ( n == 1 ) return
 !   do i = 1, n-1
 !     imin = minloc(a2(i:),1) + i - 1
 !     if ( imin /= i ) then
 !       temp2 = a2(i)
 !       a2(i) = a2(imin)
 !       a2(imin) = temp2
 !       temp1 = b(i)
 !       b(i) = b(imin)
 !       b(imin) = temp1
 !     end if
 !   end do
 ! end function argsort

  !
  ! Solve the linear system a x = b by Gaussian elimination without
  ! pivoting. On entry x holds b, on exit the solution; a is
  ! overwritten. The matrix of the microphysics has the diagonal
  ! 1 + sinks and the off-diagonal elements - sources, so it is
  ! column diagonally dominant with non-positive off-diagonal
  ! elements: no pivoting is needed, and a non-negative b gives a
  ! non-negative x.
  !
  pure subroutine gauss_solve(n,a,x)
    !$acc routine seq
    implicit none
    integer(ik4), intent(in) :: n
    real(rkx), dimension(mxqx,mxqx), intent(inout) :: a
    real(rkx), dimension(mxqx), intent(inout) :: x
    integer(ik4) :: ii, jj, kk
    real(rkx) :: fac
    ! Forward elimination
    do kk = 1, n - 1
      do ii = kk + 1, n
        fac = a(ii,kk)/a(kk,kk)
        a(ii,kk) = d_zero
        do jj = kk + 1, n
          a(ii,jj) = a(ii,jj) - fac*a(kk,jj)
        end do
        x(ii) = x(ii) - fac*x(kk)
      end do
    end do
    ! Back substitution
    do ii = n, 1, -1
      do jj = ii + 1, n
        x(ii) = x(ii) - a(ii,jj)*x(jj)
      end do
      x(ii) = x(ii)/a(ii,ii)
    end do
  end subroutine gauss_solve

end module mod_micro_nogtom

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
