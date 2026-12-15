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

module mod_moloch

  use mod_intkinds, only : ik4
  use mod_realkinds, only : is_inf, is_nan, rk4, rk8, rkx
  use mod_dynparam, only : debug_level, ds, ice1, ice1ga, ice1gb, ice2, &
    ice2ga, ice2gb, ici1, ici1ga, ici2, ici2ga, icross1, icross2, ide1, &
    ide1ga, ide2, ide2ga, idi1, idi2, idii1, idii2, iproj, jce1, jce1ga, &
    jce1gb, jce2, jce2ga, jce2gb, jci1, jci1ga, jci2, jci2ga, jcross1, &
    jcross2, jde1, jde1ga, jde2, jde2ga, jdi1, jdi2, jdii1, jdii2, kz, kzm1, &
    kzp1, mo_a0, mo_divdamp, mo_divfilter, mo_lcap, mo_nadv, mo_nsound, &
    mo_spectral_nudge, mo_top_nudge, mo_ztop, myid, ntr
  use mod_constants, only : cpd, cpovr, cvd, d_half, d_one, d_r100, d_two, &
    d_zero, degrad, egrav, eomeg2, ep1, ep2, govcp, govr, lrate, p00, rdrcv, &
    rgas, rovcp, rtice, rtwat, rtwat_rtice_r, rwat, tzero, wlhs, wlhv
  use mod_runparams, only : alarm_day, alarm_out_rad, declin, dtrad, dtsec, &
    dx, ffilt, ifrest, &
    ibltyp, ichcumtra, ichdiag, ichem, icldfrac, iclimaaer, iclimao3, icup, &
    idiag, ipptls, iqc, iqfrst, iqi, iqr, iqs, iqv, irceideal, islab_ocean, &
    lcuforcing, &
    mo_dzita, moloch_do_test_1, moloch_do_test_2, nqx, qxcheckval, qxzeroval, &
    rcmtimer, rdt, rdx, scenario, syncro_cum, syncro_emi, syncro_rad, &
    syncro_rep, syncro_srf, xslabtime, zita, zitah
  use mod_mppparam, only : exchange, exchange_bt, exchange_lr, exchange_lrbt, &
    italk, ma, maxall, minall, sumall
  use mod_mpmessage, only : fatal
  use mod_stdio, only : stderr, stdout
#ifdef DEBUG
  use mod_service, only : dbgslen, time_begin, time_end
#endif
  use mod_memutil, only : assignpnt, getmem
  use mod_atm_interface, only : ba_cr, ba_ud, ba_vd, cldfra, cldlwc, coszrs, &
    cuqdyn, cuqpbl, cutdyn, cutpbl, &
    dub, dvb, heatrt, mddom, mo_atm, qdiag, sfs, tdiag, xib, xlb, xqb, &
    xtb, xwwb
  use mod_che_interface, only : cadvhdiag, cbdydiag, cconvdiag, convcldfra, &
    ctbldiag, cumtran, morelax_chiten, tractend2
  use mod_cu_interface, only : cucloud, cumulus, shallow_convection, &
    total_precip_points
  use mod_lm_interface, only : surface_albedo, surface_model
  use mod_rad_interface, only : radiation, updateaeropp, updateaeropp_cmip6, &
    updateaerosol, updateo3
  use mod_pbl_interface, only : pblscheme, tkemin
  use mod_micro_interface, only : cldfrac, microscheme
  use mod_bdycod, only : bdyval, is_present_qc, is_present_qi, morelax, &
    mospectral_nudge, motopnudge, is_present_w, morelax_dens
  use mod_slice, only : mkslice
  use mod_sun, only : zenitm
  use mod_zita, only : gzita

  implicit none

  private

  ! generalized vertical velocity
  real(rkx), pointer, contiguous, dimension(:,:,:) :: s => null( )
  ! nonhydrostatic term in pressure gradient force
  ! tridiagonal inversion
  real(rkx), pointer, contiguous, dimension(:,:,:) :: wwkw => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: tkex => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: wz => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: tetavf => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: mxt2 => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: rmu => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: rmv => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: iden => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: p0 => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: wfw => null( )
  ! number of vertical advection sub-steps of each column
  integer(ik4), pointer, contiguous, dimension(:,:) :: nvsub => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: zpby => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: zpbw => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: zdiv2 => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: mxt => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: myt => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: myu => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: mxu => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: rmyu => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: mxv => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: myv => null( )
  real(rkx), pointer, contiguous, dimension(:,:) :: rmxv => null( )

  real(rkx), pointer, contiguous, dimension(:,:,:) :: ten0 => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: qen0 => null( )
  ! Spectral nudging temperature increment per second, held between calls
  real(rkx), pointer, contiguous, dimension(:,:,:) :: tnudge => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:,:) :: chiten0 => null( )

  real(rkx), dimension(:), pointer, contiguous :: gzitak => null( )
  real(rkx), dimension(:), pointer, contiguous :: gzitakh => null( )
  real(rkx), dimension(:), pointer, contiguous :: xkdamp => null( )
  real(rkx), dimension(:), pointer, contiguous :: xknu => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: laplacian => null( )
  real(rkx), dimension(:,:), pointer, contiguous :: xlat => null( )
  real(rkx), dimension(:,:), pointer, contiguous :: xlon => null( )
  real(rkx), dimension(:,:), pointer, contiguous :: coru => null( )
  real(rkx), dimension(:,:), pointer, contiguous :: corv => null( )
  real(rkx), dimension(:,:), pointer, contiguous :: hx => null( )
  real(rkx), dimension(:,:), pointer, contiguous :: hy => null( )
  real(rkx), dimension(:), pointer, contiguous :: rlat => null( )
  real(rkx), dimension(:,:), pointer, contiguous :: ps => null( )
  real(rkx), dimension(:,:), pointer, contiguous :: ts => null( )
  real(rkx), dimension(:,:), pointer, contiguous :: t2m => null( )
  real(rkx), dimension(:,:), pointer, contiguous :: ht => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: fmz => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: rfmzu => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: rfmzv => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: fmzf => null( )
  ! Metric of the vertical derivatives between full levels in the w
  ! equation: dzita over the full level distance
  real(rkx), dimension(:,:,:), pointer, contiguous :: fmzd => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: pai => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: tetav => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: tvirt => null( )
  ! Total density p/(R Tv): continuity in flux form in the sound waves,
  ! the Exner function follows from the equation of state
  real(rkx), dimension(:,:,:), pointer, contiguous :: dens => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: densf => null( )
  logical :: dens_ready = .false.
  ! Temperature and humidity (or their tendencies) before the dynamics and
  ! the PBL, to accumulate the cumulus forcing (lcuforcing)
  real(rkx), dimension(:,:,:), pointer, contiguous :: cuft0 => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: cufq0 => null( )
  !
  ! Mass budget of the internal points (debug_level > 0), kg summed over
  ! the day: changes by the sound waves, the advection, the lateral
  ! boundary relaxation and nudging, the physics, and the mass entering
  ! through the outer faces in the sound waves
  !
  real(rk8) :: mb_snd = 0.0_rk8
  real(rk8) :: mb_adv = 0.0_rk8
  real(rk8) :: mb_bdy = 0.0_rk8
  real(rk8) :: mb_phy = 0.0_rk8
  real(rk8) :: mb_flx = 0.0_rk8
  real(rk8) :: mb_area = 0.0_rk8
  real(rk8) :: mb_mass = 0.0_rk8
  real(rkx), dimension(:,:,:), pointer, contiguous :: z => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: u => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: v => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: w => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: ux => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: vx => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: wx => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: ud => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: vd => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: p => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: t => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: rho => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: qv => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: qc => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: qi => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: qr => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: qs => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: qsat => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: tke => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: cfp => null( )
  real(rkx), dimension(:,:,:,:), pointer, contiguous :: qx => null( )
  real(rkx), dimension(:,:,:,:), pointer, contiguous :: trac => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: uten => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: vten => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: tten => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: qvten => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: tketen => null( )
  real(rkx), dimension(:,:,:), pointer, contiguous :: cfpten => null( )
  real(rkx), dimension(:,:,:,:), pointer, contiguous :: chiten => null( )
  real(rkx), dimension(:,:,:,:), pointer, contiguous :: qxten => null( )

  public :: allocate_moloch, init_moloch, moloch

  logical, parameter :: do_bdy          = .true.
  ! Largest number of vertical advection sub-steps of a column
  integer(ik4), parameter :: maxvsub = 20
  logical, parameter :: do_phys         = .true.
  logical, parameter :: do_convection   = .true.
  logical, parameter :: do_microphysics = .true.
  logical, parameter :: do_radiation    = .true.
  logical, parameter :: do_surface      = .true.
  logical, parameter :: do_pbl          = .true.

  logical :: moloch_realcase = (.not. moloch_do_test_1) .and. &
                               (.not. moloch_do_test_2)
  logical :: lrotllr

  logical :: do_apply_bdy = .true.
  logical :: do_divdamp   = .true.
  logical :: do_divfilter = .true.

  ! Base damping coefficients
  ! Physics heating rates are Q/cp, applied at constant volume
  real(rkx), parameter :: cpovcv = cpd/cvd
  real(rkx), parameter :: numax = 0.125_rkx
  real(rkx), parameter :: ddamp = 0.850_rkx

#ifdef SINGLE_PRECISION_REAL
  real(rk4), parameter :: minden = 1.0e-15_rkx
  real(rk4), parameter :: minnum = minden
#else
  real(rk8), parameter :: minden = 1.0e-30_rkx
  real(rk8), parameter :: minnum = minden
#endif

  real(rkx) :: rdzita
  integer(ik4) :: jmin, jmax, imin, imax

  real(rkx) :: dtsound, dtstepa

  contains

#include <saturation.inc>

  subroutine allocate_moloch
    implicit none
    integer(ik4) :: i, j, k
    lrotllr = (iproj == 'ROTLLR')
    call getmem(gzitak,1,kzp1,'moloch:gzitak')
    call getmem(gzitakh,1,kz,'moloch:gzitakh')
    call getmem(fmzd,jce1,jce2,ice1,ice2,1,kzp1,'moloch:fmzd')
    call getmem(laplacian,jci1,jci2,ici1,ici2,1,kz,'moloch:laplacian')
    call getmem(wwkw,jce1,jce2,ice1,ice2,2,kzp1,'moloch:wwkw')
    call getmem(densf,jci1,jci2,ici1,ici2,1,kzp1,'moloch:densf')
    if ( lcuforcing ) then
      call getmem(cuft0,jci1,jci2,ici1,ici2,1,kz,'moloch:cuft0')
      call getmem(cufq0,jci1,jci2,ici1,ici2,1,kz,'moloch:cufq0')
    end if
    call getmem(tetavf,jce1,jce2,ice1,ice2,2,kz,'moloch:tetavf')
    call getmem(s,jce1,jce2,ice1,ice2,1,kzp1,'moloch:s')
    call getmem(zdiv2,jce1ga,jce2ga,ice1ga,ice2ga,1,kz,'moloch:zdiv2')
    call getmem(wz,jce1gb,jce2gb,ice1gb,ice2gb,1,kz,'moloch:wz')
    call getmem(p0,jce1gb,jce2gb,ice1gb,ice2gb,1,kz,'moloch:p0')
    call getmem(wfw,jce1,jce2,ice1,ice2,1,kzp1,'moloch:wfw')
    call getmem(nvsub,jce1,jce2,ice1,ice2,'moloch:nvsub')
    call getmem(wx,jce1ga,jce2ga,ice1ga,ice2ga,1,kz,'moloch:wx')
    call getmem(zpby,jce1,jce2,ici1,ice2ga,1,kz,'moloch:zpby')
    call getmem(zpbw,jci1,jce2ga,ice1,ice2,1,kz,'moloch:zpbw')
    if ( lrotllr ) then
      call getmem(iden,jde1ga,jde2ga,ide1ga,ide2ga,'moloch:iden')
    end if
    call getmem(rmu,jde1ga,jde2ga,ide1ga,ide2ga,'moloch:rmu')
    call getmem(rmv,jde1ga,jde2ga,ide1ga,ide2ga,'moloch:rmv')
    call getmem(mxt2,jde1ga,jde2ga,ide1ga,ide2ga,'moloch:mxt2')
    call getmem(coru,jde1,jde2,ice1,ice2,'moloch:coru')
    call getmem(corv,jce1,jce2,ide1,ide2,'moloch:corv')
    if ( ibltyp == 2 ) then
      call getmem(tkex,jce1,jce2,ice1,ice2,1,kz,'moloch:tkex')
    end if
    if ( idiag > 0 ) then
      call getmem(ten0,jci1,jci2,ici1,ici2,1,kz,'moloch:ten0')
      call getmem(qen0,jci1,jci2,ici1,ici2,1,kz,'moloch:qen0')
      if ( mo_spectral_nudge ) then
        call getmem(tnudge,jci1,jci2,ici1,ici2,1,kz,'moloch:tnudge')
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          tnudge(j,i,k) = d_zero
        end do
      end if
    end if
    if ( ichem == 1 ) then
      if ( ichdiag > 0 ) then
        call getmem(chiten0,jci1,jci2,ici1,ici2,1,kz,1,ntr,'moloch:chiten0')
      end if
    end if
    call getmem(ud,jde1ga,jde2ga,ice1ga,ice2ga,1,kz,'moloch:ud')
    call getmem(vd,jce1ga,jce2ga,ide1ga,ide2ga,1,kz,'moloch:vd')
    call getmem(xkdamp,1,kz,'moloch:xkdamp')
    call getmem(xknu,1,kz,'moloch:xknu')
  end subroutine allocate_moloch

  subroutine init_moloch
    implicit none
    integer(ik4) :: i, j, k
    call assignpnt(mddom%rlat,rlat)
    call assignpnt(mddom%hx,hx)
    call assignpnt(mddom%hy,hy)
    call assignpnt(mddom%xlat,xlat)
    call assignpnt(mddom%xlon,xlon)
    call assignpnt(mddom%ht,ht)
    call assignpnt(sfs%psa,ps)
    call assignpnt(sfs%tg,ts)
    call assignpnt(sfs%t2m,t2m)
    call assignpnt(mo_atm%fmz,fmz)
    call assignpnt(mo_atm%rfmzu,rfmzu)
    call assignpnt(mo_atm%rfmzv,rfmzv)
    call assignpnt(mo_atm%fmzf,fmzf)
    call assignpnt(mo_atm%pai,pai)
    call assignpnt(mo_atm%dens,dens)
    ! On restart the prognostic density comes from the save file
    dens_ready = ifrest
    call assignpnt(mo_atm%tetav,tetav)
    call assignpnt(mo_atm%u,u)
    call assignpnt(mo_atm%ux,ux)
    call assignpnt(mo_atm%v,v)
    call assignpnt(mo_atm%vx,vx)
    call assignpnt(mo_atm%w,w)
    call assignpnt(mo_atm%tvirt,tvirt)
    call assignpnt(mo_atm%zeta,z)
    call assignpnt(mo_atm%p,p)
    call assignpnt(mo_atm%t,t)
    call assignpnt(mo_atm%rho,rho)
    call assignpnt(mo_atm%qx,qx)
    call assignpnt(mo_atm%qs,qsat)
    call assignpnt(mo_atm%uten,uten)
    call assignpnt(mo_atm%vten,vten)
    call assignpnt(mo_atm%tten,tten)
    call assignpnt(mo_atm%qxten,qxten)
    call assignpnt(mo_atm%qx,qv,iqv)
    call assignpnt(mo_atm%qxten,qvten,iqv)
    if ( ipptls > 0 ) then
      call assignpnt(mo_atm%qx,qc,iqc)
      call assignpnt(mo_atm%qx,qi,iqi)
      call assignpnt(mo_atm%qx,qr,iqr)
      call assignpnt(mo_atm%qx,qs,iqs)
    end if
    if ( ibltyp == 2 ) then
      call assignpnt(mo_atm%tke,tke)
      call assignpnt(mo_atm%tketen,tketen)
    end if
    if ( icldfrac == 8 ) then
      call assignpnt(mo_atm%cfp,cfp)
      call assignpnt(mo_atm%cfpten,cfpten)
    end if
    if ( ichem == 1 ) then
      call assignpnt(mo_atm%trac,trac)
      call assignpnt(mo_atm%chiten,chiten)
    end if
#ifdef RCEMIP
    coru = 0.0_rkx
    corv = 0.0_rkx
#else
    coru = eomeg2*sin(mddom%ulat(jde1:jde2,ice1:ice2)*degrad)
    corv = eomeg2*sin(mddom%vlat(jce1:jce2,ide1:ide2)*degrad)
#endif
    gzitak = gzita(zita,mo_ztop,mo_a0)
    gzitakh = gzita(zitah,mo_ztop,mo_a0)
    rdzita = 1.0_rkx / mo_dzita
    ! Between full levels the vertical derivatives use the full level
    ! distance, not dzita/fmzf at the interface: the two differ where the
    ! layers are stretched (up to 10% near the uncapped top, up to about
    ! 1% over high orography with few capped levels). This is consistent
    ! with the hydrostatic pai of the ICBC and of the boundary conditions.
    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
      if ( k == 1 .or. k == kzp1 ) then
        fmzd(j,i,k) = fmzf(j,i,k)
      else
        fmzd(j,i,k) = mo_dzita / &
              (mo_atm%zeta(j,i,k-1) - mo_atm%zeta(j,i,k))
      end if
    end do
    do concurrent ( j = jce1:jce2, i = ice1:ice2 )
      w(j,i,1) = d_zero
    end do
    do concurrent ( j = jde1:jde2, i = ide1:ide2 )
      rmu(j,i) = d_one/mddom%msfu(j,i)
      rmv(j,i) = d_one/mddom%msfv(j,i)
    end do
    call exchange_lrbt(rmu,1,jde1,jde2,ide1,ide2)
    call exchange_lrbt(rmv,1,jde1,jde2,ide1,ide2)
    if ( lrotllr ) then
      iden(:,:) = 1.0_rkx
      call assignpnt(mddom%msfx,mxt)
      call assignpnt(iden,myt)
      call assignpnt(mddom%msfu,mxu)
      call assignpnt(iden,myu)
      call assignpnt(mddom%msfv,mxv)
      call assignpnt(iden,myv)
      call assignpnt(rmv,rmxv)
      call assignpnt(iden,rmyu)
    else
      call assignpnt(mddom%msfx,mxt)
      call assignpnt(mddom%msfx,myt)
      call assignpnt(mddom%msfu,mxu)
      call assignpnt(mddom%msfu,myu)
      call assignpnt(mddom%msfv,mxv)
      call assignpnt(mddom%msfv,myv)
      call assignpnt(rmv,rmxv)
      call assignpnt(rmu,rmyu)
    end if
    do concurrent ( j = jde1:jde2, i = ide1:ide2 )
      mxt2(j,i) = mxt(j,i) * myt(j,i)
    end do
    call exchange_lrbt(mxt2,1,jde1,jde2,ide1,ide2)
    jmin = jcross1
    jmax = jcross2
    imin = icross1
    imax = icross2
    if ( ma%bandflag ) then
      jmin = jcross1 - 2
      jmax = jcross2 + 2
    end if
    if ( ma%crmflag ) then
      jmin = jcross1 - 2
      jmax = jcross2 + 2
      imin = icross1 - 2
      imax = icross2 + 2
    end if
    do concurrent ( k = 1:kz )
      xkdamp(k) = numax * ddamp * &
        (1.0_rkx/(k+1.0_rkx) - 1.0_rkx/(kz+2.0_rkx))
      xknu(k) = min(4.0_rkx/ds,numax)  * (0.55_rkx + 0.45_rkx * &
        (real(kz-k+1,rkx)-1.0_rkx)/(real(kz,rkx)-1.0_rkx))
    end do
    do_divdamp = mo_divdamp
    do_divfilter = mo_divfilter
    do_apply_bdy = ( do_bdy .and. moloch_realcase .and. irceideal == 0 )
    dtstepa = dtsec / real(mo_nadv,rkx)
    dtsound = dtstepa / real(mo_nsound,rkx)
  end subroutine init_moloch
  !
  ! Moloch integration engine
  !
  subroutine moloch
    !@acc use nvtx
    implicit none
    real(rkx) :: maxps, minps, pmax, pmin
    real(rk8) :: mbm
    integer(ik4) :: i, j, k, n
    integer(ik4) :: iconvec
#ifdef DEBUG
    character(len=dbgslen) :: subroutine_name = 'moloch'
    integer(ik4), save :: idindx = 0
    call time_begin(subroutine_name,idindx)
#endif
    !@acc call nvtxStartRange("moloch")

    iconvec = 0

    if ( .not. dens_ready ) then
      ! Density of the initial state
      call temp_to_tvirt( )
      do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
        dens(j,i,k) = p00*pai(j,i,k)**cpovr/(rgas*tvirt(j,i,k))
      end do
      dens_ready = .true.
    end if

    call reset_tendencies

    !
    ! Dynamical core - update status variables to new timestep
    ! Status variables : tetav, pai, ud, vd, qx
    ! Update variables : t, ux, vx
    !
    call dynamical_core(dtstepa,dtsound)

    !
    ! Compute lateral boundary condition relaxation
    ! Status variables : t, pai, ud, vd, qx
    ! Update variables : t, pai, tvirt, tetav, ux, vx, qx
    !
    if ( do_apply_bdy ) then
      if ( debug_level > 0 ) mbm = moloch_mass( )
      call boundary
      if ( debug_level > 0 ) mb_bdy = mb_bdy + (moloch_mass( ) - mbm)
    end if

    !
    ! Update variables : p, rho, qs, ps
    !
#ifdef STDPAR_FIXED
    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
#else
    !$acc parallel loop collapse(3) gang vector
    do k = 1, kz
    do i = ice1, ice2
    do j = jce1, jce2
#endif
      p(j,i,k) = (pai(j,i,k)**cpovr) * p00
      rho(j,i,k) = p(j,i,k)/(rgas*t(j,i,k))
      qsat(j,i,k) = pfwsat(t(j,i,k),p(j,i,k))
#ifndef STDPAR_FIXED
    end do
    end do
#endif
    end do

    call extrapolate_surface_pressure( )

    !@acc call nvtxStartRange("mkslice")
    call mkslice
    !@acc call nvtxEndRange
    !
    ! PHYSICS
    !
    if ( do_phys .and. moloch_realcase ) then
      call physical_parametrizations
    else
      if ( debug_level > 1 ) then
        if ( myid == italk ) then
          write(stdout,*) 'WARNING: Physical package disabled!!!'
        end if
      end if
    end if
    !
    ! Update status adding extra terms
    ! Status variables : t, p, ux, vx, qx
    ! Recomputes       : pai, tetav, ud, vd, qx, qs
    !
    if ( debug_level > 0 ) mbm = moloch_mass( )
    call status_update(dtsec)
    if ( debug_level > 0 ) mb_phy = mb_phy + (moloch_mass( ) - mbm)

    !
    ! ===========================
    ! Diagnostic and end timestep
    ! ===========================
    !
    ! Mass check
    !
    if ( debug_level > 0 ) call moloch_massck
    !
#ifdef DEBUG
    do k = 1, kz
      do i = ice1, ice2
        do j = jce1, jce2
          if ( (t(j,i,k) > 350.0_rkx) .or. t(j,i,k) < 170.0_rkx ) then
            write(100+myid,*) 'On : ', myid
            write(100+myid,*) 'At : ', i,j,k
            write(100+myid,*) 'k pai u v w qv qc t tetav'
            do n = 1, kz
              write(100+myid,*) n, pai(j,i,n), u(j,i,n), v(j,i,n), &
                        w(j,i,n), qv(j,i,n), qc(j,i,n), &
                        t(j,i,n), tetav(j,i,n)
            end do
            flush(100+myid)
            call fatal(__FILE__,__LINE__, 'error')
          end if
        end do
      end do
    end do
#endif
    if ( syncro_rep%act( ) .and. rcmtimer%integrating( ) ) then
      maxps = maxval(ps(jci1:jci2,ici1:ici2))
      minps = minval(ps(jci1:jci2,ici1:ici2))
      call maxall(maxps,pmax)
      call minall(minps,pmin)
      call sumall(total_precip_points,iconvec)
      if ( is_nan(pmax) .or. is_nan(pmin) .or. &
           is_inf(pmax) .or. is_inf(pmin) ) then
        write (stderr,*) 'WHUUUUBBBASAAAGASDDWD!!!!!!!!!!!!!!!!'
        write (stderr,*) 'No more atmosphere here....'
        write (stderr,*) 'CFL violation detected, so model STOP'
        write (stderr,*) '#####################################'
        write (stderr,*) '#            DECREASE DT !!!!       #'
        write (stderr,*) '#####################################'
        call fatal(__FILE__,__LINE__,'CFL VIOLATION')
      end if
      if ( myid == 0 ) then
        write(stdout,*) '$$$ ', rcmtimer%str( )
        write(stdout,'(a,2f8.2)') &
            ' $$$ max, min of ps (mb) = ', pmax*d_r100, pmin*d_r100
        if ( any(icup > 0) ) then
          write(stdout,'(a,i7)') &
            ' $$$ no. of points with active convection = ', iconvec
        end if
      end if
    end if
    !
    ! Next timestep ready : increment elapsed forecast time
    !
    call rcmtimer%advance( )
    if ( islab_ocean == 1 ) xslabtime = xslabtime + dtsec
    !
    ! calculate new solar zenith angle
    !
    call zenitm(xlat,xlon,coszrs)
    !@acc call nvtxEndRange
#ifdef DEBUG
    call time_end(subroutine_name,idindx)
#endif
  end subroutine moloch

  subroutine boundary
    !@acc use nvtx
    implicit none
    integer(ik4) :: i, j, k, n
    ! Newtonian factor
    integer(ik4), save :: ispnudge = 0
    !@acc call nvtxStartRange("boundary")

    if ( idiag > 0 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        ten0(j,i,k) = t(j,i,k)
        qen0(j,i,k) = qv(j,i,k)
      end do
    end if
    if ( ichem == 1 .and. ichdiag > 0 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:ntr )
        chiten0(j,i,k,n) = trac(j,i,k,n)
      end do
    end if

    ! Update external boundary point

    call bdyval

    if ( mo_top_nudge ) then
      call motopnudge(t,u,v,w,0.0_rkx,dtsec)
    end if

    ! Davies boundary condition on internal point

    call morelax(jdi1,jdi2,ici1,ici2,ba_ud,u,dub)
    call morelax(jci1,jci2,idi1,idi2,ba_vd,v,dvb)
    call morelax(jci1,jci2,ici1,ici2,ba_cr,t,xtb)
    ! Density, not the Exner function: the mass convergence of the relaxed
    ! winds acts on the pressure, which drives the vertical wind.
    call morelax_dens(jci1,jci2,ici1,ici2,ba_cr,dens)
    call morelax(jci1,jci2,ici1,ici2,ba_cr,qv,xqb)
    if ( is_present_w( ) ) then
      ! towards the hydrostatic w of the driving fields
      call morelax(jci1,jci2,ici1,ici2,ba_cr,w,xwwb)
    else
      call morelax(jci1,jci2,ici1,ici2,ba_cr,w,0.0_rkx)
    end if
    if ( ipptls > 0 ) then
      if ( is_present_qc( ) ) then
        call morelax(jci1,jci2,ici1,ici2,ba_cr,qc,xlb)
      end if
      if ( is_present_qi( ) ) then
        call morelax(jci1,jci2,ici1,ici2,ba_cr,qi,xib)
      end if
    end if
    ! Prognostic cloud fraction: no cloud in the driving fields
    if ( icldfrac == 8 ) then
      call morelax(jci1,jci2,ici1,ici2,ba_cr,cfp,0.0_rkx)
    end if

    if ( ichem == 1 ) then
      call morelax_chiten(trac)
    end if

    if ( idiag > 0 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        tdiag%bdy(j,i,k) = (t(j,i,k) - ten0(j,i,k)) * rdt
        qdiag%bdy(j,i,k) = (qv(j,i,k) - qen0(j,i,k)) * rdt
        ten0(j,i,k) = t(j,i,k)
      end do
    end if

    if ( mo_spectral_nudge ) then
      ispnudge = ispnudge + 1
      if ( ispnudge >= int(dtrad/dtsec,ik4) ) then
        ispnudge = 0
        call mospectral_nudge(jce1,jce2,ice1,ice2,jci1,jci2,ici1,ici2,t,xtb)
        call mospectral_nudge(jde1,jde2,ice1,ice2,jdi1,jdi2,ici1,ici2,u,dub)
        call mospectral_nudge(jce1,jce2,ide1,ide2,jci1,jci2,idi1,idi2,v,dvb)
        !
        ! The nudging acts once every dtrad: the diagnostic spreads the
        ! increment over the interval, so that any output step sees the
        ! mean nudging tendency.
        !
        if ( idiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            tnudge(j,i,k) = (t(j,i,k) - ten0(j,i,k)) / dtrad
          end do
        end if
      end if
      if ( idiag > 0 ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          tdiag%bdy(j,i,k) = tdiag%bdy(j,i,k) + tnudge(j,i,k)
        end do
      end if
    end if
    if ( ichem == 1 .and. ichdiag > 0 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:ntr )
        cbdydiag(j,i,k,n) = (trac(j,i,k,n) - chiten0(j,i,k,n)) * rdt
      end do
    end if

    call uvstagtouvx(u,v,ux,vx)

    call temp_to_tvirt( )

    ! Boundary ring: density of the driving state. Elsewhere the Exner
    ! function from the equation of state: the relaxation zone has the
    ! relaxed density, the nudging acts at constant density (volume).
    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
      if ( (ma%has_bdyleft   .and. j == jce1) .or. &
           (ma%has_bdyright  .and. j == jce2) .or. &
           (ma%has_bdybottom .and. i == ice1) .or. &
           (ma%has_bdytop    .and. i == ice2) ) then
        dens(j,i,k) = p00*pai(j,i,k)**cpovr/(rgas*tvirt(j,i,k))
      else
        pai(j,i,k) = (rgas*dens(j,i,k)*tvirt(j,i,k)/p00)**rovcp
      end if
      tetav(j,i,k) = tvirt(j,i,k)/pai(j,i,k)
    end do

    !@acc call nvtxEndRange
  end subroutine boundary

  subroutine sound(dts)
    !@acc use nvtx
    implicit none
    real(rkx), intent(in) :: dts
    integer(ik4) :: i, j, k, nsound
    real(rkx) :: dtrdx, dtrdy, dtrdz, zcs2
    real(rkx) :: zum, zup, zvm, zvp, zuh, zvh
    real(rkx) :: zrom1w, zwexpl, zu, zd, zrapp, zca, zcb, zb
    real(rkx) :: zcx, zcy, zfz
    real(rkx) :: zrom1u, zcor1u, zrom1v, zcor1v

    !@acc call nvtxStartRange("sound")
    dtrdx = dts*rdx
    dtrdy = dts*rdx  ! DY == DX for RegCM grid
    dtrdz = dts*rdzita
    zcs2 = dtrdz**2*rdrcv

    call exchange_lrbt(tetav,1,jce1,jce2,ice1,ice2,1,kz)
    call exchange_lrbt(dens,1,jce1,jce2,ice1,ice2,1,kz)

    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 2:kz )
      tetavf(j,i,k) = 0.5_rkx * (tetav(j,i,k-1)+tetav(j,i,k))
    end do

    do nsound = 1, mo_nsound

      ! Full exchange (with corners): the Coriolis terms average the
      ! other wind component over the four surrounding points.
      call exchange(u,1,jde1,jde2,ice1,ice2,1,kz)
      call exchange(v,1,jce1,jce2,ide1,ide2,1,kz)

      do concurrent ( j = jde1ga:jde2ga, i = ice1ga:ice2ga, k = 1:kz )
        ud(j,i,k) = u(j,i,k)
      end do
      do concurrent ( j = jce1ga:jce2ga, i = ide1ga:ide2ga, k = 1:kz )
        vd(j,i,k) = v(j,i,k)
      end do

      ! partial definition of the generalized vertical velocity

      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        zuh = u(j,i,kz) * hx(j,i) + u(j+1,i,kz) * hx(j+1,i)
        zvh = v(j,i,kz) * hy(j,i) + v(j,i+1,kz) * hy(j,i+1)
        s(j,i,kzp1) = -0.5_rkx * (zuh+zvh)
        w(j,i,kzp1) = -s(j,i,kzp1)
      end do

      ! Equation 10, generalized vertical velocity

      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 2:kz )
        zuh = (u(j,i,k)   + u(j,i,k-1))   * hx(j,i) +    &
              (u(j+1,i,k) + u(j+1,i,k-1)) * hx(j+1,i)
        zvh = (v(j,i,k)   + v(j,i,k-1))   * hy(j,i) +    &
              (v(j,i+1,k) + v(j,i+1,k-1)) * hy(j,i+1)
        s(j,i,k) = -0.25_rkx * (zuh+zvh) * gzitak(k)
      end do

      ! Part of the mass divergence (except w contribution), divided by
      ! the density, put in zdiv2 (Equation 16 in flux form)

      do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
        ! face densities; the outer faces of the boundary ring take
        ! the density of the ring
        zum = dtrdx * u(j,i,k)   * rfmzu(j,i,k)   * rmyu(j,i) * &
              d_half * (dens(max(j-1,jce1ga),i,k) + dens(j,i,k))
        zup = dtrdx * u(j+1,i,k) * rfmzu(j+1,i,k) * rmyu(j+1,i) * &
              d_half * (dens(j,i,k) + dens(min(j+1,jce2ga),i,k))
        zvm = dtrdy * v(j,i,k)   * rfmzv(j,i,k)   * rmxv(j,i) * &
              d_half * (dens(j,max(i-1,ice1ga),k) + dens(j,i,k))
        zvp = dtrdy * v(j,i+1,k) * rfmzv(j,i+1,k) * rmxv(j,i+1) * &
              d_half * (dens(j,i,k) + dens(j,min(i+1,ice2ga),k))
        zdiv2(j,i,k) = fmz(j,i,k) * mxt2(j,i) * &
              ((zup-zum) + (zvp-zvm)) / dens(j,i,k)
      end do

      if ( debug_level > 0 ) call moloch_bdyflux(dts)

      if ( do_divdamp ) then
        call divergence_damping(dts)
      end if
      if ( do_divfilter ) then
        call divergence_diffusion
      end if

      ! density at the interfaces (zero mass flux at top and bottom)
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kzp1 )
        if ( k == 1 ) then
          densf(j,i,k) = dens(j,i,1)
        else if ( k == kzp1 ) then
          densf(j,i,k) = dens(j,i,kz)
        else
          densf(j,i,k) = d_half * (dens(j,i,k-1) + dens(j,i,k))
        end if
      end do

      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        zdiv2(j,i,k) = zdiv2(j,i,k) + dtrdz * fmz(j,i,k) * &
          (densf(j,i,k)*s(j,i,k) - densf(j,i,k+1)*s(j,i,k+1)) / dens(j,i,k)
      end do

      ! new w (implicit scheme) from Equation 19

      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        do k = kz, 2, -1
          ! explicit w:
          !    it must be consistent with the initialization of pai
          tetavf(j,i,k) = tetavf(j,i,k) - w(j,i,k)*fmzd(j,i,k) * &
               dtrdz * (tetav(j,i,k-1) - tetav(j,i,k))
          zrom1w = cpd * tetavf(j,i,k) * fmzd(j,i,k)
          zwexpl = w(j,i,k) - zrom1w * dtrdz * &
                   (pai(j,i,k-1) - pai(j,i,k)) - egrav*dts
          zwexpl = zwexpl + rdrcv * zrom1w * dtrdz * &
                   (pai(j,i,k-1) * zdiv2(j,i,k-1) - &
                    pai(j,i,k)   * zdiv2(j,i,k))
          ! computation of the tridiagonal matrix coefficients for the
          ! mass flux densf*w at the interfaces:
          ! -zu*w(k-1) + zb*w(k) - zd*w(k+1) = zwexpl
          zca = zcs2 * fmz(j,i,k-1) * zrom1w * pai(j,i,k-1)/dens(j,i,k-1)
          zcb = zcs2 * fmz(j,i,k)   * zrom1w * pai(j,i,k)/dens(j,i,k)
          zu = zca * densf(j,i,k-1) + ffilt(k)
          zd = zcb * densf(j,i,k+1) + ffilt(k)
          zb = d_one + (zca + zcb) * densf(j,i,k) + d_two * ffilt(k)
          ! 1st loop for the tridiagonal inversion
          zrapp = d_one / (zb - zd*wwkw(j,i,k+1))
          w(j,i,k) = zrapp * (zwexpl + zd * w(j,i,k+1))
          wwkw(j,i,k) = zrapp * zu
        end do
      end do

      ! 2nd loop for the tridiagonal inversion

      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        do k = 2, kz
          w(j,i,k) = w(j,i,k) + wwkw(j,i,k)*w(j,i,k-1)
        end do
      end do

      ! new density (continuity in flux form) and Exner function from the
      ! equation of state at constant virtual potential temperature

      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        dens(j,i,k) = dens(j,i,k) * (d_one - zdiv2(j,i,k)) - &
          dtrdz * fmz(j,i,k) * &
          (densf(j,i,k)*w(j,i,k) - densf(j,i,k+1)*w(j,i,k+1))
        pai(j,i,k) = (rgas*dens(j,i,k)*tetav(j,i,k)/p00)**rdrcv
      end do

      call exchange_lrbt(dens,1,jce1,jce2,ice1,ice2,1,kz)
      call exchange_lrbt(pai,1,jce1,jce2,ice1,ice2,1,kz)

      ! horizontal momentum equations

      do concurrent ( j = jdi1:jdi2, i = ici1:ici2, k = 1:kz )
        zcx = dtrdx * mxu(j,i)
        zfz = egrav * dts
        zrom1u = 0.5_rkx * cpd * (tetav(j-1,i,k) + tetav(j,i,k))
        ! v averaged to the u point (C grid)
        zcor1u = coru(j,i) * dts * 0.25_rkx * &
                 (vd(j-1,i,k) + vd(j,i,k) + vd(j-1,i+1,k) + vd(j,i+1,k))
        ! Equation 17
        u(j,i,k) = u(j,i,k) + zcor1u - &
                   zfz * hx(j,i) * gzitakh(k) - &
                   zcx * zrom1u * (pai(j,i,k) - pai(j-1,i,k))
      end do
      do concurrent ( j = jci1:jci2, i = idi1:idi2, k = 1:kz )
        zcy = dtrdy * myv(j,i)
        zfz = egrav * dts
        zrom1v = 0.5_rkx * cpd * (tetav(j,i-1,k) + tetav(j,i,k))
        ! u averaged to the v point (C grid)
        zcor1v = corv(j,i) * dts * 0.25_rkx * &
                 (ud(j,i-1,k) + ud(j+1,i-1,k) + ud(j,i,k) + ud(j+1,i,k))
        ! Equation 18
        v(j,i,k) = v(j,i,k) - zcor1v - &
                   zfz * hy(j,i) * gzitakh(k) - &
                   zcy * zrom1v * (pai(j,i,k) - pai(j,i-1,k))
      end do

    end do ! sound loop

    ! complete computation of generalized vertical velocity
    ! Complete Equation 10

    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 2:kz )
      s(j,i,k) = (w(j,i,k) + s(j,i,k)) * fmzf(j,i,k)
    end do
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      s(j,i,1) = 0.0_rkx
      s(j,i,kzp1) = 0.0_rkx
    end do
    !@acc call nvtxEndRange
  end subroutine sound

  subroutine divergence_diffusion
    implicit none
    integer(ik4) :: j, i, k

    ! The diffusion acts on the mass change of the internal cells, with
    ! zero gradient at the boundary ring: the mass is conserved
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      p0(j,i,k) = zdiv2(j,i,k) * dens(j,i,k) / (fmz(j,i,k) * mxt2(j,i))
    end do
    call exchange_lrbt(p0,1,jce1,jce2,ice1,ice2,1,kz)
    if ( ma%has_bdyleft ) then
      do concurrent ( i = ici1:ici2, k = 1:kz )
        p0(jci1-1,i,k) = p0(jci1,i,k)
      end do
    end if
    if ( ma%has_bdyright ) then
      do concurrent ( i = ici1:ici2, k = 1:kz )
        p0(jci2+1,i,k) = p0(jci2,i,k)
      end do
    end if
    if ( ma%has_bdybottom ) then
      do concurrent ( j = jci1:jci2, k = 1:kz )
        p0(j,ici1-1,k) = p0(j,ici1,k)
      end do
    end if
    if ( ma%has_bdytop ) then
      do concurrent ( j = jci1:jci2, k = 1:kz )
        p0(j,ici2+1,k) = p0(j,ici2,k)
      end do
    end if
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      laplacian(j,i,k) = (p0(j-1,i,k)+p0(j+1,i,k) + &
           p0(j,i-1,k)+p0(j,i+1,k) - 4.0_rkx*p0(j,i,k))
    end do
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      zdiv2(j,i,k) = zdiv2(j,i,k) + xknu(k) * laplacian(j,i,k) * &
        fmz(j,i,k) * mxt2(j,i) / dens(j,i,k)
    end do
  end subroutine divergence_diffusion

  subroutine divergence_damping(dts)
    implicit none
    real(rkx), intent(in) :: dts
    integer(ik4) :: i, j, k
    real(rkx) :: xdam, dxrdt

    dxrdt = dx/dts
    call exchange_lrbt(zdiv2,1,jce1,jce2,ice1,ice2,1,kz)
    do concurrent ( j = jdi1:jdi2, i = ici1:ici2, k = 1:kz )
      xdam = dxrdt * xkdamp(k) * mxu(j,i)
      u(j,i,k) = u(j,i,k) + xdam * (zdiv2(j,i,k)-zdiv2(j-1,i,k))
    end do
    do concurrent ( j = jci1:jci2, i = idi1:idi2, k = 1:kz )
      xdam = dxrdt * xkdamp(k) * myv(j,i)
      v(j,i,k) = v(j,i,k) + xdam * (zdiv2(j,i,k)-zdiv2(j,i-1,k))
    end do
  end subroutine divergence_damping

  subroutine advection(dta)
    !@acc use nvtx
    implicit none
    real(rkx), intent(in) :: dta
    integer(ik4) :: i, j, k, n
    real(rkx), pointer, contiguous, dimension(:,:,:) :: ptr => null( )
    real(rkx) :: tanx, tany, uux, vvx

    !@acc call nvtxStartRange("advection")

    ! Compute U,V on cross points
    call uvstagtouvx(u,v,ux,vx)
    call zstagtoh(w,wx)

    ! Compute TKE if required on zita levels
    if ( ibltyp == 2 ) then
      call zstagtoh(tke,tkex)
    end if

    call wafone(tetav,dta)
    ! Exner function of the density and the advected virtual potential
    ! temperature (equation of state)
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      pai(j,i,k) = (rgas*dens(j,i,k)*tetav(j,i,k)/p00)**rdrcv
    end do
    call wafone(ux,dta)
    call wafone(vx,dta)
    call wafone(wx,dta)

    call wafone(qv,dta)
    if ( ipptls > 0 ) then
      do n = iqfrst, nqx
        call assignpnt(qx,ptr,n)
        call wafone(ptr,dta)
      end do
    end if
    if ( ibltyp == 2 ) then
      call wafone(tkex,dta)
    end if
    if ( icldfrac == 8 ) then
      call wafone(cfp,dta)
    end if
    if ( ichem == 1 ) then
      do n = 1, ntr
        call assignpnt(trac,ptr,n)
        call wafone(ptr,dta)
      end do
    end if

    !!! Curvature terms !!!

    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      tanx = (mxu(j+1,i)-mxu(j,i))*rdx
      tany = (myv(j,i+1)-myv(j,i))*rdx
      uux = ux(j,i,k)
      vvx = vx(j,i,k)
      ux(j,i,k) = ux(j,i,k) + (uux*vvx*tanx - vvx*vvx*tany) * dta
      vx(j,i,k) = vx(j,i,k) + (uux*vvx*tany - uux*uux*tanx) * dta
    end do

    ! Interpolate on staggered points
    call uvxtouvstag(ux,vx,u,v)
    call htozstag(wx,w)

    if ( ibltyp == 2 ) then
      ! Back to half-levels
      call htozstag(tkex,tke)
    end if
    !@acc call nvtxEndRange
  end subroutine advection

  subroutine wafone(pp,dta)
    implicit none
    real(rkx), dimension(:,:,:), pointer, contiguous, intent(inout) :: pp
    real(rkx), intent(in) :: dta
    integer(ik4) :: j, i, k
    real(rkx) :: dtrdx, dtrdy, dtrdz
    real(rkx), parameter :: wlow  = 0.0_rkx
    real(rkx), parameter :: whigh = 2.0_rkx
    real(rkx) :: zamu, is, r, b, zphi, zdv, znum, zden
    real(rkx) :: zrfmu, zrfmd
    real(rkx) :: zrfmn, zrfms
    real(rkx) :: zrfme, zrfmw
    integer(ik4) :: k1, k1p1
    integer(ik4) :: ih, ihm1
    integer(ik4) :: jh, jhm1
    integer(ik4) :: n, nvmax
    real(rkx) :: zdtz, zcmax

    dtrdx = dta*rdx
    dtrdy = dta*rdx ! DY == DX for RegCM grid
    dtrdz = dta*rdzita

    ! Vertical advection, in nvsub sub-steps in each column: one, or
    ! more where the vertical Courant number of the whole step is larger
    ! than one, so that it is at most one in each sub-step (at most
    ! maxvsub sub-steps).
    do concurrent ( j = jce1:jce2, i = ice1:ice2 )
      wfw(j,i,1) = d_zero
      wfw(j,i,kzp1) = d_zero
      zcmax = d_zero
      do k = 2, kz
        zcmax = max(zcmax, abs(s(j,i,k)) * dtrdz * &
          max(d_one,max(fmz(j,i,k-1),fmz(j,i,k))/fmzf(j,i,k)))
      end do
      zcmax = min(zcmax,real(maxvsub,rkx))
      nvsub(j,i) = max(1,ceiling(zcmax))
    end do
    nvmax = maxval(nvsub)

    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzm1 )
      zdtz = dtrdz / real(nvsub(j,i),rkx)
      zamu = s(j,i,k+1) * zdtz
      if ( zamu >= d_zero ) then
        is = d_one
        k1 = k + 1
        k1p1 = k1 + 1
        if ( k1p1 > kz ) k1p1 = kz
      else
        is = -d_one
        k1 = k - 1
        k1p1 = k
        if ( k1 < 1 ) k1 = 1
      end if
      znum = pp(j,i,k1) - pp(j,i,k1p1)
      zden = pp(j,i,k) - pp(j,i,k+1)
      if ( abs(zden) < minden ) then
        if ( abs(znum) < minnum ) then
          r = 1.0_rkx
        else
          r = 0.0_rkx
        end if
      else
        r = znum/zden
      end if
      b = max(wlow, min(whigh, max(r, min(d_two*r,d_one))))
      zphi = is + zamu * b - is * b
      wfw(j,i,k+1) = 0.5_rkx * s(j,i,k+1) * ((d_one+zphi)*pp(j,i,k+1) + &
                                             (d_one-zphi)*pp(j,i,k))
    end do
    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
      zdtz = dtrdz / real(nvsub(j,i),rkx)
      if ( .not. mo_lcap .and. k == 1 ) then
        ! Uncapped: fmzf = 0 at the top interface, s = wfw = 0
        zrfmu = d_zero
      else
        zrfmu = zdtz * fmz(j,i,k)/fmzf(j,i,k)
      end if
      zrfmd = zdtz * fmz(j,i,k)/fmzf(j,i,k+1)
      zdv = (s(j,i,k)*zrfmu - s(j,i,k+1)*zrfmd) * pp(j,i,k)
      wz(j,i,k) = pp(j,i,k) - wfw(j,i,k)*zrfmu + wfw(j,i,k+1)*zrfmd + zdv
    end do

    do n = 2, nvmax

      do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzm1 )
        if ( n > nvsub(j,i) ) cycle
        zdtz = dtrdz / real(nvsub(j,i),rkx)
        zamu = s(j,i,k+1) * zdtz
        if ( zamu >= d_zero ) then
          is = d_one
          k1 = k + 1
          k1p1 = k1 + 1
          if ( k1p1 > kz ) k1p1 = kz
        else
          is = -d_one
          k1 = k - 1
          k1p1 = k
          if ( k1 < 1 ) k1 = 1
        end if
        znum = wz(j,i,k1) - wz(j,i,k1p1)
        zden = wz(j,i,k) - wz(j,i,k+1)
        if ( abs(zden) < minden ) then
          if ( abs(znum) < minnum ) then
            r = 1.0_rkx
          else
            r = 0.0_rkx
          end if
        else
          r = znum/zden
        end if
        b = max(wlow, min(whigh, max(r, min(d_two*r,d_one))))
        zphi = is + zamu * b - is * b
        wfw(j,i,k+1) = 0.5_rkx * s(j,i,k+1) * &
          ((d_one+zphi)*wz(j,i,k+1) + (d_one-zphi)*wz(j,i,k))
      end do
      do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
        if ( n > nvsub(j,i) ) cycle
        zdtz = dtrdz / real(nvsub(j,i),rkx)
        if ( .not. mo_lcap .and. k == 1 ) then
          ! Uncapped: fmzf = 0 at the top interface, s = wfw = 0
          zrfmu = d_zero
        else
          zrfmu = zdtz * fmz(j,i,k)/fmzf(j,i,k)
        end if
        zrfmd = zdtz * fmz(j,i,k)/fmzf(j,i,k+1)
        zdv = (s(j,i,k)*zrfmu - s(j,i,k+1)*zrfmd) * wz(j,i,k)
        wz(j,i,k) = wz(j,i,k) - wfw(j,i,k)*zrfmu + wfw(j,i,k+1)*zrfmd + zdv
      end do

    end do

    call exchange_bt(wz,2,jce1,jce2,ice1,ice2,1,kz)

    ! Meridional advection
    do concurrent ( j = jce1:jce2, i = ici1:ice2ga, k = 1:kz )
      zamu = v(j,i,k) * myv(j,i) * dtrdy
      if ( zamu > d_zero ) then
        is = d_one
        ih = i-1
      else
        is = -d_one
        ih = min(i+1,imax)
      end if
      ihm1 = max(ih-1,imin)
      znum = wz(j,ih,k) - wz(j,ihm1,k)
      zden = wz(j,i,k) - wz(j,i-1,k)
      if ( abs(zden) < minden ) then
        if ( abs(znum) < minnum ) then
          r = 1.0_rkx
        else
          r = 0.0_rkx
        end if
      else
        r = znum/zden
      end if
      b = max(wlow, min(whigh, max(r, min(d_two*r,d_one))))
      zphi = is + zamu*b - is*b
      zpby(j,i,k) = 0.5_rkx * v(j,i,k) * &
          ((d_one+zphi)*wz(j,i-1,k) + (d_one-zphi)*wz(j,i,k))
    end do
    do concurrent ( j = jce1:jce2, i = ici1:ici2, k = 1:kz )
      zrfmn = dtrdy * fmz(j,i,k) * rfmzv(j,i+1,k) * rmxv(j,i+1)
      zrfms = dtrdy * fmz(j,i,k) * rfmzv(j,i,k) * rmxv(j,i)
      zdv = (v(j,i+1,k)*zrfmn - v(j,i,k)*zrfms) * pp(j,i,k)
      p0(j,i,k) = wz(j,i,k) + &
        mxt2(j,i) * (zpby(j,i,k)*zrfms - zpby(j,i+1,k)*zrfmn + zdv)
    end do

    call exchange_lr(p0,2,jce1,jce2,ici1,ici2,1,kz)

    ! Zonal advection
    do concurrent ( j = jci1:jce2ga, i = ici1:ici2, k = 1:kz )
      zamu = u(j,i,k) * mxu(j,i) * dtrdx
      if ( zamu > d_zero ) then
        is = d_one
         jh = j-1
      else
        is = -d_one
        jh = min(j+1,jmax)
      end if
      jhm1 = max(jh-1,jmin)
      znum = p0(jh,i,k) - p0(jhm1,i,k)
      zden = p0(j,i,k) - p0(j-1,i,k)
      if ( abs(zden) < minden ) then
        if ( abs(znum) < minnum ) then
          r = 1.0_rkx
        else
          r = 0.0_rkx
        end if
      else
        r = znum/zden
      end if
      b = max(wlow, min(whigh, max(r, min(d_two*r,d_one))))
      zphi = is + zamu*b - is*b
      zpbw(j,i,k) = 0.5_rkx * u(j,i,k) * &
             ((d_one+zphi)*p0(j-1,i,k) + (d_one-zphi)*p0(j,i,k))
    end do
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      zrfmw = dtrdx * fmz(j,i,k) * rfmzu(j,i,k) * rmyu(j,i)
      zrfme = dtrdx * fmz(j,i,k) * rfmzu(j+1,i,k) * rmyu(j+1,i)
      zdv = (u(j+1,i,k)*zrfme - u(j,i,k)*zrfmw) * pp(j,i,k)
      pp(j,i,k) = p0(j,i,k) + &
          mxt2(j,i) * (zpbw(j,i,k)*zrfmw - zpbw(j+1,i,k)*zrfme + zdv)
    end do

  end subroutine wafone

  subroutine reset_tendencies
    !@acc use nvtx
    implicit none
    integer(ik4) :: i, j, k, n
    !@acc call nvtxStartRange("reset_tendencies")
    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
      s(j,i,k) = d_zero
    end do
    do concurrent ( j = jci1ga:jci2ga, i = ici1ga:ici2ga, k = 1:kz )
      zdiv2(j,i,k) = d_zero
    end do
    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 2:kzp1 )
      wwkw(j,i,k) = d_zero
    end do
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      tten(j,i,k) = d_zero
      uten(j,i,k) = d_zero
      vten(j,i,k) = d_zero
    end do
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:nqx )
      qxten(j,i,k,n) = d_zero
    end do
    if ( ichem == 1 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:ntr )
        chiten(j,i,k,n) = d_zero
      end do
    end if
    if ( ibltyp == 2 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kzp1 )
        tketen(j,i,k) = d_zero
      end do
    end if
    if ( icldfrac == 8 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        cfpten(j,i,k) = d_zero
      end do
    end if

    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      cldfra(j,i,k) = d_zero
      cldlwc(j,i,k) = d_zero
    end do

    !@acc call nvtxEndRange
  end subroutine reset_tendencies

  subroutine dynamical_core(dta,dts)
    !@acc use nvtx
    implicit none
    real(rkx), intent(in) :: dta, dts
    integer(ik4) :: i, j, k, n, nadv
    real(rk8) :: mbm, mbm1
    !@acc call nvtxStartRange("dynamical_core")

    if ( idiag > 0 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        ten0(j,i,k) = t(j,i,k)
        qen0(j,i,k) = qv(j,i,k)
      end do
    end if
    if ( lcuforcing ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        cuft0(j,i,k) = t(j,i,k)
        cufq0(j,i,k) = qv(j,i,k)
      end do
    end if
    if ( ichem == 1 ) then
      if ( ichdiag > 0 ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:ntr )
          chiten0(j,i,k,n) = trac(j,i,k,n)
        end do
      end if
    end if
    !
    ! ############################################
    !
    do nadv = 1, mo_nadv

      if ( debug_level > 0 ) mbm = moloch_mass( )
      call sound(dts)
      if ( debug_level > 0 ) then
        mbm1 = moloch_mass( )
        mb_snd = mb_snd + (mbm1 - mbm)
      end if

      call advection(dta)
      if ( debug_level > 0 ) mb_adv = mb_adv + (moloch_mass( ) - mbm1)

    end do ! Advection loop

    !
    ! ############################################
    !
    ! Update "physical variables" to register change
    !
    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
      tvirt(j,i,k) = tetav(j,i,k)*pai(j,i,k)
    end do

    call tvirt_to_temp( )

    if ( idiag > 0 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        tdiag%adh(j,i,k) = (t(j,i,k) - ten0(j,i,k)) * rdt
        qdiag%adh(j,i,k) = (qv(j,i,k) - qen0(j,i,k)) * rdt
      end do
    end if
    if ( lcuforcing ) then
      ! Dynamics tendency of the step summed for the cumulus scheme, in
      ! units of the physics tendency (the temperature change is
      ! tten * cp/cv); the sum is reset after each cumulus call
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        cutdyn(j,i,k) = cutdyn(j,i,k) + &
          (t(j,i,k) - cuft0(j,i,k)) * rdt / cpovcv
        cuqdyn(j,i,k) = cuqdyn(j,i,k) + (qv(j,i,k) - cufq0(j,i,k)) * rdt
      end do
    end if
    if ( ichem == 1 ) then
      if ( ichdiag > 0 ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:ntr )
          cadvhdiag(j,i,k,n) = (trac(j,i,k,n) - chiten0(j,i,k,n)) * rdt
        end do
      end if
    end if
    !@acc call nvtxEndRange
  end subroutine dynamical_core

  subroutine physical_parametrizations
    !@acc use nvtx
    implicit none
    integer(ik4) :: i, j, k, n
    logical :: loutrad, labsem
    !@acc call nvtxStartRange("physical_parametrizations")
#ifdef DEBUG
    do k = 1, kz
      do i = ice1, ice2
        do j = jce1, jce2
          if ( (t(j,i,k) > 350.0_rkx) .or. t(j,i,k) < 170.0_rkx ) then
            write(100+myid,*) 'Before Phys On : ', myid
            write(100+myid,*) 'At : ', i,j,k
            write(100+myid,*) 'k pai u v w qv qc t tetav'
            do n = 1, kz
              write(100+myid,*) n, pai(j,i,n), u(j,i,n), v(j,i,n), &
                        w(j,i,n), qv(j,i,n), qc(j,i,n), &
                        t(j,i,n), tetav(j,i,n)
            end do
            flush(100+myid)
            call fatal(__FILE__,__LINE__, 'error')
          end if
        end do
      end do
    end do
#endif
    if ( do_convection ) then
      if ( any(icup > 0) ) then
        if ( idiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            ten0(j,i,k) = tten(j,i,k)
            qen0(j,i,k) = qvten(j,i,k)
          end do
        end if
        if ( ichem == 1 .and. ichdiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, &
                          k = 1:kz, n = 1:ntr )
            chiten0(j,i,k,n) = chiten(j,i,k,n)
          end do
        end if
        !@acc call nvtxStartRange("cumulus")
        call cumulus
        !@acc call nvtxEndRange
        if ( idiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            tdiag%con(j,i,k) = (tten(j,i,k) - ten0(j,i,k)) * cpovcv
            qdiag%con(j,i,k) = qvten(j,i,k) - qen0(j,i,k)
          end do
        end if
        if ( ichem == 1 .and. ichdiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, &
                          k = 1:kz, n = 1:ntr )
            cconvdiag(j,i,k,n) = chiten(j,i,k,n) - chiten0(j,i,k,n)
          end do
        end if
      else
        if ( any(icup < 0) ) then
          !@acc call nvtxStartRange("shallow_convection")
          call shallow_convection
          !@acc call nvtxEndRange
          if ( idiag > 0 ) then
            do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
              tdiag%con(j,i,k) = (tten(j,i,k) - ten0(j,i,k)) * cpovcv
              qdiag%con(j,i,k) = qvten(j,i,k) - qen0(j,i,k)
            end do
          end if
        end if
      end if
    end if
    !
    !------------------------------------------------
    ! Large scale precipitation microphysical schemes
    !------------------------------------------------
    !
    if ( do_microphysics ) then
      if ( ipptls > 0 ) then
        if ( idiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            ten0(j,i,k) = tten(j,i,k)
            qen0(j,i,k) = qvten(j,i,k)
          end do
        end if
        ! Cumulus clouds
        if ( icldfrac /= 2 ) then
          !@acc call nvtxStartRange("cucloud")
          call cucloud
          !@acc call nvtxEndRange
        end if
        ! Save cumulus cloud fraction for chemistry before it is
        ! overwritten in cldfrac
        if ( ichem == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            convcldfra(j,i,k) = cldfra(j,i,k)
          end do
          ! Tracer transport by the cumulus of this step, as in the
          ! other cores after the cumulus cloud fraction is known
          if ( ichcumtra == 1 .and. any(icup > 0) ) then
            if ( rcmtimer%integrating( ) .and. syncro_cum%act( ) ) then
              if ( debug_level > 3 .and. myid == italk ) then
                write(stdout,*) 'Calling cumulus transport at ', &
                           trim(rcmtimer%str())
              end if
              !@acc call nvtxStartRange("cumtran")
              call cumtran(trac)
              !@acc call nvtxEndRange
            end if
          end if
        end if
        ! Clouds and large scale precipitation
        !@acc call nvtxStartRange("cldfrac")
        call cldfrac(cldlwc,cldfra)
        !@acc call nvtxEndRange
        !@acc call nvtxStartRange("microscheme")
        call microscheme
        !@acc call nvtxEndRange
        if ( idiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            tdiag%lsc(j,i,k) = (tten(j,i,k) - ten0(j,i,k)) * cpovcv
            qdiag%lsc(j,i,k) = qvten(j,i,k) - qen0(j,i,k)
          end do
        end if
      end if
    end if
    !
    !------------------------------------------------
    !       Call radiative transfer package
    !------------------------------------------------
    !
    if ( do_radiation ) then
      if ( rcmtimer%start() .or. syncro_rad%act( ) ) then
        if ( debug_level > 3 .and. myid == italk ) then
          write(stdout,*) &
            'Calling radiative transfer at ',trim(rcmtimer%str())
        end if
        ! calculate albedo
        !@acc call nvtxStartRange("surface_albedo")
        call surface_albedo
        !@acc call nvtxEndRange
        if ( iclimao3 == 1 ) then
          !@acc call nvtxStartRange("updateo3")
          call updateo3(rcmtimer%idate,scenario)
          !@acc call nvtxEndRange
        end if
        if ( iclimaaer == 1 ) then
          !@acc call nvtxStartRange("updateaero_1")
          call updateaerosol(rcmtimer%idate)
          !@acc call nvtxEndRange
        else if ( iclimaaer == 2 ) then
          !@acc call nvtxStartRange("updateaero_2")
          call updateaeropp(rcmtimer%idate)
          !@acc call nvtxEndRange
        else if ( iclimaaer == 0 .or. iclimaaer == 4 ) then
          !@acc call nvtxStartRange("updateaero_3")
          call updateaeropp_cmip6(rcmtimer%idate)
          !@acc call nvtxEndRange
        end if
        loutrad = ( rcmtimer%start() .or. alarm_out_rad%will_act(dtrad) )
        labsem = ( rcmtimer%start() .or. syncro_emi%act() )
        if ( debug_level > 3 .and. myid == italk ) then
          if ( labsem ) then
            write(stdout,*) 'Updating abs-emi at ',trim(rcmtimer%str())
          end if
          if ( loutrad ) then
            write(stdout,*) 'Collecting radiation at ',trim(rcmtimer%str())
          end if
        end if
        !@acc call nvtxStartRange("radiation")
        call radiation(rcmtimer%year,rcmtimer%month, &
                       rcmtimer%day,loutrad,labsem)
        !@acc call nvtxEndRange
      end if
      !
      ! Add radiative transfer package-calculated heating rates to
      ! temperature tendency (deg/sec)
      !
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        tten(j,i,k) = tten(j,i,k) + heatrt(j,i,k)
      end do
      if ( idiag > 0 ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          tdiag%rad(j,i,k) = heatrt(j,i,k) * cpovcv
        end do
      end if
    end if
    !
    !------------------------------------------------
    !            Call Surface model
    !------------------------------------------------
    !
    if ( do_surface ) then
      if ( rcmtimer%start() .or. syncro_srf%will_act( ) ) then
        if ( debug_level > 3 .and. myid == italk ) then
          write(stdout,*) 'Calling surface model at ',trim(rcmtimer%str())
        end if
        !@acc call nvtxStartRange("surface_model")
        call surface_model
        !@acc call nvtxEndRange
      end if
    end if
    !
    !------------------------------------------------
    !             Call PBL scheme
    !------------------------------------------------
    !
    if ( do_pbl ) then
      if ( ibltyp > 0 ) then
        if ( idiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            ten0(j,i,k) = tten(j,i,k)
            qen0(j,i,k) = qvten(j,i,k)
          end do
        end if
        if ( ichem == 1 .and. ichdiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, &
                          k = 1:kz, n = 1:ntr )
            chiten0(j,i,k,n) = chiten(j,i,k,n)
          end do
        end if
        if ( lcuforcing ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            cuft0(j,i,k) = tten(j,i,k)
            cufq0(j,i,k) = qvten(j,i,k)
          end do
        end if
        !@acc call nvtxStartRange("pblscheme")
        call pblscheme
        !@acc call nvtxEndRange
        if ( lcuforcing ) then
          ! PBL tendency summed for the next cumulus call
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            cutpbl(j,i,k) = cutpbl(j,i,k) + tten(j,i,k) - cuft0(j,i,k)
            cuqpbl(j,i,k) = cuqpbl(j,i,k) + qvten(j,i,k) - cufq0(j,i,k)
          end do
        end if
        if ( idiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            tdiag%tbl(j,i,k) = (tten(j,i,k) - ten0(j,i,k)) * cpovcv
            qdiag%tbl(j,i,k) = qvten(j,i,k) - qen0(j,i,k)
          end do
        end if
        if ( ichem == 1 .and. ichdiag > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, &
                          k = 1:kz, n = 1:ntr )
            ctbldiag(j,i,k,n) = chiten(j,i,k,n) - chiten0(j,i,k,n)
          end do
        end if
      end if
    end if

    if ( do_microphysics ) then
    end if
    !-------------------------------------------------------------
    !call chemistry/aerosol schemes
    !----------------------------------------------------------------------
    if ( ichem == 1 ) then
      call tractend2(rcmtimer%month,rcmtimer%day,declin)
    end if
    !@acc call nvtxEndRange
  end subroutine physical_parametrizations

  subroutine status_update(dtinc)
    !@acc use nvtx
    implicit none
    real(rkx), intent(in) :: dtinc
    integer(ik4) :: i, j, k, n
    !@acc call nvtxStartRange("status_update")

    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      ! Heating Q/cp at constant volume: dT = Q/cv
      t(j,i,k)  = t(j,i,k)  + dtinc * tten(j,i,k) * cpovcv
      ux(j,i,k) = ux(j,i,k) + dtinc * uten(j,i,k)
      vx(j,i,k) = vx(j,i,k) + dtinc * vten(j,i,k)
    end do
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:nqx )
      qx(j,i,k,n) = qx(j,i,k,n) + dtinc * qxten(j,i,k,n)
      if ( qx(j,i,k,n) < qxcheckval(n) ) qx(j,i,k,n) = qxzeroval(n)
    end do
    if ( ibltyp == 2 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kzp1 )
        tke(j,i,k) = tke(j,i,k) + dtinc * tketen(j,i,k)
        if ( tke(j,i,k) < tkemin ) tke(j,i,k) = tkemin
      end do
    end if
    if ( icldfrac == 8 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        cfp(j,i,k) = min(max(cfp(j,i,k) + dtinc * cfpten(j,i,k), &
                         d_zero),d_one)
      end do
    end if
    if ( ichem == 1 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:ntr )
        trac(j,i,k,n) = trac(j,i,k,n) + dtinc * chiten(j,i,k,n)
        if ( trac(j,i,k,n) < 0.0_rkx ) trac(j,i,k,n) = 0.0_rkx
      end do
    end if

    call temp_to_tvirt( )

    ! The physics acts at constant density (volume): Exner function from
    ! the equation of state
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      pai(j,i,k) = (rgas*dens(j,i,k)*tvirt(j,i,k)/p00)**rovcp
      p(j,i,k) = (pai(j,i,k)**cpovr) * p00
    end do

#ifdef STDPAR_FIXED
    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
#else
    !$acc parallel loop collapse(3) gang vector
    do k = 1, kz
    do i = ice1, ice2
    do j = jce1, jce2
#endif
      tetav(j,i,k) = tvirt(j,i,k)/pai(j,i,k)
      rho(j,i,k) = p(j,i,k)/(rgas*t(j,i,k))
      qsat(j,i,k) = pfwsat(t(j,i,k),p(j,i,k))
#ifndef STDPAR_FIXED
    end do
    end do
#endif
    end do

    call uvxtouvstag(ux,vx,u,v)

    !@acc call nvtxEndRange
  end subroutine status_update

  subroutine zstagtoh(fl,hl)
    implicit none
    real(rkx), intent(in), dimension(:,:,:), pointer, contiguous :: fl
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: hl
    integer(ik4) :: i, j, k

    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 2:kzm1 )
      hl(j,i,k) = 0.5625_rkx * (fl(j,i,k+1)+fl(j,i,k)) - &
                  0.0625_rkx * (fl(j,i,k+2)+fl(j,i,k-1))
    end do
    do concurrent ( j = jce1:jce2, i = ice1:ice2 )
      hl(j,i,1)  = 0.5_rkx * (fl(j,i,2)+fl(j,i,1))
      hl(j,i,kz) = 0.5_rkx * (fl(j,i,kzp1)+fl(j,i,kz))
    end do
  end subroutine zstagtoh

  subroutine htozstag(hl,fl)
    implicit none
    real(rkx), intent(in), dimension(:,:,:), pointer, contiguous :: hl
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: fl
    integer(ik4) :: i, j, k

    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 3:kzm1 )
      fl(j,i,k) = 0.5625_rkx * (hl(j,i,k)  +hl(j,i,k-1)) - &
                  0.0625_rkx * (hl(j,i,k+1)+hl(j,i,k-2))
    end do
    do concurrent ( j = jce1:jce2, i = ice1:ice2 )
      fl(j,i,2) = 0.5_rkx * (hl(j,i,2)  +hl(j,i,1))
      fl(j,i,kz) = 0.5_rkx * (hl(j,i,kz)+hl(j,i,kzm1))
    end do
  end subroutine htozstag

  subroutine uvxtouvstag(ux,vx,u,v)
    !@acc use nvtx
    implicit none
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: ux, vx
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: u, v
    integer(ik4) :: i, j, k
    !@acc call nvtxStartRange("uvxtouvstag")

    call exchange_lr(ux,2,jce1,jce2,ice1,ice2,1,kz)
    call exchange_bt(vx,2,jce1,jce2,ice1,ice2,1,kz)

    ! Back to wind points: U (fourth order)

    do concurrent ( j = jdii1:jdii2, i = ici1:ici2, k = 1:kz )
      u(j,i,k) = 0.5625_rkx * (ux(j,i,k)  +ux(j-1,i,k)) - &
                 0.0625_rkx * (ux(j+1,i,k)+ux(j-2,i,k))
    end do
    if ( ma%has_bdyright ) then
      do concurrent ( i = ici1:ici2, k = 1:kz )
        u(jdi2,i,k) = 0.5_rkx * (ux(jci2,i,k)+ux(jce2,i,k))
      end do
    end if
    if ( ma%has_bdyleft ) then
      do concurrent ( i = ici1:ici2, k = 1:kz )
        u(jdi1,i,k) = 0.5_rkx * (ux(jci1,i,k)+ux(jce1,i,k))
      end do
    end if

    ! Back to wind points: V (fourth order)

    do concurrent ( j = jci1:jci2, i = idii1:idii2, k = 1:kz )
      v(j,i,k) = 0.5625_rkx * (vx(j,i,k)  +vx(j,i-1,k)) - &
                 0.0625_rkx * (vx(j,i+1,k)+vx(j,i-2,k))
    end do
    if ( ma%has_bdytop ) then
      do concurrent ( j = jci1:jci2, k = 1:kz )
        v(j,idi2,k) = 0.5_rkx * (vx(j,ici2,k)+vx(j,ice2,k))
      end do
    end if
    if ( ma%has_bdybottom ) then
      do concurrent ( j = jci1:jci2, k = 1:kz )
        v(j,idi1,k) = 0.5_rkx * (vx(j,ici1,k)+vx(j,ice1,k))
      end do
    end if
    !@acc call nvtxEndRange
  end subroutine uvxtouvstag

  subroutine uvstagtouvx(u,v,ux,vx)
    !@acc use nvtx
    implicit none
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: u, v
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: ux, vx
    integer(ik4) :: i, j, k
    !@acc call nvtxStartRange("uvstagtouvx")

    call exchange_lr(u,2,jde1,jde2,ice1,ice2,1,kz)
    call exchange_bt(v,2,jce1,jce2,ide1,ide2,1,kz)

    ! Compute U-wind on T points

    do concurrent ( j = jci1:jci2, i = ice1:ice2, k = 1:kz )
      ux(j,i,k) = 0.5625_rkx * (u(j+1,i,k)+u(j,i,k)) - &
                  0.0625_rkx * (u(j+2,i,k)+u(j-1,i,k))
    end do
    if ( ma%has_bdyleft ) then
      do concurrent ( i = ice1:ice2, k = 1:kz )
        ux(jce1,i,k) = 0.5_rkx * (u(jde1,i,k)+u(jdi1,i,k))
      end do
    end if
    if ( ma%has_bdyright ) then
      do concurrent ( i = ice1:ice2, k = 1:kz )
        ux(jce2,i,k) = 0.5_rkx * (u(jde2,i,k)+u(jdi2,i,k))
      end do
    end if

    ! Compute V-wind on T points

    do concurrent ( j = jce1:jce2, i = ici1:ici2, k = 1:kz )
      vx(j,i,k) = 0.5625_rkx * (v(j,i+1,k)+v(j,i,k)) - &
                  0.0625_rkx * (v(j,i+2,k)+v(j,i-1,k))
    end do
    if ( ma%has_bdybottom ) then
      do concurrent ( j = jce1:jce2, k = 1:kz )
        vx(j,ice1,k) = 0.5_rkx * (v(j,ide1,k)+v(j,idi1,k))
      end do
    end if
    if ( ma%has_bdytop ) then
      do concurrent ( j = jce1:jce2, k = 1:kz )
        vx(j,ice2,k) = 0.5_rkx * (v(j,ide2,k)+v(j,idi2,k))
      end do
    end if
    !@acc call nvtxEndRange
  end subroutine uvstagtouvx

  !
  ! Mass (kg) of the internal points: the density in the cell volume of
  ! the mass divergence of the sound waves (Equation 16)
  !
  real(rk8) function moloch_mass( ) result(gm)
    implicit none
    integer(ik4) :: i, j, k
    real(rk8) :: lm, la
    lm = 0.0_rk8
#ifdef STDPAR
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz ) reduce(+:lm)
#else
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
#endif
      lm = lm + real(dens(j,i,k) * dx*dx/mxt2(j,i) * &
        mo_dzita/fmz(j,i,k),rk8)
    end do
    call sumall(lm,gm)
    if ( mb_area < 1.0_rk8 ) then
      la = 0.0_rk8
#ifdef STDPAR
      do concurrent ( j = jci1:jci2, i = ici1:ici2 ) reduce(+:la)
#else
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
#endif
        la = la + real(dx*dx/mxt2(j,i),rk8)
      end do
      call sumall(la,mb_area)
    end if
  end function moloch_mass
  !
  ! Mass (kg) entering the internal points through their outer faces in
  ! one sound step, with the face fluxes of the divergence (Equation 16)
  !
  subroutine moloch_bdyflux(dts)
    implicit none
    real(rkx), intent(in) :: dts
    integer(ik4) :: i, j, k
    real(rk8) :: lf, gf
    lf = 0.0_rk8
    if ( ma%has_bdyleft ) then
#ifdef STDPAR
      do concurrent ( i = ici1:ici2, k = 1:kz ) reduce(+:lf)
#else
      do concurrent ( i = ici1:ici2, k = 1:kz )
#endif
        lf = lf + real(d_half * &
          (dens(jci1-1,i,k) + dens(jci1,i,k)) * &
          u(jci1,i,k)*dx*rmyu(jci1,i)*mo_dzita*rfmzu(jci1,i,k)*dts,rk8)
      end do
    end if
    if ( ma%has_bdyright ) then
#ifdef STDPAR
      do concurrent ( i = ici1:ici2, k = 1:kz ) reduce(+:lf)
#else
      do concurrent ( i = ici1:ici2, k = 1:kz )
#endif
        lf = lf - real(d_half * &
          (dens(jci2,i,k) + dens(jci2+1,i,k)) * &
          u(jci2+1,i,k)*dx*rmyu(jci2+1,i)*mo_dzita*rfmzu(jci2+1,i,k)*dts,rk8)
      end do
    end if
    if ( ma%has_bdybottom ) then
#ifdef STDPAR
      do concurrent ( j = jci1:jci2, k = 1:kz ) reduce(+:lf)
#else
      do concurrent ( j = jci1:jci2, k = 1:kz )
#endif
        lf = lf + real(d_half * &
          (dens(j,ici1-1,k) + dens(j,ici1,k)) * &
          v(j,ici1,k)*dx*rmxv(j,ici1)*mo_dzita*rfmzv(j,ici1,k)*dts,rk8)
      end do
    end if
    if ( ma%has_bdytop ) then
#ifdef STDPAR
      do concurrent ( j = jci1:jci2, k = 1:kz ) reduce(+:lf)
#else
      do concurrent ( j = jci1:jci2, k = 1:kz )
#endif
        lf = lf - real(d_half * &
          (dens(j,ici2,k) + dens(j,ici2+1,k)) * &
          v(j,ici2+1,k)*dx*rmxv(j,ici2+1)*mo_dzita*rfmzv(j,ici2+1,k)*dts,rk8)
      end do
    end if
    call sumall(lf,gf)
    mb_flx = mb_flx + gf
  end subroutine moloch_bdyflux
  !
  ! Daily report of the mass budget as mean surface pressure (hPa/day)
  !
  subroutine moloch_massck
    implicit none
    real(rk8) :: gm, c
    if ( alarm_day%act( ) .or. rcmtimer%next_is_endtime ) then
      gm = moloch_mass( )
      if ( myid == italk .and. .not. rcmtimer%start( ) ) then
        c = real(egrav,rk8)/mb_area/100.0_rk8
        write(stdout,'(a,a)') &
          ' MOLOCH MASS BUDGET (hPa/day) to ', trim(rcmtimer%str( ))
        write(stdout,'(a,f10.4)') '   mass (hPa)          = ', gm*c
        write(stdout,'(a,f10.4)') '   change              = ', &
          (gm-mb_mass)*c
        write(stdout,'(a,f10.4)') '   sound waves         = ', mb_snd*c
        write(stdout,'(a,f10.4)') '   advection           = ', mb_adv*c
        write(stdout,'(a,f10.4)') '   boundary inflow     = ', mb_flx*c
        write(stdout,'(a,f10.4)') '   dynamics - inflow   = ', &
          (mb_snd+mb_adv-mb_flx)*c
        write(stdout,'(a,f10.4)') '   boundary relaxation = ', mb_bdy*c
        write(stdout,'(a,f10.4)') '   physics             = ', mb_phy*c
      end if
      mb_mass = gm
      mb_snd = 0.0_rk8
      mb_adv = 0.0_rk8
      mb_bdy = 0.0_rk8
      mb_phy = 0.0_rk8
      mb_flx = 0.0_rk8
    end if
  end subroutine moloch_massck

  subroutine extrapolate_surface_pressure( )
    implicit none
    integer(ik4) :: i, j
    real(rkx) :: tv, lrt
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      lrt = (tvirt(j,i,kzm1)-tvirt(j,i,kz))/(z(j,i,kzm1)-z(j,i,kz))
      if ( lrt < -govcp ) then
        lrt = -govcp
      else if ( lrt > -0.005_rkx ) then
        lrt = 0.65_rkx*lrt - 0.35_rkx*lrate
      end if
      tv = tvirt(j,i,kz) - lrt*d_half*z(j,i,kz)
      ps(j,i) = p(j,i,kz) * exp(govr*z(j,i,kz)/tv)
    end do
  end subroutine extrapolate_surface_pressure

  subroutine temp_to_tvirt( )
    implicit none
    integer(ik4) :: i, j, k
    if ( ipptls > 0 ) then
      do concurrent( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
        tvirt(j,i,k) = t(j,i,k) * (d_one + ep1*qv(j,i,k) - &
           qc(j,i,k) - qi(j,i,k) - qr(j,i,k) - qs(j,i,k))
      end do
    else
      do concurrent( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
        tvirt(j,i,k) = t(j,i,k) * (d_one + ep1*qv(j,i,k))
      end do
    end if
  end subroutine temp_to_tvirt

  subroutine tvirt_to_temp( )
    implicit none
    integer(ik4) :: i, j, k
    if ( ipptls > 0 ) then
      do concurrent( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        t(j,i,k) = tvirt(j,i,k) / (d_one + ep1*qv(j,i,k) - &
           qc(j,i,k) - qi(j,i,k) - qr(j,i,k) - qs(j,i,k))
      end do
    else
      do concurrent( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        t(j,i,k) = tvirt(j,i,k) / (d_one + ep1*qv(j,i,k))
      end do
    end if
  end subroutine tvirt_to_temp

end module mod_moloch

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
