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

module mod_init
  !
  ! RegCM Init module
  !
  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_dynparam, only : debug_level, ice1, ice1ga, ice2, ice2ga, ici1, &
    ici2, icross1, icross2, ide1, ide1gb, ide2, ide2gb, idi1, idi2, idynamic, &
    inpglob, jce1, jce1ga, jce2, jce2ga, jci1, jci2, jcross1, jcross2, jde1, &
    jde1gb, jde2, jde2gb, jdi1, jdi2, kz, kzp1, mo_a0, mo_h, mo_lcap, &
    mo_ztop, myid, ndpmax, nicross, njcross, nnsg, ntr, num_soil_layers, &
    pthsep, ptop
  use mod_stdio, only : stdout
  use mod_date, only : season_index, yeardayfrac, assignment(=), &
    operator(+), operator(-), operator(/=), operator(<), operator(<=), &
    operator(==), operator(>), operator(>=)
  use mod_runparams, only : calday, cqc, cqn, cqr, declin, &
    do_parallel_save, &
    do_restore_sst, dt, dt2, dtcb, dtsq, dtsrf, ffilt, hsigma, iaerosol, &
    ibltyp, ichdrdepo, ichecold, ichem, icldfrac, iclimao3, icup, idcsst, &
    idif, ifrest, ifupr, iindirect, ioasiscpl, iocncpl, ipptls, iqc, iqi, &
    iqr, iqs, iqv, &
    irceideal, irrtm, iseaice, islab_ocean, iwavcpl, lakemod, lcuforcing, &
    mo_dzita, nqx, &
    nsplit, rayzd, rcmtimer, rdt, scenario, solcon, stepcount
  use mod_memutil, only : assignpnt
  use mod_mppparam, only : bcast, exchange, grid_collect, grid_distribute, &
    iocpu, italk, ma, psc2psd, reproducible_sumall, subgrid_distribute
  use mod_lm_interface, only : dtbat, initialize_surface_model, lms
  use mod_atm_interface, only : albvl, albvs, aldifl, aldifs, aldirl, aldirs, &
    atm0, atm1, atm2, atms, ccn, coszrs, cuqpbl, cutpbl, &
    cuqdyn, cutdyn, &
    drydepflx, dstor, dub, dvb, flw, &
    flwd, fsw, heatrt, hstor, kpbl, mddom, mdsub, mo_atm, ptrop, sfracb2d, &
    sfracs2d, sfracv2d, sfs, sinc, solvl, solvld, solvs, solvsd, ssw2da, &
    svegfrac2d, sxlai2d, tmask, wetdepflx, xib, xlb, xpaib, xppb, xpsb, xqb, &
    xtb, xtsb, xwwb, zpbl
#if defined(CLM45) || defined(ECLM)
  use mod_atm_interface, only : dustflx_clm, sw_vol, tsoi, voc_em_clm
#endif
  use mod_che_interface, only : ccn_io, chia_io, chib_io, chifxuw, &
    chifxuw_io, cra, cra_io, drydepflx_io, drydepv, drydepv_io, duflux_io, &
    rainout, rainout_io, remdrd, remdrd_io, sfracb2d_io, sfracs2d_io, &
    ssw2da_io, start_chem, svegfrac2d_io, sxlai2d_io, trac_io, voflux_io, &
    washout, washout_io, wetdepflx_io
  use mod_cu_interface, only : avg_ww, cbmf2d, cuscheme
  use mod_pbl_interface, only : tkemin
  use mod_rad_interface, only : absemin, inito3, o3prof, &
    rebuild_radiation_tables, updateo3
  use mod_slabocean, only : qflux_restore_sst
  use rrtmg_sw_init, only : rrtmg_sw_ini
  use rrtmg_lw_init, only : rrtmg_lw_ini
  use mod_diffusion, only : initialize_diffusion
  use mod_bdycod, only : init_bdy, initideal, is_present_qc, is_present_qi, &
    is_present_w
  use mod_mpmessage, only : vprntv
  use mod_sun, only : zenitm
  use mod_ncio, only : read_ccn, tccn_data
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
    qflux_restore_sst_io, qfx_io, rah_io, ram_io, read_savefile, sfice_io, &
    sinc_io, snag_io, sncv_io, snwm_io, solvl_io, solvld_io, solvs_io, &
    solvsd_io, sw_io, swdifalb_io, swdiralb_io, swvol_io, taf_io, tdeltas_io, &
    tgbb_io, tgbrd_io, tgrd_io, tke_pbl_io, tlak_io, tlef_io, tskin_io, &
    tsoi_io, u10m_io, um10_io, ustar_io, uvdrag_io, v10m_io, w10m_io, zo_io, &
    zpbl_io
  use mod_slice, only : mkslice
  use mod_constants, only : cpd, cpovr, d_1000, d_half, d_one, d_r1000, &
    d_zero, egrav, ep1, ep2, lnd_sfcemiss, mathpi, ocn_sfcemiss, p00, rgas, &
    rtice, rtwat, rtwat_rtice_r, rwat, tzero, wlhs, wlhv
#ifdef DEBUG
  use mod_service, only : dbgslen, time_begin, time_end
#endif
  use mod_massck, only : dryerror, dryini, waterror, watini
  use mod_kdinterp, only : h_interpolate_cont, h_interpolator, &
    h_interpolator_create, h_interpolator_destroy
  use mod_vertint, only : intz1
  use mod_zita, only : md_zeta
  use mod_sound, only : init_sound
  use mod_moloch, only : init_moloch
#ifdef ECLM
  use mod_oasis_params, only : oasis_nlevsoi
#endif

  implicit none

  private

  public :: init

  real(rkx), parameter :: mo_zfilt_fac = 0.8_rkx

  contains

#include <saturation.inc>

  !
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !                                                                   c
  !  This subroutine reads in the initial and boundary conditions.    c
  !                                                                   c
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !
  subroutine init
    implicit none
    integer(ik4) :: i, j, k, n
    real(rkx) :: rdnnsg
    real(rkx) :: zzi, zdgz, zh
    real(rkx), dimension(kzp1) :: ozprnt
    real(rkx), dimension(:,:,:), pointer :: tccn => null( )
    real(rk8) :: np
    real(rk8), dimension(kz) :: gmeanz
#ifdef DEBUG
    character(len=dbgslen) :: subroutine_name = 'init'
    integer(ik4), save :: idindx = 0
    call time_begin(subroutine_name,idindx)
#endif
    !
    ! For an initial run -- not a restart
    !
    if ( .not. ifrest ) then
      if ( irceideal == 1 ) then
        call initideal( )
      end if
      !
      ! Initialize model atmospheric status variables
      ! Data are from the ICBC input at first timestep.
      !
      if ( idynamic < 3 ) then
        do concurrent ( j = jde1:jde2, i = ide1:ide2, k = 1:kz )
          atm1%u(j,i,k) = dub%b0(j,i,k)
          atm1%v(j,i,k) = dvb%b0(j,i,k)
          atm2%u(j,i,k) = dub%b0(j,i,k)
          atm2%v(j,i,k) = dvb%b0(j,i,k)
        end do
        do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
          atm1%t(j,i,k) = xtb%b0(j,i,k)
          atm2%t(j,i,k) = xtb%b0(j,i,k)
          atm1%qx(j,i,k,iqv) = xqb%b0(j,i,k)
          atm2%qx(j,i,k,iqv) = xqb%b0(j,i,k)
        end do
        if ( ipptls > 0 ) then
          if ( is_present_qc( ) ) then
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
              atm1%qx(j,i,k,iqc) = xlb%b0(j,i,k)
              atm2%qx(j,i,k,iqc) = xlb%b0(j,i,k)
            end do
          end if
          if ( is_present_qi( ) ) then
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
              atm1%qx(j,i,k,iqi) = xib%b0(j,i,k)
              atm2%qx(j,i,k,iqi) = xib%b0(j,i,k)
            end do
          end if
        end if
        if ( idynamic == 1 ) then
          do concurrent ( j = jce1:jce2, i = ice1:ice2 )
            sfs%psa(j,i) = xpsb%b0(j,i)
            sfs%psb(j,i) = xpsb%b0(j,i)
          end do
        else
          do concurrent ( j = jce1:jce2, i = ice1:ice2 )
            sfs%psa(j,i) = atm0%ps(j,i) * d_r1000
            sfs%psb(j,i) = sfs%psa(j,i)
            sfs%psc(j,i) = sfs%psa(j,i)
          end do
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
            atm1%pp(j,i,k) = xppb%b0(j,i,k)
            atm2%pp(j,i,k) = xppb%b0(j,i,k)
          end do
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
            atm1%w(j,i,k) = xwwb%b0(j,i,k)
            atm2%w(j,i,k) = xwwb%b0(j,i,k)
          end do
        end if
        call exchange(sfs%psa,1,jce1,jce2,ice1,ice2)
        call psc2psd(sfs%psa,sfs%psdota)
        call exchange(sfs%psdota,1,jde1,jde2,ide1,ide2)
        call exchange(sfs%psb,idif,jce1,jce2,ice1,ice2)
        call psc2psd(sfs%psb,sfs%psdotb)
        call exchange(sfs%psdotb,idif,jde1,jde2,ide1,ide2)
      else
        do concurrent ( j = jde1gb:jde2gb, i = ice1ga:ice2ga, k = 1:kz )
          mo_atm%u(j,i,k) = dub%b0(j,i,k)
        end do
        do concurrent ( j = jce1ga:jce2ga, i = ide1gb:ide2gb, k = 1:kz )
          mo_atm%v(j,i,k) = dvb%b0(j,i,k)
        end do
        call uvstagtox(mo_atm%u,mo_atm%v,mo_atm%ux,mo_atm%vx)
        do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
          mo_atm%t(j,i,k) = xtb%b0(j,i,k)
          mo_atm%pai(j,i,k) = xpaib%b0(j,i,k)
          mo_atm%qx(j,i,k,iqv) = xqb%b0(j,i,k)
        end do
        if ( is_present_qc( ) ) then
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
            mo_atm%qx(j,i,k,iqc) = xlb%b0(j,i,k)
          end do
        end if
        if ( is_present_qi( ) ) then
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
            mo_atm%qx(j,i,k,iqi) = xib%b0(j,i,k)
          end do
        end if
        call moloch_tvirt
        ! Compute pressure and density
        do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
          mo_atm%p(j,i,k) = (mo_atm%pai(j,i,k)**cpovr) * p00
        end do
        do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
          mo_atm%rho(j,i,k) = mo_atm%p(j,i,k)/(rgas* mo_atm%t(j,i,k))
        end do
        zh = 0.5_rkx*mo_dzita
        do concurrent ( j = jce1:jce2, i = ice1:ice2 )
          zdgz = egrav*md_zeta(zh,mddom%ht(j,i),mo_ztop,mo_h,mo_a0)
          sfs%psa(j,i) = mo_atm%p(j,i,kz) * &
                exp(zdgz/(rgas*mo_atm%tvirt(j,i,kz)))
        end do
        do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
          mo_atm%qs(j,i,k) = pfwsat(mo_atm%t(j,i,k),mo_atm%p(j,i,k))
        end do
        do concurrent ( j = jce1:jce2, i = ice1:ice2 )
          mo_atm%pf(j,i,kzp1) = sfs%psa(j,i)
        end do
        do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 2:kz )
          mo_atm%pf(j,i,k) = p00 * &
                (d_half*(mo_atm%pai(j,i,k)+mo_atm%pai(j,i,k-1)))**cpovr
        end do
        if ( mo_lcap ) then
          do concurrent ( j = jce1:jce2, i = ice1:ice2 )
            mo_atm%pf(j,i,1) = mo_atm%pf(j,i,2) - egrav * &
                      mo_atm%rho(j,i,1) * &
                      (mo_atm%zetaf(j,i,1)-mo_atm%zetaf(j,i,2))
          end do
        else
          ! Uncapped: zero pressure at the top. The physics gets the top
          ! half layer mirrored in log(p), consistent with zetaf(1).
          do concurrent ( j = jce1:jce2, i = ice1:ice2 )
            mo_atm%pf(j,i,1) = mo_atm%p(j,i,1)**2/mo_atm%pf(j,i,2)
          end do
        end if
        if ( is_present_w( ) ) then
          ! hydrostatic w of the driving fields
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
            mo_atm%w(j,i,k) = xwwb%b0(j,i,k)
          end do
        else
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
            mo_atm%w(j,i,k) = d_zero
          end do
        end if
      end if

      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        sfs%tg(j,i) = xtsb%b0(j,i)
      end do
      !
      ! Initialize PBL Hgt
      !
      zpbl(:,:) = 500.0_rkx
      !
      ! Inizialize the surface atmospheric temperature
      !
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        sfs%tgbb(j,i) = sfs%tg(j,i)
      end do
      do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
        if ( mdsub%ldmsk(n,j,i) > 0 ) then
          lms%emisv(n,j,i) = lnd_sfcemiss
        else
          lms%emisv(n,j,i) = ocn_sfcemiss
        end if
      end do
      !
      ! Initialize surface parameters for aerosol scheme
      !
      if ( ichem == 1 ) then
        sfracv2d(:,:)  = d_half
        sfracb2d(:,:)  = d_half
      end if
      !
      ! Set the TKE variables for UW PBL to a default value
      !
      if ( idynamic == 3 ) then
        if ( ibltyp == 2 ) then
          mo_atm%tke(:,:,:) = tkemin
        else if ( ibltyp == 4 ) then
          atms%tkepbl(:,:,:) = tkemin
        else if ( ibltyp == 5 ) then
          atms%tkepbl(:,:,:) = tkemin
        end if
      else
        if ( ibltyp == 2 ) then
          atm1%tke(:,:,:) = tkemin
          atm2%tke(:,:,:) = tkemin
        else if ( ibltyp == 4 ) then
          atms%tkepbl = tkemin
        else if ( ibltyp == 5 ) then
          atms%tkepbl(:,:,:) = tkemin
        end if
      end if
      !
      ! Init the diurnal cycle SST scheme
      !
      if ( idcsst == 1 ) then
        do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
          lms%sst(n,j,i) = xtsb%b0(j,i)
          lms%tskin(n,j,i) = lms%sst(n,j,i)
          lms%deltas(n,j,i) = 0.001_rkx
          lms%tdeltas(n,j,i) = lms%sst(n,j,i) - lms%deltas(n,j,i)
        end do
      end if
      do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
        lms%um10(n,j,i) = 1.0_rkx
      end do
      !
      ! Some output fields rely on atms structure. The tropopause
      ! pressure in mkslice needs the day of the year, which zenitm
      ! sets only later.
      !
      calday = real(yeardayfrac(rcmtimer%idate),rkx)
      call mkslice
      !
      ! Init ozone
      !
      if ( iclimao3 == 1 ) then
        call updateo3(rcmtimer%idate,scenario)
      else
        call inito3
      end if

      if ( ipptls == 5 .and. ichem == 0 ) then
        !
        ! Initialize number concentrations
        !    cqn = Cloud condensation nuclei
        !    cqc = Cloud droplet number concentration
        !    cqr = Rain drop number concentration
        !
        if ( myid == iocpu ) then
          write(stdout, *) 'Reading CCN data to initialize model state'
          ccnread : block
            type(tccn_data) :: ccns
            type(h_interpolator) :: hint
            real(rkx), dimension(:,:), pointer, contiguous :: alon => null( )
            real(rkx), dimension(:,:), pointer, contiguous :: alat => null( )
            real(rkx), dimension(:,:,:), pointer, contiguous :: sccn => null( )
            real(rkx), dimension(:,:,:), pointer, contiguous :: iccn => null( )
            real(rkx), dimension(:,:,:), pointer, contiguous :: occn => null( )
#ifdef OPENACC
            real(rkx), dimension(:,:,:), pointer, contiguous :: temp => null( )
#endif
            real(rkx), dimension(:), pointer, contiguous :: altitude => null( )
            integer(ik4) :: nlev
            allocate(alon(jcross1:jcross2,icross1:icross2))
            allocate(alat(jcross1:jcross2,icross1:icross2))
            call grid_collect(mddom%xlon,alon,jce1,jce2,ice1,ice2)
            call grid_collect(mddom%xlat,alat,jce1,jce2,ice1,ice2)
            call read_ccn(ccns)
            call assignpnt(ccns%ccn,sccn,season_index(rcmtimer%idate))
            nlev = ccns%nlev
            altitude => ccns%altitude
            call bcast(nlev)
            call bcast(altitude)
            call h_interpolator_create(hint,ccns%lat,ccns%lon,alat,alon)
            allocate(iccn(jcross1:jcross2,icross1:icross2,nlev))
#ifdef OPENACC
            allocate(temp(jcross1:jcross2,icross1:icross2,nlev))
            call h_interpolate_cont(hint,sccn,iccn,temp, &
                    ccns%nlon,ccns%nlat,njcross,nicross,nlev)
            deallocate(temp)
#else
            call h_interpolate_cont(hint,sccn,iccn)
#endif
            call h_interpolator_destroy(hint)
            deallocate(ccns%lat,ccns%lon,ccns%ccn)
            deallocate(alon,alat)
            allocate(occn(jce1:jce2,ice1:ice2,nlev))
            call grid_distribute(iccn,occn,jce1,jce2,ice1,ice2,1,nlev)
            deallocate(iccn)
            allocate(tccn(jce1:jce2,ice1:ice2,kz))
            call intz1(tccn,occn,atms%za,altitude,mddom%ht, &
                     jce1,jce2,ice1,ice2,kz,nlev,0.7_rkx,0.4_rkx,0.7_rkx)
            deallocate(altitude)
            deallocate(occn)
          end block ccnread
        else
          ccnrecv : block
            real(rkx), dimension(:,:), pointer, contiguous :: alon => null( )
            real(rkx), dimension(:,:), pointer, contiguous :: alat => null( )
            real(rkx), dimension(:,:,:), pointer, contiguous :: iccn => null( )
            real(rkx), dimension(:,:,:), pointer, contiguous :: occn => null( )
            real(rkx), dimension(:), pointer, contiguous :: altitude => null( )
            integer :: nlev
            call grid_collect(mddom%xlon,alon,jce1,jce2,ice1,ice2)
            call grid_collect(mddom%xlat,alat,jce1,jce2,ice1,ice2)
            call bcast(nlev)
            allocate(altitude(nlev))
            call bcast(altitude)
            allocate(occn(jce1:jce2,ice1:ice2,1:nlev))
            call grid_distribute(iccn,occn,jce1,jce2,ice1,ice2,1,nlev)
            allocate(tccn(jce1:jce2,ice1:ice2,1:kz))
            call intz1(tccn,occn,atms%za,altitude,mddom%ht, &
                     jce1,jce2,ice1,ice2,kz,nlev,0.7_rkx,0.4_rkx,0.7_rkx)
            deallocate(altitude)
            deallocate(occn)
          end block ccnrecv
        end if
        if ( idynamic < 3 ) then
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
            atm1%qx(j,i,k,cqn) = tccn(j,i,k)*xpsb%b0(j,i)
            atm2%qx(j,i,k,cqn) = tccn(j,i,k)*xpsb%b0(j,i)
            atm1%qx(j,i,k,cqc) = 10.0_rkx*xpsb%b0(j,i)
            atm2%qx(j,i,k,cqc) = 10.0_rkx*xpsb%b0(j,i)
            atm1%qx(j,i,k,cqr) = 0.01_rkx*xpsb%b0(j,i)
            atm2%qx(j,i,k,cqr) = 0.01_rkx*xpsb%b0(j,i)
          end do
        else
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
            mo_atm%qx(j,i,k,cqn) = tccn(j,i,k)
            mo_atm%qx(j,i,k,cqc) = 10.0_rkx
            mo_atm%qx(j,i,k,cqr) = 0.01_rkx
          end do
        end if
        deallocate(tccn)
      end if
      !
      ! End of initial run case
      !
    else
      if ( ichem == 1 .and. ichecold == 1 ) then
        if ( myid == italk ) then
          write(stdout,*) 'Starting tracer run in a previous run with ichem==0'
        end if
        if ( ichem == 1 ) then
          sfracv2d(:,:)  = d_half
          sfracb2d(:,:)  = d_half
        end if
      end if
      !
      ! When restarting, read in the data saved from previous run
      !
      call read_savefile(rcmtimer%idate)
      !
      ! Comunicate the data to other processors
      !
      if ( do_parallel_save ) then
        if ( idynamic == 3 ) then
          do concurrent ( j = jde1:jde2, i = ice1:ice2, k = 1:kz )
            mo_atm%u(j,i,k) = atm_u_io(j,i,k)
          end do
          do concurrent ( j = jce1:jce2, i = ide1:ide2, k = 1:kz )
            mo_atm%v(j,i,k) = atm_v_io(j,i,k)
          end do
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
            mo_atm%w(j,i,k) = atm_w_io(j,i,k)
          end do
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
            mo_atm%t(j,i,k) = atm_t_io(j,i,k)
            mo_atm%pai(j,i,k) = atm_pai_io(j,i,k)
            mo_atm%dens(j,i,k) = atm_dens_io(j,i,k)
          end do
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz, n = 1:nqx )
            mo_atm%qx(j,i,k,n) = atm_qx_io(j,i,k,n)
          end do
          if ( ibltyp == 2 ) then
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
              mo_atm%tke(j,i,k) = atm_tke_io(j,i,k)
            end do
          end if
          if ( icldfrac == 8 ) then
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
              mo_atm%cfp(j,i,k) = atm_cfp_io(j,i,k)
            end do
          end if
          if ( ichem == 1 .and. ichecold == 0 ) then
            do concurrent ( j = jce1:jce2, i = ice1:ice2, &
                            k = 1:kz, n = 1:ntr )
              mo_atm%trac(j,i,k,n) = trac_io(j,i,k,n)
            end do
          end if
          do concurrent ( j = jce1:jce2, i = ice1:ice2 )
            sfs%psa(j,i) = ps_io(j,i)
          end do
        else
          do concurrent ( j = jde1:jde2, i = ide1:ide2, k = 1:kz )
            atm1%u(j,i,k) = atm1_u_io(j,i,k)
            atm1%v(j,i,k) = atm1_v_io(j,i,k)
            atm2%u(j,i,k) = atm2_u_io(j,i,k)
            atm2%v(j,i,k) = atm2_v_io(j,i,k)
          end do
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
            atm1%t(j,i,k) = atm1_t_io(j,i,k)
            atm2%t(j,i,k) = atm2_t_io(j,i,k)
          end do
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz, n = 1:nqx )
            atm1%qx(j,i,k,n) = atm1_qx_io(j,i,k,n)
            atm2%qx(j,i,k,n) = atm2_qx_io(j,i,k,n)
          end do
          if ( ibltyp == 2 ) then
            do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
              atm1%tke(j,i,k) = atm1_tke_io(j,i,k)
              atm2%tke(j,i,k) = atm2_tke_io(j,i,k)
            end do
          end if
          if ( ichem == 1 .and. ichecold == 0 ) then
            do concurrent ( j = jce1:jce2, i = ice1:ice2, &
                            k = 1:kz, n = 1:ntr )
              atm1%chi(j,i,k,n) = chia_io(j,i,k,n)
              atm2%chi(j,i,k,n) = chib_io(j,i,k,n)
            end do
          end if
          do concurrent ( j = jce1:jce2, i = ice1:ice2 )
            sfs%psa(j,i) = psa_io(j,i)
            sfs%psb(j,i) = psb_io(j,i)
          end do
        end if
        if ( ibltyp == 2 ) then
          kpbl = kpbl_io
        end if
        if ( ibltyp == 4 ) then
          atms%tkepbl = tke_pbl_io
        end if
        if ( ibltyp == 5 ) then
          atms%tkepbl = tke_pbl_io
        end if
        if ( idynamic == 2 ) then
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
            atm1%pp(j,i,k) = atm1_pp_io(j,i,k)
            atm2%pp(j,i,k) = atm2_pp_io(j,i,k)
          end do
          do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kzp1 )
            atm1%w(j,i,k) = atm1_w_io(j,i,k)
            atm2%w(j,i,k) = atm2_w_io(j,i,k)
          end do
        end if
        sfs%hfx = hfx_io
        sfs%qfx = qfx_io
        sfs%tgbb = tgbb_io
        sfs%zo = zo_io
        if ( iocncpl == 1 .or. iwavcpl == 1 ) then
          sfs%dtrnof = dtrnof_io
        end if
        sfs%uvdrag = uvdrag_io
        sfs%ram1 = ram_io
        sfs%rah1 = rah_io
        sfs%br = br_io
        sfs%q2m = q2m_io
        sfs%u10m = u10m_io
        sfs%v10m = v10m_io
        sfs%w10m = w10m_io
        sfs%ustar = ustar_io
        heatrt = heatrt_io
        if ( iclimao3 == 0 ) then
          o3prof = o3prof_io
        end if
        zpbl = zpbl_io
        if ( any(icup == 4) ) then
          cbmf2d = cbmf2d_io
        end if
        if ( lcuforcing ) then
          cutpbl = cutpbl_io
          cuqpbl = cuqpbl_io
          cutdyn = cutdyn_io
          cuqdyn = cuqdyn_io
        end if
        if ( any(icup == 6) .or. any(icup == 5) ) then
          avg_ww = cu_avg_ww_io
        end if
        if ( irrtm == 0 ) then
          absemin = absemin_io
        end if
        lms%sw = sw_io
#ifdef CLM45
        if ( ichem == 1 .and. ichecold == 0 ) then
          tsoi = tsoi_io
          sw_vol = swvol_io
        end if
#else
        lms%gwet = gwet_io
        lms%ldew = ldew_io
        lms%taf = taf_io
#endif
#ifdef ECLM
        if ( ichem == 1 .and. ichecold == 0 ) then
          tsoi = tsoi_io
          sw_vol = swvol_io
        end if
#endif
        lms%tgrd = tgrd_io
        lms%tgbrd = tgbrd_io
        lms%tlef = tlef_io
        lms%sncv = sncv_io
        lms%sfice = sfice_io
        if ( iseaice == 1 .or. lakemod == 1 ) then
          lms%snwm = snwm_io
        end if
        lms%snag = snag_io
        lms%emisv = emisv_io
        lms%um10 = um10_io
        lms%swdiralb = swdiralb_io
        lms%swdifalb = swdifalb_io
        lms%lwdiralb = lwdiralb_io
        lms%lwdifalb = lwdifalb_io
        do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
          mdsub%ldmsk(n,j,i) = ldmsk1_io(n,j,i)
        end do
        if ( ioasiscpl == 1 ) then
          solvs = solvs_io
          solvsd = solvsd_io
          solvl = solvl_io
          solvld = solvld_io
          flw = flw_io
          flwd = flwd_io
          fsw = fsw_io
          sinc = sinc_io
        end if
        mddom%ldmsk = ldmsk_io
        if ( lakemod == 1 ) then
          lms%eta = eta_io
          lms%hi = hi_io
          lms%tlake = tlak_io
        end if
        if ( idcsst == 1 ) then
          lms%tskin = tskin_io
          lms%deltas = deltas_io
          lms%tdeltas = tdeltas_io
        end if
        if ( idynamic == 1 ) then
          dstor(jde1:jde2,ide1:ide2,:) = dstor_io(jde1:jde2,ide1:ide2,:)
          hstor(jde1:jde2,ide1:ide2,:) = hstor_io(jde1:jde2,ide1:ide2,:)
        end if
        if ( ichem == 1 .and. ichecold == 0 ) then
          rainout = rainout_io
          washout = washout_io
          remdrd = remdrd_io
          ssw2da = ssw2da_io
#if defined(CLM45) || defined(ECLM)
          dustflx_clm = duflux_io
          voc_em_clm = voflux_io
#else
          svegfrac2d = svegfrac2d_io
#endif
          sfracb2d = sfracb2d_io
          sfracs2d = sfracs2d_io
          sxlai2d = sxlai2d_io
          cra = cra_io
          if ( iaerosol == 1 .and. iindirect == 2 ) then
            ccn = ccn_io
          end if
          if ( ichdrdepo == 2 ) then
            drydepv = drydepv_io
            if ( ibltyp == 2 ) then
              chifxuw = chifxuw_io
            end if
          end if
#ifdef CLM45
          wetdepflx = wetdepflx_io
          drydepflx = drydepflx_io
#endif
        end if
        if ( islab_ocean == 1 .and. do_restore_sst ) then
          qflux_restore_sst = qflux_restore_sst_io
        end if
      else
        if ( idynamic == 3 ) then
          call grid_distribute(atm_u_io,mo_atm%u,jde1,jde2,ice1,ice2,1,kz)
          call grid_distribute(atm_v_io,mo_atm%v,jce1,jce2,ide1,ide2,1,kz)
          call grid_distribute(atm_w_io,mo_atm%w,jce1,jce2,ice1,ice2,1,kzp1)
          call grid_distribute(atm_t_io,mo_atm%t,jce1,jce2,ice1,ice2,1,kz)
          call grid_distribute(atm_pai_io,mo_atm%pai,jce1,jce2,ice1,ice2,1,kz)
          call grid_distribute(atm_dens_io,mo_atm%dens, &
                               jce1,jce2,ice1,ice2,1,kz)
          call grid_distribute(atm_qx_io,mo_atm%qx, &
                               jce1,jce2,ice1,ice2,1,kz,1,nqx)
          if ( ibltyp == 2 ) then
            call grid_distribute(atm_tke_io,mo_atm%tke, &
                                 jce1,jce2,ice1,ice2,1,kzp1)
          end if
          if ( icldfrac == 8 ) then
            call grid_distribute(atm_cfp_io,mo_atm%cfp, &
                                 jce1,jce2,ice1,ice2,1,kz)
          end if
          if ( ichem == 1 .and. ichecold == 0 ) then
            call grid_distribute(trac_io,mo_atm%trac, &
                                 jce1,jce2,ice1,ice2,1,kz,1,ntr)
          end if
          call grid_distribute(ps_io,sfs%psa,jce1,jce2,ice1,ice2)
        else
          call grid_distribute(atm1_u_io,atm1%u,jde1,jde2,ide1,ide2,1,kz)
          call grid_distribute(atm1_v_io,atm1%v,jde1,jde2,ide1,ide2,1,kz)
          call grid_distribute(atm1_t_io,atm1%t,jce1,jce2,ice1,ice2,1,kz)
          call grid_distribute(atm1_qx_io,atm1%qx, &
                               jce1,jce2,ice1,ice2,1,kz,1,nqx)
          call grid_distribute(atm2_u_io,atm2%u,jde1,jde2,ide1,ide2,1,kz)
          call grid_distribute(atm2_v_io,atm2%v,jde1,jde2,ide1,ide2,1,kz)
          call grid_distribute(atm2_t_io,atm2%t,jce1,jce2,ice1,ice2,1,kz)
          call grid_distribute(atm2_qx_io,atm2%qx, &
                               jce1,jce2,ice1,ice2,1,kz,1,nqx)
          if ( ibltyp == 2 ) then
            call grid_distribute(atm1_tke_io,atm1%tke, &
                                 jce1,jce2,ice1,ice2,1,kzp1)
            call grid_distribute(atm2_tke_io,atm2%tke, &
                                 jce1,jce2,ice1,ice2,1,kzp1)
          end if
          if ( ichem == 1 .and. ichecold == 0 ) then
            call grid_distribute(chia_io,atm1%chi, &
                                 jce1,jce2,ice1,ice2,1,kz,1,ntr)
            call grid_distribute(chib_io,atm2%chi, &
                                 jce1,jce2,ice1,ice2,1,kz,1,ntr)
          end if
          call grid_distribute(psa_io,sfs%psa,jce1,jce2,ice1,ice2)
          call grid_distribute(psb_io,sfs%psb,jce1,jce2,ice1,ice2)
        end if
        if ( ibltyp == 2 ) then
          call grid_distribute(kpbl_io,kpbl,jci1,jci2,ici1,ici2)
        end if
        if ( ibltyp == 4 ) then
          call grid_distribute(tke_pbl_io,atms%tkepbl, &
                               jci1,jci2,ici1,ici2,1,kz)
        end if
        if ( ibltyp == 5 ) then
          call grid_distribute(tke_pbl_io,atms%tkepbl, &
                               jci1,jci2,ici1,ici2,1,kz)
        end if
        if ( idynamic == 2 ) then
          call grid_distribute(atm1_w_io,atm1%w,jce1,jce2,ice1,ice2,1,kzp1)
          call grid_distribute(atm2_w_io,atm2%w,jce1,jce2,ice1,ice2,1,kzp1)
          call grid_distribute(atm1_pp_io,atm1%pp,jce1,jce2,ice1,ice2,1,kz)
          call grid_distribute(atm2_pp_io,atm2%pp,jce1,jce2,ice1,ice2,1,kz)
        end if
        call grid_distribute(hfx_io,sfs%hfx,jci1,jci2,ici1,ici2)
        call grid_distribute(qfx_io,sfs%qfx,jci1,jci2,ici1,ici2)
        call grid_distribute(tgbb_io,sfs%tgbb,jci1,jci2,ici1,ici2)
        call grid_distribute(zo_io,sfs%zo,jci1,jci2,ici1,ici2)
        if ( iocncpl == 1 .or. iwavcpl == 1 ) then
          call grid_distribute(dtrnof_io,sfs%dtrnof,jci1,jci2,ici1,ici2)
        end if
        call grid_distribute(uvdrag_io,sfs%uvdrag,jci1,jci2,ici1,ici2)
        call grid_distribute(ram_io,sfs%ram1,jci1,jci2,ici1,ici2)
        call grid_distribute(rah_io,sfs%rah1,jci1,jci2,ici1,ici2)
        call grid_distribute(br_io,sfs%br,jci1,jci2,ici1,ici2)
        call grid_distribute(q2m_io,sfs%q2m,jci1,jci2,ici1,ici2)
        call grid_distribute(u10m_io,sfs%u10m,jci1,jci2,ici1,ici2)
        call grid_distribute(v10m_io,sfs%v10m,jci1,jci2,ici1,ici2)
        call grid_distribute(w10m_io,sfs%w10m,jci1,jci2,ici1,ici2)
        call grid_distribute(ustar_io,sfs%ustar,jci1,jci2,ici1,ici2)
        call grid_distribute(heatrt_io,heatrt,jci1,jci2,ici1,ici2,1,kz)
        if ( iclimao3 == 0 ) then
          call grid_distribute(o3prof_io,o3prof,jci1,jci2,ici1,ici2,1,kzp1)
        end if
        call grid_distribute(zpbl_io,zpbl,jci1,jci2,ici1,ici2)
        if ( any(icup == 4) ) then
          call grid_distribute(cbmf2d_io,cbmf2d,jci1,jci2,ici1,ici2)
        end if
        if ( lcuforcing ) then
          call grid_distribute(cutpbl_io,cutpbl,jci1,jci2,ici1,ici2,1,kz)
          call grid_distribute(cuqpbl_io,cuqpbl,jci1,jci2,ici1,ici2,1,kz)
          call grid_distribute(cutdyn_io,cutdyn,jci1,jci2,ici1,ici2,1,kz)
          call grid_distribute(cuqdyn_io,cuqdyn,jci1,jci2,ici1,ici2,1,kz)
        end if
        if ( any(icup == 6) .or. any(icup == 5 ) ) then
          call grid_distribute(cu_avg_ww_io,avg_ww,jci1,jci2,ici1,ici2,1,kz)
        end if
        if ( irrtm == 0 ) then
          call grid_distribute(absemin_io,absemin, &
                               jci1,jci2,ici1,ici2,1,10*kz+3)
        end if
        call subgrid_distribute(sw_io,lms%sw,jci1,jci2, &
                                ici1,ici2,1,num_soil_layers)
#ifdef CLM45
        if ( ichem == 1 .and. ichecold == 0 ) then
          call grid_distribute(tsoi_io,tsoi,jci1,jci2, &
                               ici1,ici2,1,num_soil_layers)
          call grid_distribute(swvol_io,sw_vol,jci1,jci2, &
                               ici1,ici2,1,num_soil_layers)
        end if
#else
        call subgrid_distribute(gwet_io,lms%gwet,jci1,jci2,ici1,ici2)
        call subgrid_distribute(ldew_io,lms%ldew,jci1,jci2,ici1,ici2)
        call subgrid_distribute(taf_io,lms%taf,jci1,jci2,ici1,ici2)
#endif
#ifdef ECLM
        if ( ichem == 1 .and. ichecold == 0 ) then
          call grid_distribute(tsoi_io,tsoi,jci1,jci2, &
                               ici1,ici2,1,oasis_nlevsoi)
          call grid_distribute(swvol_io,sw_vol,jci1,jci2, &
                               ici1,ici2,1,oasis_nlevsoi)
        end if
#endif
        call subgrid_distribute(tgrd_io,lms%tgrd,jci1,jci2,ici1,ici2)
        call subgrid_distribute(tgbrd_io,lms%tgbrd,jci1,jci2,ici1,ici2)
        call subgrid_distribute(tlef_io,lms%tlef,jci1,jci2,ici1,ici2)
        call subgrid_distribute(sncv_io,lms%sncv,jci1,jci2,ici1,ici2)
        call subgrid_distribute(sfice_io,lms%sfice,jci1,jci2,ici1,ici2)
        if ( iseaice == 1 .or. lakemod == 1 ) then
          call subgrid_distribute(snwm_io,lms%snwm,jci1,jci2,ici1,ici2)
        end if
        call subgrid_distribute(snag_io,lms%snag,jci1,jci2,ici1,ici2)
        call subgrid_distribute(emisv_io,lms%emisv,jci1,jci2,ici1,ici2)
        call subgrid_distribute(um10_io,lms%um10,jci1,jci2,ici1,ici2)
        call subgrid_distribute(swdiralb_io,lms%swdiralb,jci1,jci2,ici1,ici2)
        call subgrid_distribute(swdifalb_io,lms%swdifalb,jci1,jci2,ici1,ici2)
        call subgrid_distribute(lwdiralb_io,lms%lwdiralb,jci1,jci2,ici1,ici2)
        call subgrid_distribute(lwdifalb_io,lms%lwdifalb,jci1,jci2,ici1,ici2)
        call subgrid_distribute(ldmsk1_io,mdsub%ldmsk,jci1,jci2,ici1,ici2)
        if ( ioasiscpl == 1 ) then
          call grid_distribute(solvs_io,solvs,jci1,jci2,ici1,ici2)
          call grid_distribute(solvsd_io,solvsd,jci1,jci2,ici1,ici2)
          call grid_distribute(solvl_io,solvl,jci1,jci2,ici1,ici2)
          call grid_distribute(solvld_io,solvld,jci1,jci2,ici1,ici2)
          call grid_distribute(flw_io,flw,jci1,jci2,ici1,ici2)
          call grid_distribute(fsw_io,fsw,jci1,jci2,ici1,ici2)
          call grid_distribute(flwd_io,flwd,jci1,jci2,ici1,ici2)
          call grid_distribute(sinc_io,sinc,jci1,jci2,ici1,ici2)
        end if
        call grid_distribute(ldmsk_io,mddom%ldmsk,jci1,jci2,ici1,ici2)
        if ( lakemod == 1 ) then
          call subgrid_distribute(eta_io,lms%eta,jci1,jci2,ici1,ici2)
          call subgrid_distribute(hi_io,lms%hi,jci1,jci2,ici1,ici2)
          call subgrid_distribute(tlak_io,lms%tlake, &
                                  jci1,jci2,ici1,ici2,1,ndpmax)
        endif
        if ( idcsst == 1 ) then
          call subgrid_distribute(tskin_io,lms%tskin,jci1,jci2,ici1,ici2)
          call subgrid_distribute(deltas_io,lms%deltas,jci1,jci2,ici1,ici2)
          call subgrid_distribute(tdeltas_io,lms%tdeltas,jci1,jci2,ici1,ici2)
        end if
        if ( idynamic == 1 ) then
          call grid_distribute(dstor_io,dstor,jde1,jde2,ide1,ide2,1,nsplit)
          call grid_distribute(hstor_io,hstor,jde1,jde2,ide1,ide2,1,nsplit)
        end if
        if ( ichem == 1 .and. ichecold == 0 ) then
          call grid_distribute(rainout_io,rainout, &
                               jci1,jci2,ici1,ici2,1,kz,1,ntr)
          call grid_distribute(washout_io,washout, &
                               jci1,jci2,ici1,ici2,1,kz,1,ntr)
          call grid_distribute(remdrd_io,remdrd,jci1,jci2,ici1,ici2,1,ntr)
          call grid_distribute(ssw2da_io,ssw2da,jci1,jci2,ici1,ici2)
#if defined(CLM45) || defined(ECLM)
          call grid_distribute(duflux_io,dustflx_clm,jci1,jci2,ici1,ici2,1,4)
          call grid_distribute(voflux_io,voc_em_clm,jci1,jci2,ici1,ici2,1,ntr)
#else
          call grid_distribute(svegfrac2d_io,svegfrac2d,jci1,jci2,ici1,ici2)
#endif
          call grid_distribute(sfracb2d_io,sfracb2d,jci1,jci2,ici1,ici2)
          call grid_distribute(sfracs2d_io,sfracs2d,jci1,jci2,ici1,ici2)
          call grid_distribute(sxlai2d_io,sxlai2d,jci1,jci2,ici1,ici2)
          call grid_distribute(cra_io,cra,jci1,jci2,ici1,ici2)
          if ( iaerosol == 1 .and. iindirect == 2 ) then
            call grid_distribute(ccn_io,ccn,jci1,jci2,ici1,ici2,1,kz)
          end if
          if ( ichdrdepo == 2 ) then
            call grid_distribute(drydepv_io,drydepv, &
                                 jci1,jci2,ici1,ici2,1,ntr)
            if ( ibltyp == 2 ) then
              call grid_distribute(chifxuw_io,chifxuw, &
                                   jci1,jci2,ici1,ici2,1,ntr)
            end if
          end if
#ifdef CLM45
          call grid_distribute(wetdepflx_io,wetdepflx, &
                               jci1,jci2,ici1,ici2,1,ntr)
          call grid_distribute(drydepflx_io,drydepflx, &
                               jci1,jci2,ici1,ici2,1,ntr)
#endif
        end if
      end if

      !
      ! Absorptivity/emissivity tables of the last update
      !
      call rebuild_radiation_tables

      if ( myid == italk .and. iclimao3 == 0 ) then
        ozprnt = real(o3prof(jci1,ici1,:),rkx)
        call vprntv(ozprnt,kzp1,'Ozone profiles restart')
      end if

      if ( idynamic /= 3 ) then
        call exchange(sfs%psb,idif,jce1,jce2,ice1,ice2)
        call exchange(sfs%psa,1,jce1,jce2,ice1,ice2)
        call psc2psd(sfs%psa,sfs%psdota)
        call psc2psd(sfs%psb,sfs%psdotb)
        call exchange(sfs%psdota,1,jde1,jde2,ide1,ide2)
        call exchange(sfs%psdotb,idif,jde1,jde2,ide1,ide2)
      end if

      if ( idynamic == 2 ) then
        do concurrent ( j = jce1:jce2, i = ice1:ice2 )
          sfs%psc(j,i) = sfs%psa(j,i)
        end do
      end if
      rdnnsg = d_one/real(nnsg,rkx)
      aldirs = sum(lms%swdiralb,1)*rdnnsg
      aldirl = sum(lms%lwdiralb,1)*rdnnsg
      aldifs = sum(lms%swdifalb,1)*rdnnsg
      aldifl = sum(lms%lwdifalb,1)*rdnnsg
      albvs = sum(lms%swalb,1)*rdnnsg
      albvl = sum(lms%lwalb,1)*rdnnsg
      sfs%tg = sum(lms%tgrd,1)*rdnnsg

      call bcast(declin)
      call bcast(solcon)

      if ( islab_ocean == 1 .and. do_restore_sst ) then
        call grid_distribute(qflux_restore_sst_io,qflux_restore_sst, &
          jci1,jci2,ici1,ici2,1,12)
        call bcast(stepcount)
      end if
      if ( idynamic == 2 .and. ifupr == 1 ) then
        call bcast(tmask)
      end if

      if ( debug_level > 0 ) then
        call bcast(dryini)
        call bcast(watini)
        call bcast(dryerror)
        call bcast(waterror)
      end if
      !
      ! Init boundary
      !
      if ( irceideal /= 1 ) then
        call init_bdy
      end if
      !
      ! Report success
      !
      if ( myid == italk ) then
        write(stdout,*) 'Successfully read restart file at time = ', &
                rcmtimer%str( )
      end if
      !
      ! Setup all timeseps for a restart
      !
      dtbat = dtsrf
      if ( idynamic /= 3 ) then
        dt = dt2
        rdt = d_one/dt
        dtsq = dt*dt
        dtcb = dt*dt*dt
      end if
      !
      ! End of restart phase
      !
    end if

    if ( idynamic == 3 ) then
      call init_moloch
    end if

    if ( idynamic == 1 ) then
      do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
        atm1%pr(j,i,k) = (hsigma(k)*sfs%psa(j,i) + ptop)*d_1000
        atm2%pr(j,i,k) = (hsigma(k)*sfs%psb(j,i) + ptop)*d_1000
      end do
    else if ( idynamic == 2 ) then
      do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
        atm1%pr(j,i,k) = atm0%pr(j,i,k) + atm1%pp(j,i,k)/sfs%psa(j,i)
        atm2%pr(j,i,k) = atm0%pr(j,i,k) + atm2%pp(j,i,k)/sfs%psb(j,i)
      end do
      do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
        atm1%rho(j,i,k) = atm1%pr(j,i,k) /        &
                (rgas*atm1%t(j,i,k)/sfs%psa(j,i) *    &
                (d_one+ep1*atm1%qx(j,i,k,iqv)/sfs%psa(j,i)))
      end do
    else if ( idynamic == 3 ) then
      do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
        mo_atm%p(j,i,k) = (mo_atm%pai(j,i,k)**cpovr) * p00
      end do
      do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
        mo_atm%qs(j,i,k) = pfwsat(mo_atm%t(j,i,k),mo_atm%p(j,i,k))
        mo_atm%rho(j,i,k) = mo_atm%p(j,i,k)/(rgas*mo_atm%t(j,i,k))
      end do
      call moloch_tvirt
      do concurrent ( j = jce1:jce2, i = ice1:ice2 )
        mo_atm%pf(j,i,kzp1) = sfs%psa(j,i)
      end do
      do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 2:kz )
        mo_atm%pf(j,i,k) = p00 * &
              (d_half*(mo_atm%pai(j,i,k)+mo_atm%pai(j,i,k-1)))**cpovr
      end do
      ! Top pressure
      if ( mo_lcap ) then
        do concurrent ( j = jce1:jce2, i = ice1:ice2 )
          mo_atm%pf(j,i,1) = mo_atm%p(j,i,1) - egrav * mo_atm%rho(j,i,1) * &
                        (mo_atm%zetaf(j,i,1)-mo_atm%zeta(j,i,1))
        end do
      else
        do concurrent ( j = jce1:jce2, i = ice1:ice2 )
          mo_atm%pf(j,i,1) = mo_atm%p(j,i,1)**2/mo_atm%pf(j,i,2)
        end do
      end if
    end if

    if ( irceideal == 1 ) then
      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        ptrop(j,i) = 10000.0_rkx
      end do
    end if

    if ( .not. ifrest ) then
      if ( any(icup == 6)  .or. any(icup == 5) ) then
        if ( idynamic == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            if ( cuscheme(j,i) == 6 ) then
              avg_ww(j,i,k) = 0.5_rkx * &
                    (atm1%w(j,i,k) + atm1%w(j,i,k+1)) / sfs%psa(j,i)
            end if
            if ( cuscheme(j,i) == 5 ) then
              avg_ww(j,i,k) = -0.5_rkx * egrav * atm1%rho(j,i,k) * &
                    (atm1%w(j,i,k) + atm1%w(j,i,k+1)) / sfs%psa(j,i)
            end if
          end do
        end if
      end if
    end if
    !
    ! The following allows to change landuse on restart.
    !
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      mddom%iveg(j,i) = nint(mddom%lndcat(j,i))
      mddom%itex(j,i) = nint(mddom%lndtex(j,i))
    end do
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      mdsub%iveg(n,j,i) = nint(mdsub%lndcat(n,j,i))
      mdsub%itex(n,j,i) = nint(mdsub%lndtex(n,j,i))
    end do
    !
    ! Initialize solar elevation (zenith angle)
    !
    call zenitm(mddom%xlat,mddom%xlon,coszrs)
    !
    ! Initialize the Surface Model
    !
    if ( idynamic == 3 ) then
      np = real(njcross*nicross,rk8)
      call reproducible_sumall(mo_atm%zeta,jce1,jce2,ice1,ice2,gmeanz)
      gmeanz(:) = gmeanz(:)/np
      ! Sponge layer at the top of the atmosphere
      do concurrent ( k = 1:kz )
        if ( gmeanz(k) < 18000.0_rkx ) then
          ffilt(k) = d_zero
        else
          if ( mo_lcap ) then
            zzi = (gmeanz(k)-18000.0_rkx)/(mo_ztop-18000.0_rkx)
          else
            zzi = (gmeanz(k)-18000.0_rkx)/(rayzd-18000.0_rkx)
          end if
          ffilt(k) = mo_zfilt_fac*sin(d_half*mathpi*zzi)**2
        end if
      end do
    end if
    call initialize_surface_model
    if ( idynamic /= 3 ) then
      call initialize_diffusion
      if ( idynamic == 2 ) then
        call init_sound
      end if
    end if
    !
    ! RRTM_SW gas / abs constant initialisation
    !
    if ( irrtm == 1 ) then
      call rrtmg_sw_ini(real(cpd,rk8), &
        trim(inpglob)//pthsep//'RRTM'//pthsep//'rrtmg_sw.nc')
      call rrtmg_lw_ini(real(cpd,rk8), &
        trim(inpglob)//pthsep//'RRTM'//pthsep//'rrtmg_lw.nc')
    end if
    !
    ! chemistry initialisation
    !
    if ( ichem == 1 ) then
      call start_chem
    end if

#ifdef DEBUG
    call time_end(subroutine_name,idindx)
#endif

  end subroutine init

  !
  ! MOLOCH virtual temperature with the condensate loading and virtual
  ! potential temperature, as computed by the model at the end of each
  ! time step (temp_to_tvirt in mod_moloch).
  !
  subroutine moloch_tvirt
    implicit none
    integer(ik4) :: i, j, k
    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
      mo_atm%tvirt(j,i,k) = mo_atm%t(j,i,k) * &
             (d_one + ep1*mo_atm%qx(j,i,k,iqv) - &
              mo_atm%qx(j,i,k,iqc) - mo_atm%qx(j,i,k,iqi) - &
              mo_atm%qx(j,i,k,iqr) - mo_atm%qx(j,i,k,iqs))
    end do
    do concurrent ( j = jce1:jce2, i = ice1:ice2, k = 1:kz )
      mo_atm%tetav(j,i,k) = mo_atm%tvirt(j,i,k)/mo_atm%pai(j,i,k)
    end do
  end subroutine moloch_tvirt

  subroutine uvstagtox(u,v,ux,vx)
    implicit none
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: u, v
    real(rkx), intent(inout), dimension(:,:,:), pointer, contiguous :: ux, vx
    integer(ik4) :: i, j, k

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
  end subroutine uvstagtox

end module mod_init

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
