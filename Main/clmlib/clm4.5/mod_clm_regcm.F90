module mod_clm_regcm
  use mod_date, only : lfdomonth, lmidnight, ndaypm, rcm_time_and_date, &
    rcm_time_interval, split_idate, tochar, tochar10, yeardayfrac, yearpoint, &
    assignment(=), operator(+), operator(-), operator(/=), operator(<), &
    operator(<=), operator(==), operator(>), operator(>=)
  use mod_stdio, only : stderr, stdout
  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_dynparam, only : debug_level, ici1, ici2, icross1, icross2, &
    inpglob, iy, iym1, jci1, jci2, jcross1, jcross2, myid, nnsg, &
    pthsep, savfrq
#ifdef CLM45
  use mod_dynparam, only : enable_megan_emission
#endif
  use mod_kdinterp, only : h_interpolate_nn, h_interpolator, &
    h_interpolator_create
  use mod_runparams, only : alarm_out_sav, alarm_out_srf, declin, dtsec, &
    dtsrf, eccen, ibchb, ibchl, ich4, ichbion, ichdustemd, ichem, ichsursrc, &
    iisop, ino, &
    iochb, iochl, isnowdark, lambm0, mvelpp, nbchl, nochl, obliqr, rcmtimer, &
    rhmax, rhmin, syncro_rad, syncro_srf
  use mod_ipcc_scenario, only : ghg_gridded, ghgval, igh_co2, igh_ch4
  use mod_memutil, only : getmem
  use mod_mppparam, only : bcast, glb_c2l_gs, glb_c2l_ss, glb_l2c_ss, &
    glb_l2c_ss2, glb_l2c_ss4, grid_collect, grid_distribute, iocpu, italk, &
    lndcomm, subgrid_mask_mean
  use mod_ensemble, only : random_pick
  use mod_mpmessage, only : fatal
  use mod_constants, only : d_zero, egrav, ep2, lrate, regrav, rgas, &
    rovcp, rtice, rtwat, rtwat_rtice_r, rwat, secpd, tzero, vonkar, wlhs, wlhv
  use mod_sunorbit, only : orb_decl
  use mod_regcm_types, only : lm_exchange, lm_state
  use mod_clm_initialize, only : initialize1, initialize2
  use mod_clm_driver, only : clm_drv
  use mod_clm_varctl, only : use_c13, co2_ppmv, tcrit, nextdate
  use mod_clm_varctl, only : ndep_nochem, luse_cru, crufile, lcru_rand
  use mod_clm_varpar, only : nlevsoi
  use mod_clm_varcon, only : o2_molar_const, c13ratio, tfrz, sb
  use mod_clm_atmlnd, only : clm_a2l, clm_l2a, adomain
  use mod_clm_decomp, only : procinfo, get_proc_bounds
  use mod_clm_megan, only : shr_megan_mechcomps, shr_megan_mechcomps_n
  use mod_clm_drydep, only : n_drydep
  use netcdf
  implicit none

  private

  save

  public :: initclm45, runclm45, albedoclm45
  public :: initsaclm45, runsaclm45

  real(rkx), dimension(:), pointer, contiguous :: glon, glat
  real(rkx), dimension(:), pointer, contiguous :: ihfac
  real(rkx), dimension(:,:), pointer, contiguous :: temps
  real(rkx), dimension(:,:), pointer, contiguous :: alon, alat
  real(rkx), dimension(:,:), pointer, contiguous :: rcp
  real(rkx), dimension(:,:), pointer, contiguous :: crupre, acp0, acp1, acp2
  real(rk8), dimension(:,:,:), pointer, contiguous :: emis2d
  ! Greenhouse gases of the driving GCM on the model grid
  real(rkx), dimension(:,:), pointer, contiguous :: ghg2d => null()
  real(rk8), dimension(:), pointer, contiguous :: ghgco2 => null()
  real(rk8), dimension(:), pointer, contiguous :: ghgch4 => null()

  type(h_interpolator) :: hint

  ! Height of each land subgrid point above the area weighted mean height
  ! of the land subgrid points of its cell (m), for the downscaling of the
  ! forcing to the subgrid (nsg > 1)
  real(rk8), dimension(:), pointer, contiguous :: dzsg => null()
  real(rkx), dimension(:,:), pointer, contiguous :: hsg => null()
  ! Temperature range (K above tfrz) of the rain-snow ramp used to move
  ! the precipitation phase with the downscaled temperature
  real(rk8), parameter :: tramp = 2.0_rk8

  contains

  subroutine initsaclm45(lm)
    implicit none
    type(lm_exchange), intent(inout) :: lm
    integer(ik4) :: begg, endg
    character(len=64) :: rdate

    call getmem(temps,jci1,jci2,ici1,ici2,'initclm45:temps')
    if ( ichem == 1 ) then
      call getmem(emis2d,1,nnsg,jci1,jci2,ici1,ici2,'initclm45:emis2d')
    end if

    allocate(adomain%xlon(lndcomm%linear_npoint_sg(myid+1)))
    allocate(adomain%xlat(lndcomm%linear_npoint_sg(myid+1)))
    allocate(adomain%topo(lndcomm%linear_npoint_sg(myid+1)))
    allocate(adomain%area(lndcomm%linear_npoint_sg(myid+1)))

    call glb_c2l_ss(lndcomm,lm%xlat1,adomain%xlat)
    call glb_c2l_ss(lndcomm,lm%xlon1,adomain%xlon)
    call glb_c2l_ss(lndcomm,lm%ht1,adomain%topo)
    call glb_c2l_ss(lndcomm,lm%area1,adomain%area)
    adomain%topo = adomain%topo*regrav

    nextdate = rcmtimer%idate

    call initialize1( )

    call get_proc_bounds(begg,endg)

    deallocate(adomain%topo)
    deallocate(adomain%area)
    deallocate(adomain%xlon)
    deallocate(adomain%xlat)
    allocate(adomain%tgrd(begg:endg))
    allocate(adomain%itex(begg:endg))
    allocate(adomain%topo(begg:endg))
    allocate(adomain%area(begg:endg))
    allocate(adomain%xlon(begg:endg))
    allocate(adomain%xlat(begg:endg))
    call glb_c2l_gs(lndcomm,lm%tg,adomain%tgrd)
    call glb_c2l_ss(lndcomm,lm%ht1,adomain%topo)
    call glb_c2l_ss(lndcomm,lm%area1,adomain%area)
    call glb_c2l_ss(lndcomm,lm%xlat1,adomain%xlat)
    call glb_c2l_ss(lndcomm,lm%xlon1,adomain%xlon)
    adomain%topo = adomain%topo*regrav
    call subgrid_height(lm)
    call glb_c2l_ss(lndcomm,lm%itex1,adomain%itex)
    where ( adomain%itex == 14 )
      adomain%itex = 17
    end where

    write(rdate,'(a)') tochar10(rcmtimer%idate)
    call initialize2(rdate)

  end subroutine initsaclm45

  subroutine initclm45(lm,lms)
    implicit none
    type(lm_exchange), intent(inout) :: lm
    type(lm_state), intent(inout) :: lms
    integer(ik4) :: i, j, n, begg, endg
    character(len=64) :: rdate

    call getmem(temps,jci1,jci2,ici1,ici2,'initclm45:temps')
    if ( ichem == 1 ) then
      call getmem(emis2d,1,nnsg,jci1,jci2,ici1,ici2,'initclm45:emis2d')
    end if

    allocate(adomain%xlon(lndcomm%linear_npoint_sg(myid+1)))
    allocate(adomain%xlat(lndcomm%linear_npoint_sg(myid+1)))
    allocate(adomain%topo(lndcomm%linear_npoint_sg(myid+1)))
    allocate(adomain%area(lndcomm%linear_npoint_sg(myid+1)))

    call glb_c2l_ss(lndcomm,lm%xlat1,adomain%xlat)
    call glb_c2l_ss(lndcomm,lm%xlon1,adomain%xlon)
    call glb_c2l_ss(lndcomm,lm%ht1,adomain%topo)
    call glb_c2l_ss(lndcomm,lm%area1,adomain%area)
    adomain%topo = adomain%topo*regrav

    nextdate = rcmtimer%idate

    call initialize1( )

    call get_proc_bounds(begg,endg)

    deallocate(adomain%topo)
    deallocate(adomain%area)
    deallocate(adomain%xlon)
    deallocate(adomain%xlat)
    allocate(adomain%tgrd(begg:endg))
    allocate(adomain%itex(begg:endg))
    allocate(adomain%topo(begg:endg))
    allocate(adomain%area(begg:endg))
    allocate(adomain%xlon(begg:endg))
    allocate(adomain%xlat(begg:endg))
    call glb_c2l_gs(lndcomm,lm%tg,adomain%tgrd)
    call glb_c2l_ss(lndcomm,lm%ht1,adomain%topo)
    call glb_c2l_ss(lndcomm,lm%area1,adomain%area)
    call glb_c2l_ss(lndcomm,lm%xlat1,adomain%xlat)
    call glb_c2l_ss(lndcomm,lm%xlon1,adomain%xlon)
    adomain%topo = adomain%topo*regrav
    call subgrid_height(lm)
    call glb_c2l_ss(lndcomm,lm%itex1,adomain%itex)
    where ( adomain%itex == 14 )
      adomain%itex = 17
    end where

    write(rdate,'(a)') tochar10(rcmtimer%idate)
    call initialize2(rdate)

    if ( rcmtimer%start( ) ) then
      do i = ici1, ici2
        do j = jci1, jci2
          do n = 1, nnsg
            if ( lm%ldmsk1(n,j,i) == 1 ) then
              lms%swdiralb(n,j,i) = 0.16_rkx
              lms%swdifalb(n,j,i) = 0.16_rkx
              lms%lwdiralb(n,j,i) = 0.32_rkx
              lms%lwdifalb(n,j,i) = 0.32_rkx
              lms%swalb(n,j,i) = (lms%swdiralb(n,j,i) + lms%swdifalb(n,j,i))
              lms%lwalb(n,j,i) = (lms%lwdiralb(n,j,i) + lms%lwdifalb(n,j,i))
              lms%tgbrd(n,j,i) = lm%tg(j,i)
              lms%tgbb(n,j,i) = lm%tg(j,i)
            end if
          end do
        end do
      end do
    end if
  end subroutine initclm45

  subroutine runsaclm45(lm,lrstwr,rstdate)
    implicit none
    type(lm_exchange), intent(inout) :: lm
    ! True if the CLM restart file is written at the end of this step, and
    ! the date in its name (used by the standalone driver for its own file)
    logical, intent(out), optional :: lrstwr
    character(len=*), intent(out), optional :: rstdate
    real(rk8) :: caldayp1, declinp1, eccfp1, declinp
    logical :: doalb, rstwr, nlend, nlomon
    type(rcm_time_interval) :: tdiff, triff
    type(rcm_time_and_date) :: nextt, nextr
    character(len=64) :: rdate
    integer(ik4) :: i, j
    real(rkx) :: ptot

    ! The forcing of the standalone model has the total precipitation
    ! only: its phase comes from the lowest level temperature.
    do i = ici1, ici2
      do j = jci1, jci2
        ptot = (lm%cvrain(j,i) + lm%lsrain(j,i)) * syncro_srf%rw
        if ( lm%tatm(j,i)-tfrz < tcrit ) then
          lm%prliq(j,i) = d_zero
          lm%prsol(j,i) = ptot
        else
          lm%prliq(j,i) = ptot
          lm%prsol(j,i) = d_zero
        end if
      end do
    end do
    call atmosphere_to_land(lm)

    ! Compute NEXT calday
    tdiff = dtsrf
    triff = dtsec
    nextt = rcmtimer%idate+tdiff
    nextr = rcmtimer%idate+triff
    declinp = declin
    caldayp1 = yeardayfrac(nextt)
    call orb_decl(real(yearpoint(nextt),rk8),eccen,mvelpp, &
                  lambm0,obliqr,declinp1,eccfp1)
    if ( rcmtimer%start( ) .or. syncro_rad%will_act() ) then
      if ( debug_level > 3 .and. myid == italk ) then
        write(stdout,*) 'Updating albedo at ',trim(rcmtimer%str())
      end if
      doalb = .true.
    else
      doalb = .false.
    end if
    rstwr = .false.
    nlend = .false.
    nlomon = .false.
    if ( rcmtimer%integrating( ) ) then
      ! Final timestep
      if ( rcmtimer%next_is_endtime ) then
        rstwr = .true.
        nlend = .true.
        if ( (lfdomonth(nextr) .and. lmidnight(nextr)) ) then
          nlomon = .true.
        end if
      else
        if ( associated(alarm_out_sav) ) then
          if ( savfrq > d_zero ) then
            if ( alarm_out_sav%will_act(dtsrf) ) then
              rstwr = .true.
              if ( (lfdomonth(nextr) .and. lmidnight(nextr)) ) then
                nlomon = .true.
              end if
            end if
          else
            if ( alarm_out_sav%will_act(dtsrf) .or. &
                 (lfdomonth(nextr) .and. lmidnight(nextr)) ) then
              rstwr = .true.
              if ( (lfdomonth(nextr) .and. lmidnight(nextr)) ) then
                nlomon = .true.
              end if
            end if
          end if
        else
          if ( (lfdomonth(nextr) .and. lmidnight(nextr)) ) then
            ! End of the month
            nlomon = .true.
            rstwr = .true.
          end if
        end if
      end if
      if ( rstwr .and. myid == italk ) then
        write(rdate,'(a)') tochar10(nextr)
        write (stdout,*) 'Write restart file for CLM at ', tochar(nextr)
      end if
    end if
    if ( present(lrstwr) ) lrstwr = rstwr
    if ( present(rstdate) ) rstdate = tochar10(nextr)

    ! Run CLM
    call clm_drv(doalb,caldayp1,declinp1,declinp,rstwr,nlend,nlomon,rdate)

  end subroutine runsaclm45

  subroutine runclm45(lm,lms)
    !@acc use nvtx
    implicit none
    type(lm_exchange), intent(inout) :: lm
    type(lm_state), intent(inout) :: lms
    real(rk8) :: caldayp1, declinp1, eccfp1, declinp
    logical :: doalb, rstwr, nlend, nlomon
    type(rcm_time_interval) :: triff
    type(rcm_time_and_date) :: nextr
    character(len=64) :: rdate
    !@acc call nvtxStartRange("runclm45")
    !@acc call nvtxStartRange("atmosphere_to_land")
    call atmosphere_to_land(lm)
    !@acc call nvtxEndRange
    ! Compute NEXT calday
    triff = dtsec
    nextr = rcmtimer%idate+triff
    declinp = declin
    ! The albedo computed at this call (doalb) is used by the radiation
    ! at the next model time step: compute it for that time.
    caldayp1 = yeardayfrac(nextr)
    call orb_decl(real(yearpoint(nextr),rk8),eccen,mvelpp, &
                  lambm0,obliqr,declinp1,eccfp1)
    if ( rcmtimer%start( ) .or. syncro_rad%will_act() ) then
      if ( debug_level > 3 .and. myid == italk ) then
        write(stdout,*) 'Updating albedo at ',trim(rcmtimer%str())
      end if
      doalb = .true.
    else
      doalb = .false.
    end if
    rstwr = .false.
    nlend = .false.
    nlomon = .false.
    if ( rcmtimer%integrating( ) ) then
      ! Final timestep
      if ( rcmtimer%next_is_endtime ) then
        rstwr = .true.
        nlend = .true.
        if ( (lfdomonth(nextr) .and. lmidnight(nextr)) ) then
          nlomon = .true.
        end if
      else
        if ( associated(alarm_out_sav) ) then
          if ( savfrq > d_zero ) then
            if ( alarm_out_sav%will_act(dtsrf) ) then
              rstwr = .true.
              if ( (lfdomonth(nextr) .and. lmidnight(nextr)) ) then
                nlomon = .true.
              end if
            end if
          else
            if ( alarm_out_sav%will_act(dtsrf) .or. &
                 (lfdomonth(nextr) .and. lmidnight(nextr)) ) then
              rstwr = .true.
              if ( (lfdomonth(nextr) .and. lmidnight(nextr)) ) then
                nlomon = .true.
              end if
            end if
          end if
        else
          if ( (lfdomonth(nextr) .and. lmidnight(nextr)) ) then
            ! End of the month
            nlomon = .true.
            rstwr = .true.
          end if
        end if
      end if
      if ( rstwr .and. myid == italk ) then
        write(rdate,'(a)') tochar10(nextr)
        write (stdout,*) 'Write restart file for CLM at ', tochar(nextr)
      end if
    end if

    ! Run CLM
    call clm_drv(doalb,caldayp1,declinp1,declinp,rstwr,nlend,nlomon,rdate)
    !@acc call nvtxStartRange("land_to_atmosphere")
    call land_to_atmosphere(lm,lms)
    !@acc call nvtxEndRange
    !@acc call nvtxEndRange
  end subroutine runclm45

  subroutine albedoclm45(lm,lms)
    implicit none
    type(lm_exchange), intent(inout) :: lm
    type(lm_state), intent(inout) :: lms
    real(rkx), dimension(1:nnsg,jci1:jci2,ici1:ici2) :: lastgood
    integer(ik4) :: i, j, n, ibeg, iend

    call get_proc_bounds(ibeg,iend)
    ! Just get albedoes from clm_l2a
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      lastgood(n,j,i) = lms%swdiralb(n,j,i)
    end do
    do concurrent ( i = ibeg:iend )
      clm_l2a%notused(i) = clm_l2a%albd(i,1)
    end do
    call glb_l2c_ss(lndcomm,clm_l2a%notused,lms%swdiralb)
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( lm%ldmsk1(n,j,i) == 1 ) then
        if ( lms%swdiralb(n,j,i) > 0.9999_rkx ) then
          lms%swdiralb(n,j,i) = lastgood(n,j,i)
        end if
      end if
    end do
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      lastgood(n,j,i) = lms%lwdiralb(n,j,i)
    end do
    do concurrent ( i = ibeg:iend )
      clm_l2a%notused(i) = clm_l2a%albd(i,2)
    end do
    call glb_l2c_ss(lndcomm,clm_l2a%notused,lms%lwdiralb)
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( lm%ldmsk1(n,j,i) == 1 ) then
        if ( lms%lwdiralb(n,j,i) > 0.9999_rkx ) then
          lms%lwdiralb(n,j,i) = lastgood(n,j,i)
        end if
      end if
    end do
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      lastgood(n,j,i) = lms%swdifalb(n,j,i)
    end do
    do concurrent ( i = ibeg:iend )
      clm_l2a%notused(i) = clm_l2a%albi(i,1)
    end do
    call glb_l2c_ss(lndcomm,clm_l2a%notused,lms%swdifalb)
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( lm%ldmsk1(n,j,i) == 1 ) then
        if ( lms%swdifalb(n,j,i) > 0.9999_rkx ) then
          lms%swdifalb(n,j,i) = lastgood(n,j,i)
        end if
      end if
    end do
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      lastgood(n,j,i) = lms%lwdifalb(n,j,i)
    end do
    do concurrent ( i = ibeg:iend )
      clm_l2a%notused(i) = clm_l2a%albi(i,2)
    end do
    call glb_l2c_ss(lndcomm,clm_l2a%notused,lms%lwdifalb)
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( lm%ldmsk1(n,j,i) == 1 ) then
        if ( lms%lwdifalb(n,j,i) > 0.9999_rkx ) then
          lms%lwdifalb(n,j,i) = lastgood(n,j,i)
        end if
      end if
    end do
    ! This should be the vegetation albedo!
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( lm%ldmsk1(n,j,i) == 1 ) then
        lms%swalb(n,j,i) = max(lms%swdiralb(n,j,i),lms%swdifalb(n,j,i))
        lms%lwalb(n,j,i) = max(lms%lwdiralb(n,j,i),lms%lwdifalb(n,j,i))
      end if
    end do
  end subroutine albedoclm45

  subroutine atmosphere_to_land(lm)
    implicit none
    type(lm_exchange), intent(inout) :: lm
    integer(ik4) :: begg, endg, i, j, n
    real(rkx) :: satq
    real(rk8) :: lat, ptot

    call get_proc_bounds(begg,endg)

    ! Fill clm_a2l
    call glb_c2l_gs(lndcomm,lm%tatm,clm_a2l%forc_t)
    call glb_c2l_gs(lndcomm,lm%uatm,clm_a2l%forc_u)
    call glb_c2l_gs(lndcomm,lm%vatm,clm_a2l%forc_v)
    call glb_c2l_gs(lndcomm,lm%qvatm,clm_a2l%forc_q)
    call glb_c2l_gs(lndcomm,lm%hgt,clm_a2l%forc_hgt)
    call glb_c2l_gs(lndcomm,lm%patm,clm_a2l%forc_pbot)
    call glb_c2l_gs(lndcomm,lm%thatm,clm_a2l%forc_th)
    call glb_c2l_gs(lndcomm,lm%sfps,clm_a2l%forc_psrf)
    call glb_c2l_gs(lndcomm,lm%dwrlwf,clm_a2l%forc_lwrad)
    ! Liquid and solid precipitation as the atmospheric schemes give them
    call glb_c2l_gs(lndcomm,lm%prliq,clm_a2l%forc_rain)
    call glb_c2l_gs(lndcomm,lm%prsol,clm_a2l%forc_snow)
    if ( luse_cru ) then
      ! The CRU total replaces the model one with the same liquid and solid
      ! parts. Where the model has none, the phase is set by the lowest
      ! level temperature.
      temps = lm%prliq + lm%prsol
      call read_cru_pre(lm,temps)
      call glb_c2l_gs(lndcomm,temps,clm_a2l%rainf)
      do i = begg, endg
        ptot = clm_a2l%forc_rain(i) + clm_a2l%forc_snow(i)
        if ( ptot > 0.0_rk8 ) then
          clm_a2l%forc_rain(i) = clm_a2l%forc_rain(i)*clm_a2l%rainf(i)/ptot
          clm_a2l%forc_snow(i) = clm_a2l%forc_snow(i)*clm_a2l%rainf(i)/ptot
        else if ( clm_a2l%forc_t(i)-tfrz < tcrit ) then
          clm_a2l%forc_snow(i) = clm_a2l%rainf(i)
        else
          clm_a2l%forc_rain(i) = clm_a2l%rainf(i)
        end if
      end do
    end if
    if ( associated(dzsg) ) call downscale_forcing(begg,endg)
    clm_a2l%rainf = clm_a2l%forc_rain + clm_a2l%forc_snow

    ! Band 1 is the visible, band 2 the near-infrared. CLM splits them at
    ! 0.7 micron. RRTMG gives them split at 0.625 micron (its band 24,
    ! 0.625-0.778 micron, is all near-infrared), so with RRTMG the part
    ! of that band below 0.7 micron (about half of its flux), visible for
    ! CLM, comes in the near-infrared.
    ! The CCM radiation splits at 0.7 micron as CLM. RRTMG takes the
    ! albedos back with the same 0.625 micron split, so each scheme is
    ! consistent in itself.
    call glb_c2l_gs(lndcomm,lm%swdir,clm_a2l%notused)
    clm_a2l%forc_solad(:,1) = clm_a2l%notused
    call glb_c2l_gs(lndcomm,lm%lwdir,clm_a2l%notused)
    clm_a2l%forc_solad(:,2) = clm_a2l%notused
    call glb_c2l_gs(lndcomm,lm%swdif,clm_a2l%notused)
    clm_a2l%forc_solai(:,1) = clm_a2l%notused
    call glb_c2l_gs(lndcomm,lm%lwdif,clm_a2l%notused)
    clm_a2l%forc_solai(:,2) = clm_a2l%notused
    ! Total incident solar (sinc): lm%solar is the visible flux for BATS
    clm_a2l%forc_solar = clm_a2l%forc_solad(:,1) + clm_a2l%forc_solad(:,2) + &
                         clm_a2l%forc_solai(:,1) + clm_a2l%forc_solai(:,2)

    ! Compute or alias
    !these kernels cause illegal memory access
    !!!$acc kernels
    clm_a2l%forc_wind = max(sqrt(clm_a2l%forc_u**2+clm_a2l%forc_v**2),1.0_rk8)
    clm_a2l%forc_hgt_u = clm_a2l%forc_hgt
    clm_a2l%forc_hgt_t = clm_a2l%forc_hgt
    clm_a2l%forc_hgt_q = clm_a2l%forc_hgt
    !!!$acc end kernels

    do concurrent ( i = begg:endg )
      clm_a2l%forc_rho(i) = clm_a2l%forc_pbot(i)/(rgas*clm_a2l%forc_t(i))
      satq = pfwsats(real(clm_a2l%forc_t(i),rkx), &
                    real(clm_a2l%forc_pbot(i),rkx))
      clm_a2l%forc_rh(i) = clm_a2l%forc_q(i)/satq
      clm_a2l%forc_rh(i) = min(real(rhmax,rk8), clm_a2l%forc_rh(i))
      clm_a2l%forc_rh(i) = max(real(rhmin,rk8), clm_a2l%forc_rh(i))
      clm_a2l%forc_rh(i) = clm_a2l%forc_rh(i) * 100.0_rk8
    end do
    ! Specific humidity
    clm_a2l%forc_q = clm_a2l%forc_q/(1.0_rk8+clm_a2l%forc_q)

    ! interface chemistry / surface

    call gridded_ghg(igh_co2,ghgco2)
#ifdef LCH4
    call gridded_ghg(igh_ch4,ghgch4)
#endif
    if ( ichem /= 1 ) then
      do i = begg, endg
        lat = real(adomain%xlat(i),rk8)
        clm_a2l%forc_pco2(i) = &
          surface_ghg(igh_co2,ghgco2,i,lat) * clm_a2l%forc_psrf(i)
#ifdef LCH4
        clm_a2l%forc_pch4(i) = &
          surface_ghg(igh_ch4,ghgch4,i,lat) * clm_a2l%forc_psrf(i)
#endif
      end do
      !clm_a2l%forc_ndep = 6.34e-5_rk8
      if ( use_c13 ) then
        clm_a2l%forc_pc13o2 = c13ratio*clm_a2l%forc_pco2
      end if
      clm_a2l%forc_po2 = o2_molar_const*clm_a2l%forc_psrf
      ! deposition of aerosol == zero
      clm_a2l%forc_aer(:,:) = d_zero !
    else
      !
      ! interface with atmospheric chemistry
      ! CO2 partial pressure (Pa)
      do i = begg, endg
        lat = real(adomain%xlat(i),rkx)
        clm_a2l%forc_pco2(i) = &
          surface_ghg(igh_co2,ghgco2,i,lat) * clm_a2l%forc_psrf(i)
#ifdef LCH4
        clm_a2l%forc_pch4(i) = &
          surface_ghg(igh_ch4,ghgch4,i,lat) * clm_a2l%forc_psrf(i)
#endif
      end do
      if ( use_c13 ) then
        ! C13O2 partial pressure (Pa)
        clm_a2l%forc_pc13o2 = c13ratio*clm_a2l%forc_pco2
      end if
      ! O2 partial pressure (Pa)
      clm_a2l%forc_po2 = o2_molar_const*clm_a2l%forc_psrf
      ! FAB: this is the interactive part
      ! a) snow ageing
      !    flux of species have to be consistent with snowhydrology use
      !    of indices unit is kg/m2/s
      ! b) drydeposition BC HL
      !    flux arriving through lm interface are accumulated between
      !    two surface call : needs to average with syncro_srf%rw
      if ( isnowdark == 1 ) then
        ! dry deposition BC HL
        if ( nbchl > 0 ) then
          temps = d_zero
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            do n = 1, nbchl
              temps(j,i) = temps(j,i) + &
                lm%drydepflx(j,i,ibchl(n)) * syncro_srf%rw
            end do
          end do
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,1) = clm_a2l%notused
        end if
        ! drydeposition BC HB
        if ( ibchb > 0 ) then
          temps(:,:) = lm%drydepflx(jci1:jci2,ici1:ici2,ibchb) * syncro_srf%rw
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,2) = clm_a2l%notused
        end if
        ! wet dep BC (sum rainout and washout fluxes, sum hb amd hl)
        if ( ibchb > 0 .and. nbchl > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            temps(j,i) = lm%wetdepflx(j,i,ibchb) * syncro_srf%rw
            do n = 1, nbchl
              temps(j,i) = temps(j,i) + &
                   lm%wetdepflx(j,i,ibchl(n)) * syncro_srf%rw
            end do
          end do
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,3) = clm_a2l%notused
        end if
        ! drydeposition OC HL
        if ( nochl > 0 ) then
          temps = d_zero
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            do n = 1, nochl
              temps(j,i) = temps(j,i) + &
                lm%drydepflx(j,i,iochl(n)) * syncro_srf%rw
            end do
          end do
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,4) = clm_a2l%notused
        end if
        ! drydeposition OC HB
        if ( iochb > 0 ) then
          temps(:,:) =  lm%drydepflx(jci1:jci2,ici1:ici2,iochb) * syncro_srf%rw
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,5) = clm_a2l%notused
        end if
        ! wet dep OC (sum rainout and washout fluxes, sum hb and hl)
        if ( iochb > 0 .and. nochl > 0 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2 )
            temps(j,i) = lm%wetdepflx(j,i,iochb) * syncro_srf%rw
            do n = 1, nochl
              temps(j,i) = temps(j,i) + &
                     lm%wetdepflx(j,i,iochl(n)) * syncro_srf%rw
            end do
          end do
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,6) = clm_a2l%notused
        end if
        if ( size(lm%idust) == 4 ) then
          ! wet dep dust 1
          temps(:,:) = lm%wetdepflx(jci1:jci2,ici1:ici2,lm%idust(1)) * &
                       syncro_srf%rw
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,7) = clm_a2l%notused
          ! dry dep dust 1
          temps(:,:) = lm%drydepflx(jci1:jci2,ici1:ici2,lm%idust(1)) * &
                       syncro_srf%rw
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,8) = clm_a2l%notused

          ! wet dep dust 2
          temps(:,:) = lm%wetdepflx(jci1:jci2,ici1:ici2,lm%idust(2)) * &
                       syncro_srf%rw
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,9) = clm_a2l%notused
          ! dry dep dust 2
          temps(:,:) = lm%drydepflx(jci1:jci2,ici1:ici2,lm%idust(2)) * &
                       syncro_srf%rw
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,10) = clm_a2l%notused

          ! wet dep dust 3
          temps(:,:) = lm%wetdepflx(jci1:jci2,ici1:ici2,lm%idust(3)) * &
                       syncro_srf%rw
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,11) = clm_a2l%notused
          ! dry dep dust 3
          temps(:,:) = lm%drydepflx(jci1:jci2,ici1:ici2,lm%idust(3)) * &
                       syncro_srf%rw
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,12) = clm_a2l%notused

          ! wet dep dust 4
          temps(:,:) = lm%wetdepflx(jci1:jci2,ici1:ici2,lm%idust(4)) * &
                       syncro_srf%rw
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,13) = clm_a2l%notused
          ! dry dep dust 4
          temps(:,:) = lm%drydepflx(jci1:jci2,ici1:ici2,lm%idust(4)) * &
                       syncro_srf%rw
          call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
          clm_a2l%forc_aer(:,14) = clm_a2l%notused
        end if
      end if
      if ( ichsursrc == 1 .and. ino > 0 .and. ichbion == 1 ) then
        ndep_nochem = .false.
        temps(:,:) = (lm%drydepflx(jci1:jci2,ici1:ici2,ino) + &
                      lm%wetdepflx(jci1:jci2,ici1:ici2,ino)) * syncro_srf%rw
        call glb_c2l_gs(lndcomm,temps,clm_a2l%notused)
        ! to convert NO flux from mg/m2/day to g/m2/sec,
        ! we multiply by 1.15740741 * 10-8
        clm_a2l%forc_ndep(:) = clm_a2l%notused * 1.15740741e-8_rk8
      end if
      ! FAB to do : treat the 12 bins case ..
      ! b : pass the nitrogen deposition flux
    end if ! end test on ichem

    if ( .true. ) then
      clm_a2l%forc_flood = 0.0_rk8
      clm_a2l%volr = 0.0_rk8
    else
      ! Runoff in input ? Chym ?
      ! clm_a2l%forc_flood  ! flood (mm/s)
      ! clm_a2l%volr        ! rof volr (m3)
    end if

    contains

#include <saturation.inc>

    ! Bring the forcing of the atmospheric cell to the height of each land
    ! point (BATS does the same for its subgrid): temperature with the
    ! standard lapse rate, hydrostatic pressure, constant relative humidity,
    ! longwave with the fourth power of temperature. The precipitation total
    ! is kept, its snow fraction moves with the ramp of the temperature
    ! between tfrz and tfrz+tramp. The water vapour is still a mixing ratio.
    subroutine downscale_forcing(begg,endg)
      implicit none
      integer(ik4), intent(in) :: begg, endg
      integer(ik4) :: i
      real(rk8) :: t0, t1, pfac, rh, qs1, ptot, fs, dfs
      real(rkx) :: qs0
      do concurrent ( i = begg:endg )
        t0 = clm_a2l%forc_t(i)
        t1 = t0 - lrate*dzsg(i)
        pfac = exp(-egrav*dzsg(i)/(rgas*0.5_rk8*(t0+t1)))
        qs0 = pfwsats(real(t0,rkx),real(clm_a2l%forc_pbot(i),rkx))
        rh = min(1.0_rk8,clm_a2l%forc_q(i)/qs0)
        clm_a2l%forc_pbot(i) = clm_a2l%forc_pbot(i)*pfac
        clm_a2l%forc_psrf(i) = clm_a2l%forc_psrf(i)*pfac
        clm_a2l%forc_t(i) = t1
        clm_a2l%forc_th(i) = clm_a2l%forc_th(i)*(t1/t0)*pfac**(-rovcp)
        qs1 = pfwsats(real(t1,rkx),real(clm_a2l%forc_pbot(i),rkx))
        clm_a2l%forc_q(i) = rh*qs1
        clm_a2l%forc_lwrad(i) = clm_a2l%forc_lwrad(i)*(t1/t0)**4
        ptot = clm_a2l%forc_rain(i) + clm_a2l%forc_snow(i)
        if ( ptot > 0.0_rk8 ) then
          dfs = min(1.0_rk8,max(0.0_rk8,(tfrz+tramp-t1)/tramp)) - &
                min(1.0_rk8,max(0.0_rk8,(tfrz+tramp-t0)/tramp))
          fs = min(1.0_rk8,max(0.0_rk8,clm_a2l%forc_snow(i)/ptot+dfs))
          clm_a2l%forc_snow(i) = fs*ptot
          clm_a2l%forc_rain(i) = ptot - clm_a2l%forc_snow(i)
        end if
      end do
    end subroutine downscale_forcing

      !
      ! Gas of the driving GCM on the model grid at the land points
      !
      subroutine gridded_ghg(igas,vec)
        implicit none
        integer(ik4), intent(in) :: igas
        real(rk8), dimension(:), pointer, contiguous, intent(inout) :: vec
        integer(ik4) :: ii, jj
        if ( .not. ghg_gridded(igas) ) return
        if ( .not. associated(ghg2d) ) then
          call getmem(ghg2d,jci1,jci2,ici1,ici2,'clm:ghg2d')
        end if
        if ( .not. associated(vec) ) then
          allocate(vec(begg:endg))
        end if
        do ii = ici1, ici2
          do jj = jci1, jci2
            ghg2d(jj,ii) = ghgval(igas,rcmtimer%year,rcmtimer%month, &
                                  real(lm%xlat(jj,ii),rk8),jj,ii,     &
                                  real(lm%sfps(jj,ii),rk8))
          end do
        end do
        call glb_c2l_gs(lndcomm,ghg2d,vec)
      end subroutine gridded_ghg
      !
      ! Mole fraction of the gas at the surface of the land point n
      !
      real(rk8) function surface_ghg(igas,vec,n,xlat)
        implicit none
        integer(ik4), intent(in) :: igas, n
        real(rk8), dimension(:), pointer, contiguous, intent(in) :: vec
        real(rk8), intent(in) :: xlat
        if ( ghg_gridded(igas) ) then
          surface_ghg = vec(n)
        else
          surface_ghg = ghgval(igas,rcmtimer%year,rcmtimer%month,xlat, &
                               p=clm_a2l%forc_psrf(n))
        end if
      end function surface_ghg

  end subroutine atmosphere_to_land

  ! With a subgrid (nsg > 1) the forcing is downscaled to the height of
  ! each land subgrid point, taken from the area weighted mean height of
  ! the land subgrid points of the cell: the land mean of the downscaled
  ! temperature is the cell value.
  subroutine subgrid_height(lm)
    implicit none
    type(lm_exchange), intent(inout) :: lm
    integer(ik4) :: begg, endg, i
    if ( nnsg == 1 ) return
    call get_proc_bounds(begg,endg)
    if ( .not. associated(dzsg) ) allocate(dzsg(begg:endg))
    call getmem(hsg,jci1,jci2,ici1,ici2,'clm:hsg')
    call subgrid_mask_mean(lndcomm,lm%area1,lm%ht1,hsg)
    call glb_c2l_gs(lndcomm,hsg,clm_a2l%notused)
    do i = begg, endg
      dzsg(i) = adomain%topo(i) - clm_a2l%notused(i)*regrav
    end do
  end subroutine subgrid_height

  subroutine land_profile_to_atmosphere(npt,input,output,work)
    implicit none
    integer(ik4), intent(in) :: npt
    real(rk8), intent(in) :: input(npt,1:nlevsoi)
    real(rkx), intent(inout) :: output(nnsg,jci1:jci2,ici1:ici2,1:nlevsoi)
    real(rkx), target, intent(inout) :: work(nnsg,jci1:jci2,ici1:ici2)
    real(rkx), pointer, contiguous :: work_ptr(:,:,:)
    real(rk8), pointer, contiguous :: l2a_notused(:)
    logical, pointer, contiguous :: sgmask(:,:,:)
    integer(ik4) :: n, j, i, k, p, nlev, ibeg

    l2a_notused => clm_l2a%notused
    sgmask => lndcomm%sgmask
    ibeg = lbound(l2a_notused,1)
    nlev = nlevsoi
    do concurrent ( k = 1:nlev, n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( .not. sgmask(n,j,i) ) output(n,j,i,k) = work(n,j,i)
    end do
    do k = 1, nlev-3, 4
      call glb_l2c_ss4(lndcomm, &
           input(:,k),output(:,:,:,k), &
           input(:,k+1),output(:,:,:,k+1), &
           input(:,k+2),output(:,:,:,k+2), &
           input(:,k+3),output(:,:,:,k+3))
    end do
    k = 4*(nlev/4)+1
    if ( k+1 <= nlev ) then
      call glb_l2c_ss2(lndcomm, &
           input(:,k),output(:,:,:,k), &
           input(:,k+1),output(:,:,:,k+1))
      k = k+2
    end if
    if ( k <= nlev ) then
      do concurrent (p=1:npt)
        l2a_notused(ibeg+p-1) = input(p,k)
      end do
      work_ptr => work
      call glb_l2c_ss(lndcomm,l2a_notused,work_ptr)
      do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
        output(n,j,i,k) = work(n,j,i)
      end do
    end if
    do concurrent (p=1:npt)
      l2a_notused(ibeg+p-1) = input(p,nlev)
    end do
    do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
      work(n,j,i) = output(n,j,i,nlev)
    end do
  end subroutine land_profile_to_atmosphere

  subroutine land_to_atmosphere(lm,lms)
    implicit none
    type(lm_exchange), intent(inout) :: lm
    type(lm_state), intent(inout) :: lms
    integer(ik4) :: i, j, n, k, p, begg, endg
    real(rk8) :: tauy_lnd(size(clm_l2a%tauy))
    integer(ik4), pointer, contiguous :: ldmsk1(:,:,:)
    real(rkx), pointer, contiguous :: emisv(:,:,:)
    real(rk8), pointer, contiguous :: a2l_notused(:)
    real(rk8), pointer, contiguous :: l2a_u_ref10m(:)
    real(rk8), pointer, contiguous :: a2l_forc_wind(:)
    real(rk8), pointer, contiguous :: l2a_notused(:)
    real(rk8), pointer, contiguous :: a2l_forc_u(:)
    real(rk8), pointer, contiguous :: l2a_t_rad(:)
    real(rkx), pointer, contiguous :: tgbb(:,:,:)
    real(rk8), pointer, contiguous :: l2a_t_ref2m(:)
    real(rkx), pointer, contiguous :: t2m(:,:,:)
    real(rk8), pointer, contiguous :: l2a_q_ref2m(:)
    real(rkx), pointer, contiguous :: q2m(:,:,:)
    real(rkx), pointer, contiguous :: u10m(:,:,:)
    real(rk8), pointer, contiguous :: a2l_forc_v(:)
    real(rkx), pointer, contiguous :: v10m(:,:,:)
    real(rk8), pointer, contiguous :: l2a_eflx_sh_tot(:)
    real(rkx), pointer, contiguous :: sent(:,:,:)
    real(rk8), pointer, contiguous :: l2a_qflx_evap_tot(:)
    real(rkx), pointer, contiguous :: evpr(:,:,:)
    real(rk8), pointer, contiguous :: l2a_ram1(:)
    real(rkx), pointer, contiguous :: ram1(:,:,:)
    real(rk8), pointer, contiguous :: l2a_ustar(:)
    real(rk8), pointer, contiguous :: a2l_forc_rho(:)
    real(rk8), pointer, contiguous :: l2a_br1(:)
    real(rkx), pointer, contiguous :: br(:,:,:)
    real(rkx), pointer, contiguous :: ustar(:,:,:)
    real(rkx), pointer, contiguous :: drag(:,:,:)
    real(rk8), pointer, contiguous :: l2a_h2osno(:)
    real(rkx), pointer, contiguous :: sncv(:,:,:)
    real(rkx), pointer, contiguous :: rah1(:,:,:)
    real(rk8), pointer, contiguous :: l2a_taux(:)
    real(rk8), pointer, contiguous :: l2a_tauy(:)
    real(rk8), pointer, contiguous :: l2a_zom(:)
    real(rk8), pointer, contiguous :: l2a_vdustfrac(:)
    real(rkx), pointer, contiguous :: wt(:,:,:)
    real(rkx), pointer, contiguous :: taux(:,:,:)
    real(rkx), pointer, contiguous :: tauy(:,:,:)
    real(rkx), pointer, contiguous :: zo(:,:,:)
    real(rk8), pointer, contiguous :: l2a_tsoi(:,:)
    real(rkx), pointer, contiguous :: tsoi(:,:,:,:)
    real(rkx), pointer, contiguous :: tsw(:,:,:)
    real(rkx), pointer, contiguous :: tgrd(:,:,:)
    real(rkx), pointer, contiguous :: tgbrd(:,:,:)
    real(rk8), pointer, contiguous :: l2a_h2osoi(:,:)
    real(rkx), pointer, contiguous :: sw(:,:,:,:)
    real(rk8), pointer, contiguous :: l2a_h2osoi_vol(:,:)
    real(rkx), pointer, contiguous :: sw_vol(:,:,:,:)
    real(rk8), pointer, contiguous :: l2a_t_veg(:)
    real(rkx), pointer, contiguous :: tlef(:,:,:)
    real(rk8), pointer, contiguous :: l2a_eflx_gnet(:)
    real(rkx), pointer, contiguous :: hfso(:,:,:)
    real(rk8), pointer, contiguous :: l2a_h2o10cm(:)
    real(rk8), pointer, contiguous :: l2a_qflx_surf(:)
    real(rkx), pointer, contiguous :: srnof(:,:,:)
    real(rk8), pointer, contiguous :: l2a_qflx_tot(:)
    real(rkx), pointer, contiguous :: trnof(:,:,:)
    real(rk8), pointer, contiguous :: l2a_qflx_snow_melt(:)
    real(rkx), pointer, contiguous :: snwm(:,:,:)
    real(rk8), pointer, contiguous :: a2l_rainf(:)
    real(rkx), pointer, contiguous :: prcp(:,:,:)
    real(rk8), pointer, contiguous :: a2l_forc_psrf(:)
    real(rkx), pointer, contiguous :: sfcp(:,:,:)
    real(rk8), pointer, contiguous :: l2a_tlai(:)
    real(rkx), pointer, contiguous :: xlai(:,:,:)
    real(rk8), pointer, contiguous :: l2a_flxvoc(:,:)
    real(rkx), pointer, contiguous :: vocemiss(:,:,:,:)
    real(rk8), pointer, contiguous :: l2a_flxdst(:,:)
    real(rkx), pointer, contiguous :: dustemiss(:,:,:,:)
#ifdef LCH4
    real(rk8), pointer, contiguous :: l2a_flux_ch4(:)
#endif
    real(rk8), pointer, contiguous :: l2a_ddvel(:,:)
    real(rkx), pointer, contiguous :: ddepv(:,:,:,:)

    call get_proc_bounds(begg,endg)

    a2l_notused => clm_a2l%notused
    l2a_u_ref10m => clm_l2a%u_ref10m
    a2l_forc_wind => clm_a2l%forc_wind
    l2a_notused => clm_l2a%notused
    a2l_forc_u => clm_a2l%forc_u
    l2a_t_rad => clm_l2a%t_rad
    tgbb => lms%tgbb
    l2a_t_ref2m => clm_l2a%t_ref2m
    t2m => lms%t2m
    l2a_q_ref2m => clm_l2a%q_ref2m
    q2m => lms%q2m
    u10m => lms%u10m
    a2l_forc_v => clm_a2l%forc_v
    v10m => lms%v10m
    l2a_eflx_sh_tot => clm_l2a%eflx_sh_tot
    sent => lms%sent
    l2a_qflx_evap_tot => clm_l2a%qflx_evap_tot
    evpr => lms%evpr
    l2a_ram1 => clm_l2a%ram1
    ram1 => lms%ram1
    l2a_ustar => clm_l2a%ustar
    a2l_forc_rho => clm_a2l%forc_rho
    l2a_br1 => clm_l2a%br1
    br => lms%br
    ustar => lms%ustar
    drag => lms%drag
    l2a_h2osno => clm_l2a%h2osno
    sncv => lms%sncv
    ldmsk1 => lm%ldmsk1
    emisv => lms%emisv
    rah1 => lms%rah1
    l2a_taux => clm_l2a%taux
    l2a_tauy => clm_l2a%tauy
    l2a_zom => clm_l2a%zom
    l2a_vdustfrac => clm_l2a%vdustfrac
    wt => lms%wt
    taux => lms%taux
    tauy => lms%tauy
    zo => lms%zo
    l2a_tsoi => clm_l2a%tsoi
    tsoi => lms%tsoi
    tsw => lms%tsw
    tgrd => lms%tgrd
    tgbrd => lms%tgbrd
    l2a_h2osoi => clm_l2a%h2osoi
    sw => lms%sw
    l2a_h2osoi_vol => clm_l2a%h2osoi_vol
    sw_vol => lms%sw_vol
    l2a_t_veg => clm_l2a%t_veg
    tlef => lms%tlef
    l2a_eflx_gnet => clm_l2a%eflx_gnet
    hfso => lms%hfso
    l2a_h2o10cm => clm_l2a%h2o10cm
    l2a_qflx_surf => clm_l2a%qflx_surf
    srnof => lms%srnof
    l2a_qflx_tot => clm_l2a%qflx_tot
    trnof => lms%trnof
    l2a_qflx_snow_melt => clm_l2a%qflx_snow_melt
    snwm => lms%snwm
    a2l_rainf => clm_a2l%rainf
    prcp => lms%prcp
    a2l_forc_psrf => clm_a2l%forc_psrf
    sfcp => lms%sfcp

    ! Get back data from clm_l2a
    ! CLM gives just wind speed, assume directions are same as input.
    do concurrent (p=begg:endg)
      a2l_notused(p) = l2a_u_ref10m(p)/a2l_forc_wind(p)
      l2a_notused(p) = a2l_forc_u(p)*a2l_notused(p)
    end do
    call glb_l2c_ss4(lndcomm, &
         l2a_t_rad,tgbb, &
         l2a_t_ref2m,t2m, &
         l2a_q_ref2m,q2m, &
         l2a_notused,u10m)
    do concurrent (p=begg:endg)
      l2a_notused(p) = a2l_forc_v(p)*a2l_notused(p)
    end do
    call glb_l2c_ss4(lndcomm, &
         l2a_notused,v10m, &
         l2a_eflx_sh_tot,sent, &
         l2a_qflx_evap_tot,evpr, &
         l2a_ram1,ram1)
    do concurrent (p=begg:endg)
      l2a_notused(p) = l2a_ustar(p)*l2a_ustar(p) * &
                a2l_forc_rho(p)/a2l_forc_wind(p)
    end do
    call glb_l2c_ss4(lndcomm, &
         l2a_br1,br, &
         l2a_ustar,ustar, &
         l2a_notused,drag, &
         l2a_h2osno,sncv)
    do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
      ! CLM45 outputs Um/ustar**2 [s/m];
      ! convert to dimensionless vonkar·Um/ustar to match BATS and Ocean
      if (ldmsk1(n,j,i) == 1) then
        ram1(n,j,i) = vonkar * ustar(n,j,i) * ram1(n,j,i)
        rah1(n,j,i) = ram1(n,j,i)
      end if
    end do

    ! For CLM45, we collect total fraction of ground emitting dust.
    do concurrent (p=begg:endg)
      l2a_notused(p) = -l2a_taux(p)
    end do
    do concurrent (p=begg:endg)
      tauy_lnd(p-begg+1) = -l2a_tauy(p)
    end do
    do concurrent (p=begg:endg)
      l2a_zom(p) = max(l2a_zom(p),1.0e-4_rk8)
    end do
    call glb_l2c_ss4(lndcomm, &
         l2a_vdustfrac,wt, &
         l2a_notused,taux, &
         tauy_lnd,tauy, &
         l2a_zom,zo)

    ! soil temperature profile
    ! note tsw is used as a temporary table
    call land_profile_to_atmosphere(endg-begg+1,l2a_tsoi,tsoi,tsw)

    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( ldmsk1(n,j,i) == 1 ) then
        tgrd(n,j,i) = tsoi(n,j,i,1)
        tgbrd(n,j,i) = tsoi(n,j,i,1)
      end if
    end do
    call land_profile_to_atmosphere(endg-begg+1,l2a_h2osoi,sw,tsw)

    ! volumetric soil water profile (m3/m3) is saved for chem
    call land_profile_to_atmosphere(endg-begg+1,l2a_h2osoi_vol,sw_vol,tsw)
    ! tsw is finally passed as the soil water in Kg/m2 in the first
    ! 10 cm of soil
    ! a bit obsolete since volumetric water profile is passed ,
    ! but still could be potentuially usefull
    call glb_l2c_ss4(lndcomm, &
         l2a_t_veg,tlef, &
         l2a_eflx_gnet,hfso, &
         l2a_h2o10cm,tsw, &
         l2a_qflx_surf,srnof)
    call glb_l2c_ss4(lndcomm, &
         l2a_qflx_tot,trnof, &
         l2a_qflx_snow_melt,snwm, &
    ! From the input
         a2l_rainf,prcp, &
         a2l_forc_psrf,sfcp)

    ! Output diagnostics, needed only when the SRF file is written:
    ! snow depth, snow cover fraction, soil ice (sice10 is the scratch
    ! field for the profile before it gets the top 10 cm ice).
    if ( alarm_out_srf%will_act(dtsrf) ) then
      call land_profile_to_atmosphere(endg-begg+1,clm_l2a%h2osoi_ice, &
                                      lms%sice,lms%sice10)
      call glb_l2c_ss2(lndcomm, &
           clm_l2a%snow_depth,lms%snd, &
           clm_l2a%frac_sno,lms%snc)
      call glb_l2c_ss(lndcomm,clm_l2a%ice10cm,lms%sice10)
    end if

    ! If CLM45, the surface emissivity is not used.
    ! The CLM outputs directly to RegCM the radiant Temperature.
    ! We fill it here the output not to leave it empy, but it is not
    ! used in computing the surface Long Wave Radiation
    !clm_l2a%notused = 1.0_rkx
    !call glb_l2c_ss(lndcomm,clm_l2a%notused,lms%emisv)
    do concurrent ( n = 1:nnsg, j = jci1:jci2, i = ici1:ici2 )
      if ( ldmsk1(n,j,i) == 1 ) emisv(n,j,i) = 1.0_rkx
    end do

    !--------------------------------------------------
    ! From land to chemistry
    ! only for Isoprene, and in kg/m^2/sec
    ! FAB add compatibility for other biogenic species /
    ! TO BE UPDATED IF THE CHEM MECHANISM CHANGES (e.g add limonene, pinene etc)
    ! passed to the chemistry scheme for the right  mechanism tracer index
    ! use temporary table emis2d for calling glb_l2c_ss

    if ( ichem == 1 ) then
      l2a_tlai => clm_l2a%tlai
      xlai => lms%xlai

      call glb_l2c_ss(lndcomm,l2a_tlai,xlai)

      if ( enable_megan_emission ) then
        l2a_flxvoc => clm_l2a%flxvoc
        vocemiss => lms%vocemiss
        do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
          emis2d(n,j,i) = 0.0_rk8
        end do
        do k = 1, shr_megan_mechcomps_n
          if (shr_megan_mechcomps(k)%name == 'ISOP' .and. iisop > 0 ) then
            do concurrent (p=begg:endg)
              l2a_notused(p) = l2a_flxvoc(p,k)
            end do
            call glb_l2c_ss(lndcomm, l2a_notused, emis2d)
            do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
              vocemiss(n,j,i,iisop) = real(emis2d(n,j,i),rkx)
            end do
          end if
          ! add compatibility for other biogenic species !! /
          !
        end do
      end if

      ! pass the CLM dust flux to regcm
      ! nb: CLM considers 4 emission bins roughly equivalent to the regcm
      ! 4 bin version.
      ! if use the regcm 12 bin, the total mass is redistributed
      ! (chemlib/mod_che_dust)
      if ( ichdustemd == 3 ) then
        l2a_flxdst => clm_l2a%flxdst
        dustemiss => lms%dustemiss
        do k = 1, 4
          do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
            emis2d(n,j,i) = 0.0_rk8
          end do
          do concurrent (p=begg:endg)
            l2a_notused(p) = l2a_flxdst(p,k)
          end do
          call glb_l2c_ss(lndcomm, l2a_notused, emis2d)
          do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
            dustemiss(n,j,i,k) = real(emis2d(n,j,i),rkx)
          end do
        end do
      end if
#ifdef LCH4
      ! factor 1.33 is to convert from kgC to kgCH4
      if ( ich4 > 0 ) then
        l2a_flux_ch4 => clm_l2a%flux_ch4
        vocemiss => lms%vocemiss
        do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
          emis2d(n,j,i) = 0.0_rk8
        end do
        do concurrent (p=begg:endg)
          l2a_notused(p) = l2a_flux_ch4(p) * 1.33_rk8
        end do
        call glb_l2c_ss(lndcomm, l2a_notused, emis2d)
        do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
          vocemiss(n,j,i,ich4) = real(emis2d(n,j,i),rkx)
        end do
      end if
#endif
     !FAB : test  drydep velocities for gas, based on w98 / improve by passing the real indices
      if (n_drydep > 0) then
        l2a_ddvel => clm_l2a%ddvel
        ddepv => lms%ddepv
        do k = 1, n_drydep
          do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
            emis2d(n,j,i) = 0.0_rk8
          end do
          if (4 > 0 ) then
            do concurrent (p=begg:endg)
              l2a_notused(p) = l2a_ddvel(p,k)
            end do
            call glb_l2c_ss(lndcomm, l2a_notused, emis2d)
            do concurrent (n=1:nnsg, j=jci1:jci2, i=ici1:ici2)
              ddepv(n,j,i,4) = real(emis2d(n,j,i),rkx)
            end do
          end if
        end do
      end if
    end if
    !--------------------------------------------------
    ! Will fix
    !clm_l2a%eflx_lwrad_out
    !clm_l2a%emv
    !clm_l2a%emg
    !clm_l2a%fsa
    !clm_l2a%nee
    !clm_l2a%rofliq
    !clm_l2a%rofice
    !clm_l2a%ddvel
  end subroutine land_to_atmosphere

  subroutine read_cru_pre(lm,temps)
    implicit none
    type(lm_exchange), intent(inout) :: lm
    real(rkx), dimension(:,:), pointer, contiguous, intent(inout) :: temps
    integer(ik4), save :: ncid = -1
    integer(ik4), save :: ivar = -1
    integer(ik4), save :: imon = -1
    integer(ik4), save :: iday = -1
    integer(ik4) :: istatus, idimid
    integer(ik4) :: nlat, nlon
    character(len=256) :: fname
    integer(ik4) :: iy, im, id, ih, imm, iss, ndm
    integer(ik4) :: iym1, iyp1, imm1, imp1
    integer(ik4) :: i, j
    real(rk8) :: pm, f1, f2, m1, m2
    integer(ik4), dimension(3), save :: istart, icount

    call split_idate(nextdate,iy,im,id,ih,imm,iss)

    if ( myid == iocpu ) then
      if ( ncid == -1 ) then
        call getmem(alon,jcross1,jcross2,icross1,icross2,'clm45:alon')
        call getmem(alat,jcross1,jcross2,icross1,icross2,'clm45:alat')
        call getmem(rcp,jcross1,jcross2,icross1,icross2,'clm45:rcp')
        call grid_collect(lm%xlon,alon,jci1,jci2,ici1,ici2)
        call grid_collect(lm%xlat,alat,jci1,jci2,ici1,ici2)
        fname = trim(inpglob)//pthsep//'CLM45'//pthsep// &
                'crudata'//pthsep//trim(crufile)
        istatus = nf90_open(fname,nf90_nowrite,ncid)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR OPEN CRU DATASET')
        end if
        istatus = nf90_inq_dimid(ncid,'lat',idimid)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR SEARCH DIM LAT IN CRU DATASET')
        end if
        istatus = nf90_inquire_dimension(ncid,idimid,len=nlat)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR READ DIM LAT IN CRU DATASET')
        end if
        istatus = nf90_inq_dimid(ncid,'lon',idimid)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR SEARCH DIM LON IN CRU DATASET')
        end if
        istatus = nf90_inquire_dimension(ncid,idimid,len=nlon)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR READ DIM LON IN CRU DATASET')
        end if
        call getmem(crupre,1,nlon,1,nlat,'clm45:crupre')
        call getmem(glon,1,nlon,'clm45:glon')
        call getmem(glat,1,nlat,'clm45:glat')
        call getmem(acp0,jci1,jci2,ici1,ici2,'clm45:acp0')
        call getmem(acp1,jci1,jci2,ici1,ici2,'clm45:acp1')
        call getmem(acp2,jci1,jci2,ici1,ici2,'clm45:acp2')
        if ( lcru_rand ) then
          call getmem(ihfac,1,24,'clm45:ihfac')
        end if
        istatus = nf90_inq_varid(ncid,'lat',ivar)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR SEARCH VAR LAT IN CRU DATASET')
        end if
        istatus = nf90_get_var(ncid,ivar,glat)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR READ VAR LAT FROM CRU DATASET')
        end if
        istatus = nf90_inq_varid(ncid,'lon',ivar)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR SEARCH VAR LON IN CRU DATASET')
        end if
        istatus = nf90_get_var(ncid,ivar,glon)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR READ VAR LON FROM CRU DATASET')
        end if
        istatus = nf90_inq_varid(ncid,'pre',ivar)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR SEARCH VAR PRE IN CRU DATASET')
        end if
        istart(1) = 1
        istart(2) = 1
        icount(1) = nlon
        icount(2) = nlat
        icount(3) = 1
        call h_interpolator_create(hint,glat,glon,alat,alon)
        write (stdout,*) 'Reading CRU Precipitation for month ', im
        iym1 = iy
        imm1 = im - 1
        if ( imm1 == 0 ) then
          imm1 = 12
          iym1 = iy - 1
        end if
        istart(3) = imm1
        istatus = nf90_get_var(ncid,ivar,crupre,istart,icount)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR READ VAR PRE FROM CRU DATASET')
        end if
        call h_interpolate_nn(hint,crupre,rcp)
        ndm = ndaypm(iym1,imm1,nextdate%calendar)
        rcp = rcp / real(ndm,rkx)
        call grid_distribute(rcp,acp0,jci1,jci2,ici1,ici2)
        istart(3) = im
        istatus = nf90_get_var(ncid,ivar,crupre,istart,icount)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR READ VAR PRE FROM CRU DATASET')
        end if
        call h_interpolate_nn(hint,crupre,rcp)
        ndm = ndaypm(iy,im,nextdate%calendar)
        rcp = rcp / real(ndm,rkx)
        call grid_distribute(rcp,acp1,jci1,jci2,ici1,ici2)
        iyp1 = iy
        imp1 = im + 1
        if ( imp1 == 13 ) then
          iyp1 = iy + 1
          imp1 = 1
        end if
        istart(3) = imp1
        istatus = nf90_get_var(ncid,ivar,crupre,istart,icount)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR READ VAR PRE FROM CRU DATASET')
        end if
        call h_interpolate_nn(hint,crupre,rcp)
        ndm = ndaypm(iyp1,imp1,nextdate%calendar)
        rcp = rcp / real(ndm,rkx)
        call grid_distribute(rcp,acp2,jci1,jci2,ici1,ici2)
        imon = im
      end if
      if ( imon /= im ) then
        acp0 = acp1
        acp1 = acp2
        write (stdout,*) 'Reading CRU Precipitation for month ', im
        iyp1 = iy
        imp1 = im + 1
        if ( imp1 == 13 ) then
          imp1 = 1
          iyp1 = iy + 1
        end if
        istart(3) = imp1
        istatus = nf90_get_var(ncid,ivar,crupre,istart,icount)
        if ( istatus /= nf90_noerr ) then
          write (stderr, *) nf90_strerror(istatus)
          call fatal(__FILE__,__LINE__,'ERROR READ VAR PRE FROM CRU DATASET')
        end if
        call h_interpolate_nn(hint,crupre,rcp)
        ndm = ndaypm(iyp1,imp1,nextdate%calendar)
        rcp = rcp / real(ndm,rkx)
        call grid_distribute(rcp,acp2,jci1,jci2,ici1,ici2)
        imon = im
      end if
      if ( lcru_rand ) then
        if ( iday /= id ) then
          call random_pick(24.0_rkx,ihfac,24)
          call bcast(ihfac)
          iday = id
        end if
      end if
    else
      if ( ncid == -1 ) then
        call grid_collect(lm%xlon,alon,jci1,jci2,ici1,ici2)
        call grid_collect(lm%xlat,alat,jci1,jci2,ici1,ici2)
        call getmem(acp0,jci1,jci2,ici1,ici2,'clm45:acp0')
        call getmem(acp1,jci1,jci2,ici1,ici2,'clm45:acp1')
        call getmem(acp2,jci1,jci2,ici1,ici2,'clm45:acp2')
        if ( lcru_rand ) then
          call getmem(ihfac,1,24,'clm45:ihfac')
        end if
        call grid_distribute(rcp,acp0,jci1,jci2,ici1,ici2)
        call grid_distribute(rcp,acp1,jci1,jci2,ici1,ici2)
        call grid_distribute(rcp,acp2,jci1,jci2,ici1,ici2)
        ncid = 0
        imon = im
      end if
      if ( imon /= im ) then
        acp0 = acp1
        acp1 = acp2
        call grid_distribute(rcp,acp2,jci1,jci2,ici1,ici2)
        imon = im
      end if
      if ( lcru_rand ) then
        if ( iday /= id ) then
          call bcast(ihfac)
          iday = id
        end if
      end if
    end if
    ndm = ndaypm(iy,im,nextdate%calendar)
    pm = real(id,rk8)/real(ndm,rk8)
    f1 = max(0.5_rk8 - pm,0.0_rk8)
    f2 = max(pm - 0.5_rk8,0.0_rk8)
    if ( lcru_rand ) then
      do i = ici1, ici2
        do j = jci1, jci2
          if ( acp0(j,i) > 0.0_rk8 .and. acp0(j,i) < 10000.0_rk8 ) then
            m1 = acp0(j,i) * f1 + acp1(j,i) * (1.0_rk8-f1)
            m2 = acp1(j,i) * (1.0_rk8-f2) + acp2(j,i) * f2
            temps(j,i) = real((m1+m2) / (2.0_rk8*secpd) * ihfac(ih+1),rkx)
          end if
        end do
      end do
    else
      do i = ici1, ici2
        do j = jci1, jci2
          if ( acp0(j,i) > 0.0_rk8 .and. acp0(j,i) < 10000.0_rk8 ) then
            m1 = acp0(j,i) * f1 + acp1(j,i) * (1.0_rk8-f1)
            m2 = acp1(j,i) * (1.0_rk8-f2) + acp2(j,i) * f2
            temps(j,i) = real((m1+m2) / (2.0_rk8*secpd),rkx)
          end if
        end do
      end do
    end if
  end subroutine read_cru_pre

end module mod_clm_regcm
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
