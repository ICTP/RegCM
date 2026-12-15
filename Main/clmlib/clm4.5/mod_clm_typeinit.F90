module mod_clm_typeinit
  !
  ! Allocate clmtype components and initialize them to signaling NaN.
  !
  use mod_intkinds, only : bigint, ik4
  use mod_realkinds, only : nan_r8, rk8
  use mod_mpmessage, only : fatal
  use mod_clm_type, only : carbon_balance_type, clm3, column_cflux_type, &
    column_cstate_type, column_eflux_type, column_estate_type, &
    column_nflux_type, column_nstate_type, column_pstate_type, column_type, &
    column_wflux_type, column_wstate_type, decomp_cascade_con, &
    energy_balance_type, gridcell_eflux_type, gridcell_efstate_type, &
    gridcell_estate_type, gridcell_type, gridcell_wflux_type, &
    gridcell_wstate_type, landunit_eflux_type, landunit_pstate_type, &
    landunit_type, nitrogen_balance_type, pft_cflux_type, pft_cstate_type, &
    pft_depvd_type, pft_dflux_type, pft_eflux_type, pft_epv_type, &
    pft_estate_type, pft_mflux_type, pft_nflux_type, pft_nstate_type, &
    pft_pstate_type, pft_psynstate_type, pft_type, pft_vflux_type, &
    pft_vstate_type, pft_wflux_type, pft_wstate_type, pftcon, &
    water_balance_type
#if (defined CNDV)
  use mod_clm_type, only : dgv_pftcon, gridcell_dgvstate_type, &
    pft_dgvstate_type
#endif
#ifdef LCH4
  use mod_clm_type, only : column_ch4_type, gridcell_ch4_type
#endif
  use mod_clm_varpar, only : ndecomp_cascade_transitions, ndecomp_pools, &
    ndst, ngases, nlevcan, nlevdecomp_full, nlevgrnd, nlevlak, nlevsno, &
    nlevsoi, nlevurb, numpft, numrad
#if (defined VICHYDRO)
  use mod_clm_varpar, only : nlayer, nlayert
#endif
#if (defined VICHYDRO)
#endif
  use mod_clm_varctl, only : source, use_c13, use_c14
  use mod_clm_decomp, only : get_proc_bounds, get_proc_global
  use mod_clm_varcon, only : spval, ispval
  use mod_clm_surfrd, only : crop_prog
  use mod_clm_megan, only : shr_megan_megcomps_n
  use mod_clm_drydep, only : n_drydep, drydep_method, DD_XLND

  implicit none

  private

  save

  public :: initClmtype

  contains
  !
  ! Initialize clmtype components to signaling nan
  ! The following clmtype components should NOT be initialized here
  ! since they are set in routine clm_map which is called before this
  ! routine is invoked
  !    *%area, *%wtlnd, *%wtxy, *%ixy, *%jxy, *%mxy, %snindex
  !    *%ifspecial, *%ityplun, *%itype
  !    *%pfti, *%pftf, *%pftn
  !    *%coli, *%colf, *%coln
  !    *%luni, *%lunf, *%lunn
  !
  subroutine initClmtype()
    implicit none
    integer(ik4) :: begp, endp ! per-proc beginning and ending pft indices
    integer(ik4) :: begc, endc ! per-proc beginning and ending column indices
    integer(ik4) :: begl, endl ! per-proc beginning and ending landunit indices
    integer(ik4) :: begg, endg ! per-proc gridcell ending gridcell indices
    integer(ik4) :: numg        ! total number of gridcells across all proc
    integer(ik4) :: numl        ! total number of landunits across all proc
    integer(ik4) :: numc        ! total number of columns across all proc
    integer(ik4) :: nump        ! total number of pfts across all proc

    ! Determine necessary indices

    call get_proc_bounds(begg,endg,begl,endl,begc,endc,begp,endp)
    call get_proc_global(numg,numl,numc,nump)

    call init_pft_type     (begp, endp, clm3%g%l%c%p)
    call init_column_type  (begc, endc, clm3%g%l%c)
    call init_landunit_type(begl, endl, clm3%g%l)
    call init_gridcell_type(begg, endg, clm3%g)

    ! pft ecophysiological constants

    call init_pft_ecophys_constants()

    call init_decomp_cascade_constants()

#if (defined CNDV)
    ! pft DGVM-specific ecophysiological constants

    call init_pft_DGVMecophys_constants()
#endif

    ! energy balance structures (all levels)

    call init_energy_balance_type(begp, endp, clm3%g%l%c%p%pebal)
    call init_energy_balance_type(begc, endc, clm3%g%l%c%cebal)

    ! water balance structures (all levels)

    call init_water_balance_type(begp, endp, clm3%g%l%c%p%pwbal)
    call init_water_balance_type(begc, endc, clm3%g%l%c%cwbal)

    ! carbon balance structures (pft and column levels)

    call init_carbon_balance_type(begp, endp, clm3%g%l%c%p%pcbal)
    call init_carbon_balance_type(begc, endc, clm3%g%l%c%ccbal)

    ! nitrogen balance structures (pft and column levels)

    call init_nitrogen_balance_type(begp, endp, clm3%g%l%c%p%pnbal)
    call init_nitrogen_balance_type(begc, endc, clm3%g%l%c%cnbal)

    ! pft physical state variables at pft level and averaged to the column

    call init_pft_pstate_type(begp, endp, clm3%g%l%c%p%pps)
    call init_pft_pstate_type(begc, endc, clm3%g%l%c%cps%pps_a)

    ! pft ecophysiological variables (only at the pft level for now)
    call init_pft_epv_type(begp, endp, clm3%g%l%c%p%pepv)

    !pft photosynthesis relevant variables
    call init_pft_psynstate_type(begp, endp, clm3%g%l%c%p%ppsyns)
#if (defined CNDV)
    ! pft DGVM state variables at pft level and averaged to column

    call init_pft_pdgvstate_type(begp, endp, clm3%g%l%c%p%pdgvs)
#endif
#if (defined CNDV)
    call init_pft_pdgvstate_type(begc, endc, clm3%g%l%c%cdgvs%pdgvs_a)
#endif
    call init_pft_vstate_type(begp, endp, clm3%g%l%c%p%pvs)

    ! pft energy state variables at the pft level and averaged to the column

    call init_pft_estate_type(begp, endp, clm3%g%l%c%p%pes)
    call init_pft_estate_type(begc, endc, clm3%g%l%c%ces%pes_a)

    ! pft water state variables at the pft level and averaged to the column

    call init_pft_wstate_type(begp, endp, clm3%g%l%c%p%pws)
    call init_pft_wstate_type(begc, endc, clm3%g%l%c%cws%pws_a)

    ! pft carbon state variables at the pft level and averaged to the column

    call init_pft_cstate_type(begp, endp, clm3%g%l%c%p%pcs)
    call init_pft_cstate_type(begc, endc, clm3%g%l%c%ccs%pcs_a)

    if ( use_c13 ) then
      call init_pft_cstate_type(begp, endp, clm3%g%l%c%p%pc13s)
      call init_pft_cstate_type(begc, endc, clm3%g%l%c%cc13s%pcs_a)
#ifdef CROP
      call fatal(__FILE__,__LINE__, &
       "initClmtype ERROR:: CROP and C13 can NOT be on at the same time")
#endif
    end if

    if ( use_c14 ) then
      call init_pft_cstate_type(begp, endp, clm3%g%l%c%p%pc14s)
      call init_pft_cstate_type(begc, endc, clm3%g%l%c%cc14s%pcs_a)
#ifdef CROP
      call fatal(__FILE__,__LINE__,&
       "initClmtype ERROR:: CROP and C14 can NOT be on at the same time")
#endif
    end if

    ! pft nitrogen state variables at the pft level and averaged to the column

    call init_pft_nstate_type(begp, endp, clm3%g%l%c%p%pns)
    call init_pft_nstate_type(begc, endc, clm3%g%l%c%cns%pns_a)

    ! pft energy flux variables at pft level and averaged to column

    call init_pft_eflux_type(begp, endp, clm3%g%l%c%p%pef)
    call init_pft_eflux_type(begc, endc, clm3%g%l%c%cef%pef_a)

    ! pft momentum flux variables at pft level and averaged to the column

    call init_pft_mflux_type(begp, endp, clm3%g%l%c%p%pmf)
    call init_pft_mflux_type(begc, endc, clm3%g%l%c%cmf%pmf_a)

    ! pft water flux variables

    call init_pft_wflux_type(begp, endp, clm3%g%l%c%p%pwf)
    call init_pft_wflux_type(begc, endc, clm3%g%l%c%cwf%pwf_a)

    ! pft carbon flux variables at pft level and averaged to column

    call init_pft_cflux_type(begp, endp, clm3%g%l%c%p%pcf)
    call init_pft_cflux_type(begc, endc, clm3%g%l%c%ccf%pcf_a)

    if ( use_c13 ) then
      call init_pft_cflux_type(begp, endp, clm3%g%l%c%p%pc13f)
      call init_pft_cflux_type(begc, endc, clm3%g%l%c%cc13f%pcf_a)
    end if

    if ( use_c14 ) then
      call init_pft_cflux_type(begp, endp, clm3%g%l%c%p%pc14f)
      call init_pft_cflux_type(begc, endc, clm3%g%l%c%cc14f%pcf_a)
    end if

    ! pft nitrogen flux variables at pft level and averaged to column

    call init_pft_nflux_type(begp, endp, clm3%g%l%c%p%pnf)
    call init_pft_nflux_type(begc, endc, clm3%g%l%c%cnf%pnf_a)

    ! pft VOC flux variables at pft level

    call init_pft_vflux_type(begp, endp, clm3%g%l%c%p%pvf)

    ! gridcell VOC emission factors (heald, 05/06)

    call init_gridcell_efstate_type(begg, endg, clm3%g%gve)

    ! pft dust flux variables at pft level and averaged to column

    call init_pft_dflux_type(begp, endp, clm3%g%l%c%p%pdf)
    call init_pft_dflux_type(begc, endc, clm3%g%l%c%cdf%pdf_a)

    ! pft dry dep velocity variables at pft level and averaged to column

    call init_pft_depvd_type(begp, endp, clm3%g%l%c%p%pdd)

    ! column physical state variables at column level and averaged to
    ! the landunit

    call init_column_pstate_type(begc, endc, clm3%g%l%c%cps)
    call init_column_pstate_type(begl, endl, clm3%g%l%lps%cps_a)

    ! column energy state variables at column level and averaged to
    ! the gridcell

    call init_column_estate_type(begc, endc, clm3%g%l%c%ces)
    call init_column_estate_type(begg, endg, clm3%g%ges%ces_a)

    ! column water state variables at column level and averaged to
    ! the gridcell

    call init_column_wstate_type(begc, endc, clm3%g%l%c%cws)
    call init_column_wstate_type(begg, endg, clm3%g%gws%cws_a)

    ! column carbon state variables at column level

    call init_column_cstate_type(begc, endc, clm3%g%l%c%ccs)

    if ( use_c13 ) then
      call init_column_cstate_type(begc, endc, clm3%g%l%c%cc13s)
    end if

    if ( use_c14 ) then
      call init_column_cstate_type(begc, endc, clm3%g%l%c%cc14s)
    end if
    ! column nitrogen state variables at column level

    ! column nitrogen state variables at column level

    call init_column_nstate_type(begc, endc, clm3%g%l%c%cns)

    ! column energy flux variables at column level and averaged to
    ! the landunit and gridcell

    call init_column_eflux_type(begc, endc, clm3%g%l%c%cef)
    call init_column_eflux_type(begl, endl, clm3%g%l%lef%cef_a)
    call init_column_eflux_type(begg, endg, clm3%g%gef%cef_a)

    ! column water flux variables at column level and averaged to
    ! gridcell

    call init_column_wflux_type(begc, endc, clm3%g%l%c%cwf)
    call init_column_wflux_type(begg, endg, clm3%g%gwf%cwf_a)

    ! column carbon flux variables at column level

    call init_column_cflux_type(begc, endc, clm3%g%l%c%ccf)

    if ( use_c13 ) then
      call init_column_cflux_type(begc, endc, clm3%g%l%c%cc13f)
    end if

    if ( use_c14 ) then
      call init_column_cflux_type(begc, endc, clm3%g%l%c%cc14f)
    end if

#if (defined LCH4)
    ! column CH4 flux variables at column level
    call init_column_ch4_type(begc, endc, clm3%g%l%c%cch4)
#endif

    ! column nitrogen flux variables at column level

    call init_column_nflux_type(begc, endc, clm3%g%l%c%cnf)

    ! land unit physical state variables

    call init_landunit_pstate_type(begl, endl, clm3%g%l%lps)

    ! land unit energy flux variables

    call init_landunit_eflux_type(begl, endl, clm3%g%l%lef)

#if (defined CNDV)
    ! gridcell DGVM variables

    call init_gridcell_dgvstate_type(begg, endg, clm3%g%gdgvs)
#endif

    ! gridcell physical state variables


    ! gridcell: water flux variables

    call init_gridcell_wflux_type(begg, endg, clm3%g%gwf)

    ! gridcell: energy flux variables

    call init_gridcell_eflux_type(begg, endg, clm3%g%gef)

    ! gridcell: water state variables

    call init_gridcell_wstate_type(begg, endg, clm3%g%gws)

    ! gridcell: energy state variables

    call init_gridcell_estate_type(begg, endg, clm3%g%ges)

#if (defined LCH4)
    ! gridcell: ch4 variables

    call init_gridcell_ch4_type(begg, endg, clm3%g%gch4)
#endif

  contains
  !
  ! Initialize components of pft_type structure
  !
  subroutine init_pft_type (ibeg,iend,p)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type(pft_type), intent(inout) :: p

    allocate(p%gridcell(ibeg:iend),p%wtgcell(ibeg:iend))
    allocate(p%landunit(ibeg:iend),p%wtlunit(ibeg:iend))
    allocate(p%column  (ibeg:iend),p%wtcol  (ibeg:iend))

    allocate(p%itype(ibeg:iend))
    allocate(p%mxy(ibeg:iend))
    allocate(p%active(ibeg:iend))
  end subroutine init_pft_type
  !
  ! Initialize components of column_type structure
  !
  subroutine init_column_type (ibeg,iend,c)
! !ARGUMENTS:
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type(column_type), intent(inout) :: c

   allocate(c%gridcell(ibeg:iend),c%wtgcell(ibeg:iend))
   allocate(c%landunit(ibeg:iend),c%wtlunit(ibeg:iend))

   allocate(c%pfti(ibeg:iend),c%pftf(ibeg:iend),c%npfts(ibeg:iend))

   allocate(c%itype(ibeg:iend))
   allocate(c%active(ibeg:iend))
  end subroutine init_column_type
  !
  ! Initialize components of landunit_type structure
  !
  subroutine init_landunit_type (ibeg,iend,l)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type(landunit_type), intent(inout) :: l

    allocate(l%gridcell(ibeg:iend),l%wtgcell(ibeg:iend))

    allocate(l%coli(ibeg:iend),l%colf(ibeg:iend),l%ncolumns(ibeg:iend))
    allocate(l%pfti(ibeg:iend),l%pftf(ibeg:iend),l%npfts   (ibeg:iend))

    allocate(l%itype(ibeg:iend))
    allocate(l%ifspecial(ibeg:iend))
    allocate(l%lakpoi(ibeg:iend))
    allocate(l%urbpoi(ibeg:iend))
    allocate(l%udenstype(ibeg:iend))
    allocate(l%active(ibeg:iend))

    ! MV - these should be moved to landunit physical state -MV
    allocate(l%canyon_hwr(ibeg:iend))
    l%canyon_hwr = nan_r8
    allocate(l%wtroad_perv(ibeg:iend))
    l%wtroad_perv = nan_r8
    allocate(l%ht_roof(ibeg:iend))
    l%ht_roof = nan_r8
    allocate(l%wtlunit_roof(ibeg:iend))
    l%wtlunit_roof = nan_r8
    allocate(l%wind_hgt_canyon(ibeg:iend))
    l%wind_hgt_canyon = nan_r8
    allocate(l%z_0_town(ibeg:iend))
    l%z_0_town = nan_r8
    allocate(l%z_d_town(ibeg:iend))
    l%z_d_town = nan_r8
  end subroutine init_landunit_type
  !
  ! Initialize components of gridcell_type structure
  !
  subroutine init_gridcell_type (ibeg,iend,g)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type(gridcell_type), intent(inout) :: g

    allocate(g%luni(ibeg:iend),g%lunf(ibeg:iend),g%nlandunits(ibeg:iend))
    allocate(g%coli(ibeg:iend),g%colf(ibeg:iend),g%ncolumns  (ibeg:iend))
    allocate(g%pfti(ibeg:iend),g%pftf(ibeg:iend),g%npfts     (ibeg:iend))

    allocate(g%gindex(ibeg:iend))
    allocate(g%area(ibeg:iend))
    allocate(g%lat(ibeg:iend))
    allocate(g%lon(ibeg:iend))
    allocate(g%latdeg(ibeg:iend))
    allocate(g%londeg(ibeg:iend))
    allocate(g%gindex_a(ibeg:iend))
    allocate(g%lat_a(ibeg:iend))
    allocate(g%lon_a(ibeg:iend))
    allocate(g%latdeg_a(ibeg:iend))
    allocate(g%londeg_a(ibeg:iend))

    allocate(g%gris_mask(ibeg:iend))
    g%gris_mask = nan_r8
    allocate(g%gris_area(ibeg:iend))
    g%gris_area = nan_r8
    allocate(g%aais_mask(ibeg:iend))
    g%aais_mask = nan_r8
    allocate(g%aais_area(ibeg:iend))
    g%aais_area = nan_r8
    allocate(g%tws(ibeg:iend))
    g%tws = nan_r8
  end subroutine init_gridcell_type
  !
  ! Initialize energy balance variables
  !
  subroutine init_energy_balance_type(ibeg,iend,ebal)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type(energy_balance_type), intent(inout) :: ebal

    allocate(ebal%errsoi(ibeg:iend))
    ebal%errsoi = nan_r8
    allocate(ebal%errseb(ibeg:iend))
    ebal%errseb = nan_r8
    allocate(ebal%errsol(ibeg:iend))
    ebal%errsol = nan_r8
    allocate(ebal%errlon(ibeg:iend))
    ebal%errlon = nan_r8
  end subroutine init_energy_balance_type
  !
  ! Initialize water balance variables
  !
  subroutine init_water_balance_type(ibeg,iend,wbal)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type(water_balance_type), intent(inout) :: wbal

    allocate(wbal%begwb(ibeg:iend))
    wbal%begwb = nan_r8
    allocate(wbal%endwb(ibeg:iend))
    wbal%endwb = nan_r8
    allocate(wbal%errh2o(ibeg:iend))
    wbal%errh2o = nan_r8
  end subroutine init_water_balance_type
  !
  ! Initialize carbon balance variables
  !
  subroutine init_carbon_balance_type(ibeg,iend,cbal)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type(carbon_balance_type), intent(inout) :: cbal

    allocate(cbal%begcb(ibeg:iend))
    cbal%begcb = nan_r8
    allocate(cbal%endcb(ibeg:iend))
    cbal%endcb = nan_r8
    allocate(cbal%errcb(ibeg:iend))
    cbal%errcb = nan_r8
  end subroutine init_carbon_balance_type
  !
  ! Initialize nitrogen balance variables
  !
  subroutine init_nitrogen_balance_type(ibeg,iend,nbal)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type(nitrogen_balance_type), intent(inout) :: nbal

    allocate(nbal%begnb(ibeg:iend))
    nbal%begnb = nan_r8
    allocate(nbal%endnb(ibeg:iend))
    nbal%endnb = nan_r8
    allocate(nbal%errnb(ibeg:iend))
    nbal%errnb = nan_r8
  end subroutine init_nitrogen_balance_type
  !
  ! Initialize pft physical state
  !
  subroutine init_pft_ecophys_constants()
    implicit none

    allocate(pftcon%noveg(0:numpft))
    pftcon%noveg = bigint
    allocate(pftcon%tree(0:numpft))
    pftcon%tree = bigint
    allocate(pftcon%smpso(0:numpft))
    pftcon%smpso = nan_r8
    allocate(pftcon%smpsc(0:numpft))
    pftcon%smpsc = nan_r8
    allocate(pftcon%fnitr(0:numpft))
    pftcon%fnitr = nan_r8
    allocate(pftcon%foln(0:numpft))
    pftcon%foln = nan_r8
    allocate(pftcon%dleaf(0:numpft))
    pftcon%dleaf = nan_r8
    allocate(pftcon%c3psn(0:numpft))
    pftcon%c3psn = nan_r8
    allocate(pftcon%xl(0:numpft))
    pftcon%xl = nan_r8
    allocate(pftcon%rhol(0:numpft,numrad))
    pftcon%rhol = nan_r8
    allocate(pftcon%rhos(0:numpft,numrad))
    pftcon%rhos = nan_r8
    allocate(pftcon%taul(0:numpft,numrad))
    pftcon%taul = nan_r8
    allocate(pftcon%taus(0:numpft,numrad))
    pftcon%taus = nan_r8
    allocate(pftcon%z0mr(0:numpft))
    pftcon%z0mr = nan_r8
    allocate(pftcon%displar(0:numpft))
    pftcon%displar = nan_r8
    allocate(pftcon%roota_par(0:numpft))
    pftcon%roota_par = nan_r8
    allocate(pftcon%rootb_par(0:numpft))
    pftcon%rootb_par = nan_r8
    allocate(pftcon%slatop(0:numpft))
    pftcon%slatop = nan_r8
    allocate(pftcon%dsladlai(0:numpft))
    pftcon%dsladlai = nan_r8
    allocate(pftcon%leafcn(0:numpft))
    pftcon%leafcn = nan_r8
    allocate(pftcon%flnr(0:numpft))
    pftcon%flnr = nan_r8
    allocate(pftcon%woody(0:numpft))
    pftcon%woody = nan_r8
    allocate(pftcon%lflitcn(0:numpft))
    pftcon%lflitcn = nan_r8
    allocate(pftcon%frootcn(0:numpft))
    pftcon%frootcn = nan_r8
    allocate(pftcon%livewdcn(0:numpft))
    pftcon%livewdcn = nan_r8
    allocate(pftcon%deadwdcn(0:numpft))
    pftcon%deadwdcn = nan_r8
    allocate(pftcon%graincn(0:numpft))
    pftcon%graincn = nan_r8
    allocate(pftcon%froot_leaf(0:numpft))
    pftcon%froot_leaf = nan_r8
    allocate(pftcon%stem_leaf(0:numpft))
    pftcon%stem_leaf = nan_r8
    allocate(pftcon%croot_stem(0:numpft))
    pftcon%croot_stem = nan_r8
    allocate(pftcon%flivewd(0:numpft))
    pftcon%flivewd = nan_r8
    allocate(pftcon%fcur(0:numpft))
    pftcon%fcur = nan_r8
    allocate(pftcon%lf_flab(0:numpft))
    pftcon%lf_flab = nan_r8
    allocate(pftcon%lf_fcel(0:numpft))
    pftcon%lf_fcel = nan_r8
    allocate(pftcon%lf_flig(0:numpft))
    pftcon%lf_flig = nan_r8
    allocate(pftcon%fr_flab(0:numpft))
    pftcon%fr_flab = nan_r8
    allocate(pftcon%fr_fcel(0:numpft))
    pftcon%fr_fcel = nan_r8
    allocate(pftcon%fr_flig(0:numpft))
    pftcon%fr_flig = nan_r8
    allocate(pftcon%leaf_long(0:numpft))
    pftcon%leaf_long = nan_r8
    allocate(pftcon%evergreen(0:numpft))
    pftcon%evergreen = nan_r8
    allocate(pftcon%stress_decid(0:numpft))
    pftcon%stress_decid = nan_r8
    allocate(pftcon%season_decid(0:numpft))
    pftcon%season_decid = nan_r8
    allocate(pftcon%dwood(0:numpft))
    pftcon%dwood = nan_r8
    allocate(pftcon%rootprof_beta(0:numpft))
    pftcon%rootprof_beta = nan_r8
    allocate(pftcon%fertnitro(0:numpft))
    pftcon%fertnitro = nan_r8
    allocate(pftcon%fleafcn(0:numpft))
    pftcon%fleafcn = nan_r8
    allocate(pftcon%ffrootcn(0:numpft))
    pftcon%ffrootcn = nan_r8
    allocate(pftcon%fstemcn(0:numpft))
    pftcon%fstemcn = nan_r8
  end subroutine init_pft_ecophys_constants
  !
  ! Initialize decomposition cascade state
  !
  subroutine init_decomp_cascade_constants()
    implicit none
    integer(ik4) :: nct, np
    nct = ndecomp_cascade_transitions
    np = ndecomp_pools
    !-- properties of each pathway along decomposition cascade
    allocate(decomp_cascade_con%cascade_step_name(1:nct))
    allocate(decomp_cascade_con%cascade_donor_pool(1:nct))
    decomp_cascade_con%cascade_donor_pool = 0
    allocate(decomp_cascade_con%cascade_receiver_pool(1:nct))
    decomp_cascade_con%cascade_receiver_pool = 0
    !-- properties of each decomposing pool
    allocate(decomp_cascade_con%floating_cn_ratio_decomp_pools(0:np))
    decomp_cascade_con%floating_cn_ratio_decomp_pools = .false.
    allocate(decomp_cascade_con%decomp_pool_name_restart(0:np))
    allocate(decomp_cascade_con%decomp_pool_name_history(0:np))
    allocate(decomp_cascade_con%decomp_pool_name_long(0:np))
    allocate(decomp_cascade_con%decomp_pool_name_short(0:np))
    allocate(decomp_cascade_con%is_litter(0:np))
    decomp_cascade_con%is_litter = .false.
    allocate(decomp_cascade_con%is_soil(0:np))
    decomp_cascade_con%is_soil = .false.
    allocate(decomp_cascade_con%is_cwd(0:np))
    decomp_cascade_con%is_cwd = .false.
    allocate(decomp_cascade_con%initial_cn_ratio(0:np))
    decomp_cascade_con%initial_cn_ratio = nan_r8
    allocate(decomp_cascade_con%initial_stock(0:np))
    decomp_cascade_con%initial_stock = nan_r8
    allocate(decomp_cascade_con%is_metabolic(0:np))
    decomp_cascade_con%is_metabolic = .false.
    allocate(decomp_cascade_con%is_cellulose(0:np))
    decomp_cascade_con%is_cellulose = .false.
    allocate(decomp_cascade_con%is_lignin(0:np))
    decomp_cascade_con%is_lignin = .false.
    allocate(decomp_cascade_con%spinup_factor(0:np))
    decomp_cascade_con%spinup_factor = nan_r8
    !-- properties of each pathway along decomposition cascade
    decomp_cascade_con%cascade_step_name(1:nct) = ''
    !-- properties of each decomposing pool
    decomp_cascade_con%decomp_pool_name_history(0:np) = ''
    decomp_cascade_con%decomp_pool_name_restart(0:np) = ''
    decomp_cascade_con%decomp_pool_name_long(0:np) = ''
    decomp_cascade_con%decomp_pool_name_short(0:np) = ''
  end subroutine init_decomp_cascade_constants

#if (defined CNDV)
  !
  ! Initialize pft physical state
  !
  subroutine init_pft_DGVMecophys_constants()
    implicit none

    allocate(dgv_pftcon%crownarea_max(0:numpft))
    dgv_pftcon%crownarea_max = nan_r8
    allocate(dgv_pftcon%tcmin(0:numpft))
    dgv_pftcon%tcmin = nan_r8
    allocate(dgv_pftcon%tcmax(0:numpft))
    dgv_pftcon%tcmax = nan_r8
    allocate(dgv_pftcon%gddmin(0:numpft))
    dgv_pftcon%gddmin = nan_r8
    allocate(dgv_pftcon%twmax(0:numpft))
    dgv_pftcon%twmax = nan_r8
    allocate(dgv_pftcon%reinickerp(0:numpft))
    dgv_pftcon%reinickerp = nan_r8
    allocate(dgv_pftcon%allom1(0:numpft))
    dgv_pftcon%allom1 = nan_r8
    allocate(dgv_pftcon%allom2(0:numpft))
    dgv_pftcon%allom2 = nan_r8
    allocate(dgv_pftcon%allom3(0:numpft))
    dgv_pftcon%allom3 = nan_r8
  end subroutine init_pft_DGVMecophys_constants

#endif
  !
  ! Initialize pft physical state
  !
  subroutine init_pft_pstate_type(ibeg,iend,pps)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_pstate_type), intent(inout) :: pps

    allocate(pps%prec10(ibeg:iend))
    pps%prec10 = nan_r8 !F. Li and S. Levis
    allocate(pps%prec60(ibeg:iend))
    pps%prec60 = nan_r8 !F. Li and S. Levis
    allocate(pps%frac_veg_nosno(ibeg:iend))
    pps%frac_veg_nosno = bigint
    allocate(pps%frac_veg_nosno_alb(ibeg:iend))
    pps%frac_veg_nosno_alb = 0
    allocate(pps%emv(ibeg:iend))
    pps%emv = nan_r8
    allocate(pps%z0mv(ibeg:iend))
    pps%z0mv = 0.0_rk8
    allocate(pps%z0hv(ibeg:iend))
    pps%z0hv = 0.0_rk8
    allocate(pps%z0qv(ibeg:iend))
    pps%z0qv = 0.0_rk8
    allocate(pps%rootfr(ibeg:iend,1:nlevgrnd))
    pps%rootfr = spval
    allocate(pps%rootr(ibeg:iend,1:nlevgrnd))
    pps%rootr = spval
    allocate(pps%rresis(ibeg:iend,1:nlevgrnd))
    pps%rresis = spval
    allocate(pps%dewmx(ibeg:iend))
    pps%dewmx = nan_r8
    allocate(pps%rssun(ibeg:iend))
    pps%rssun = nan_r8
    allocate(pps%rssha(ibeg:iend))
    pps%rssha = nan_r8
    allocate(pps%rhal(ibeg:iend))
    pps%rhal = nan_r8
    allocate(pps%vpdal(ibeg:iend))
    pps%vpdal = nan_r8
    allocate(pps%rssun_z(ibeg:iend,1:nlevcan))
    pps%rssun_z = nan_r8
    allocate(pps%rssha_z(ibeg:iend,1:nlevcan))
    pps%rssha_z = nan_r8
    allocate(pps%laisun(ibeg:iend))
    pps%laisun = nan_r8
    allocate(pps%laisha(ibeg:iend))
    pps%laisha = nan_r8
    allocate(pps%laisun_z(ibeg:iend,1:nlevcan))
    pps%laisun_z = nan_r8
    allocate(pps%laisha_z(ibeg:iend,1:nlevcan))
    pps%laisha_z = nan_r8
    allocate(pps%btran(ibeg:iend))
    pps%btran = spval
    allocate(pps%btran2(ibeg:iend))
    pps%btran2 = spval ! F. Li and S. Levis
    allocate(pps%fsun(ibeg:iend))
    pps%fsun = spval
    allocate(pps%tlai(ibeg:iend))
    pps%tlai = 0.0_rk8
    allocate(pps%tsai(ibeg:iend))
    pps%tsai = 0.0_rk8
    allocate(pps%elai(ibeg:iend))
    pps%elai = 0.0_rk8
    allocate(pps%esai(ibeg:iend))
    pps%esai = 0.0_rk8
    allocate(pps%fwet(ibeg:iend))
    pps%fwet = nan_r8
    allocate(pps%fdry(ibeg:iend))
    pps%fdry = nan_r8
    allocate(pps%dt_veg(ibeg:iend))
    pps%dt_veg = nan_r8
    allocate(pps%htop(ibeg:iend))
    pps%htop = 0.0_rk8
    allocate(pps%hbot(ibeg:iend))
    pps%hbot = 0.0_rk8
    allocate(pps%z0m(ibeg:iend))
    pps%z0m = nan_r8
    allocate(pps%z0h(ibeg:iend))
    pps%z0h = nan_r8
    allocate(pps%z0q(ibeg:iend))
    pps%z0q = nan_r8
    allocate(pps%displa(ibeg:iend))
    pps%displa = nan_r8
    allocate(pps%albd(ibeg:iend,1:numrad))
    pps%albd = nan_r8
    allocate(pps%albi(ibeg:iend,1:numrad))
    pps%albi = nan_r8
    allocate(pps%fabd(ibeg:iend,1:numrad))
    pps%fabd = nan_r8
    allocate(pps%fabd_sun(ibeg:iend,1:numrad))
    pps%fabd_sun = nan_r8
    allocate(pps%fabd_sha(ibeg:iend,1:numrad))
    pps%fabd_sha = nan_r8
    allocate(pps%fabi(ibeg:iend,1:numrad))
    pps%fabi = nan_r8
    allocate(pps%fabi_sun(ibeg:iend,1:numrad))
    pps%fabi_sun = nan_r8
    allocate(pps%fabi_sha(ibeg:iend,1:numrad))
    pps%fabi_sha = nan_r8
    allocate(pps%ftdd(ibeg:iend,1:numrad))
    pps%ftdd = nan_r8
    allocate(pps%ftid(ibeg:iend,1:numrad))
    pps%ftid = nan_r8
    allocate(pps%ftii(ibeg:iend,1:numrad))
    pps%ftii = nan_r8
    allocate(pps%vcmaxcintsun(ibeg:iend))
    pps%vcmaxcintsun = nan_r8
    allocate(pps%vcmaxcintsha(ibeg:iend))
    pps%vcmaxcintsha = nan_r8
    allocate(pps%ncan(ibeg:iend))
    pps%ncan = 0
    allocate(pps%nrad(ibeg:iend))
    pps%nrad = 0
    allocate(pps%fabd_sun_z(ibeg:iend,1:nlevcan))
    pps%fabd_sun_z = 0.0_rk8
    allocate(pps%fabd_sha_z(ibeg:iend,1:nlevcan))
    pps%fabd_sha_z = 0.0_rk8
    allocate(pps%fabi_sun_z(ibeg:iend,1:nlevcan))
    pps%fabi_sun_z = 0.0_rk8
    allocate(pps%fabi_sha_z(ibeg:iend,1:nlevcan))
    pps%fabi_sha_z = 0.0_rk8
    allocate(pps%fsun_z(ibeg:iend,1:nlevcan))
    pps%fsun_z = 0.0_rk8
    allocate(pps%tlai_z(ibeg:iend,1:nlevcan))
    pps%tlai_z = 0.0_rk8
    allocate(pps%tsai_z(ibeg:iend,1:nlevcan))
    pps%tsai_z = 0.0_rk8
    allocate(pps%u10(ibeg:iend))
    pps%u10 = nan_r8
    allocate(pps%u10_clm(ibeg:iend))
    pps%u10_clm = nan_r8
    allocate(pps%va(ibeg:iend))
    pps%va = nan_r8
    allocate(pps%fv(ibeg:iend))
    pps%fv = nan_r8
    allocate(pps%ram1(ibeg:iend))
    pps%ram1 = nan_r8
    allocate(pps%rah1(ibeg:iend))
    pps%rah1 = nan_r8
    allocate(pps%br1(ibeg:iend))
    pps%br1 = nan_r8
    allocate(pps%burndate(ibeg:iend))
    pps%burndate = ispval ! F. Li and S. Levis
    allocate(pps%ram1_lake(ibeg:iend))
    pps%ram1_lake = nan_r8
    allocate(pps%rh_leaf(ibeg:iend))
    pps%rh_leaf = spval
    allocate(pps%rhaf(ibeg:iend))
    pps%rhaf = spval
    if ( crop_prog ) then
      allocate(pps%hdidx(ibeg:iend))
      pps%hdidx = nan_r8
      allocate(pps%cumvd(ibeg:iend))
      pps%cumvd = nan_r8
      allocate(pps%htmx(ibeg:iend))
      pps%htmx = 0.0_rk8
      allocate(pps%vf(ibeg:iend))
      pps%vf = 0.0_rk8
      allocate(pps%gddmaturity(ibeg:iend))
      pps%gddmaturity = spval
      allocate(pps%gdd0(ibeg:iend))
      pps%gdd0 = spval
      allocate(pps%gdd8(ibeg:iend))
      pps%gdd8 = spval
      allocate(pps%gdd10(ibeg:iend))
      pps%gdd10 = spval
      allocate(pps%gdd020(ibeg:iend))
      pps%gdd020 = spval
      allocate(pps%gdd820(ibeg:iend))
      pps%gdd820 = spval
      allocate(pps%gdd1020(ibeg:iend))
      pps%gdd1020 = spval
      allocate(pps%gddplant(ibeg:iend))
      pps%gddplant = spval
      allocate(pps%gddtsoi(ibeg:iend))
      pps%gddtsoi = spval
      allocate(pps%huileaf(ibeg:iend))
      pps%huileaf = nan_r8
      allocate(pps%huigrain(ibeg:iend))
      pps%huigrain = nan_r8
      allocate(pps%aleafi(ibeg:iend))
      pps%aleafi = nan_r8
      allocate(pps%astemi(ibeg:iend))
      pps%astemi = nan_r8
      allocate(pps%aleaf(ibeg:iend))
      pps%aleaf = nan_r8
      allocate(pps%astem(ibeg:iend))
      pps%astem = nan_r8
      allocate(pps%croplive(ibeg:iend))
      pps%croplive = .false.
      ! make 2-D if using crop rotation
      allocate(pps%cropplant(ibeg:iend))
      pps%cropplant = .false. !,numpft))
      allocate(pps%harvdate(ibeg:iend))
      pps%harvdate = bigint !,numpft))
      allocate(pps%idop(ibeg:iend))
      pps%idop = bigint
      allocate(pps%peaklai(ibeg:iend))
      pps%peaklai = 0
    end if
    allocate(pps%vds(ibeg:iend))
    pps%vds = nan_r8
    allocate(pps%forc_hgt_u_pft(ibeg:iend))
    pps%forc_hgt_u_pft = nan_r8
    allocate(pps%forc_hgt_t_pft(ibeg:iend))
    pps%forc_hgt_t_pft = nan_r8
    allocate(pps%forc_hgt_q_pft(ibeg:iend))
    pps%forc_hgt_q_pft = nan_r8
    allocate(pps%lfpftd(ibeg:iend))      !F. Li and S. Levis

    ! 4/14/05: PET
    ! Adding isotope code

    if ( use_c13 ) then
      allocate(pps%alphapsnsun(ibeg:iend))
      pps%alphapsnsun = spval
      allocate(pps%alphapsnsha(ibeg:iend))
      pps%alphapsnsha = spval
    endif

    allocate(pps%sandfrac(ibeg:iend))
    pps%sandfrac = nan_r8
    allocate(pps%clayfrac(ibeg:iend))
    pps%clayfrac = nan_r8
    allocate(pps%mlaidiff(ibeg:iend))
    pps%mlaidiff = nan_r8
    allocate(pps%rb1(ibeg:iend))
    pps%rb1 = nan_r8
    allocate(pps%annlai(12,ibeg:iend))
    pps%annlai = nan_r8

#if (defined LCH4)
    ! CH4 code
    allocate(pps%grnd_ch4_cond(ibeg:iend))
    pps%grnd_ch4_cond = nan_r8
    allocate(pps%canopy_cond(ibeg:iend))
    pps%canopy_cond = nan_r8
#endif
   ! and vertical profiles for calculating fluxes
    allocate(pps%leaf_prof(ibeg:iend,1:nlevdecomp_full))
    pps%leaf_prof = spval
    allocate(pps%froot_prof(ibeg:iend,1:nlevdecomp_full))
    pps%froot_prof = spval
    allocate(pps%croot_prof(ibeg:iend,1:nlevdecomp_full))
    pps%croot_prof = spval
    allocate(pps%stem_prof(ibeg:iend,1:nlevdecomp_full))
    pps%stem_prof = spval

    ! 4/14/05: PET
    ! Adding isotope code    ! EBK Check this!
    !!!pps%cisun(ibeg:iend) = spval
    !!!pps%cisha(ibeg:iend) = spval
  end subroutine init_pft_pstate_type
  !
  ! Initialize pft ecophysiological variables
  !
  subroutine init_pft_epv_type(ibeg,iend,pepv)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_epv_type), intent(inout) :: pepv

    allocate(pepv%dormant_flag(ibeg:iend))
    pepv%dormant_flag = nan_r8
    allocate(pepv%days_active(ibeg:iend))
    pepv%days_active = nan_r8
    allocate(pepv%onset_flag(ibeg:iend))
    pepv%onset_flag = nan_r8
    allocate(pepv%onset_counter(ibeg:iend))
    pepv%onset_counter = nan_r8
    allocate(pepv%onset_gddflag(ibeg:iend))
    pepv%onset_gddflag = nan_r8
    allocate(pepv%onset_fdd(ibeg:iend))
    pepv%onset_fdd = nan_r8
    allocate(pepv%onset_gdd(ibeg:iend))
    pepv%onset_gdd = nan_r8
    allocate(pepv%onset_swi(ibeg:iend))
    pepv%onset_swi = nan_r8
    allocate(pepv%offset_flag(ibeg:iend))
    pepv%offset_flag = nan_r8
    allocate(pepv%offset_counter(ibeg:iend))
    pepv%offset_counter = nan_r8
    allocate(pepv%offset_fdd(ibeg:iend))
    pepv%offset_fdd = nan_r8
    allocate(pepv%offset_swi(ibeg:iend))
    pepv%offset_swi = nan_r8
    allocate(pepv%fert_counter(ibeg:iend))
    pepv%fert_counter = nan_r8
    allocate(pepv%grain_flag(ibeg:iend))
    pepv%grain_flag = nan_r8
    allocate(pepv%lgsf(ibeg:iend))
    pepv%lgsf = nan_r8
    allocate(pepv%bglfr(ibeg:iend))
    pepv%bglfr = nan_r8
    allocate(pepv%bgtr(ibeg:iend))
    pepv%bgtr = nan_r8
    allocate(pepv%dayl(ibeg:iend))
    pepv%dayl = nan_r8
    allocate(pepv%prev_dayl(ibeg:iend))
    pepv%prev_dayl = nan_r8
    allocate(pepv%annavg_t2m(ibeg:iend))
    pepv%annavg_t2m = nan_r8
    allocate(pepv%tempavg_t2m(ibeg:iend))
    pepv%tempavg_t2m = nan_r8
    allocate(pepv%gpp(ibeg:iend))
    pepv%gpp = nan_r8
    allocate(pepv%availc(ibeg:iend))
    pepv%availc = nan_r8
    allocate(pepv%xsmrpool_recover(ibeg:iend))
    pepv%xsmrpool_recover = nan_r8
    if ( use_c13 ) then
      allocate(pepv%xsmrpool_c13ratio(ibeg:iend))
      pepv%xsmrpool_c13ratio = nan_r8
    endif
    allocate(pepv%alloc_pnow(ibeg:iend))
    pepv%alloc_pnow = nan_r8
    allocate(pepv%c_allometry(ibeg:iend))
    pepv%c_allometry = nan_r8
    allocate(pepv%n_allometry(ibeg:iend))
    pepv%n_allometry = nan_r8
    allocate(pepv%plant_ndemand(ibeg:iend))
    pepv%plant_ndemand = nan_r8
    allocate(pepv%tempsum_potential_gpp(ibeg:iend))
    pepv%tempsum_potential_gpp = nan_r8
    allocate(pepv%annsum_potential_gpp(ibeg:iend))
    pepv%annsum_potential_gpp = nan_r8
    allocate(pepv%tempmax_retransn(ibeg:iend))
    pepv%tempmax_retransn = nan_r8
    allocate(pepv%annmax_retransn(ibeg:iend))
    pepv%annmax_retransn = nan_r8
    allocate(pepv%avail_retransn(ibeg:iend))
    pepv%avail_retransn = nan_r8
    allocate(pepv%plant_nalloc(ibeg:iend))
    pepv%plant_nalloc = nan_r8
    allocate(pepv%plant_calloc(ibeg:iend))
    pepv%plant_calloc = nan_r8
    allocate(pepv%excess_cflux(ibeg:iend))
    pepv%excess_cflux = nan_r8
    allocate(pepv%downreg(ibeg:iend))
    pepv%downreg = nan_r8
    allocate(pepv%prev_leafc_to_litter(ibeg:iend))
    pepv%prev_leafc_to_litter = nan_r8
    allocate(pepv%prev_frootc_to_litter(ibeg:iend))
    pepv%prev_frootc_to_litter = nan_r8
    allocate(pepv%tempsum_npp(ibeg:iend))
    pepv%tempsum_npp = nan_r8
    allocate(pepv%annsum_npp(ibeg:iend))
    pepv%annsum_npp = nan_r8
#if (defined CNDV)
    allocate(pepv%tempsum_litfall(ibeg:iend))
    pepv%tempsum_litfall = nan_r8
    allocate(pepv%annsum_litfall(ibeg:iend))
    pepv%annsum_litfall = nan_r8
#endif
    if ( use_c13 ) then
      allocate(pepv%rc13_canair(ibeg:iend))
      pepv%rc13_canair = spval
      allocate(pepv%rc13_psnsun(ibeg:iend))
      pepv%rc13_psnsun = spval
      allocate(pepv%rc13_psnsha(ibeg:iend))
      pepv%rc13_psnsha = spval
    endif

    if ( use_c14 ) then
      allocate(pepv%rc14_atm(ibeg:iend))
      pepv%rc14_atm = nan_r8
      ! allocate(pepv%rc14_canair(ibeg:iend), source=nan_r8)
      ! allocate(pepv%rc14_psnsun(ibeg:iend), source=nan_r8)
      ! allocate(pepv%rc14_psnsha(ibeg:iend), source=nan_r8)
    endif
  end subroutine init_pft_epv_type

#if (defined CNDV)
  !
  ! Initialize pft DGVM state variables
  !
  subroutine init_pft_pdgvstate_type(ibeg,iend,pdgvs)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_dgvstate_type), intent(inout) :: pdgvs

    allocate(pdgvs%agddtw(ibeg:iend))
    pdgvs%agddtw = nan_r8
    allocate(pdgvs%agdd(ibeg:iend))
    pdgvs%agdd = nan_r8
    allocate(pdgvs%t_mo(ibeg:iend))
    pdgvs%t_mo = nan_r8
    allocate(pdgvs%t_mo_min(ibeg:iend))
    pdgvs%t_mo_min = nan_r8
    allocate(pdgvs%prec365(ibeg:iend))
    pdgvs%prec365 = nan_r8
    allocate(pdgvs%present(ibeg:iend))
    pdgvs%present = .false.
    allocate(pdgvs%pftmayexist(ibeg:iend))
    pdgvs%pftmayexist = .true.
    allocate(pdgvs%nind(ibeg:iend))
    pdgvs%nind = nan_r8
    allocate(pdgvs%lm_ind(ibeg:iend))
    pdgvs%lm_ind = nan_r8
    allocate(pdgvs%lai_ind(ibeg:iend))
    pdgvs%lai_ind = nan_r8
    allocate(pdgvs%fpcinc(ibeg:iend))
    pdgvs%fpcinc = nan_r8
    allocate(pdgvs%fpcgrid(ibeg:iend))
    pdgvs%fpcgrid = nan_r8
    allocate(pdgvs%fpcgridold(ibeg:iend))
    pdgvs%fpcgridold = nan_r8
    allocate(pdgvs%crownarea(ibeg:iend))
    pdgvs%crownarea = nan_r8
    allocate(pdgvs%greffic(ibeg:iend))
    pdgvs%greffic = nan_r8
    allocate(pdgvs%heatstress(ibeg:iend))
    pdgvs%heatstress = nan_r8
  end subroutine init_pft_pdgvstate_type
#endif
  !
  ! Initialize pft VOC variables
  !
  subroutine init_pft_vstate_type(ibeg,iend,pvs)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_vstate_type), intent(inout) :: pvs

    allocate(pvs%t_veg24 (ibeg:iend))
    pvs%t_veg24 = spval
    allocate(pvs%t_veg240(ibeg:iend))
    pvs%t_veg240 = spval
    allocate(pvs%fsd24   (ibeg:iend))
    pvs%fsd24 = spval
    allocate(pvs%fsd240  (ibeg:iend))
    pvs%fsd240 = spval
    allocate(pvs%fsi24   (ibeg:iend))
    pvs%fsi24 = spval
    allocate(pvs%fsi240  (ibeg:iend))
    pvs%fsi240 = spval
    allocate(pvs%fsun24  (ibeg:iend))
    pvs%fsun24 = spval
    allocate(pvs%fsun240 (ibeg:iend))
    pvs%fsun240 = spval
    allocate(pvs%elai_p  (ibeg:iend))
    pvs%elai_p = spval
  end subroutine init_pft_vstate_type
  !
  ! Initialize pft energy state
  !
  subroutine init_pft_psynstate_type(ibeg,iend,ppsyns)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_psynstate_type), intent(inout) :: ppsyns

    allocate(ppsyns%c3flag(ibeg:iend))
    ppsyns%c3flag = .false.
    allocate(ppsyns%ac(ibeg:iend,1:nlevcan))
    ppsyns%ac = nan_r8
    allocate(ppsyns%aj(ibeg:iend,1:nlevcan))
    ppsyns%aj = nan_r8
    allocate(ppsyns%ap(ibeg:iend,1:nlevcan))
    ppsyns%ap = nan_r8
    allocate(ppsyns%ag(ibeg:iend,1:nlevcan))
    ppsyns%ag = nan_r8
    allocate(ppsyns%an(ibeg:iend,1:nlevcan))
    ppsyns%an = nan_r8
    allocate(ppsyns%vcmax_z(ibeg:iend,1:nlevcan))
    ppsyns%vcmax_z = nan_r8
    allocate(ppsyns%cp(ibeg:iend))
    ppsyns%cp = nan_r8
    allocate(ppsyns%kc(ibeg:iend))
    ppsyns%kc = nan_r8
    allocate(ppsyns%ko(ibeg:iend))
    ppsyns%ko = nan_r8
    allocate(ppsyns%qe(ibeg:iend))
    ppsyns%qe = nan_r8
    allocate(ppsyns%tpu_z(ibeg:iend,1:nlevcan))
    ppsyns%tpu_z = nan_r8
    allocate(ppsyns%kp_z(ibeg:iend,1:nlevcan))
    ppsyns%kp_z = nan_r8
    allocate(ppsyns%theta_cj(ibeg:iend))
    ppsyns%theta_cj = nan_r8
    allocate(ppsyns%bbb(ibeg:iend))
    ppsyns%bbb = nan_r8
    allocate(ppsyns%mbb(ibeg:iend))
    ppsyns%mbb = nan_r8
    allocate(ppsyns%gb_mol(ibeg:iend))
    ppsyns%gb_mol = nan_r8
    allocate(ppsyns%gs_mol(ibeg:iend,1:nlevcan))
    ppsyns%gs_mol = nan_r8
  end subroutine init_pft_psynstate_type
  !
  ! Initialize pft energy state
  !
  subroutine init_pft_estate_type(ibeg,iend,pes)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_estate_type), intent(inout) :: pes

    allocate(pes%t_ref2m(ibeg:iend))
    pes%t_ref2m = nan_r8
    allocate(pes%q10m(ibeg:iend))
    pes%q10m = nan_r8
    allocate(pes%t_ref2m_min(ibeg:iend))
    pes%t_ref2m_min = nan_r8
    allocate(pes%t_ref2m_max(ibeg:iend))
    pes%t_ref2m_max = nan_r8
    allocate(pes%t_ref2m_min_inst(ibeg:iend))
    pes%t_ref2m_min_inst = nan_r8
    allocate(pes%t_ref2m_max_inst(ibeg:iend))
    pes%t_ref2m_max_inst = nan_r8
    allocate(pes%q_ref2m(ibeg:iend))
    pes%q_ref2m = nan_r8
    allocate(pes%t_ref2m_u(ibeg:iend))
    pes%t_ref2m_u = nan_r8
    allocate(pes%t_ref2m_r(ibeg:iend))
    pes%t_ref2m_r = nan_r8
    allocate(pes%t_ref2m_min_u(ibeg:iend))
    pes%t_ref2m_min_u = nan_r8
    allocate(pes%t_ref2m_min_r(ibeg:iend))
    pes%t_ref2m_min_r = nan_r8
    allocate(pes%t_ref2m_max_u(ibeg:iend))
    pes%t_ref2m_max_u = nan_r8
    allocate(pes%t_ref2m_max_r(ibeg:iend))
    pes%t_ref2m_max_r = nan_r8
    allocate(pes%t_ref2m_min_inst_u(ibeg:iend))
    pes%t_ref2m_min_inst_u = nan_r8
    allocate(pes%t_ref2m_min_inst_r(ibeg:iend))
    pes%t_ref2m_min_inst_r = nan_r8
    allocate(pes%t_ref2m_max_inst_u(ibeg:iend))
    pes%t_ref2m_max_inst_u = nan_r8
    allocate(pes%t_ref2m_max_inst_r(ibeg:iend))
    pes%t_ref2m_max_inst_r = nan_r8
    allocate(pes%t10(ibeg:iend))
    pes%t10 = spval
    if ( crop_prog ) then
      allocate(pes%a10tmin(ibeg:iend))
      pes%a10tmin = spval
      allocate(pes%a5tmin(ibeg:iend))
      pes%a5tmin = spval
    end if
    allocate(pes%rh_ref2m(ibeg:iend))
    pes%rh_ref2m = nan_r8
    allocate(pes%rh_ref2m_u(ibeg:iend))
    pes%rh_ref2m_u = nan_r8
    allocate(pes%rh_ref2m_r(ibeg:iend))
    pes%rh_ref2m_r = nan_r8
    allocate(pes%t_veg(ibeg:iend))
    pes%t_veg = nan_r8
    allocate(pes%thm(ibeg:iend))
    pes%thm = nan_r8
  end subroutine init_pft_estate_type
  !
  ! Initialize pft water state
  !
  subroutine init_pft_wstate_type(ibeg,iend,pws)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_wstate_type), intent(inout) :: pws !pft water state

    allocate(pws%h2ocan(ibeg:iend))
    pws%h2ocan = spval
  end subroutine init_pft_wstate_type
  !
  ! Initialize pft carbon state
  !
  subroutine init_pft_cstate_type(ibeg,iend,pcs)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_cstate_type), intent(inout) :: pcs !pft carbon state

    allocate(pcs%leafc(ibeg:iend))
    pcs%leafc = nan_r8
    allocate(pcs%leafc_storage(ibeg:iend))
    pcs%leafc_storage = nan_r8
    allocate(pcs%leafc_xfer(ibeg:iend))
    pcs%leafc_xfer = nan_r8
    allocate(pcs%frootc(ibeg:iend))
    pcs%frootc = nan_r8
    allocate(pcs%frootc_storage(ibeg:iend))
    pcs%frootc_storage = nan_r8
    allocate(pcs%frootc_xfer(ibeg:iend))
    pcs%frootc_xfer = nan_r8
    allocate(pcs%livestemc(ibeg:iend))
    pcs%livestemc = nan_r8
    allocate(pcs%livestemc_storage(ibeg:iend))
    pcs%livestemc_storage = nan_r8
    allocate(pcs%livestemc_xfer(ibeg:iend))
    pcs%livestemc_xfer = nan_r8
    allocate(pcs%deadstemc(ibeg:iend))
    pcs%deadstemc = nan_r8
    allocate(pcs%deadstemc_storage(ibeg:iend))
    pcs%deadstemc_storage = nan_r8
    allocate(pcs%deadstemc_xfer(ibeg:iend))
    pcs%deadstemc_xfer = nan_r8
    allocate(pcs%livecrootc(ibeg:iend))
    pcs%livecrootc = nan_r8
    allocate(pcs%livecrootc_storage(ibeg:iend))
    pcs%livecrootc_storage = nan_r8
    allocate(pcs%livecrootc_xfer(ibeg:iend))
    pcs%livecrootc_xfer = nan_r8
    allocate(pcs%deadcrootc(ibeg:iend))
    pcs%deadcrootc = nan_r8
    allocate(pcs%deadcrootc_storage(ibeg:iend))
    pcs%deadcrootc_storage = nan_r8
    allocate(pcs%deadcrootc_xfer(ibeg:iend))
    pcs%deadcrootc_xfer = nan_r8
    allocate(pcs%gresp_storage(ibeg:iend))
    pcs%gresp_storage = nan_r8
    allocate(pcs%gresp_xfer(ibeg:iend))
    pcs%gresp_xfer = nan_r8
    allocate(pcs%cpool(ibeg:iend))
    pcs%cpool = nan_r8
    allocate(pcs%xsmrpool(ibeg:iend))
    pcs%xsmrpool = nan_r8
    allocate(pcs%pft_ctrunc(ibeg:iend))
    pcs%pft_ctrunc = nan_r8
    allocate(pcs%dispvegc(ibeg:iend))
    pcs%dispvegc = nan_r8
    allocate(pcs%storvegc(ibeg:iend))
    pcs%storvegc = nan_r8
    allocate(pcs%totvegc(ibeg:iend))
    pcs%totvegc = nan_r8
    allocate(pcs%totpftc(ibeg:iend))
    pcs%totpftc = nan_r8
    allocate(pcs%leafcmax(ibeg:iend))
    pcs%leafcmax = nan_r8
    if ( crop_prog )then
      allocate(pcs%grainc(ibeg:iend))
      pcs%grainc = nan_r8
      allocate(pcs%grainc_storage(ibeg:iend))
      pcs%grainc_storage = nan_r8
      allocate(pcs%grainc_xfer(ibeg:iend))
      pcs%grainc_xfer = nan_r8
    end if
#ifdef CN
    allocate(pcs%woodc(ibeg:iend))
    pcs%woodc = nan_r8
#endif
  end subroutine init_pft_cstate_type
  !
  ! Initialize pft nitrogen state
  !
  subroutine init_pft_nstate_type(ibeg,iend,pns)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_nstate_type), intent(inout) :: pns !pft nitrogen state

    if ( crop_prog )then
      allocate(pns%grainn(ibeg:iend))
      pns%grainn = nan_r8
      allocate(pns%grainn_storage(ibeg:iend))
      pns%grainn_storage = nan_r8
      allocate(pns%grainn_xfer(ibeg:iend))
      pns%grainn_xfer = nan_r8
    end if
    allocate(pns%leafn(ibeg:iend))
    pns%leafn = nan_r8
    allocate(pns%leafn_storage(ibeg:iend))
    pns%leafn_storage = nan_r8
    allocate(pns%leafn_xfer(ibeg:iend))
    pns%leafn_xfer = nan_r8
    allocate(pns%frootn(ibeg:iend))
    pns%frootn = nan_r8
    allocate(pns%frootn_storage(ibeg:iend))
    pns%frootn_storage = nan_r8
    allocate(pns%frootn_xfer(ibeg:iend))
    pns%frootn_xfer = nan_r8
    allocate(pns%livestemn(ibeg:iend))
    pns%livestemn = nan_r8
    allocate(pns%livestemn_storage(ibeg:iend))
    pns%livestemn_storage = nan_r8
    allocate(pns%livestemn_xfer(ibeg:iend))
    pns%livestemn_xfer = nan_r8
    allocate(pns%deadstemn(ibeg:iend))
    pns%deadstemn = nan_r8
    allocate(pns%deadstemn_storage(ibeg:iend))
    pns%deadstemn_storage = nan_r8
    allocate(pns%deadstemn_xfer(ibeg:iend))
    pns%deadstemn_xfer = nan_r8
    allocate(pns%livecrootn(ibeg:iend))
    pns%livecrootn = nan_r8
    allocate(pns%livecrootn_storage(ibeg:iend))
    pns%livecrootn_storage = nan_r8
    allocate(pns%livecrootn_xfer(ibeg:iend))
    pns%livecrootn_xfer = nan_r8
    allocate(pns%deadcrootn(ibeg:iend))
    pns%deadcrootn = nan_r8
    allocate(pns%deadcrootn_storage(ibeg:iend))
    pns%deadcrootn_storage = nan_r8
    allocate(pns%deadcrootn_xfer(ibeg:iend))
    pns%deadcrootn_xfer = nan_r8
    allocate(pns%retransn(ibeg:iend))
    pns%retransn = nan_r8
    allocate(pns%npool(ibeg:iend))
    pns%npool = nan_r8
    allocate(pns%pft_ntrunc(ibeg:iend))
    pns%pft_ntrunc = nan_r8
    allocate(pns%dispvegn(ibeg:iend))
    pns%dispvegn = nan_r8
    allocate(pns%storvegn(ibeg:iend))
    pns%storvegn = nan_r8
    allocate(pns%totvegn(ibeg:iend))
    pns%totvegn = nan_r8
    allocate(pns%totpftn(ibeg:iend))
    pns%totpftn = nan_r8
  end subroutine init_pft_nstate_type
  !
  ! Initialize pft energy flux variables
  !
  subroutine init_pft_eflux_type(ibeg,iend,pef)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_eflux_type), intent(inout) :: pef

    allocate(pef%sabg(ibeg:iend))
    pef%sabg = nan_r8
    allocate(pef%sabv(ibeg:iend))
    pef%sabv = nan_r8
    allocate(pef%fsa(ibeg:iend))
    pef%fsa = nan_r8
    allocate(pef%fsa_u(ibeg:iend))
    pef%fsa_u = nan_r8
    allocate(pef%fsa_r(ibeg:iend))
    pef%fsa_r = nan_r8
    allocate(pef%fsr(ibeg:iend))
    pef%fsr = nan_r8
    allocate(pef%parsun_z(ibeg:iend,1:nlevcan))
    pef%parsun_z = nan_r8
    allocate(pef%parsha_z(ibeg:iend,1:nlevcan))
    pef%parsha_z = nan_r8
    allocate(pef%dlrad(ibeg:iend))
    pef%dlrad = nan_r8
    allocate(pef%ulrad(ibeg:iend))
    pef%ulrad = nan_r8
    allocate(pef%eflx_lh_tot(ibeg:iend))
    pef%eflx_lh_tot = nan_r8
    allocate(pef%eflx_lh_tot_u(ibeg:iend))
    pef%eflx_lh_tot_u = nan_r8
    allocate(pef%eflx_lh_tot_r(ibeg:iend))
    pef%eflx_lh_tot_r = nan_r8
    allocate(pef%eflx_lh_grnd(ibeg:iend))
    pef%eflx_lh_grnd = nan_r8
    allocate(pef%eflx_soil_grnd(ibeg:iend))
    pef%eflx_soil_grnd = nan_r8
    allocate(pef%eflx_soil_grnd_u(ibeg:iend))
    pef%eflx_soil_grnd_u = nan_r8
    allocate(pef%eflx_soil_grnd_r(ibeg:iend))
    pef%eflx_soil_grnd_r = nan_r8
    allocate(pef%eflx_sh_tot(ibeg:iend))
    pef%eflx_sh_tot = nan_r8
    allocate(pef%eflx_sh_tot_u(ibeg:iend))
    pef%eflx_sh_tot_u = nan_r8
    allocate(pef%eflx_sh_tot_r(ibeg:iend))
    pef%eflx_sh_tot_r = nan_r8
    allocate(pef%eflx_sh_grnd(ibeg:iend))
    pef%eflx_sh_grnd = nan_r8
    allocate(pef%eflx_sh_veg(ibeg:iend))
    pef%eflx_sh_veg = nan_r8
    allocate(pef%eflx_lh_vege(ibeg:iend))
    pef%eflx_lh_vege = nan_r8
    allocate(pef%eflx_lh_vegt(ibeg:iend))
    pef%eflx_lh_vegt = nan_r8
    allocate(pef%eflx_wasteheat_pft(ibeg:iend))
    pef%eflx_wasteheat_pft = nan_r8
    allocate(pef%eflx_heat_from_ac_pft(ibeg:iend))
    pef%eflx_heat_from_ac_pft = nan_r8
    allocate(pef%eflx_traffic_pft(ibeg:iend))
    pef%eflx_traffic_pft = nan_r8
    allocate(pef%eflx_anthro(ibeg:iend))
    pef%eflx_anthro = nan_r8
    allocate(pef%cgrnd(ibeg:iend))
    pef%cgrnd = nan_r8
    allocate(pef%cgrndl(ibeg:iend))
    pef%cgrndl = nan_r8
    allocate(pef%cgrnds(ibeg:iend))
    pef%cgrnds = nan_r8
    allocate(pef%eflx_gnet(ibeg:iend))
    pef%eflx_gnet = nan_r8
    allocate(pef%eflx_grnd_lake(ibeg:iend))
    pef%eflx_grnd_lake = nan_r8
    allocate(pef%dgnetdT(ibeg:iend))
    pef%dgnetdT = nan_r8
    allocate(pef%eflx_lwrad_out(ibeg:iend))
    pef%eflx_lwrad_out = nan_r8
    allocate(pef%eflx_lwrad_net(ibeg:iend))
    pef%eflx_lwrad_net = nan_r8
    allocate(pef%eflx_lwrad_net_u(ibeg:iend))
    pef%eflx_lwrad_net_u = nan_r8
    allocate(pef%eflx_lwrad_net_r(ibeg:iend))
    pef%eflx_lwrad_net_r = nan_r8
    allocate(pef%netrad(ibeg:iend))
    pef%netrad = nan_r8
    allocate(pef%fsds_vis_d(ibeg:iend))
    pef%fsds_vis_d = nan_r8
    allocate(pef%fsds_nir_d(ibeg:iend))
    pef%fsds_nir_d = nan_r8
    allocate(pef%fsds_vis_i(ibeg:iend))
    pef%fsds_vis_i = nan_r8
    allocate(pef%fsds_nir_i(ibeg:iend))
    pef%fsds_nir_i = nan_r8
    allocate(pef%fsr_vis_d(ibeg:iend))
    pef%fsr_vis_d = nan_r8
    allocate(pef%fsr_nir_d(ibeg:iend))
    pef%fsr_nir_d = nan_r8
    allocate(pef%fsr_vis_i(ibeg:iend))
    pef%fsr_vis_i = nan_r8
    allocate(pef%fsr_nir_i(ibeg:iend))
    pef%fsr_nir_i = nan_r8
    allocate(pef%fsds_vis_d_ln(ibeg:iend))
    pef%fsds_vis_d_ln = nan_r8
    allocate(pef%fsds_vis_i_ln(ibeg:iend))
    pef%fsds_vis_i_ln = nan_r8
    allocate(pef%parveg_ln(ibeg:iend))
    pef%parveg_ln = nan_r8
    allocate(pef%fsds_nir_d_ln(ibeg:iend))
    pef%fsds_nir_d_ln = nan_r8
    allocate(pef%fsr_vis_d_ln(ibeg:iend))
    pef%fsr_vis_d_ln = nan_r8
    allocate(pef%fsr_nir_d_ln(ibeg:iend))
    pef%fsr_nir_d_ln = nan_r8
    allocate(pef%sabg_lyr(ibeg:iend,-nlevsno+1:1))
    pef%sabg_lyr = nan_r8
    allocate(pef%sabg_pen(ibeg:iend))
    pef%sabg_pen = nan_r8
    allocate(pef%sfc_frc_aer(ibeg:iend))
    pef%sfc_frc_aer = nan_r8
    allocate(pef%sfc_frc_bc(ibeg:iend))
    pef%sfc_frc_bc = nan_r8
    allocate(pef%sfc_frc_oc(ibeg:iend))
    pef%sfc_frc_oc = nan_r8
    allocate(pef%sfc_frc_dst(ibeg:iend))
    pef%sfc_frc_dst = nan_r8
    allocate(pef%sfc_frc_aer_sno(ibeg:iend))
    pef%sfc_frc_aer_sno = nan_r8
    allocate(pef%sfc_frc_bc_sno(ibeg:iend))
    pef%sfc_frc_bc_sno = nan_r8
    allocate(pef%sfc_frc_oc_sno(ibeg:iend))
    pef%sfc_frc_oc_sno = nan_r8
    allocate(pef%sfc_frc_dst_sno(ibeg:iend))
    pef%sfc_frc_dst_sno = nan_r8
    allocate(pef%fsr_sno_vd(ibeg:iend))
    pef%fsr_sno_vd = nan_r8
    allocate(pef%fsr_sno_nd(ibeg:iend))
    pef%fsr_sno_nd = nan_r8
    allocate(pef%fsr_sno_vi(ibeg:iend))
    pef%fsr_sno_vi = nan_r8
    allocate(pef%fsr_sno_ni(ibeg:iend))
    pef%fsr_sno_ni = nan_r8
    allocate(pef%fsds_sno_vd(ibeg:iend))
    pef%fsds_sno_vd = nan_r8
    allocate(pef%fsds_sno_nd(ibeg:iend))
    pef%fsds_sno_nd = nan_r8
    allocate(pef%fsds_sno_vi(ibeg:iend))
    pef%fsds_sno_vi = nan_r8
    allocate(pef%fsds_sno_ni(ibeg:iend))
    pef%fsds_sno_ni = nan_r8

    allocate(pef%eflx_sh_snow(ibeg:iend))
    pef%eflx_sh_snow = nan_r8
    allocate(pef%eflx_sh_soil(ibeg:iend))
    pef%eflx_sh_soil = nan_r8
    allocate(pef%eflx_sh_h2osfc(ibeg:iend))
    pef%eflx_sh_h2osfc = nan_r8

    allocate(pef%sabg_soil(ibeg:iend))
    pef%sabg_soil = nan_r8
    allocate(pef%sabg_snow(ibeg:iend))
    pef%sabg_snow = nan_r8
    allocate(pef%sabg_chk(ibeg:iend))
    pef%sabg_chk = nan_r8
  end subroutine init_pft_eflux_type
  !
  ! Initialize pft momentum flux variables
  !
  subroutine init_pft_mflux_type(ibeg,iend,pmf)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_mflux_type), intent(inout) :: pmf

    allocate(pmf%ustar(ibeg:iend))
    pmf%ustar = nan_r8
    allocate(pmf%taux(ibeg:iend))
    pmf%taux = nan_r8
    allocate(pmf%tauy(ibeg:iend))
    pmf%tauy = nan_r8
  end subroutine init_pft_mflux_type
  !
  ! Initialize pft water flux variables
  !
  subroutine init_pft_wflux_type(ibeg,iend,pwf)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_wflux_type), intent(inout) :: pwf

    allocate(pwf%qflx_prec_intr(ibeg:iend))
    pwf%qflx_prec_intr = nan_r8
    allocate(pwf%qflx_prec_grnd(ibeg:iend))
    pwf%qflx_prec_grnd = nan_r8
    allocate(pwf%qflx_rain_grnd(ibeg:iend))
    pwf%qflx_rain_grnd = nan_r8
    allocate(pwf%qflx_snow_grnd(ibeg:iend))
    pwf%qflx_snow_grnd = nan_r8
    allocate(pwf%qflx_snwcp_liq(ibeg:iend))
    pwf%qflx_snwcp_liq = nan_r8
    allocate(pwf%qflx_snwcp_ice(ibeg:iend))
    pwf%qflx_snwcp_ice = nan_r8
    allocate(pwf%qflx_evap_veg(ibeg:iend))
    pwf%qflx_evap_veg = nan_r8
    allocate(pwf%qflx_tran_veg(ibeg:iend))
    pwf%qflx_tran_veg = nan_r8
    allocate(pwf%qflx_evap_can(ibeg:iend))
    pwf%qflx_evap_can = nan_r8
    allocate(pwf%qflx_evap_soi(ibeg:iend))
    pwf%qflx_evap_soi = nan_r8
    allocate(pwf%qflx_evap_tot(ibeg:iend))
    pwf%qflx_evap_tot = nan_r8
    allocate(pwf%qflx_evap_grnd(ibeg:iend))
    pwf%qflx_evap_grnd = 0.0_rk8
    allocate(pwf%qflx_dew_grnd(ibeg:iend))
    pwf%qflx_dew_grnd = 0.0_rk8
    allocate(pwf%qflx_sub_snow(ibeg:iend))
    pwf%qflx_sub_snow = 0.0_rk8
    allocate(pwf%qflx_dew_snow(ibeg:iend))
    pwf%qflx_dew_snow = 0.0_rk8

    allocate(pwf%qflx_ev_snow(ibeg:iend))
    pwf%qflx_ev_snow = nan_r8
    allocate(pwf%qflx_ev_soil(ibeg:iend))
    pwf%qflx_ev_soil = nan_r8
    allocate(pwf%qflx_ev_h2osfc(ibeg:iend))
    pwf%qflx_ev_h2osfc = nan_r8
  end subroutine init_pft_wflux_type
  !
  ! Initialize pft carbon flux variables
  !
  subroutine init_pft_cflux_type(ibeg,iend,pcf)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_cflux_type), intent(inout) :: pcf

    allocate(pcf%psnsun(ibeg:iend))
    pcf%psnsun = nan_r8
    allocate(pcf%psnsha(ibeg:iend))
    pcf%psnsha = nan_r8
    allocate(pcf%psnsun_z(ibeg:iend,1:nlevcan))
    pcf%psnsun_z = nan_r8
    allocate(pcf%psnsha_z(ibeg:iend,1:nlevcan))
    pcf%psnsha_z = nan_r8
    allocate(pcf%cisun_z(ibeg:iend,1:nlevcan))
    pcf%cisun_z = nan_r8
    allocate(pcf%cisha_z(ibeg:iend,1:nlevcan))
    pcf%cisha_z = nan_r8
    allocate(pcf%lmrsun(ibeg:iend))
    pcf%lmrsun = nan_r8
    allocate(pcf%lmrsha(ibeg:iend))
    pcf%lmrsha = nan_r8
    allocate(pcf%lmrsun_z(ibeg:iend,1:nlevcan))
    pcf%lmrsun_z = nan_r8
    allocate(pcf%lmrsha_z(ibeg:iend,1:nlevcan))
    pcf%lmrsha_z = nan_r8
    allocate(pcf%fpsn(ibeg:iend))
    pcf%fpsn = spval
    allocate(pcf%fco2(ibeg:iend))
    pcf%fco2 = 0.0_rk8
    allocate(pcf%psnsun_wc(ibeg:iend))
    pcf%psnsun_wc = nan_r8
    allocate(pcf%psnsha_wc(ibeg:iend))
    pcf%psnsha_wc = nan_r8
    allocate(pcf%fpsn_wc(ibeg:iend))
    pcf%fpsn_wc = nan_r8
    allocate(pcf%psnsun_wj(ibeg:iend))
    pcf%psnsun_wj = nan_r8
    allocate(pcf%psnsha_wj(ibeg:iend))
    pcf%psnsha_wj = nan_r8
    allocate(pcf%fpsn_wj(ibeg:iend))
    pcf%fpsn_wj = nan_r8
    allocate(pcf%psnsun_wp(ibeg:iend))
    pcf%psnsun_wp = nan_r8
    allocate(pcf%psnsha_wp(ibeg:iend))
    pcf%psnsha_wp = nan_r8
    allocate(pcf%fpsn_wp(ibeg:iend))
    pcf%fpsn_wp = nan_r8

    allocate(pcf%m_leafc_to_litter(ibeg:iend))
    pcf%m_leafc_to_litter = nan_r8
    allocate(pcf%m_frootc_to_litter(ibeg:iend))
    pcf%m_frootc_to_litter = nan_r8
    allocate(pcf%m_leafc_storage_to_litter(ibeg:iend))
    pcf%m_leafc_storage_to_litter = nan_r8
    allocate(pcf%m_frootc_storage_to_litter(ibeg:iend))
    pcf%m_frootc_storage_to_litter = nan_r8
    allocate(pcf%m_livestemc_storage_to_litter(ibeg:iend))
    pcf%m_livestemc_storage_to_litter = nan_r8
    allocate(pcf%m_deadstemc_storage_to_litter(ibeg:iend))
    pcf%m_deadstemc_storage_to_litter = nan_r8
    allocate(pcf%m_livecrootc_storage_to_litter(ibeg:iend))
    pcf%m_livecrootc_storage_to_litter = nan_r8
    allocate(pcf%m_deadcrootc_storage_to_litter(ibeg:iend))
    pcf%m_deadcrootc_storage_to_litter = nan_r8
    allocate(pcf%m_leafc_xfer_to_litter(ibeg:iend))
    pcf%m_leafc_xfer_to_litter = nan_r8
    allocate(pcf%m_frootc_xfer_to_litter(ibeg:iend))
    pcf%m_frootc_xfer_to_litter = nan_r8
    allocate(pcf%m_livestemc_xfer_to_litter(ibeg:iend))
    pcf%m_livestemc_xfer_to_litter = nan_r8
    allocate(pcf%m_deadstemc_xfer_to_litter(ibeg:iend))
    pcf%m_deadstemc_xfer_to_litter = nan_r8
    allocate(pcf%m_livecrootc_xfer_to_litter(ibeg:iend))
    pcf%m_livecrootc_xfer_to_litter = nan_r8
    allocate(pcf%m_deadcrootc_xfer_to_litter(ibeg:iend))
    pcf%m_deadcrootc_xfer_to_litter = nan_r8
    allocate(pcf%m_livestemc_to_litter(ibeg:iend))
    pcf%m_livestemc_to_litter = nan_r8
    allocate(pcf%m_deadstemc_to_litter(ibeg:iend))
    pcf%m_deadstemc_to_litter = nan_r8
    allocate(pcf%m_livecrootc_to_litter(ibeg:iend))
    pcf%m_livecrootc_to_litter = nan_r8
    allocate(pcf%m_deadcrootc_to_litter(ibeg:iend))
    pcf%m_deadcrootc_to_litter = nan_r8
    allocate(pcf%m_gresp_storage_to_litter(ibeg:iend))
    pcf%m_gresp_storage_to_litter = nan_r8
    allocate(pcf%m_gresp_xfer_to_litter(ibeg:iend))
    pcf%m_gresp_xfer_to_litter = nan_r8
    allocate(pcf%hrv_leafc_to_litter(ibeg:iend))
    pcf%hrv_leafc_to_litter = nan_r8
    allocate(pcf%hrv_leafc_storage_to_litter(ibeg:iend))
    pcf%hrv_leafc_storage_to_litter = nan_r8
    allocate(pcf%hrv_leafc_xfer_to_litter(ibeg:iend))
    pcf%hrv_leafc_xfer_to_litter = nan_r8
    allocate(pcf%hrv_frootc_to_litter(ibeg:iend))
    pcf%hrv_frootc_to_litter = nan_r8
    allocate(pcf%hrv_frootc_storage_to_litter(ibeg:iend))
    pcf%hrv_frootc_storage_to_litter = nan_r8
    allocate(pcf%hrv_frootc_xfer_to_litter(ibeg:iend))
    pcf%hrv_frootc_xfer_to_litter = nan_r8
    allocate(pcf%hrv_livestemc_to_litter(ibeg:iend))
    pcf%hrv_livestemc_to_litter = nan_r8
    allocate(pcf%hrv_livestemc_storage_to_litter(ibeg:iend))
    pcf%hrv_livestemc_storage_to_litter = nan_r8
    allocate(pcf%hrv_livestemc_xfer_to_litter(ibeg:iend))
    pcf%hrv_livestemc_xfer_to_litter = nan_r8
    allocate(pcf%hrv_deadstemc_to_prod10c(ibeg:iend))
    pcf%hrv_deadstemc_to_prod10c = nan_r8
    allocate(pcf%hrv_deadstemc_to_prod100c(ibeg:iend))
    pcf%hrv_deadstemc_to_prod100c = nan_r8
    allocate(pcf%hrv_deadstemc_storage_to_litter(ibeg:iend))
    pcf%hrv_deadstemc_storage_to_litter = nan_r8
    allocate(pcf%hrv_deadstemc_xfer_to_litter(ibeg:iend))
    pcf%hrv_deadstemc_xfer_to_litter = nan_r8
    allocate(pcf%hrv_livecrootc_to_litter(ibeg:iend))
    pcf%hrv_livecrootc_to_litter = nan_r8
    allocate(pcf%hrv_livecrootc_storage_to_litter(ibeg:iend))
    pcf%hrv_livecrootc_storage_to_litter = nan_r8
    allocate(pcf%hrv_livecrootc_xfer_to_litter(ibeg:iend))
    pcf%hrv_livecrootc_xfer_to_litter = nan_r8
    allocate(pcf%hrv_deadcrootc_to_litter(ibeg:iend))
    pcf%hrv_deadcrootc_to_litter = nan_r8
    allocate(pcf%hrv_deadcrootc_storage_to_litter(ibeg:iend))
    pcf%hrv_deadcrootc_storage_to_litter = nan_r8
    allocate(pcf%hrv_deadcrootc_xfer_to_litter(ibeg:iend))
    pcf%hrv_deadcrootc_xfer_to_litter = nan_r8
    allocate(pcf%hrv_gresp_storage_to_litter(ibeg:iend))
    pcf%hrv_gresp_storage_to_litter = nan_r8
    allocate(pcf%hrv_gresp_xfer_to_litter(ibeg:iend))
    pcf%hrv_gresp_xfer_to_litter = nan_r8
    allocate(pcf%hrv_xsmrpool_to_atm(ibeg:iend))
    pcf%hrv_xsmrpool_to_atm = nan_r8

    ! fire related variables changed by F. Li and S. Levis
    allocate(pcf%m_leafc_to_fire(ibeg:iend))
    pcf%m_leafc_to_fire = nan_r8
    allocate(pcf%m_leafc_storage_to_fire(ibeg:iend))
    pcf%m_leafc_storage_to_fire = nan_r8
    allocate(pcf%m_leafc_xfer_to_fire(ibeg:iend))
    pcf%m_leafc_xfer_to_fire = nan_r8
    allocate(pcf%m_livestemc_to_fire(ibeg:iend))
    pcf%m_livestemc_to_fire = nan_r8
    allocate(pcf%m_livestemc_storage_to_fire(ibeg:iend))
    allocate(pcf%m_livestemc_xfer_to_fire(ibeg:iend))
    pcf%m_livestemc_xfer_to_fire = nan_r8
    allocate(pcf%m_deadstemc_to_fire(ibeg:iend))
    pcf%m_deadstemc_to_fire = nan_r8
    allocate(pcf%m_deadstemc_storage_to_fire(ibeg:iend))
    pcf%m_deadstemc_storage_to_fire = nan_r8
    allocate(pcf%m_deadstemc_xfer_to_fire(ibeg:iend))
    pcf%m_deadstemc_xfer_to_fire = nan_r8
    allocate(pcf%m_frootc_to_fire(ibeg:iend))
    pcf%m_frootc_to_fire = nan_r8
    allocate(pcf%m_frootc_storage_to_fire(ibeg:iend))
    pcf%m_frootc_storage_to_fire = nan_r8
    allocate(pcf%m_frootc_xfer_to_fire(ibeg:iend))
    pcf%m_frootc_xfer_to_fire = nan_r8
    allocate(pcf%m_livecrootc_to_fire(ibeg:iend))
    pcf%m_livecrootc_to_fire = nan_r8
    allocate(pcf%m_livecrootc_storage_to_fire(ibeg:iend))
    pcf%m_livecrootc_storage_to_fire = nan_r8
    allocate(pcf%m_livecrootc_xfer_to_fire(ibeg:iend))
    pcf%m_livecrootc_xfer_to_fire = nan_r8
    allocate(pcf%m_deadcrootc_to_fire(ibeg:iend))
    pcf%m_deadcrootc_to_fire = nan_r8
    allocate(pcf%m_deadcrootc_storage_to_fire(ibeg:iend))
    pcf%m_deadcrootc_storage_to_fire = nan_r8
    allocate(pcf%m_deadcrootc_xfer_to_fire(ibeg:iend))
    pcf%m_deadcrootc_xfer_to_fire = nan_r8
    allocate(pcf%m_gresp_storage_to_fire(ibeg:iend))
    pcf%m_gresp_storage_to_fire = nan_r8
    allocate(pcf%m_gresp_xfer_to_fire(ibeg:iend))
    pcf%m_gresp_xfer_to_fire = nan_r8

    allocate(pcf%m_leafc_to_litter_fire(ibeg:iend))
    pcf%m_leafc_to_litter_fire = nan_r8
    allocate(pcf%m_leafc_storage_to_litter_fire(ibeg:iend))
    pcf%m_leafc_storage_to_litter_fire = nan_r8
    allocate(pcf%m_leafc_xfer_to_litter_fire(ibeg:iend))
    pcf%m_leafc_xfer_to_litter_fire = nan_r8
    allocate(pcf%m_livestemc_to_litter_fire(ibeg:iend))
    pcf%m_livestemc_to_litter_fire = nan_r8
    allocate(pcf%m_livestemc_storage_to_litter_fire(ibeg:iend))
    pcf%m_livestemc_storage_to_litter_fire = nan_r8
    allocate(pcf%m_livestemc_xfer_to_litter_fire(ibeg:iend))
    pcf%m_livestemc_xfer_to_litter_fire = nan_r8
    allocate(pcf%m_livestemc_to_deadstemc_fire(ibeg:iend))
    pcf%m_livestemc_to_deadstemc_fire = nan_r8
    allocate(pcf%m_deadstemc_to_litter_fire(ibeg:iend))
    pcf%m_deadstemc_to_litter_fire = nan_r8
    allocate(pcf%m_deadstemc_storage_to_litter_fire(ibeg:iend))
    pcf%m_deadstemc_storage_to_litter_fire = nan_r8
    allocate(pcf%m_deadstemc_xfer_to_litter_fire(ibeg:iend))
    pcf%m_deadstemc_xfer_to_litter_fire = nan_r8
    allocate(pcf%m_frootc_to_litter_fire(ibeg:iend))
    pcf%m_frootc_to_litter_fire = nan_r8
    allocate(pcf%m_frootc_storage_to_litter_fire(ibeg:iend))
    pcf%m_frootc_storage_to_litter_fire = nan_r8
    allocate(pcf%m_frootc_xfer_to_litter_fire(ibeg:iend))
    pcf%m_frootc_xfer_to_litter_fire = nan_r8
    allocate(pcf%m_livecrootc_to_litter_fire(ibeg:iend))
    pcf%m_livecrootc_to_litter_fire = nan_r8
    allocate(pcf%m_livecrootc_storage_to_litter_fire(ibeg:iend))
    pcf%m_livecrootc_storage_to_litter_fire = nan_r8
    allocate(pcf%m_livecrootc_xfer_to_litter_fire(ibeg:iend))
    pcf%m_livecrootc_xfer_to_litter_fire = nan_r8
    allocate(pcf%m_livecrootc_to_deadcrootc_fire(ibeg:iend))
    pcf%m_livecrootc_to_deadcrootc_fire = nan_r8
    allocate(pcf%m_deadcrootc_to_litter_fire(ibeg:iend))
    pcf%m_deadcrootc_to_litter_fire = nan_r8
    allocate(pcf%m_deadcrootc_storage_to_litter_fire(ibeg:iend))
    pcf%m_deadcrootc_storage_to_litter_fire = nan_r8
    allocate(pcf%m_deadcrootc_xfer_to_litter_fire(ibeg:iend))
    pcf%m_deadcrootc_xfer_to_litter_fire = nan_r8
    allocate(pcf%m_gresp_storage_to_litter_fire(ibeg:iend))
    pcf%m_gresp_storage_to_litter_fire = nan_r8
    allocate(pcf%m_gresp_xfer_to_litter_fire(ibeg:iend))
    pcf%m_gresp_xfer_to_litter_fire = nan_r8

    allocate(pcf%leafc_xfer_to_leafc(ibeg:iend))
    pcf%leafc_xfer_to_leafc = nan_r8
    allocate(pcf%frootc_xfer_to_frootc(ibeg:iend))
    pcf%frootc_xfer_to_frootc = nan_r8
    allocate(pcf%livestemc_xfer_to_livestemc(ibeg:iend))
    pcf%livestemc_xfer_to_livestemc = nan_r8
    allocate(pcf%deadstemc_xfer_to_deadstemc(ibeg:iend))
    pcf%deadstemc_xfer_to_deadstemc = nan_r8
    allocate(pcf%livecrootc_xfer_to_livecrootc(ibeg:iend))
    pcf%livecrootc_xfer_to_livecrootc = nan_r8
    allocate(pcf%deadcrootc_xfer_to_deadcrootc(ibeg:iend))
    pcf%deadcrootc_xfer_to_deadcrootc = nan_r8
    allocate(pcf%leafc_to_litter(ibeg:iend))
    pcf%leafc_to_litter = nan_r8
    allocate(pcf%frootc_to_litter(ibeg:iend))
    pcf%frootc_to_litter = nan_r8
    allocate(pcf%leaf_mr(ibeg:iend))
    pcf%leaf_mr = nan_r8
    allocate(pcf%froot_mr(ibeg:iend))
    pcf%froot_mr = nan_r8
    allocate(pcf%livestem_mr(ibeg:iend))
    pcf%livestem_mr = nan_r8
    allocate(pcf%livecroot_mr(ibeg:iend))
    pcf%livecroot_mr = nan_r8
    allocate(pcf%grain_mr(ibeg:iend))
    pcf%grain_mr = nan_r8
    allocate(pcf%leaf_curmr(ibeg:iend))
    pcf%leaf_curmr = nan_r8
    allocate(pcf%froot_curmr(ibeg:iend))
    pcf%froot_curmr = nan_r8
    allocate(pcf%livestem_curmr(ibeg:iend))
    pcf%livestem_curmr = nan_r8
    allocate(pcf%livecroot_curmr(ibeg:iend))
    pcf%livecroot_curmr = nan_r8
    allocate(pcf%grain_curmr(ibeg:iend))
    pcf%grain_curmr = nan_r8
    allocate(pcf%leaf_xsmr(ibeg:iend))
    pcf%leaf_xsmr = nan_r8
    allocate(pcf%froot_xsmr(ibeg:iend))
    pcf%froot_xsmr = nan_r8
    allocate(pcf%livestem_xsmr(ibeg:iend))
    pcf%livestem_xsmr = nan_r8
    allocate(pcf%livecroot_xsmr(ibeg:iend))
    pcf%livecroot_xsmr = nan_r8

    allocate(pcf%grain_xsmr(ibeg:iend))
    pcf%grain_xsmr = nan_r8
    allocate(pcf%psnsun_to_cpool(ibeg:iend))
    pcf%psnsun_to_cpool = nan_r8
    allocate(pcf%psnshade_to_cpool(ibeg:iend))
    pcf%psnshade_to_cpool = nan_r8
    allocate(pcf%cpool_to_xsmrpool(ibeg:iend))
    pcf%cpool_to_xsmrpool = nan_r8
    allocate(pcf%cpool_to_leafc(ibeg:iend))
    pcf%cpool_to_leafc = nan_r8
    allocate(pcf%cpool_to_leafc_storage(ibeg:iend))
    pcf%cpool_to_leafc_storage = nan_r8
    allocate(pcf%cpool_to_frootc(ibeg:iend))
    pcf%cpool_to_frootc = nan_r8
    allocate(pcf%cpool_to_frootc_storage(ibeg:iend))
    pcf%cpool_to_frootc_storage = nan_r8
    allocate(pcf%cpool_to_livestemc(ibeg:iend))
    pcf%cpool_to_livestemc = nan_r8
    allocate(pcf%cpool_to_livestemc_storage(ibeg:iend))
    pcf%cpool_to_livestemc_storage = nan_r8
    allocate(pcf%cpool_to_deadstemc(ibeg:iend))
    pcf%cpool_to_deadstemc = nan_r8
    allocate(pcf%cpool_to_deadstemc_storage(ibeg:iend))
    pcf%cpool_to_deadstemc_storage = nan_r8
    allocate(pcf%cpool_to_livecrootc(ibeg:iend))
    pcf%cpool_to_livecrootc = nan_r8
    allocate(pcf%cpool_to_livecrootc_storage(ibeg:iend))
    pcf%cpool_to_livecrootc_storage = nan_r8
    allocate(pcf%cpool_to_deadcrootc(ibeg:iend))
    pcf%cpool_to_deadcrootc = nan_r8
    allocate(pcf%cpool_to_deadcrootc_storage(ibeg:iend))
    pcf%cpool_to_deadcrootc_storage = nan_r8
    allocate(pcf%cpool_to_gresp_storage(ibeg:iend))
    pcf%cpool_to_gresp_storage = nan_r8
    allocate(pcf%cpool_leaf_gr(ibeg:iend))
    pcf%cpool_leaf_gr = nan_r8
    allocate(pcf%cpool_leaf_storage_gr(ibeg:iend))
    pcf%cpool_leaf_storage_gr = nan_r8

    allocate(pcf%transfer_leaf_gr(ibeg:iend))
    pcf%transfer_leaf_gr = nan_r8
    allocate(pcf%cpool_froot_gr(ibeg:iend))
    pcf%cpool_froot_gr = nan_r8
    allocate(pcf%cpool_froot_storage_gr(ibeg:iend))
    pcf%cpool_froot_storage_gr = nan_r8
    allocate(pcf%transfer_froot_gr(ibeg:iend))
    pcf%transfer_froot_gr = nan_r8
    allocate(pcf%cpool_livestem_gr(ibeg:iend))
    pcf%cpool_livestem_gr = nan_r8
    allocate(pcf%cpool_livestem_storage_gr(ibeg:iend))
    pcf%cpool_livestem_storage_gr = nan_r8
    allocate(pcf%transfer_livestem_gr(ibeg:iend))
    pcf%transfer_livestem_gr = nan_r8
    allocate(pcf%cpool_deadstem_gr(ibeg:iend))
    pcf%cpool_deadstem_gr = nan_r8
    allocate(pcf%cpool_deadstem_storage_gr(ibeg:iend))
    pcf%cpool_deadstem_storage_gr = nan_r8
    allocate(pcf%transfer_deadstem_gr(ibeg:iend))
    pcf%transfer_deadstem_gr = nan_r8
    allocate(pcf%cpool_livecroot_gr(ibeg:iend))
    pcf%cpool_livecroot_gr = nan_r8
    allocate(pcf%cpool_livecroot_storage_gr(ibeg:iend))
    pcf%cpool_livecroot_storage_gr = nan_r8
    allocate(pcf%transfer_livecroot_gr(ibeg:iend))
    pcf%transfer_livecroot_gr = nan_r8
    allocate(pcf%cpool_deadcroot_gr(ibeg:iend))
    pcf%cpool_deadcroot_gr = nan_r8
    allocate(pcf%cpool_deadcroot_storage_gr(ibeg:iend))
    pcf%cpool_deadcroot_storage_gr = nan_r8
    allocate(pcf%transfer_deadcroot_gr(ibeg:iend))
    pcf%transfer_deadcroot_gr = nan_r8
    allocate(pcf%leafc_storage_to_xfer(ibeg:iend))
    pcf%leafc_storage_to_xfer = nan_r8
    allocate(pcf%frootc_storage_to_xfer(ibeg:iend))
    pcf%frootc_storage_to_xfer = nan_r8
    allocate(pcf%livestemc_storage_to_xfer(ibeg:iend))
    pcf%livestemc_storage_to_xfer = nan_r8
    allocate(pcf%deadstemc_storage_to_xfer(ibeg:iend))
    pcf%deadstemc_storage_to_xfer = nan_r8
    allocate(pcf%livecrootc_storage_to_xfer(ibeg:iend))
    pcf%livecrootc_storage_to_xfer = nan_r8
    allocate(pcf%deadcrootc_storage_to_xfer(ibeg:iend))
    pcf%deadcrootc_storage_to_xfer = nan_r8
    allocate(pcf%gresp_storage_to_xfer(ibeg:iend))
    pcf%gresp_storage_to_xfer = nan_r8
    allocate(pcf%livestemc_to_deadstemc(ibeg:iend))
    pcf%livestemc_to_deadstemc = nan_r8
    allocate(pcf%livecrootc_to_deadcrootc(ibeg:iend))
    pcf%livecrootc_to_deadcrootc = nan_r8

    allocate(pcf%gpp(ibeg:iend))
    pcf%gpp = nan_r8
    allocate(pcf%mr(ibeg:iend))
    pcf%mr = nan_r8
    allocate(pcf%current_gr(ibeg:iend))
    pcf%current_gr = nan_r8
    allocate(pcf%transfer_gr(ibeg:iend))
    pcf%transfer_gr = nan_r8
    allocate(pcf%storage_gr(ibeg:iend))
    pcf%storage_gr = nan_r8
    allocate(pcf%gr(ibeg:iend))
    pcf%gr = nan_r8
    allocate(pcf%ar(ibeg:iend))
    pcf%ar = nan_r8
    allocate(pcf%rr(ibeg:iend))
    pcf%rr = nan_r8
    allocate(pcf%npp(ibeg:iend))
    pcf%npp = nan_r8
    allocate(pcf%agnpp(ibeg:iend))
    pcf%agnpp = nan_r8
    allocate(pcf%bgnpp(ibeg:iend))
    pcf%bgnpp = nan_r8
    allocate(pcf%litfall(ibeg:iend))
    pcf%litfall = nan_r8
    allocate(pcf%vegfire(ibeg:iend))
    pcf%vegfire = nan_r8
    allocate(pcf%wood_harvestc(ibeg:iend))
    pcf%wood_harvestc = nan_r8
    allocate(pcf%pft_cinputs(ibeg:iend))
    pcf%pft_cinputs = nan_r8
    allocate(pcf%pft_coutputs(ibeg:iend))
    pcf%pft_coutputs = nan_r8
    allocate(pcf%pft_fire_closs(ibeg:iend))
    pcf%pft_fire_closs = nan_r8

    if ( crop_prog )then
      allocate(pcf%xsmrpool_to_atm(ibeg:iend))
      pcf%xsmrpool_to_atm = nan_r8
      allocate(pcf%grainc_xfer_to_grainc(ibeg:iend))
      pcf%grainc_xfer_to_grainc = nan_r8
      allocate(pcf%livestemc_to_litter(ibeg:iend))
      pcf%livestemc_to_litter = nan_r8
      allocate(pcf%grainc_to_food(ibeg:iend))
      pcf%grainc_to_food = nan_r8
      allocate(pcf%cpool_to_grainc(ibeg:iend))
      pcf%cpool_to_grainc = nan_r8
      allocate(pcf%cpool_to_grainc_storage(ibeg:iend))
      pcf%cpool_to_grainc_storage = nan_r8
      allocate(pcf%cpool_grain_gr(ibeg:iend))
      pcf%cpool_grain_gr = nan_r8
      allocate(pcf%cpool_grain_storage_gr(ibeg:iend))
      pcf%cpool_grain_storage_gr = nan_r8
      allocate(pcf%transfer_grain_gr(ibeg:iend))
      pcf%transfer_grain_gr = nan_r8
      allocate(pcf%grainc_storage_to_xfer(ibeg:iend))
      pcf%grainc_storage_to_xfer = nan_r8
    end if
#ifdef CN
    allocate(pcf%frootc_alloc(ibeg:iend))
    pcf%frootc_alloc = nan_r8
    allocate(pcf%frootc_loss(ibeg:iend))
    pcf%frootc_loss = nan_r8
    allocate(pcf%leafc_alloc(ibeg:iend))
    pcf%leafc_alloc = nan_r8
    allocate(pcf%leafc_loss(ibeg:iend))
    pcf%leafc_loss = nan_r8
    allocate(pcf%woodc_alloc(ibeg:iend))
    pcf%woodc_alloc = nan_r8
    allocate(pcf%woodc_loss(ibeg:iend))
    pcf%woodc_loss = nan_r8
#endif
#ifdef LCH4
    allocate(pcf%tempavg_agnpp(ibeg:iend))
    pcf%tempavg_agnpp = spval
    allocate(pcf%tempavg_bgnpp(ibeg:iend))
    pcf%tempavg_bgnpp = spval
    allocate(pcf%annavg_agnpp(ibeg:iend))
    pcf%annavg_agnpp = spval
    allocate(pcf%annavg_bgnpp(ibeg:iend))
    pcf%annavg_bgnpp = spval
#endif
  end subroutine init_pft_cflux_type
  !
  ! Initialize pft nitrogen flux variables
  !
  subroutine init_pft_nflux_type(ibeg,iend,pnf)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_nflux_type), intent(inout) :: pnf

    allocate(pnf%m_leafn_to_litter(ibeg:iend))
    pnf%m_leafn_to_litter = nan_r8
    allocate(pnf%m_frootn_to_litter(ibeg:iend))
    pnf%m_frootn_to_litter = nan_r8
    allocate(pnf%m_leafn_storage_to_litter(ibeg:iend))
    pnf%m_leafn_storage_to_litter = nan_r8
    allocate(pnf%m_frootn_storage_to_litter(ibeg:iend))
    pnf%m_frootn_storage_to_litter = nan_r8
    allocate(pnf%m_livestemn_storage_to_litter(ibeg:iend))
    pnf%m_livestemn_storage_to_litter = nan_r8
    allocate(pnf%m_deadstemn_storage_to_litter(ibeg:iend))
    pnf%m_deadstemn_storage_to_litter = nan_r8
    allocate(pnf%m_livecrootn_storage_to_litter(ibeg:iend))
    pnf%m_livecrootn_storage_to_litter = nan_r8
    allocate(pnf%m_deadcrootn_storage_to_litter(ibeg:iend))
    pnf%m_deadcrootn_storage_to_litter = nan_r8
    allocate(pnf%m_leafn_xfer_to_litter(ibeg:iend))
    pnf%m_leafn_xfer_to_litter = nan_r8
    allocate(pnf%m_frootn_xfer_to_litter(ibeg:iend))
    pnf%m_frootn_xfer_to_litter = nan_r8
    allocate(pnf%m_livestemn_xfer_to_litter(ibeg:iend))
    pnf%m_livestemn_xfer_to_litter = nan_r8
    allocate(pnf%m_deadstemn_xfer_to_litter(ibeg:iend))
    pnf%m_deadstemn_xfer_to_litter = nan_r8
    allocate(pnf%m_livecrootn_xfer_to_litter(ibeg:iend))
    pnf%m_livecrootn_xfer_to_litter = nan_r8
    allocate(pnf%m_deadcrootn_xfer_to_litter(ibeg:iend))
    pnf%m_deadcrootn_xfer_to_litter = nan_r8
    allocate(pnf%m_livestemn_to_litter(ibeg:iend))
    pnf%m_livestemn_to_litter = nan_r8
    allocate(pnf%m_deadstemn_to_litter(ibeg:iend))
    pnf%m_deadstemn_to_litter = nan_r8
    allocate(pnf%m_livecrootn_to_litter(ibeg:iend))
    pnf%m_livecrootn_to_litter = nan_r8
    allocate(pnf%m_deadcrootn_to_litter(ibeg:iend))
    pnf%m_deadcrootn_to_litter = nan_r8
    allocate(pnf%m_retransn_to_litter(ibeg:iend))
    pnf%m_retransn_to_litter = nan_r8

    allocate(pnf%hrv_leafn_to_litter(ibeg:iend))
    pnf%hrv_leafn_to_litter = nan_r8
    allocate(pnf%hrv_frootn_to_litter(ibeg:iend))
    pnf%hrv_frootn_to_litter = nan_r8
    allocate(pnf%hrv_leafn_storage_to_litter(ibeg:iend))
    pnf%hrv_leafn_storage_to_litter = nan_r8
    allocate(pnf%hrv_frootn_storage_to_litter(ibeg:iend))
    pnf%hrv_frootn_storage_to_litter = nan_r8
    allocate(pnf%hrv_livestemn_storage_to_litter(ibeg:iend))
    pnf%hrv_livestemn_storage_to_litter = nan_r8
    allocate(pnf%hrv_deadstemn_storage_to_litter(ibeg:iend))
    pnf%hrv_deadstemn_storage_to_litter = nan_r8
    allocate(pnf%hrv_livecrootn_storage_to_litter(ibeg:iend))
    pnf%hrv_livecrootn_storage_to_litter = nan_r8
    allocate(pnf%hrv_deadcrootn_storage_to_litter(ibeg:iend))
    pnf%hrv_deadcrootn_storage_to_litter = nan_r8
    allocate(pnf%hrv_leafn_xfer_to_litter(ibeg:iend))
    pnf%hrv_leafn_xfer_to_litter = nan_r8
    allocate(pnf%hrv_frootn_xfer_to_litter(ibeg:iend))
    pnf%hrv_frootn_xfer_to_litter = nan_r8
    allocate(pnf%hrv_livestemn_xfer_to_litter(ibeg:iend))
    pnf%hrv_livestemn_xfer_to_litter = nan_r8
    allocate(pnf%hrv_deadstemn_xfer_to_litter(ibeg:iend))
    pnf%hrv_deadstemn_xfer_to_litter = nan_r8
    allocate(pnf%hrv_livecrootn_xfer_to_litter(ibeg:iend))
    pnf%hrv_livecrootn_xfer_to_litter = nan_r8
    allocate(pnf%hrv_deadcrootn_xfer_to_litter(ibeg:iend))
    pnf%hrv_deadcrootn_xfer_to_litter = nan_r8
    allocate(pnf%hrv_livestemn_to_litter(ibeg:iend))
    pnf%hrv_livestemn_to_litter = nan_r8
    allocate(pnf%hrv_deadstemn_to_prod10n(ibeg:iend))
    pnf%hrv_deadstemn_to_prod10n = nan_r8
    allocate(pnf%hrv_deadstemn_to_prod100n(ibeg:iend))
    pnf%hrv_deadstemn_to_prod100n = nan_r8
    allocate(pnf%hrv_livecrootn_to_litter(ibeg:iend))
    pnf%hrv_livecrootn_to_litter = nan_r8
    allocate(pnf%hrv_deadcrootn_to_litter(ibeg:iend))
    pnf%hrv_deadcrootn_to_litter = nan_r8
    allocate(pnf%hrv_retransn_to_litter(ibeg:iend))
    pnf%hrv_retransn_to_litter = nan_r8

    ! fire varibles changed by F. Li and S. Levis
    allocate(pnf%m_leafn_to_fire(ibeg:iend))
    pnf%m_leafn_to_fire = nan_r8
    allocate(pnf%m_leafn_storage_to_fire(ibeg:iend))
    pnf%m_leafn_storage_to_fire = nan_r8
    allocate(pnf%m_leafn_xfer_to_fire(ibeg:iend))
    pnf%m_leafn_xfer_to_fire = nan_r8
    allocate(pnf%m_livestemn_to_fire(ibeg:iend))
    pnf%m_livestemn_to_fire = nan_r8
    allocate(pnf%m_livestemn_storage_to_fire(ibeg:iend))
    pnf%m_livestemn_storage_to_fire = nan_r8
    allocate(pnf%m_livestemn_xfer_to_fire(ibeg:iend))
    pnf%m_livestemn_xfer_to_fire = nan_r8
    allocate(pnf%m_deadstemn_to_fire(ibeg:iend))
    pnf%m_deadstemn_to_fire = nan_r8
    allocate(pnf%m_deadstemn_storage_to_fire(ibeg:iend))
    pnf%m_deadstemn_storage_to_fire = nan_r8
    allocate(pnf%m_deadstemn_xfer_to_fire(ibeg:iend))
    pnf%m_deadstemn_xfer_to_fire = nan_r8
    allocate(pnf%m_frootn_to_fire(ibeg:iend))
    pnf%m_frootn_to_fire = nan_r8
    allocate(pnf%m_frootn_storage_to_fire(ibeg:iend))
    pnf%m_frootn_storage_to_fire = nan_r8
    allocate(pnf%m_frootn_xfer_to_fire(ibeg:iend))
    pnf%m_frootn_xfer_to_fire = nan_r8
    allocate(pnf%m_livecrootn_to_fire(ibeg:iend))
    pnf%m_livecrootn_to_fire = nan_r8
    allocate(pnf%m_livecrootn_storage_to_fire(ibeg:iend))
    pnf%m_livecrootn_storage_to_fire = nan_r8
    allocate(pnf%m_livecrootn_xfer_to_fire(ibeg:iend))
    pnf%m_livecrootn_xfer_to_fire = nan_r8
    allocate(pnf%m_deadcrootn_to_fire(ibeg:iend))
    pnf%m_deadcrootn_to_fire = nan_r8
    allocate(pnf%m_deadcrootn_storage_to_fire(ibeg:iend))
    pnf%m_deadcrootn_storage_to_fire = nan_r8
    allocate(pnf%m_deadcrootn_xfer_to_fire(ibeg:iend))
    pnf%m_deadcrootn_xfer_to_fire = nan_r8
    allocate(pnf%m_retransn_to_fire(ibeg:iend))
    pnf%m_retransn_to_fire = nan_r8

    allocate(pnf%m_leafn_to_litter_fire(ibeg:iend))
    pnf%m_leafn_to_litter_fire = nan_r8
    allocate(pnf%m_leafn_storage_to_litter_fire(ibeg:iend))
    pnf%m_leafn_storage_to_litter_fire = nan_r8
    allocate(pnf%m_leafn_xfer_to_litter_fire(ibeg:iend))
    pnf%m_leafn_xfer_to_litter_fire = nan_r8
    allocate(pnf%m_livestemn_to_litter_fire(ibeg:iend))
    pnf%m_livestemn_to_litter_fire = nan_r8
    allocate(pnf%m_livestemn_storage_to_litter_fire(ibeg:iend))
    pnf%m_livestemn_storage_to_litter_fire = nan_r8
    allocate(pnf%m_livestemn_xfer_to_litter_fire(ibeg:iend))
    pnf%m_livestemn_xfer_to_litter_fire = nan_r8
    allocate(pnf%m_livestemn_to_deadstemn_fire(ibeg:iend))
    pnf%m_livestemn_to_deadstemn_fire = nan_r8
    allocate(pnf%m_deadstemn_to_litter_fire(ibeg:iend))
    pnf%m_deadstemn_to_litter_fire = nan_r8
    allocate(pnf%m_deadstemn_storage_to_litter_fire(ibeg:iend))
    pnf%m_deadstemn_storage_to_litter_fire = nan_r8
    allocate(pnf%m_deadstemn_xfer_to_litter_fire(ibeg:iend))
    pnf%m_deadstemn_xfer_to_litter_fire = nan_r8
    allocate(pnf%m_frootn_to_litter_fire(ibeg:iend))
    pnf%m_frootn_to_litter_fire = nan_r8
    allocate(pnf%m_frootn_storage_to_litter_fire(ibeg:iend))
    pnf%m_frootn_storage_to_litter_fire = nan_r8
    allocate(pnf%m_frootn_xfer_to_litter_fire(ibeg:iend))
    pnf%m_frootn_xfer_to_litter_fire = nan_r8
    allocate(pnf%m_livecrootn_to_litter_fire(ibeg:iend))
    pnf%m_livecrootn_to_litter_fire = nan_r8
    allocate(pnf%m_livecrootn_storage_to_litter_fire(ibeg:iend))
    pnf%m_livecrootn_storage_to_litter_fire = nan_r8
    allocate(pnf%m_livecrootn_xfer_to_litter_fire(ibeg:iend))
    pnf%m_livecrootn_xfer_to_litter_fire = nan_r8
    allocate(pnf%m_livecrootn_to_deadcrootn_fire(ibeg:iend))
    pnf%m_livecrootn_to_deadcrootn_fire = nan_r8
    allocate(pnf%m_deadcrootn_to_litter_fire(ibeg:iend))
    pnf%m_deadcrootn_to_litter_fire = nan_r8
    allocate(pnf%m_deadcrootn_storage_to_litter_fire(ibeg:iend))
    pnf%m_deadcrootn_storage_to_litter_fire = nan_r8
    allocate(pnf%m_deadcrootn_xfer_to_litter_fire(ibeg:iend))
    pnf%m_deadcrootn_xfer_to_litter_fire = nan_r8
    allocate(pnf%m_retransn_to_litter_fire(ibeg:iend))
    pnf%m_retransn_to_litter_fire = nan_r8

    allocate(pnf%leafn_xfer_to_leafn(ibeg:iend))
    pnf%leafn_xfer_to_leafn = nan_r8
    allocate(pnf%frootn_xfer_to_frootn(ibeg:iend))
    pnf%frootn_xfer_to_frootn = nan_r8
    allocate(pnf%livestemn_xfer_to_livestemn(ibeg:iend))
    pnf%livestemn_xfer_to_livestemn = nan_r8
    allocate(pnf%deadstemn_xfer_to_deadstemn(ibeg:iend))
    pnf%deadstemn_xfer_to_deadstemn = nan_r8
    allocate(pnf%livecrootn_xfer_to_livecrootn(ibeg:iend))
    pnf%livecrootn_xfer_to_livecrootn = nan_r8
    allocate(pnf%deadcrootn_xfer_to_deadcrootn(ibeg:iend))
    pnf%deadcrootn_xfer_to_deadcrootn = nan_r8
    allocate(pnf%leafn_to_litter(ibeg:iend))
    pnf%leafn_to_litter = nan_r8
    allocate(pnf%leafn_to_retransn(ibeg:iend))
    pnf%leafn_to_retransn = nan_r8
    allocate(pnf%frootn_to_retransn(ibeg:iend))
    pnf%frootn_to_retransn = nan_r8
    allocate(pnf%frootn_to_litter(ibeg:iend))
    pnf%frootn_to_litter = nan_r8
    allocate(pnf%retransn_to_npool(ibeg:iend))
    pnf%retransn_to_npool = nan_r8
    allocate(pnf%sminn_to_npool(ibeg:iend))
    pnf%sminn_to_npool = nan_r8

    allocate(pnf%npool_to_leafn(ibeg:iend))
    pnf%npool_to_leafn = nan_r8
    allocate(pnf%npool_to_leafn_storage(ibeg:iend))
    pnf%npool_to_leafn_storage = nan_r8
    allocate(pnf%npool_to_frootn(ibeg:iend))
    pnf%npool_to_frootn = nan_r8
    allocate(pnf%npool_to_frootn_storage(ibeg:iend))
    pnf%npool_to_frootn_storage = nan_r8
    allocate(pnf%npool_to_livestemn(ibeg:iend))
    pnf%npool_to_livestemn = nan_r8
    allocate(pnf%npool_to_livestemn_storage(ibeg:iend))
    pnf%npool_to_livestemn_storage = nan_r8
    allocate(pnf%npool_to_deadstemn(ibeg:iend))
    pnf%npool_to_deadstemn = nan_r8
    allocate(pnf%npool_to_deadstemn_storage(ibeg:iend))
    pnf%npool_to_deadstemn_storage = nan_r8
    allocate(pnf%npool_to_livecrootn(ibeg:iend))
    pnf%npool_to_livecrootn = nan_r8
    allocate(pnf%npool_to_livecrootn_storage(ibeg:iend))
    pnf%npool_to_livecrootn_storage = nan_r8
    allocate(pnf%npool_to_deadcrootn(ibeg:iend))
    pnf%npool_to_deadcrootn = nan_r8
    allocate(pnf%npool_to_deadcrootn_storage(ibeg:iend))
    pnf%npool_to_deadcrootn_storage = nan_r8

    allocate(pnf%leafn_storage_to_xfer(ibeg:iend))
    pnf%leafn_storage_to_xfer = nan_r8
    allocate(pnf%frootn_storage_to_xfer(ibeg:iend))
    pnf%frootn_storage_to_xfer = nan_r8
    allocate(pnf%livestemn_storage_to_xfer(ibeg:iend))
    pnf%livestemn_storage_to_xfer = nan_r8
    allocate(pnf%deadstemn_storage_to_xfer(ibeg:iend))
    pnf%deadstemn_storage_to_xfer = nan_r8
    allocate(pnf%livecrootn_storage_to_xfer(ibeg:iend))
    pnf%livecrootn_storage_to_xfer = nan_r8
    allocate(pnf%deadcrootn_storage_to_xfer(ibeg:iend))
    pnf%deadcrootn_storage_to_xfer = nan_r8
    allocate(pnf%livestemn_to_deadstemn(ibeg:iend))
    pnf%livestemn_to_deadstemn = nan_r8
    allocate(pnf%livestemn_to_retransn(ibeg:iend))
    pnf%livestemn_to_retransn = nan_r8
    allocate(pnf%livecrootn_to_deadcrootn(ibeg:iend))
    pnf%livecrootn_to_deadcrootn = nan_r8
    allocate(pnf%livecrootn_to_retransn(ibeg:iend))
    pnf%livecrootn_to_retransn = nan_r8
    allocate(pnf%ndeploy(ibeg:iend))
    pnf%ndeploy = nan_r8
    allocate(pnf%pft_ninputs(ibeg:iend))
    pnf%pft_ninputs = nan_r8
    allocate(pnf%pft_noutputs(ibeg:iend))
    pnf%pft_noutputs = nan_r8
    allocate(pnf%wood_harvestn(ibeg:iend))
    pnf%wood_harvestn = nan_r8
    allocate(pnf%pft_fire_nloss(ibeg:iend))
    pnf%pft_fire_nloss = nan_r8
    if ( crop_prog )then
      allocate(pnf%grainn_xfer_to_grainn(ibeg:iend))
      pnf%grainn_xfer_to_grainn = nan_r8
      allocate(pnf%livestemn_to_litter(ibeg:iend))
      pnf%livestemn_to_litter = nan_r8
      allocate(pnf%grainn_to_food(ibeg:iend))
      pnf%grainn_to_food = nan_r8
      allocate(pnf%npool_to_grainn(ibeg:iend))
      pnf%npool_to_grainn = nan_r8
      allocate(pnf%npool_to_grainn_storage(ibeg:iend))
      pnf%npool_to_grainn_storage = nan_r8
      allocate(pnf%grainn_storage_to_xfer(ibeg:iend))
      pnf%grainn_storage_to_xfer = nan_r8
      allocate(pnf%fert(ibeg:iend))
      pnf%fert = nan_r8
      allocate(pnf%soyfixn(ibeg:iend))
      pnf%soyfixn = nan_r8
    end if
  end subroutine init_pft_nflux_type
  !
  ! Initialize pft VOC flux variables
  !
  subroutine init_pft_vflux_type(ibeg,iend,pvf)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_vflux_type), intent(inout) :: pvf
    integer(ik4) :: i

    if ( shr_megan_megcomps_n < 1 ) return

    allocate(pvf%vocflx_tot(ibeg:iend))
    pvf%vocflx_tot = nan_r8
    allocate(pvf%vocflx(ibeg:iend,1:shr_megan_megcomps_n))
    pvf%vocflx = nan_r8
    allocate(pvf%Eopt_out(ibeg:iend))
    pvf%Eopt_out = nan_r8
    allocate(pvf%topt_out(ibeg:iend))
    pvf%topt_out = nan_r8
    allocate(pvf%alpha_out(ibeg:iend))
    pvf%alpha_out = nan_r8
    allocate(pvf%cp_out(ibeg:iend))
    pvf%cp_out = nan_r8
    allocate(pvf%para_out(ibeg:iend))
    pvf%para_out = nan_r8
    allocate(pvf%par24a_out(ibeg:iend))
    pvf%par24a_out = nan_r8
    allocate(pvf%par240a_out(ibeg:iend))
    pvf%par240a_out = nan_r8
    allocate(pvf%paru_out(ibeg:iend))
    pvf%paru_out = nan_r8
    allocate(pvf%par24u_out(ibeg:iend))
    pvf%par24u_out = nan_r8
    allocate(pvf%par240u_out(ibeg:iend))
    pvf%par240u_out = nan_r8
    allocate(pvf%gamma_out(ibeg:iend))
    pvf%gamma_out = nan_r8
    allocate(pvf%gammaL_out(ibeg:iend))
    pvf%gammaL_out = nan_r8
    allocate(pvf%gammaT_out(ibeg:iend))
    pvf%gammaT_out = nan_r8
    allocate(pvf%gammaP_out(ibeg:iend))
    pvf%gammaP_out = nan_r8
    allocate(pvf%gammaA_out(ibeg:iend))
    pvf%gammaA_out = nan_r8
    allocate(pvf%gammaS_out(ibeg:iend))
    pvf%gammaS_out = nan_r8
    allocate(pvf%gammaC_out(ibeg:iend))
    pvf%gammaC_out = nan_r8

    allocate(pvf%meg(shr_megan_megcomps_n))

    do i = 1, shr_megan_megcomps_n
      allocate(pvf%meg(i)%flux_out(ibeg:iend))
      pvf%meg(i)%flux_out = nan_r8
    enddo
  end subroutine init_pft_vflux_type
  !
  ! Initialize pft dust flux variables
  !
  subroutine init_pft_dflux_type(ibeg,iend,pdf)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_dflux_type), intent(inout) :: pdf

    allocate(pdf%flx_mss_vrt_dst(ibeg:iend,1:ndst))
    pdf%flx_mss_vrt_dst = nan_r8
    allocate(pdf%flx_mss_vrt_dst_tot(ibeg:iend))
    pdf%flx_mss_vrt_dst_tot = nan_r8
    allocate(pdf%vlc_trb(ibeg:iend,1:ndst))
    pdf%vlc_trb = nan_r8
    allocate(pdf%lnd_frc_mbl_dst(ibeg:iend))
    pdf%lnd_frc_mbl_dst = nan_r8
    allocate(pdf%vlc_trb_1(ibeg:iend))
    pdf%vlc_trb_1 = nan_r8
    allocate(pdf%vlc_trb_2(ibeg:iend))
    pdf%vlc_trb_2 = nan_r8
    allocate(pdf%vlc_trb_3(ibeg:iend))
    pdf%vlc_trb_3 = nan_r8
    allocate(pdf%vlc_trb_4(ibeg:iend))
    pdf%vlc_trb_4 = nan_r8
  end subroutine init_pft_dflux_type
  !
  ! Initialize pft dep velocity variables
  !
  subroutine init_pft_depvd_type(ibeg,iend,pdd)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (pft_depvd_type), intent(inout) :: pdd

    if ( n_drydep > 0 .and. drydep_method == DD_XLND ) then
      allocate(pdd%drydepvel(ibeg:iend,n_drydep))
      pdd%drydepvel = nan_r8
    end if
  end subroutine init_pft_depvd_type
  !
  ! Initialize column physical state variables
  !
  subroutine init_column_pstate_type(ibeg,iend,cps)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (column_pstate_type), intent(inout) :: cps

    allocate(cps%snl(ibeg:iend))      !* cannot be averaged up
    allocate(cps%isoicol(ibeg:iend))
    cps%isoicol = bigint !* cannot be averaged up
#ifdef HAMSTER_ALBEDO
    allocate(cps%hamster_alb(ibeg:iend,numrad))
    cps%hamster_alb = nan_r8
#endif
    ! F. Li and S. Levis
    allocate(cps%gdp_lf(ibeg:iend))
    cps%gdp_lf = nan_r8
    allocate(cps%peatf_lf(ibeg:iend))
    cps%peatf_lf = nan_r8
    allocate(cps%abm_lf(ibeg:iend))
    cps%abm_lf = 13
    allocate(cps%lgdp_col(ibeg:iend))
    cps%lgdp_col = nan_r8
    allocate(cps%lgdp1_col(ibeg:iend))
    cps%lgdp1_col = nan_r8
    allocate(cps%lpop_col(ibeg:iend))
    cps%lpop_col = nan_r8

    allocate(cps%bsw(ibeg:iend,nlevgrnd))
    cps%bsw = nan_r8
    allocate(cps%watsat(ibeg:iend,nlevgrnd))
    cps%watsat = nan_r8
    allocate(cps%watfc(ibeg:iend,nlevgrnd))
    cps%watfc = nan_r8
    allocate(cps%watdry(ibeg:iend,nlevgrnd))
    cps%watdry = nan_r8
    allocate(cps%watopt(ibeg:iend,nlevgrnd))
    cps%watopt = nan_r8
    allocate(cps%hksat(ibeg:iend,nlevgrnd))
    cps%hksat = nan_r8
    allocate(cps%sucsat(ibeg:iend,nlevgrnd))
    cps%sucsat = nan_r8
    allocate(cps%csol(ibeg:iend,nlevgrnd))
    cps%csol = nan_r8
    allocate(cps%tkmg(ibeg:iend,nlevgrnd))
    cps%tkmg = nan_r8
    allocate(cps%tkdry(ibeg:iend,nlevgrnd))
    cps%tkdry = nan_r8
    allocate(cps%tksatu(ibeg:iend,nlevgrnd))
    cps%tksatu = nan_r8
    allocate(cps%smpmin(ibeg:iend))
    cps%smpmin = nan_r8
    allocate(cps%hkdepth(ibeg:iend))
    cps%hkdepth = nan_r8
    allocate(cps%wtfact(ibeg:iend))
    cps%wtfact = nan_r8
    allocate(cps%fracice(ibeg:iend,nlevgrnd))
    cps%fracice = nan_r8
    allocate(cps%gwc_thr(ibeg:iend))
    cps%gwc_thr = nan_r8
    allocate(cps%mss_frc_cly_vld(ibeg:iend))
    cps%mss_frc_cly_vld = nan_r8
    allocate(cps%mbl_bsn_fct(ibeg:iend))
    cps%mbl_bsn_fct = nan_r8
    allocate(cps%do_capsnow(ibeg:iend))
    cps%do_capsnow = .false.
    allocate(cps%snow_depth(ibeg:iend))
    cps%snow_depth = nan_r8
    allocate(cps%snowdp(ibeg:iend))
    cps%snowdp = nan_r8
    allocate(cps%frac_sno(ibeg:iend))
    cps%frac_sno = nan_r8
    allocate(cps%zi(ibeg:iend,-nlevsno+0:nlevgrnd))
    cps%zi = nan_r8
    allocate(cps%dz(ibeg:iend,-nlevsno+1:nlevgrnd))
    cps%dz = nan_r8
    allocate(cps%z (ibeg:iend,-nlevsno+1:nlevgrnd))
    cps%z = nan_r8
    allocate(cps%frac_iceold(ibeg:iend,-nlevsno+1:nlevgrnd))
    allocate(cps%imelt(ibeg:iend,-nlevsno+1:nlevgrnd))
    cps%imelt = bigint
    allocate(cps%eff_porosity(ibeg:iend,nlevgrnd))
    cps%eff_porosity = spval
    allocate(cps%emg(ibeg:iend))
    cps%emg = nan_r8
    allocate(cps%z0mg(ibeg:iend))
    cps%z0mg = nan_r8
    allocate(cps%z0hg(ibeg:iend))
    cps%z0hg = nan_r8
    allocate(cps%z0qg(ibeg:iend))
    cps%z0qg = nan_r8
    allocate(cps%htvp(ibeg:iend))
    cps%htvp = nan_r8
    allocate(cps%beta(ibeg:iend))
    cps%beta = nan_r8
    allocate(cps%zii(ibeg:iend))
    cps%zii = nan_r8
    allocate(cps%albgrd(ibeg:iend,numrad))
    cps%albgrd = nan_r8
    allocate(cps%albgri(ibeg:iend,numrad))
    cps%albgri = nan_r8
    allocate(cps%rootr_column(ibeg:iend,nlevgrnd))
    cps%rootr_column = spval
    allocate(cps%rootfr_road_perv(ibeg:iend,nlevgrnd))
    cps%rootfr_road_perv = nan_r8
    allocate(cps%rootr_road_perv(ibeg:iend,nlevgrnd))
    cps%rootr_road_perv = nan_r8
    allocate(cps%wf(ibeg:iend))
    cps%wf = nan_r8
    allocate(cps%wf2(ibeg:iend))
!   allocate(cps%xirrig(ibeg:iend))
    allocate(cps%max_dayl(ibeg:iend))
    allocate(cps%soilpsi(ibeg:iend,nlevgrnd))
    cps%soilpsi = spval
    allocate(cps%decl(ibeg:iend))
    cps%decl = nan_r8
    allocate(cps%coszen(ibeg:iend))
    cps%coszen = nan_r8
    allocate(cps%bd(ibeg:iend,nlevgrnd))
    cps%bd = spval
    allocate(cps%fpi(ibeg:iend))
    cps%fpi = nan_r8
    allocate(cps%fpi_vr(ibeg:iend,1:nlevdecomp_full))
    cps%fpi_vr = nan_r8
    allocate(cps%fpg(ibeg:iend))
    cps%fpg = nan_r8
    allocate(cps%annsum_counter(ibeg:iend))
    cps%annsum_counter = nan_r8
    allocate(cps%cannsum_npp(ibeg:iend))
    cps%cannsum_npp = nan_r8
    allocate(cps%col_lag_npp(ibeg:iend))
    cps%col_lag_npp = spval
    allocate(cps%cannavg_t2m(ibeg:iend))
    cps%cannavg_t2m = nan_r8

    ! fire-related variables changed by F. Li and S. Levis
    allocate(cps%nfire(ibeg:iend))
    cps%nfire = spval
    allocate(cps%farea_burned(ibeg:iend))
    cps%farea_burned = nan_r8
    allocate(cps%fsr_col(ibeg:iend))
    cps%fsr_col = nan_r8
    allocate(cps%fd_col(ibeg:iend))
    cps%fd_col = nan_r8
    allocate(cps%cropf_col(ibeg:iend))
    cps%cropf_col = nan_r8
    allocate(cps%prec10_col(ibeg:iend))
    cps%prec10_col = nan_r8
    allocate(cps%prec60_col(ibeg:iend))
    cps%prec60_col = nan_r8
    allocate(cps%lfc(ibeg:iend))
    cps%lfc = spval
    allocate(cps%lfc2(ibeg:iend))
    cps%lfc2 = 0.0_rk8
    allocate(cps%trotr1_col(ibeg:iend))
    cps%trotr1_col = 0.0_rk8
    allocate(cps%trotr2_col(ibeg:iend))
    cps%trotr2_col = 0.0_rk8
    allocate(cps%dtrotr_col(ibeg:iend))
    cps%dtrotr_col = 0.0_rk8
    allocate(cps%baf_crop(ibeg:iend))
    cps%baf_crop = nan_r8
    allocate(cps%baf_peatf(ibeg:iend))
    cps%baf_peatf = nan_r8
    allocate(cps%fbac(ibeg:iend))
    cps%fbac = nan_r8
    allocate(cps%fbac1(ibeg:iend))
    cps%fbac1 = nan_r8
    allocate(cps%btran_col(ibeg:iend))
    cps%btran_col = nan_r8
    allocate(cps%wtlf(ibeg:iend))
    cps%wtlf = nan_r8
    allocate(cps%lfwt(ibeg:iend))
    cps%lfwt = nan_r8
    allocate(cps%albsnd_hst(ibeg:iend,numrad))
    cps%albsnd_hst = spval
    allocate(cps%albsni_hst(ibeg:iend,numrad))
    cps%albsni_hst = spval
    allocate(cps%albsod(ibeg:iend,numrad))
    cps%albsod = spval
    allocate(cps%albsoi(ibeg:iend,numrad))
    cps%albsoi = spval
    allocate(cps%flx_absdv(ibeg:iend,-nlevsno+1:1))
    cps%flx_absdv = spval
    allocate(cps%flx_absdn(ibeg:iend,-nlevsno+1:1))
    cps%flx_absdn = spval
    allocate(cps%flx_absiv(ibeg:iend,-nlevsno+1:1))
    cps%flx_absiv = spval
    allocate(cps%flx_absin(ibeg:iend,-nlevsno+1:1))
    cps%flx_absin = spval
    allocate(cps%snw_rds(ibeg:iend,-nlevsno+1:0))
    cps%snw_rds = nan_r8
    allocate(cps%snw_rds_top(ibeg:iend))
    cps%snw_rds_top = nan_r8
    allocate(cps%sno_liq_top(ibeg:iend))
    cps%sno_liq_top = nan_r8
    allocate(cps%mss_bcpho(ibeg:iend,-nlevsno+1:0))
    cps%mss_bcpho = nan_r8
    allocate(cps%mss_bcphi(ibeg:iend,-nlevsno+1:0))
    cps%mss_bcphi = nan_r8
    allocate(cps%mss_bctot(ibeg:iend,-nlevsno+1:0))
    cps%mss_bctot = nan_r8
    allocate(cps%mss_bc_col(ibeg:iend))
    cps%mss_bc_col = nan_r8
    allocate(cps%mss_bc_top(ibeg:iend))
    cps%mss_bc_top = nan_r8
    allocate(cps%mss_ocpho(ibeg:iend,-nlevsno+1:0))
    cps%mss_ocpho = nan_r8
    allocate(cps%mss_ocphi(ibeg:iend,-nlevsno+1:0))
    cps%mss_ocphi = nan_r8
    allocate(cps%mss_octot(ibeg:iend,-nlevsno+1:0))
    cps%mss_octot = nan_r8
    allocate(cps%mss_oc_col(ibeg:iend))
    cps%mss_oc_col = nan_r8
    allocate(cps%mss_oc_top(ibeg:iend))
    cps%mss_oc_top = nan_r8
    allocate(cps%mss_dst1(ibeg:iend,-nlevsno+1:0))
    cps%mss_dst1 = nan_r8
    allocate(cps%mss_dst2(ibeg:iend,-nlevsno+1:0))
    cps%mss_dst2 = nan_r8
    allocate(cps%mss_dst3(ibeg:iend,-nlevsno+1:0))
    cps%mss_dst3 = nan_r8
    allocate(cps%mss_dst4(ibeg:iend,-nlevsno+1:0))
    cps%mss_dst4 = nan_r8
    allocate(cps%mss_dsttot(ibeg:iend,-nlevsno+1:0))
    cps%mss_dsttot = nan_r8
    allocate(cps%mss_dst_col(ibeg:iend))
    cps%mss_dst_col = nan_r8
    allocate(cps%mss_dst_top(ibeg:iend))
    cps%mss_dst_top = nan_r8
    allocate(cps%h2osno_top(ibeg:iend))
    cps%h2osno_top = nan_r8
    allocate(cps%mss_cnc_bcphi(ibeg:iend,-nlevsno+1:0))
    cps%mss_cnc_bcphi = nan_r8
    allocate(cps%mss_cnc_bcpho(ibeg:iend,-nlevsno+1:0))
    cps%mss_cnc_bcpho = nan_r8
    allocate(cps%mss_cnc_ocphi(ibeg:iend,-nlevsno+1:0))
    cps%mss_cnc_ocphi = nan_r8
    allocate(cps%mss_cnc_ocpho(ibeg:iend,-nlevsno+1:0))
    cps%mss_cnc_ocpho = nan_r8
    allocate(cps%mss_cnc_dst1(ibeg:iend,-nlevsno+1:0))
    cps%mss_cnc_dst1 = nan_r8
    allocate(cps%mss_cnc_dst2(ibeg:iend,-nlevsno+1:0))
    cps%mss_cnc_dst2 = nan_r8
    allocate(cps%mss_cnc_dst3(ibeg:iend,-nlevsno+1:0))
    cps%mss_cnc_dst3 = nan_r8
    allocate(cps%mss_cnc_dst4(ibeg:iend,-nlevsno+1:0))
    cps%mss_cnc_dst4 = nan_r8
    allocate(cps%albgrd_pur(ibeg:iend,numrad))
    cps%albgrd_pur = nan_r8
    allocate(cps%albgri_pur(ibeg:iend,numrad))
    cps%albgri_pur = nan_r8
    allocate(cps%albgrd_bc(ibeg:iend,numrad))
    cps%albgrd_bc = nan_r8
    allocate(cps%albgri_bc(ibeg:iend,numrad))
    cps%albgri_bc = nan_r8
    allocate(cps%albgrd_oc(ibeg:iend,numrad))
    cps%albgrd_oc = nan_r8
    allocate(cps%albgri_oc(ibeg:iend,numrad))
    cps%albgri_oc = nan_r8
    allocate(cps%albgrd_dst(ibeg:iend,numrad))
    cps%albgrd_dst = nan_r8
    allocate(cps%albgri_dst(ibeg:iend,numrad))
    cps%albgri_dst = nan_r8
    allocate(cps%dTdz_top(ibeg:iend))
    cps%dTdz_top = nan_r8
    allocate(cps%snot_top(ibeg:iend))
    cps%snot_top = nan_r8
    ! New variables for "S" Lakes
    allocate(cps%ws(ibeg:iend))
    cps%ws = nan_r8
    allocate(cps%ks(ibeg:iend))
    cps%ks = nan_r8
    allocate(cps%dz_lake(ibeg:iend,nlevlak))
    cps%dz_lake = nan_r8
    allocate(cps%z_lake(ibeg:iend,nlevlak))
    cps%z_lake = nan_r8
    ! Initialize to spval so that c->g averaging will be done properly
    allocate(cps%savedtke1(ibeg:iend))
    cps%savedtke1 = spval
    allocate(cps%cellsand(ibeg:iend,nlevsoi))
    cps%cellsand = nan_r8
    allocate(cps%cellclay(ibeg:iend,nlevsoi))
    cps%cellclay = nan_r8
    allocate(cps%cellorg(ibeg:iend,nlevsoi))
    cps%cellorg = nan_r8
    ! Initialize to spval so that it can be a placeholder
    ! for future file input
    allocate(cps%lakedepth(ibeg:iend))
    cps%lakedepth = spval
    allocate(cps%etal(ibeg:iend))
    cps%etal = nan_r8
    allocate(cps%lakefetch(ibeg:iend))
    cps%lakefetch = nan_r8
    ! Initial to spval to detect input from restart file if not arbinit
    allocate(cps%ust_lake(ibeg:iend))
    cps%ust_lake = spval
    ! End new variables for S Lakes
#if (defined VICHYDRO)
    ! new variables for VIC hydrology
    allocate(cps%b_infil(ibeg:iend))
    cps%b_infil = nan_r8
    allocate(cps%dsmax(ibeg:iend))
    cps%dsmax = nan_r8
    allocate(cps%ds(ibeg:iend))
    cps%ds = nan_r8
    allocate(cps%Wsvic(ibeg:iend))
    cps%Wsvic = nan_r8
    allocate(cps%c_param(ibeg:iend))
    cps%c_param = nan_r8
    allocate(cps%expt(ibeg:iend, nlayer))
    cps%expt = nan_r8
    allocate(cps%ksat(ibeg:iend, nlayer))
    cps%ksat = nan_r8
    allocate(cps%phi_s(ibeg:iend, nlayer))
    cps%phi_s = nan_r8
    allocate(cps%depth(ibeg:iend, nlayert))
    cps%depth = nan_r8
    allocate(cps%porosity(ibeg:iend, nlayer))
    cps%porosity = nan_r8
    allocate(cps%max_moist(ibeg:iend, nlayer))
    cps%max_moist = nan_r8
    allocate(cps%vic_clm_fract(ibeg:iend, nlayer, nlevsoi))
    cps%vic_clm_fract = nan_r8
#endif
#ifdef LCH4
    ! New variable for finundated parameterization
    !allocate(cps%zwt0(ibeg:iend), source=nan_r8)
    !allocate(cps%f0(ibeg:iend), source=nan_r8)
    !allocate(cps%p3(ibeg:iend), source=nan_r8)
    allocate(cps%k(ibeg:iend))
    cps%k = nan_r8
    allocate(cps%q(ibeg:iend))
    cps%q = nan_r8
    allocate(cps%v(ibeg:iend))
    cps%v = nan_r8
    allocate(cps%maxf(ibeg:iend))
    cps%maxf = nan_r8
    ! New variable for methane
    allocate(cps%pH(ibeg:iend))
    cps%pH = nan_r8
#endif

#ifdef CN
    allocate(cps%q10(ibeg:iend))
    cps%q10 = nan_r8
    allocate(cps%ndep(ibeg:iend))
    cps%ndep = nan_r8
#endif

    allocate(cps%irrig_rate(ibeg:iend))
    cps%irrig_rate = nan_r8
    allocate(cps%n_irrig_steps_left(ibeg:iend))
    cps%n_irrig_steps_left = 0
    allocate(cps%forc_pbot(ibeg:iend))
    cps%forc_pbot = nan_r8
    allocate(cps%forc_rho(ibeg:iend))
    cps%forc_rho = nan_r8

    allocate(cps%rf_decomp_cascade(ibeg:iend,1:nlevdecomp_full, &
          1:ndecomp_cascade_transitions))
    cps%rf_decomp_cascade = nan_r8
    allocate(cps%pathfrac_decomp_cascade(ibeg:iend,1:nlevdecomp_full, &
          1:ndecomp_cascade_transitions))
    cps%pathfrac_decomp_cascade = nan_r8
    allocate(cps%nfixation_prof(ibeg:iend,1:nlevdecomp_full))
    cps%nfixation_prof = spval
    allocate(cps%ndep_prof(ibeg:iend,1:nlevdecomp_full))
    cps%ndep_prof = spval
    allocate(cps%alt(ibeg:iend))
    cps%alt = spval
    allocate(cps%altmax(ibeg:iend))
    cps%altmax = spval
    allocate(cps%altmax_lastyear(ibeg:iend))
    cps%altmax_lastyear = spval
    allocate(cps%alt_indx(ibeg:iend))
    cps%alt_indx = bigint
    allocate(cps%altmax_indx(ibeg:iend))
    cps%altmax_indx = bigint
    allocate(cps%altmax_lastyear_indx(ibeg:iend))
    cps%altmax_lastyear_indx = bigint
    allocate(cps%som_adv_coef(ibeg:iend,1:nlevdecomp_full))
    cps%som_adv_coef = spval
    allocate(cps%som_diffus_coef(ibeg:iend,1:nlevdecomp_full))
    cps%som_diffus_coef = spval

    allocate(cps%frac_sno_eff(ibeg:iend))
    cps%frac_sno_eff = spval
    allocate(cps%topo_std(ibeg:iend))
    cps%topo_std = nan_r8
    allocate(cps%topo_ndx(ibeg:iend))
    cps%topo_ndx = nan_r8
    allocate(cps%topo_slope(ibeg:iend))
    cps%topo_slope = nan_r8
    allocate(cps%hksat_min(ibeg:iend,nlevgrnd))
    cps%hksat_min = nan_r8
    allocate(cps%frac_h2osfc(ibeg:iend))
    cps%frac_h2osfc = spval
    allocate(cps%micro_sigma(ibeg:iend))
    cps%micro_sigma = nan_r8
    allocate(cps%h2osfc_thresh(ibeg:iend))
    cps%h2osfc_thresh = nan_r8
    allocate(cps%n_melt(ibeg:iend))
    cps%n_melt = nan_r8
  end subroutine init_column_pstate_type
  !
  ! Initialize column energy state variables
  !
  subroutine init_column_estate_type(ibeg,iend,ces)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (column_estate_type), intent(inout) :: ces

    allocate(ces%t_grnd(ibeg:iend))
    ces%t_grnd = nan_r8
    allocate(ces%t_grnd_u(ibeg:iend))
    ces%t_grnd_u = nan_r8
    allocate(ces%t_grnd_r(ibeg:iend))
    ces%t_grnd_r = nan_r8
    allocate(ces%dt_grnd(ibeg:iend))
    ces%dt_grnd = nan_r8
    allocate(ces%t_soisno(ibeg:iend,-nlevsno+1:nlevgrnd))
    ces%t_soisno = spval
    allocate(ces%t_soi_10cm(ibeg:iend))
    ces%t_soi_10cm = spval
    allocate(ces%tsoi17(ibeg:iend))
    ces%tsoi17 = spval
    allocate(ces%t_lake(ibeg:iend,1:nlevlak))
    ces%t_lake = nan_r8
    allocate(ces%tssbef(ibeg:iend,-nlevsno+1:nlevgrnd))
    ces%tssbef = nan_r8
    allocate(ces%thv(ibeg:iend))
    ces%thv = nan_r8
    allocate(ces%hc_soi(ibeg:iend))
    ces%hc_soi = nan_r8
    allocate(ces%hc_soisno(ibeg:iend))
    ces%hc_soisno = nan_r8
    allocate(ces%forc_t(ibeg:iend))
    ces%forc_t = nan_r8
    allocate(ces%forc_th(ibeg:iend))
    ces%forc_th = nan_r8

    allocate(ces%t_h2osfc(ibeg:iend))
    ces%t_h2osfc = spval
    allocate(ces%t_h2osfc_bef(ibeg:iend))
    ces%t_h2osfc_bef = nan_r8
  end subroutine init_column_estate_type
  !
  ! Initialize column water state variables
  !
  subroutine init_column_wstate_type(ibeg,iend,cws)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (column_wstate_type), intent(inout) :: cws !column water state

    allocate(cws%h2osno(ibeg:iend))
    cws%h2osno = nan_r8
    allocate(cws%errh2osno(ibeg:iend))
    cws%errh2osno = nan_r8
    allocate(cws%snow_sources(ibeg:iend))
    cws%snow_sources = nan_r8
    allocate(cws%snow_sinks(ibeg:iend))
    cws%snow_sinks = nan_r8
    allocate(cws%h2osoi_liq(ibeg:iend,-nlevsno+1:nlevgrnd))
    cws%h2osoi_liq = spval
    allocate(cws%h2osoi_ice(ibeg:iend,-nlevsno+1:nlevgrnd))
    cws%h2osoi_ice = spval
    allocate(cws%h2osoi_liqice_10cm(ibeg:iend))
    cws%h2osoi_liqice_10cm = spval
    allocate(cws%h2osoi_vol(ibeg:iend,1:nlevgrnd))
    cws%h2osoi_vol = spval
    allocate(cws%h2osno_old(ibeg:iend))
    cws%h2osno_old = nan_r8
    allocate(cws%qg(ibeg:iend))
    cws%qg = nan_r8
    allocate(cws%dqgdT(ibeg:iend))
    cws%dqgdT = nan_r8
    allocate(cws%snowice(ibeg:iend))
    cws%snowice = nan_r8
    allocate(cws%snowliq(ibeg:iend))
    cws%snowliq = nan_r8
    allocate(cws%soilalpha(ibeg:iend))
    cws%soilalpha = nan_r8
    allocate(cws%soilbeta(ibeg:iend))
    cws%soilbeta = nan_r8
    allocate(cws%soilresis(ibeg:iend))
    cws%soilresis = -1.0_rk8
    allocate(cws%soilalpha_u(ibeg:iend))
    cws%soilalpha_u = nan_r8
    allocate(cws%zwt(ibeg:iend))
    cws%zwt = nan_r8
    allocate(cws%fcov(ibeg:iend))
    cws%fcov = nan_r8
    allocate(cws%fsat(ibeg:iend))
    cws%fsat = nan_r8
    !New variable for methane code
#ifdef LCH4
    allocate(cws%finundated(ibeg:iend))
    cws%finundated = nan_r8
#endif
    allocate(cws%wa(ibeg:iend))
    cws%wa = spval
    allocate(cws%qcharge(ibeg:iend))
    cws%qcharge = nan_r8
    allocate(cws%smp_l(ibeg:iend,1:nlevgrnd))
    cws%smp_l = spval
    allocate(cws%hk_l(ibeg:iend,1:nlevgrnd))
    cws%hk_l = spval
    ! New variables for "S" lakes
    ! Initialize to spval for detection of whether
    ! it has not been initialized by file input
    allocate(cws%lake_icefrac(ibeg:iend,1:nlevlak))
    cws%lake_icefrac = spval
    ! and so c->g averaging will be done properly
    allocate(cws%lake_icethick(ibeg:iend))
    cws%lake_icethick = nan_r8
    ! End new variables for S lakes
    allocate(cws%forc_q(ibeg:iend))
    cws%forc_q = nan_r8
#if (defined VICHYDRO)
    allocate(cws%moist(ibeg:iend,1:nlayert))
    cws%moist = spval
    allocate(cws%ice(ibeg:iend,1:nlayert))
    cws%ice = spval
    allocate(cws%moist_vol(ibeg:iend,1:nlayert))
    cws%moist_vol = spval
    allocate(cws%max_infil(ibeg:iend))
    cws%max_infil = spval
    allocate(cws%i_0(ibeg:iend))
    cws%i_0 = spval
#endif

    allocate(cws%h2osfc(ibeg:iend))
    cws%h2osfc = spval
    allocate(cws%qg_snow(ibeg:iend))
    cws%qg_snow = nan_r8
    allocate(cws%qg_soil(ibeg:iend))
    cws%qg_soil = nan_r8
    allocate(cws%qg_h2osfc(ibeg:iend))
    cws%qg_h2osfc = nan_r8
    allocate(cws%frost_table(ibeg:iend))
    cws%frost_table = spval
    allocate(cws%zwt_perched(ibeg:iend))
    cws%zwt_perched = spval
    allocate(cws%int_snow(ibeg:iend))
    cws%int_snow = spval
    allocate(cws%swe_old(ibeg:iend,-nlevsno+1:0))
    cws%swe_old = nan_r8
  end subroutine init_column_wstate_type
  !
  ! Initialize column carbon state variables
  !
  subroutine init_column_cstate_type(ibeg,iend,ccs)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (column_cstate_type), intent(inout) :: ccs

    allocate(ccs%soilc(ibeg:iend))
    ccs%soilc = nan_r8
    allocate(ccs%cwdc(ibeg:iend))
    ccs%cwdc = nan_r8
    allocate(ccs%col_ctrunc(ibeg:iend))
    ccs%col_ctrunc = nan_r8
    allocate(ccs%decomp_cpools_vr(ibeg:iend, 1:nlevdecomp_full,1:ndecomp_pools))
    ccs%decomp_cpools_vr = nan_r8
    allocate(ccs%decomp_cpools(ibeg:iend,1:ndecomp_pools))
    ccs%decomp_cpools = nan_r8
    allocate(ccs%decomp_cpools_1m(ibeg:iend,1:ndecomp_pools))
    ccs%decomp_cpools_1m = nan_r8
    allocate(ccs%col_ctrunc_vr(ibeg:iend,1:nlevdecomp_full))
    ccs%col_ctrunc_vr = nan_r8
    allocate(ccs%seedc(ibeg:iend))
    ccs%seedc = nan_r8
    allocate(ccs%prod10c(ibeg:iend))
    ccs%prod10c = nan_r8
    allocate(ccs%prod100c(ibeg:iend))
    ccs%prod100c = nan_r8
    allocate(ccs%totprodc(ibeg:iend))
    ccs%totprodc = nan_r8
    allocate(ccs%totlitc(ibeg:iend))
    ccs%totlitc = nan_r8
    allocate(ccs%totsomc(ibeg:iend))
    ccs%totsomc = nan_r8
    allocate(ccs%totlitc_1m(ibeg:iend))
    ccs%totlitc_1m = nan_r8
    allocate(ccs%totsomc_1m(ibeg:iend))
    ccs%totsomc_1m = nan_r8
    allocate(ccs%totecosysc(ibeg:iend))
    ccs%totecosysc = nan_r8
    allocate(ccs%totcolc(ibeg:iend))
    ccs%totcolc = nan_r8

    !F. Li and S. Levis
    allocate(ccs%rootc_col(ibeg:iend))
    ccs%rootc_col = nan_r8
    allocate(ccs%totvegc_col(ibeg:iend))
    ccs%totvegc_col = nan_r8
    allocate(ccs%leafc_col(ibeg:iend))
    ccs%leafc_col = nan_r8
    allocate(ccs%fuelc(ibeg:iend))
    ccs%fuelc = spval
    allocate(ccs%fuelc_crop(ibeg:iend))
    ccs%fuelc_crop = nan_r8
  end subroutine init_column_cstate_type
  !
  ! Initialize column nitrogen state variables
  !
  subroutine init_column_nstate_type(ibeg,iend,cns)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (column_nstate_type), intent(inout) :: cns

    allocate(cns%decomp_npools(ibeg:iend,1:ndecomp_pools))
    cns%decomp_npools = nan_r8
    allocate(cns%decomp_npools_1m(ibeg:iend,1:ndecomp_pools))
    cns%decomp_npools_1m = nan_r8
    allocate(cns%decomp_npools_vr(ibeg:iend, 1:nlevdecomp_full,1:ndecomp_pools))
    cns%decomp_npools_vr = nan_r8
    allocate(cns%sminn_vr(ibeg:iend,1:nlevdecomp_full))
    cns%sminn_vr = nan_r8
    allocate(cns%col_ntrunc_vr(ibeg:iend,1:nlevdecomp_full))
    cns%col_ntrunc_vr = nan_r8
#ifdef NITRIF_DENITRIF
    allocate(cns%smin_no3_vr(ibeg:iend,1:nlevdecomp_full))
    cns%smin_no3_vr = nan_r8
    allocate(cns%smin_nh4_vr(ibeg:iend,1:nlevdecomp_full))
    cns%smin_nh4_vr = nan_r8
    allocate(cns%smin_no3(ibeg:iend))
    cns%smin_no3 = nan_r8
    allocate(cns%smin_nh4(ibeg:iend))
    cns%smin_nh4 = nan_r8
#endif
    allocate(cns%cwdn(ibeg:iend))
    cns%cwdn = nan_r8
    allocate(cns%sminn(ibeg:iend))
    cns%sminn = nan_r8
    allocate(cns%col_ntrunc(ibeg:iend))
    cns%col_ntrunc = nan_r8
    allocate(cns%seedn(ibeg:iend))
    cns%seedn = nan_r8
    allocate(cns%prod10n(ibeg:iend))
    cns%prod10n = nan_r8
    allocate(cns%prod100n(ibeg:iend))
    cns%prod100n = nan_r8
    allocate(cns%totprodn(ibeg:iend))
    cns%totprodn = nan_r8
    allocate(cns%totlitn(ibeg:iend))
    cns%totlitn = nan_r8
    allocate(cns%totsomn(ibeg:iend))
    cns%totsomn = nan_r8
    allocate(cns%totlitn_1m(ibeg:iend))
    cns%totlitn_1m = nan_r8
    allocate(cns%totsomn_1m(ibeg:iend))
    cns%totsomn_1m = nan_r8
    allocate(cns%totecosysn(ibeg:iend))
    cns%totecosysn = nan_r8
    allocate(cns%totcoln(ibeg:iend))
    cns%totcoln = nan_r8
  end subroutine init_column_nstate_type
  !
  ! Initialize column energy flux variables
  !
  subroutine init_column_eflux_type(ibeg,iend,cef)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (column_eflux_type), intent(inout) :: cef

    allocate(cef%eflx_snomelt(ibeg:iend))
    cef%eflx_snomelt = spval
    allocate(cef%eflx_snomelt_u(ibeg:iend))
    cef%eflx_snomelt_u = spval
    allocate(cef%eflx_snomelt_r(ibeg:iend))
    cef%eflx_snomelt_r = spval
    allocate(cef%eflx_impsoil(ibeg:iend))
    cef%eflx_impsoil = nan_r8
    allocate(cef%eflx_fgr12(ibeg:iend))
    cef%eflx_fgr12 = nan_r8
    allocate(cef%eflx_fgr(ibeg:iend, 1:nlevgrnd))
    cef%eflx_fgr = nan_r8
    allocate(cef%eflx_building_heat(ibeg:iend))
    cef%eflx_building_heat = nan_r8
    allocate(cef%eflx_urban_ac(ibeg:iend))
    cef%eflx_urban_ac = nan_r8
    allocate(cef%eflx_urban_heat(ibeg:iend))
    cef%eflx_urban_heat = nan_r8
    allocate(cef%eflx_bot(ibeg:iend))
    cef%eflx_bot = nan_r8
  end subroutine init_column_eflux_type
  !
  ! Initialize column water flux variables
  !
  subroutine init_column_wflux_type(ibeg,iend,cwf)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (column_wflux_type), intent(inout) :: cwf

    allocate(cwf%qflx_infl(ibeg:iend))
    cwf%qflx_infl = nan_r8
    allocate(cwf%qflx_surf(ibeg:iend))
    cwf%qflx_surf = nan_r8
    allocate(cwf%qflx_drain(ibeg:iend))
    cwf%qflx_drain = nan_r8
    allocate(cwf%qflx_top_soil(ibeg:iend))
    cwf%qflx_top_soil = spval
    allocate(cwf%qflx_sl_top_soil(ibeg:iend))
    cwf%qflx_sl_top_soil = nan_r8
    allocate(cwf%qflx_snomelt(ibeg:iend))
    cwf%qflx_snomelt = nan_r8
    allocate(cwf%qflx_qrgwl(ibeg:iend))
    cwf%qflx_qrgwl = nan_r8
    allocate(cwf%qflx_runoff(ibeg:iend))
    cwf%qflx_runoff = nan_r8
    allocate(cwf%qflx_runoff_u(ibeg:iend))
    cwf%qflx_runoff_u = nan_r8
    allocate(cwf%qflx_runoff_r(ibeg:iend))
    cwf%qflx_runoff_r = nan_r8
    allocate(cwf%qmelt(ibeg:iend))
    cwf%qmelt = nan_r8
    allocate(cwf%h2ocan_loss(ibeg:iend))
    cwf%h2ocan_loss = nan_r8
    allocate(cwf%qflx_rsub_sat(ibeg:iend))
    cwf%qflx_rsub_sat = spval
    allocate(cwf%flx_bc_dep_dry(ibeg:iend))
    cwf%flx_bc_dep_dry = nan_r8
    allocate(cwf%flx_bc_dep_wet(ibeg:iend))
    cwf%flx_bc_dep_wet = nan_r8
    allocate(cwf%flx_bc_dep_pho(ibeg:iend))
    cwf%flx_bc_dep_pho = nan_r8
    allocate(cwf%flx_bc_dep_phi(ibeg:iend))
    cwf%flx_bc_dep_phi = nan_r8
    allocate(cwf%flx_bc_dep(ibeg:iend))
    cwf%flx_bc_dep = nan_r8
    allocate(cwf%flx_oc_dep_dry(ibeg:iend))
    cwf%flx_oc_dep_dry = nan_r8
    allocate(cwf%flx_oc_dep_wet(ibeg:iend))
    cwf%flx_oc_dep_wet = nan_r8
    allocate(cwf%flx_oc_dep_pho(ibeg:iend))
    cwf%flx_oc_dep_pho = nan_r8
    allocate(cwf%flx_oc_dep_phi(ibeg:iend))
    cwf%flx_oc_dep_phi = nan_r8
    allocate(cwf%flx_oc_dep(ibeg:iend))
    cwf%flx_oc_dep = nan_r8

    allocate(cwf%flx_dst_dep_dry1(ibeg:iend))
    cwf%flx_dst_dep_dry1 = nan_r8
    allocate(cwf%flx_dst_dep_wet1(ibeg:iend))
    cwf%flx_dst_dep_wet1 = nan_r8
    allocate(cwf%flx_dst_dep_dry2(ibeg:iend))
    cwf%flx_dst_dep_dry2 = nan_r8
    allocate(cwf%flx_dst_dep_wet2(ibeg:iend))
    cwf%flx_dst_dep_wet2 = nan_r8
    allocate(cwf%flx_dst_dep_dry3(ibeg:iend))
    cwf%flx_dst_dep_dry3 = nan_r8
    allocate(cwf%flx_dst_dep_wet3(ibeg:iend))
    cwf%flx_dst_dep_wet3 = nan_r8
    allocate(cwf%flx_dst_dep_dry4(ibeg:iend))
    cwf%flx_dst_dep_dry4 = nan_r8
    allocate(cwf%flx_dst_dep_wet4(ibeg:iend))
    cwf%flx_dst_dep_wet4 = nan_r8
    allocate(cwf%flx_dst_dep(ibeg:iend))
    cwf%flx_dst_dep = nan_r8
    allocate(cwf%qflx_snofrz_lyr(ibeg:iend,-nlevsno+1:0))
    cwf%qflx_snofrz_lyr = spval
    allocate(cwf%qflx_snofrz_col(ibeg:iend))
    cwf%qflx_snofrz_col = nan_r8
    allocate(cwf%qflx_irrig(ibeg:iend))
    cwf%qflx_irrig = spval
    allocate(cwf%qflx_floodc(ibeg:iend))
    cwf%qflx_floodc = spval

    allocate(cwf%qflx_h2osfc_to_ice(ibeg:iend))
    cwf%qflx_h2osfc_to_ice = spval
    allocate(cwf%qflx_h2osfc_surf(ibeg:iend))
    cwf%qflx_h2osfc_surf = spval
    allocate(cwf%qflx_snow_h2osfc(ibeg:iend))
    cwf%qflx_snow_h2osfc = nan_r8
    allocate(cwf%qflx_drain_perched(ibeg:iend))
    cwf%qflx_drain_perched = spval
    allocate(cwf%qflx_floodc(ibeg:iend))
    cwf%qflx_floodc = spval
    allocate(cwf%qflx_snow_melt(ibeg:iend))
    cwf%qflx_snow_melt = spval
  end subroutine init_column_wflux_type
  !
  ! Initialize column carbon flux variables
  !
  subroutine init_column_cflux_type(ibeg,iend,ccf)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (column_cflux_type), intent(inout) :: ccf

    allocate(ccf%hrv_deadstemc_to_prod10c(ibeg:iend))
    ccf%hrv_deadstemc_to_prod10c = nan_r8
    allocate(ccf%hrv_deadstemc_to_prod100c(ibeg:iend))
    ccf%hrv_deadstemc_to_prod100c = nan_r8
    allocate(ccf%m_decomp_cpools_to_fire_vr(ibeg:iend, 1:nlevdecomp_full, &
          1:ndecomp_pools))
    ccf%m_decomp_cpools_to_fire_vr = nan_r8
    allocate(ccf%m_decomp_cpools_to_fire(ibeg:iend,1:ndecomp_pools))
    ccf%m_decomp_cpools_to_fire = nan_r8
    allocate(ccf%decomp_cascade_hr_vr(ibeg:iend, 1:nlevdecomp_full, &
          1:ndecomp_cascade_transitions))
    ccf%decomp_cascade_hr_vr = nan_r8
    allocate(ccf%decomp_cascade_hr(ibeg:iend, 1:ndecomp_cascade_transitions))
    ccf%decomp_cascade_hr = nan_r8
    allocate(ccf%decomp_cascade_ctransfer_vr(ibeg:iend, 1:nlevdecomp_full, &
          1:ndecomp_cascade_transitions))
    ccf%decomp_cascade_ctransfer_vr = nan_r8
    allocate(ccf%decomp_cascade_ctransfer(ibeg:iend, &
          1:ndecomp_cascade_transitions))
    ccf%decomp_cascade_ctransfer = nan_r8
    allocate(ccf%decomp_cpools_sourcesink(ibeg:iend, 1:nlevdecomp_full, &
          1:ndecomp_pools))
    ccf%decomp_cpools_sourcesink = nan_r8
    allocate(ccf%decomp_k(ibeg:iend,1:nlevdecomp_full, &
          1:ndecomp_cascade_transitions))
    ccf%decomp_k = spval
    ! Initialize these four below to spval to allow history to not average
    ! over inactive points.
    allocate(ccf%t_scalar(ibeg:iend,1:nlevdecomp_full))
    ccf%t_scalar = spval
    allocate(ccf%w_scalar(ibeg:iend,1:nlevdecomp_full))
    ccf%w_scalar = spval
    allocate(ccf%hr_vr(ibeg:iend,1:nlevdecomp_full))
    ccf%hr_vr = spval
    allocate(ccf%o_scalar(ibeg:iend,1:nlevdecomp_full))
    ccf%o_scalar = spval

    allocate(ccf%som_c_leached(ibeg:iend))
    ccf%som_c_leached = nan_r8
    allocate(ccf%decomp_cpools_leached(ibeg:iend,1:ndecomp_pools))
    ccf%decomp_cpools_leached = nan_r8
    allocate(ccf%decomp_cpools_transport_tendency(ibeg:iend, &
          1:nlevdecomp_full,1:ndecomp_pools))
    ccf%decomp_cpools_transport_tendency = nan_r8

    allocate(ccf%phenology_c_to_litr_met_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%phenology_c_to_litr_met_c = nan_r8
    allocate(ccf%phenology_c_to_litr_cel_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%phenology_c_to_litr_cel_c = nan_r8
    allocate(ccf%phenology_c_to_litr_lig_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%phenology_c_to_litr_lig_c = nan_r8
    allocate(ccf%gap_mortality_c_to_litr_met_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%gap_mortality_c_to_litr_met_c = nan_r8
    allocate(ccf%gap_mortality_c_to_litr_cel_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%gap_mortality_c_to_litr_cel_c = nan_r8
    allocate(ccf%gap_mortality_c_to_litr_lig_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%gap_mortality_c_to_litr_lig_c = nan_r8
    allocate(ccf%gap_mortality_c_to_cwdc(ibeg:iend, 1:nlevdecomp_full))
    ccf%gap_mortality_c_to_cwdc = nan_r8
    allocate(ccf%fire_mortality_c_to_cwdc(ibeg:iend, 1:nlevdecomp_full))
    ccf%fire_mortality_c_to_cwdc = nan_r8
    allocate(ccf%m_c_to_litr_met_fire(ibeg:iend,1:nlevdecomp_full))
    ccf%m_c_to_litr_met_fire = nan_r8
    allocate(ccf%m_c_to_litr_cel_fire(ibeg:iend,1:nlevdecomp_full))
    ccf%m_c_to_litr_cel_fire = nan_r8
    allocate(ccf%m_c_to_litr_lig_fire(ibeg:iend,1:nlevdecomp_full))
    ccf%m_c_to_litr_lig_fire = nan_r8
    allocate(ccf%harvest_c_to_litr_met_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%harvest_c_to_litr_met_c = nan_r8
    allocate(ccf%harvest_c_to_litr_cel_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%harvest_c_to_litr_cel_c = nan_r8
    allocate(ccf%harvest_c_to_litr_lig_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%harvest_c_to_litr_lig_c = nan_r8
    allocate(ccf%harvest_c_to_cwdc(ibeg:iend, 1:nlevdecomp_full))
    ccf%harvest_c_to_cwdc = nan_r8

#ifdef NITRIF_DENITRIF
    allocate(ccf%phr_vr(ibeg:iend,1:nlevdecomp_full))
    ccf%phr_vr = nan_r8
#endif

#ifdef CN
    !F. Li and S. Levis
    allocate(ccf%somc_fire(ibeg:iend))
    ccf%somc_fire = nan_r8
    allocate(ccf%lf_conv_cflux(ibeg:iend))
    ccf%lf_conv_cflux = nan_r8
    allocate(ccf%dwt_seedc_to_leaf(ibeg:iend))
    ccf%dwt_seedc_to_leaf = nan_r8
    allocate(ccf%dwt_seedc_to_deadstem(ibeg:iend))
    ccf%dwt_seedc_to_deadstem = nan_r8
    allocate(ccf%dwt_conv_cflux(ibeg:iend))
    ccf%dwt_conv_cflux = nan_r8
    allocate(ccf%dwt_prod10c_gain(ibeg:iend))
    ccf%dwt_prod10c_gain = nan_r8
    allocate(ccf%dwt_prod100c_gain(ibeg:iend))
    ccf%dwt_prod100c_gain = nan_r8
    allocate(ccf%dwt_frootc_to_litr_met_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%dwt_frootc_to_litr_met_c = nan_r8
    allocate(ccf%dwt_frootc_to_litr_cel_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%dwt_frootc_to_litr_cel_c = nan_r8
    allocate(ccf%dwt_frootc_to_litr_lig_c(ibeg:iend, 1:nlevdecomp_full))
    ccf%dwt_frootc_to_litr_lig_c = nan_r8
    allocate(ccf%dwt_livecrootc_to_cwdc(ibeg:iend, 1:nlevdecomp_full))
    ccf%dwt_livecrootc_to_cwdc = nan_r8
    allocate(ccf%dwt_deadcrootc_to_cwdc(ibeg:iend, 1:nlevdecomp_full))
    ccf%dwt_deadcrootc_to_cwdc = nan_r8
    allocate(ccf%dwt_closs(ibeg:iend))
    ccf%dwt_closs = nan_r8
    allocate(ccf%landuseflux(ibeg:iend))
    ccf%landuseflux = nan_r8
    allocate(ccf%landuptake(ibeg:iend))
    ccf%landuptake = nan_r8
    allocate(ccf%prod10c_loss(ibeg:iend))
    ccf%prod10c_loss = nan_r8
    allocate(ccf%prod100c_loss(ibeg:iend))
    ccf%prod100c_loss = nan_r8
    allocate(ccf%product_closs(ibeg:iend))
    ccf%product_closs = nan_r8
#endif
    allocate(ccf%lithr(ibeg:iend))
    ccf%lithr = nan_r8
    allocate(ccf%somhr(ibeg:iend))
    ccf%somhr = nan_r8
    allocate(ccf%hr(ibeg:iend))
    ccf%hr = nan_r8
    allocate(ccf%sr(ibeg:iend))
    ccf%sr = nan_r8
    allocate(ccf%er(ibeg:iend))
    ccf%er = nan_r8
    allocate(ccf%litfire(ibeg:iend))
    ccf%litfire = nan_r8
    allocate(ccf%somfire(ibeg:iend))
    ccf%somfire = nan_r8
    allocate(ccf%totfire(ibeg:iend))
    ccf%totfire = nan_r8
    allocate(ccf%nep(ibeg:iend))
    ccf%nep = nan_r8
    allocate(ccf%nbp(ibeg:iend))
    ccf%nbp = nan_r8
    allocate(ccf%nee(ibeg:iend))
    ccf%nee = nan_r8
    allocate(ccf%col_cinputs(ibeg:iend))
    ccf%col_cinputs = nan_r8
    allocate(ccf%col_coutputs(ibeg:iend))
    ccf%col_coutputs = nan_r8
    allocate(ccf%col_fire_closs(ibeg:iend))
    ccf%col_fire_closs = nan_r8

#if (defined CN)
    allocate(ccf%cwdc_hr(ibeg:iend))
    ccf%cwdc_hr = nan_r8
    allocate(ccf%cwdc_loss(ibeg:iend))
    ccf%cwdc_loss = nan_r8
    allocate(ccf%litterc_loss(ibeg:iend))
    ccf%litterc_loss = nan_r8
#endif
  end subroutine init_column_cflux_type
#ifdef LCH4
  !
  ! Initialize column methane flux variables
  !
  subroutine init_column_ch4_type(ibeg,iend,cch4)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (column_ch4_type), intent(inout) :: cch4

    allocate(cch4%ch4_prod_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%ch4_prod_depth_sat = nan_r8
    allocate(cch4%ch4_prod_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%ch4_prod_depth_unsat = nan_r8
    allocate(cch4%ch4_prod_depth_lake(ibeg:iend,1:nlevgrnd))
    cch4%ch4_prod_depth_lake = nan_r8
    allocate(cch4%ch4_oxid_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%ch4_oxid_depth_sat = nan_r8
    allocate(cch4%ch4_oxid_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%ch4_oxid_depth_unsat = nan_r8
    allocate(cch4%ch4_oxid_depth_lake(ibeg:iend,1:nlevgrnd))
    cch4%ch4_oxid_depth_lake = nan_r8
    allocate(cch4%o2_oxid_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%o2_oxid_depth_sat = nan_r8
    allocate(cch4%o2_oxid_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%o2_oxid_depth_unsat = nan_r8
    allocate(cch4%o2_decomp_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%o2_decomp_depth_sat = nan_r8
    ! To detect first time-step for denitrification code
    allocate(cch4%o2_decomp_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%o2_decomp_depth_unsat = spval
    allocate(cch4%o2_aere_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%o2_aere_depth_sat = nan_r8
    allocate(cch4%o2_aere_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%o2_aere_depth_unsat = nan_r8
    allocate(cch4%co2_decomp_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%co2_decomp_depth_sat = nan_r8
    allocate(cch4%co2_decomp_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%co2_decomp_depth_unsat = nan_r8
    allocate(cch4%co2_oxid_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%co2_oxid_depth_sat = nan_r8
    allocate(cch4%co2_oxid_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%co2_oxid_depth_unsat = nan_r8
    allocate(cch4%ch4_aere_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%ch4_aere_depth_sat = nan_r8
    allocate(cch4%ch4_aere_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%ch4_aere_depth_unsat = nan_r8
    allocate(cch4%ch4_tran_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%ch4_tran_depth_sat = nan_r8
    allocate(cch4%ch4_tran_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%ch4_tran_depth_unsat = nan_r8
    allocate(cch4%co2_aere_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%co2_aere_depth_sat = nan_r8
    allocate(cch4%co2_aere_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%co2_aere_depth_unsat = nan_r8
    allocate(cch4%ch4_surf_aere_sat(ibeg:iend))
    cch4%ch4_surf_aere_sat = nan_r8
    allocate(cch4%ch4_surf_aere_unsat(ibeg:iend))
    cch4%ch4_surf_aere_unsat = nan_r8
    allocate(cch4%ch4_ebul_depth_sat(ibeg:iend,1:nlevgrnd))
    cch4%ch4_ebul_depth_sat = nan_r8
    allocate(cch4%ch4_ebul_depth_unsat(ibeg:iend,1:nlevgrnd))
    cch4%ch4_ebul_depth_unsat = nan_r8
    allocate(cch4%ch4_ebul_total_sat(ibeg:iend))
    cch4%ch4_ebul_total_sat = nan_r8
    allocate(cch4%ch4_ebul_total_unsat(ibeg:iend))
    cch4%ch4_ebul_total_unsat = nan_r8
    allocate(cch4%ch4_surf_ebul_sat(ibeg:iend))
    cch4%ch4_surf_ebul_sat = nan_r8
    allocate(cch4%ch4_surf_ebul_unsat(ibeg:iend))
    cch4%ch4_surf_ebul_unsat = nan_r8
    allocate(cch4%ch4_surf_ebul_lake(ibeg:iend))
    cch4%ch4_surf_ebul_lake = nan_r8
    allocate(cch4%conc_ch4_sat(ibeg:iend,1:nlevgrnd))
    cch4%conc_ch4_sat = spval
    allocate(cch4%conc_ch4_unsat(ibeg:iend,1:nlevgrnd))
    cch4%conc_ch4_unsat = spval

    ! Just a diagnostic, so nan is fine
    allocate(cch4%conc_ch4_lake(ibeg:iend,1:nlevgrnd))
    cch4%conc_ch4_lake = nan_r8
    allocate(cch4%ch4_surf_diff_sat(ibeg:iend))
    cch4%ch4_surf_diff_sat = nan_r8
    allocate(cch4%ch4_surf_diff_unsat(ibeg:iend))
    cch4%ch4_surf_diff_unsat = nan_r8
    allocate(cch4%ch4_surf_diff_lake(ibeg:iend))
    cch4%ch4_surf_diff_lake = nan_r8
    allocate(cch4%conc_o2_sat(ibeg:iend,1:nlevgrnd))
    cch4%conc_o2_sat = spval

    ! To detect file input and detect first time-step for denitrification code
    allocate(cch4%conc_o2_unsat(ibeg:iend,1:nlevgrnd))
    cch4%conc_o2_unsat = spval
    allocate(cch4%conc_o2_lake(ibeg:iend,1:nlevgrnd))
    cch4%conc_o2_lake = nan_r8
    allocate(cch4%ch4_dfsat_flux(ibeg:iend))
    cch4%ch4_dfsat_flux = nan_r8
    allocate(cch4%zwt_ch4_unsat(ibeg:iend))
    cch4%zwt_ch4_unsat = nan_r8
    allocate(cch4%fsat_bef(ibeg:iend))
    cch4%fsat_bef = spval
    allocate(cch4%lake_soilc(ibeg:iend,1:nlevgrnd))
    cch4%lake_soilc = spval
    allocate(cch4%lake_raw(ibeg:iend))
    cch4%lake_raw = nan_r8
    allocate(cch4%totcolch4(ibeg:iend))
    cch4%totcolch4 = spval

    allocate(cch4%fphr(ibeg:iend,1:nlevgrnd))
    allocate(cch4%annsum_counter(ibeg:iend))
    cch4%annsum_counter = spval
    allocate(cch4%tempavg_somhr(ibeg:iend))
    cch4%tempavg_somhr = nan_r8
    allocate(cch4%annavg_somhr(ibeg:iend))
    cch4%annavg_somhr = spval
    allocate(cch4%tempavg_finrw(ibeg:iend))
    cch4%tempavg_finrw = nan_r8
    allocate(cch4%annavg_finrw(ibeg:iend))
    cch4%annavg_finrw = spval
    allocate(cch4%sif(ibeg:iend))
    cch4%sif = nan_r8
    allocate(cch4%o2stress_unsat(ibeg:iend,1:nlevgrnd))
    cch4%o2stress_unsat = spval
    allocate(cch4%o2stress_sat(ibeg:iend,1:nlevgrnd))
    cch4%o2stress_sat = spval
    allocate(cch4%ch4stress_unsat(ibeg:iend,1:nlevgrnd))
    cch4%ch4stress_unsat = nan_r8
    allocate(cch4%ch4stress_sat(ibeg:iend,1:nlevgrnd))
    cch4%ch4stress_sat = nan_r8
    allocate(cch4%qflx_surf_lag(ibeg:iend))
    cch4%qflx_surf_lag = spval
    allocate(cch4%finundated_lag(ibeg:iend))
    cch4%finundated_lag = spval
    allocate(cch4%layer_sat_lag(ibeg:iend,1:nlevgrnd))
    cch4%layer_sat_lag = spval
  end subroutine init_column_ch4_type
#endif
  !
  ! Initialize column nitrogen flux variables
  !
  subroutine init_column_nflux_type(ibeg,iend,cnf)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (column_nflux_type), intent(inout) :: cnf

    allocate(cnf%ndep_to_sminn(ibeg:iend))
    cnf%ndep_to_sminn = nan_r8
    allocate(cnf%nfix_to_sminn(ibeg:iend))
    cnf%nfix_to_sminn = nan_r8
    allocate(cnf%fert_to_sminn(ibeg:iend))
    cnf%fert_to_sminn = nan_r8
    allocate(cnf%soyfixn_to_sminn(ibeg:iend))
    cnf%soyfixn_to_sminn = nan_r8
    allocate(cnf%hrv_deadstemn_to_prod10n(ibeg:iend))
    cnf%hrv_deadstemn_to_prod10n = nan_r8
    allocate(cnf%hrv_deadstemn_to_prod100n(ibeg:iend))
    cnf%hrv_deadstemn_to_prod100n = nan_r8

    allocate(cnf%m_n_to_litr_met_fire(ibeg:iend,1:nlevdecomp_full))
    cnf%m_n_to_litr_met_fire = nan_r8
    allocate(cnf%m_n_to_litr_cel_fire(ibeg:iend,1:nlevdecomp_full))
    cnf%m_n_to_litr_cel_fire = nan_r8
    allocate(cnf%m_n_to_litr_lig_fire(ibeg:iend,1:nlevdecomp_full))
    cnf%m_n_to_litr_lig_fire = nan_r8
    allocate(cnf%sminn_to_plant(ibeg:iend))
    cnf%sminn_to_plant = nan_r8
    allocate(cnf%potential_immob(ibeg:iend))
    cnf%potential_immob = nan_r8
    allocate(cnf%actual_immob(ibeg:iend))
    cnf%actual_immob = nan_r8
    allocate(cnf%gross_nmin(ibeg:iend))
    cnf%gross_nmin = nan_r8
    allocate(cnf%net_nmin(ibeg:iend))
    cnf%net_nmin = nan_r8
    allocate(cnf%denit(ibeg:iend))
    cnf%denit = nan_r8
    allocate(cnf%supplement_to_sminn(ibeg:iend))
    cnf%supplement_to_sminn = nan_r8

    allocate(cnf%m_decomp_npools_to_fire_vr(ibeg:iend, 1:nlevdecomp_full, &
          1:ndecomp_pools))
    cnf%m_decomp_npools_to_fire_vr = nan_r8
    allocate(cnf%m_decomp_npools_to_fire(ibeg:iend,1:ndecomp_pools))
    cnf%m_decomp_npools_to_fire = nan_r8
    allocate(cnf%decomp_cascade_ntransfer_vr(ibeg:iend, 1:nlevdecomp_full, &
          1:ndecomp_cascade_transitions))
    cnf%decomp_cascade_ntransfer_vr = nan_r8
    allocate(cnf%decomp_cascade_ntransfer(ibeg:iend, &
          1:ndecomp_cascade_transitions))
    cnf%decomp_cascade_ntransfer = nan_r8
    allocate(cnf%decomp_cascade_sminn_flux_vr(ibeg:iend, 1:nlevdecomp_full, &
          1:ndecomp_cascade_transitions))
    cnf%decomp_cascade_sminn_flux_vr = nan_r8
    allocate(cnf%decomp_cascade_sminn_flux(ibeg:iend, &
          1:ndecomp_cascade_transitions))
    cnf%decomp_cascade_sminn_flux = nan_r8
    allocate(cnf%decomp_npools_sourcesink(ibeg:iend, 1:nlevdecomp_full, &
          1:ndecomp_pools))
    cnf%decomp_npools_sourcesink = nan_r8

    allocate(cnf%phenology_n_to_litr_met_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%phenology_n_to_litr_met_n = nan_r8
    allocate(cnf%phenology_n_to_litr_cel_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%phenology_n_to_litr_cel_n = nan_r8
    allocate(cnf%phenology_n_to_litr_lig_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%phenology_n_to_litr_lig_n = nan_r8
    allocate(cnf%gap_mortality_n_to_litr_met_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%gap_mortality_n_to_litr_met_n = nan_r8
    allocate(cnf%gap_mortality_n_to_litr_cel_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%gap_mortality_n_to_litr_cel_n = nan_r8
    allocate(cnf%gap_mortality_n_to_litr_lig_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%gap_mortality_n_to_litr_lig_n = nan_r8
    allocate(cnf%gap_mortality_n_to_cwdn(ibeg:iend, 1:nlevdecomp_full))
    cnf%gap_mortality_n_to_cwdn = nan_r8
    allocate(cnf%fire_mortality_n_to_cwdn(ibeg:iend, 1:nlevdecomp_full))
    cnf%fire_mortality_n_to_cwdn = nan_r8
    allocate(cnf%harvest_n_to_litr_met_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%harvest_n_to_litr_met_n = nan_r8
    allocate(cnf%harvest_n_to_litr_cel_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%harvest_n_to_litr_cel_n = nan_r8
    allocate(cnf%harvest_n_to_litr_lig_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%harvest_n_to_litr_lig_n = nan_r8
    allocate(cnf%harvest_n_to_cwdn(ibeg:iend, 1:nlevdecomp_full))
    cnf%harvest_n_to_cwdn = nan_r8

#ifndef NITRIF_DENITRIF
    allocate(cnf%sminn_to_denit_decomp_cascade_vr(ibeg:iend, &
          1:nlevdecomp_full,1:ndecomp_cascade_transitions))
    cnf%sminn_to_denit_decomp_cascade_vr = nan_r8
    allocate(cnf%sminn_to_denit_decomp_cascade(ibeg:iend, &
          1:ndecomp_cascade_transitions))
    cnf%sminn_to_denit_decomp_cascade = nan_r8
    allocate(cnf%sminn_to_denit_excess_vr(ibeg:iend,1:nlevdecomp_full))
    allocate(cnf%sminn_to_denit_excess(ibeg:iend))
    cnf%sminn_to_denit_excess = nan_r8
    allocate(cnf%sminn_leached_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%sminn_leached_vr = nan_r8
    allocate(cnf%sminn_leached(ibeg:iend))
    cnf%sminn_leached = nan_r8
#else
    allocate(cnf%f_nit_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%f_nit_vr = nan_r8
    allocate(cnf%f_denit_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%f_denit_vr = nan_r8
    allocate(cnf%smin_no3_leached_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%smin_no3_leached_vr = nan_r8
    allocate(cnf%smin_no3_leached(ibeg:iend))
    cnf%smin_no3_leached = nan_r8
    allocate(cnf%smin_no3_runoff_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%smin_no3_runoff_vr = nan_r8
    allocate(cnf%smin_no3_runoff(ibeg:iend))
    cnf%smin_no3_runoff = nan_r8
    allocate(cnf%pot_f_nit_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%pot_f_nit_vr = nan_r8
    allocate(cnf%pot_f_nit(ibeg:iend))
    cnf%pot_f_nit = nan_r8
    allocate(cnf%pot_f_denit_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%pot_f_denit_vr = nan_r8
    allocate(cnf%pot_f_denit(ibeg:iend))
    cnf%pot_f_denit = nan_r8
    allocate(cnf%actual_immob_no3_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%actual_immob_no3_vr = nan_r8
    allocate(cnf%actual_immob_nh4_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%actual_immob_nh4_vr = nan_r8
    allocate(cnf%smin_no3_to_plant_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%smin_no3_to_plant_vr = nan_r8
    allocate(cnf%smin_nh4_to_plant_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%smin_nh4_to_plant_vr = nan_r8
    allocate(cnf%f_nit(ibeg:iend))
    cnf%f_nit = nan_r8
    allocate(cnf%f_denit(ibeg:iend))
    cnf%f_denit = nan_r8
    allocate(cnf%n2_n2o_ratio_denit_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%n2_n2o_ratio_denit_vr = nan_r8
    allocate(cnf%f_n2o_denit(ibeg:iend))
    cnf%f_n2o_denit = nan_r8
    allocate(cnf%f_n2o_denit_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%f_n2o_denit_vr = nan_r8
    allocate(cnf%f_n2o_nit(ibeg:iend))
    cnf%f_n2o_nit = nan_r8
    allocate(cnf%f_n2o_nit_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%f_n2o_nit_vr = nan_r8
    allocate(cnf%f_n2o_tot(ibeg:iend))
    cnf%f_n2o_tot = nan_r8
    allocate(cnf%f_n2o_tot_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%f_n2o_tot_vr = nan_r8

    allocate(cnf%smin_no3_massdens_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%smin_no3_massdens_vr = nan_r8
    allocate(cnf%soil_bulkdensity(ibeg:iend,1:nlevdecomp_full))
    cnf%soil_bulkdensity = nan_r8
    allocate(cnf%k_nitr_t_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%k_nitr_t_vr = nan_r8
    allocate(cnf%k_nitr_ph_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%k_nitr_ph_vr = nan_r8
    allocate(cnf%k_nitr_h2o_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%k_nitr_h2o_vr = nan_r8
    allocate(cnf%k_nitr_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%k_nitr_vr = nan_r8
    allocate(cnf%wfps_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%wfps_vr = nan_r8
    allocate(cnf%fmax_denit_carbonsubstrate_vr(ibeg:iend, 1:nlevdecomp_full))
    cnf%fmax_denit_carbonsubstrate_vr = nan_r8
    allocate(cnf%fmax_denit_nitrate_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%fmax_denit_nitrate_vr = nan_r8
    allocate(cnf%f_denit_base_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%f_denit_base_vr = nan_r8
    allocate(cnf%diffus(ibeg:iend,1:nlevdecomp_full))
    cnf%diffus = spval
    allocate(cnf%ratio_k1(ibeg:iend,1:nlevdecomp_full))
    cnf%ratio_k1 = nan_r8
    allocate(cnf%ratio_no3_co2(ibeg:iend,1:nlevdecomp_full))
    cnf%ratio_no3_co2 = spval
    allocate(cnf%soil_co2_prod(ibeg:iend,1:nlevdecomp_full))
    cnf%soil_co2_prod = nan_r8
    allocate(cnf%fr_WFPS(ibeg:iend,1:nlevdecomp_full))
    cnf%fr_WFPS = spval

    allocate(cnf%r_psi(ibeg:iend,1:nlevdecomp_full))
    cnf%r_psi = spval
    allocate(cnf%anaerobic_frac(ibeg:iend,1:nlevdecomp_full))
    cnf%anaerobic_frac = spval
#endif
    allocate(cnf%potential_immob_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%potential_immob_vr = nan_r8
    allocate(cnf%actual_immob_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%actual_immob_vr = nan_r8
    allocate(cnf%sminn_to_plant_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%sminn_to_plant_vr = nan_r8
    allocate(cnf%supplement_to_sminn_vr(ibeg:iend, 1:nlevdecomp_full))
    cnf%supplement_to_sminn_vr = nan_r8
    allocate(cnf%gross_nmin_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%gross_nmin_vr = nan_r8
    allocate(cnf%net_nmin_vr(ibeg:iend,1:nlevdecomp_full))
    cnf%net_nmin_vr = nan_r8
    allocate(cnf%dwt_seedn_to_leaf(ibeg:iend))
    cnf%dwt_seedn_to_leaf = nan_r8
    allocate(cnf%dwt_seedn_to_deadstem(ibeg:iend))
    cnf%dwt_seedn_to_deadstem = nan_r8
    allocate(cnf%dwt_conv_nflux(ibeg:iend))
    cnf%dwt_conv_nflux = nan_r8
    allocate(cnf%dwt_prod10n_gain(ibeg:iend))
    cnf%dwt_prod10n_gain = nan_r8
    allocate(cnf%dwt_prod100n_gain(ibeg:iend))
    cnf%dwt_prod100n_gain = nan_r8
    allocate(cnf%dwt_frootn_to_litr_met_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%dwt_frootn_to_litr_met_n = nan_r8
    allocate(cnf%dwt_frootn_to_litr_cel_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%dwt_frootn_to_litr_cel_n = nan_r8
    allocate(cnf%dwt_frootn_to_litr_lig_n(ibeg:iend, 1:nlevdecomp_full))
    cnf%dwt_frootn_to_litr_lig_n = nan_r8
    allocate(cnf%dwt_livecrootn_to_cwdn(ibeg:iend, 1:nlevdecomp_full))
    cnf%dwt_livecrootn_to_cwdn = nan_r8
    allocate(cnf%dwt_deadcrootn_to_cwdn(ibeg:iend, 1:nlevdecomp_full))
    cnf%dwt_deadcrootn_to_cwdn = nan_r8
    allocate(cnf%dwt_nloss(ibeg:iend))
    cnf%dwt_nloss = nan_r8
    allocate(cnf%prod10n_loss(ibeg:iend))
    cnf%prod10n_loss = nan_r8
    allocate(cnf%prod100n_loss(ibeg:iend))
    cnf%prod100n_loss = nan_r8
    allocate(cnf%product_nloss(ibeg:iend))
    cnf%product_nloss = nan_r8
    allocate(cnf%col_ninputs(ibeg:iend))
    cnf%col_ninputs = nan_r8
    allocate(cnf%col_noutputs(ibeg:iend))
    cnf%col_noutputs = nan_r8
    allocate(cnf%col_fire_nloss(ibeg:iend))
    cnf%col_fire_nloss = nan_r8
    allocate(cnf%som_n_leached(ibeg:iend))
    cnf%som_n_leached = nan_r8
    allocate(cnf%decomp_npools_leached(ibeg:iend,1:ndecomp_pools))
    cnf%decomp_npools_leached = nan_r8
    allocate(cnf%decomp_npools_transport_tendency(ibeg:iend, &
          1:nlevdecomp_full,1:ndecomp_pools))
    cnf%decomp_npools_transport_tendency = nan_r8
  end subroutine init_column_nflux_type
  !
  ! Initialize landunit physical state variables
  !
  subroutine init_landunit_pstate_type(ibeg,iend,lps)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (landunit_pstate_type), intent(inout) :: lps

    allocate(lps%t_building(ibeg:iend))
    lps%t_building = nan_r8
    allocate(lps%t_building_max(ibeg:iend))
    lps%t_building_max = nan_r8
    allocate(lps%t_building_min(ibeg:iend))
    lps%t_building_min = nan_r8
    if ( nlevurb > 0 )then
      allocate(lps%tk_wall(ibeg:iend,nlevurb))
      lps%tk_wall = nan_r8
      allocate(lps%tk_roof(ibeg:iend,nlevurb))
      lps%tk_roof = nan_r8
      allocate(lps%cv_wall(ibeg:iend,nlevurb))
      lps%cv_wall = nan_r8
      allocate(lps%cv_roof(ibeg:iend,nlevurb))
      lps%cv_roof = nan_r8
    end if
    allocate(lps%tk_improad(ibeg:iend,nlevurb))
    lps%tk_improad = nan_r8
    allocate(lps%cv_improad(ibeg:iend,nlevurb))
    lps%cv_improad = nan_r8
    allocate(lps%thick_wall(ibeg:iend))
    lps%thick_wall = nan_r8
    allocate(lps%thick_roof(ibeg:iend))
    lps%thick_roof = nan_r8
    allocate(lps%nlev_improad(ibeg:iend))
    lps%nlev_improad = bigint
    allocate(lps%vf_sr(ibeg:iend))
    lps%vf_sr = nan_r8
    allocate(lps%vf_wr(ibeg:iend))
    lps%vf_wr = nan_r8
    allocate(lps%vf_sw(ibeg:iend))
    lps%vf_sw = nan_r8
    allocate(lps%vf_rw(ibeg:iend))
    lps%vf_rw = nan_r8
    allocate(lps%vf_ww(ibeg:iend))
    lps%vf_ww = nan_r8
    allocate(lps%taf(ibeg:iend))
    lps%taf = nan_r8
    allocate(lps%qaf(ibeg:iend))
    lps%qaf = nan_r8
    allocate(lps%sabs_roof_dir(ibeg:iend,1:numrad))
    lps%sabs_roof_dir = nan_r8
    allocate(lps%sabs_roof_dif(ibeg:iend,1:numrad))
    lps%sabs_roof_dif = nan_r8
    allocate(lps%sabs_sunwall_dir(ibeg:iend,1:numrad))
    lps%sabs_sunwall_dir = nan_r8
    allocate(lps%sabs_sunwall_dif(ibeg:iend,1:numrad))
    lps%sabs_sunwall_dif = nan_r8
    allocate(lps%sabs_shadewall_dir(ibeg:iend,1:numrad))
    lps%sabs_shadewall_dir = nan_r8
    allocate(lps%sabs_shadewall_dif(ibeg:iend,1:numrad))
    lps%sabs_shadewall_dif = nan_r8
    allocate(lps%sabs_improad_dir(ibeg:iend,1:numrad))
    lps%sabs_improad_dir = nan_r8
    allocate(lps%sabs_improad_dif(ibeg:iend,1:numrad))
    lps%sabs_improad_dif = nan_r8
    allocate(lps%sabs_perroad_dir(ibeg:iend,1:numrad))
    lps%sabs_perroad_dir = nan_r8
    allocate(lps%sabs_perroad_dif(ibeg:iend,1:numrad))
    lps%sabs_perroad_dif = nan_r8
  end subroutine init_landunit_pstate_type
  !
  ! Initialize landunit energy flux variables
  !
  subroutine init_landunit_eflux_type(ibeg,iend,lef)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (landunit_eflux_type), intent(inout) :: lef

    allocate(lef%eflx_traffic(ibeg:iend))
    lef%eflx_traffic = nan_r8
    allocate(lef%eflx_traffic_factor(ibeg:iend))
    lef%eflx_traffic_factor = nan_r8
    allocate(lef%eflx_wasteheat(ibeg:iend))
    lef%eflx_wasteheat = nan_r8
    allocate(lef%eflx_heat_from_ac(ibeg:iend))
    lef%eflx_heat_from_ac = nan_r8
  end subroutine init_landunit_eflux_type

#if (defined CNDV)
  !
  ! Initialize gridcell DGVM variables
  !
  subroutine init_gridcell_dgvstate_type(ibeg,iend,gps)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (gridcell_dgvstate_type), intent(inout) :: gps

    allocate(gps%agdd20(ibeg:iend))
    gps%agdd20 = nan_r8
    allocate(gps%tmomin20(ibeg:iend))
    gps%tmomin20 = nan_r8
    allocate(gps%t10min(ibeg:iend))
    gps%t10min = nan_r8
  end subroutine init_gridcell_dgvstate_type
#endif
  !
  ! Initialize gridcell isoprene emission factor variables
  !
  subroutine init_gridcell_efstate_type(ibeg,iend,gve)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (gridcell_efstate_type), intent(inout) :: gve

    allocate(gve%efisop(6,ibeg:iend))
    gve%efisop = nan_r8
  end subroutine init_gridcell_efstate_type
  !
  ! Initialize gridcell water flux variables
  !
  subroutine init_gridcell_wflux_type(ibeg,iend,gwf)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (gridcell_wflux_type), intent(inout) :: gwf

    allocate(gwf%qflx_runoffg(ibeg:iend))
    gwf%qflx_runoffg = 0.0_rk8
    allocate(gwf%qflx_snwcp_iceg(ibeg:iend))
    gwf%qflx_snwcp_iceg = 0.0_rk8
    allocate(gwf%qflx_liq_dynbal(ibeg:iend))
    gwf%qflx_liq_dynbal = nan_r8
    allocate(gwf%qflx_ice_dynbal(ibeg:iend))
    gwf%qflx_ice_dynbal = nan_r8
  end subroutine init_gridcell_wflux_type
  !
  ! Initialize gridcell energy flux variables
  !
  subroutine init_gridcell_eflux_type(ibeg,iend,gef)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (gridcell_eflux_type), intent(inout) :: gef

    allocate(gef%eflx_sh_totg(ibeg:iend))
    gef%eflx_sh_totg = nan_r8
    allocate(gef%eflx_dynbal(ibeg:iend))
    gef%eflx_dynbal = nan_r8
  end subroutine init_gridcell_eflux_type
  !
  ! Initialize gridcell water state variables
  !
  subroutine init_gridcell_wstate_type(ibeg,iend,gws)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (gridcell_wstate_type), intent(inout) :: gws

    allocate(gws%gc_liq1(ibeg:iend))
    gws%gc_liq1 = nan_r8
    allocate(gws%gc_liq2(ibeg:iend))
    gws%gc_liq2 = nan_r8
    allocate(gws%gc_ice1(ibeg:iend))
    gws%gc_ice1 = nan_r8
    allocate(gws%gc_ice2(ibeg:iend))
    gws%gc_ice2 = nan_r8
  end subroutine init_gridcell_wstate_type
  !
  ! Initialize gridcell energy state variables
  !
  subroutine init_gridcell_estate_type(ibeg,iend,ges)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (gridcell_estate_type), intent(inout) :: ges

    allocate(ges%gc_heat1(ibeg:iend))
    ges%gc_heat1 = nan_r8
    allocate(ges%gc_heat2(ibeg:iend))
    ges%gc_heat2 = nan_r8
  end subroutine init_gridcell_estate_type
#ifdef LCH4
  !
  ! Initialize gridcell ch4 variables
  !
  subroutine init_gridcell_ch4_type(ibeg,iend,gch4)
    implicit none
    integer(ik4), intent(in) :: ibeg, iend
    type (gridcell_ch4_type), intent(inout) :: gch4

    allocate(gch4%c_atm(ibeg:iend,1:ngases))
    gch4%c_atm = nan_r8
    allocate(gch4%ch4co2f(ibeg:iend))
    gch4%ch4co2f = nan_r8
    allocate(gch4%ch4prodg(ibeg:iend))
    gch4%ch4prodg = nan_r8
    allocate(gch4%nem(ibeg:iend))
    gch4%nem = nan_r8
  end subroutine init_gridcell_ch4_type
#endif

  end subroutine initClmtype

end module mod_clm_typeinit
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
