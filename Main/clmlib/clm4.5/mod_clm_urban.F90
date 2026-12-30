module mod_clm_urban
  !
  ! Calculate solar and longwave radiation, and turbulent fluxes for
  ! urban landunit
  !
  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8
  use mod_runparams, only : dtsrf, rcmtimer
  use mod_clm_varctl, only : nextdate
  use mod_clm_varpar, only : numrad
  use mod_clm_varcon, only : isecspday, degpsec
  use mod_mpmessage, only : fatal
  use mod_stdio, only : stderr

  implicit none

  private

  save

  public :: UrbanClumpInit    ! Initialization of urban data structure
  public :: UrbanRadiation    ! Urban radiative fluxes
  public :: UrbanAlbedo       ! Urban albedos
  public :: UrbanSnowAlbedo   ! Urban snow albedos
  public :: UrbanFluxes       ! Urban turbulent fluxes

  ! Urban control variables
  character(len= *), parameter, public :: urban_hac_off = 'OFF'
  character(len= *), parameter, public :: urban_hac_on =  'ON'
  character(len= *), parameter, public :: urban_wasteheat_on = 'ON_WASTEHEAT'
  character(len= 16), public :: urban_hac = urban_hac_off
  logical, public :: urban_traffic = .false. ! urban traffic fluxes
  ! View factors for road and one wall
  private :: view_factor
  ! Direct beam solar rad incident on walls and road in urban canyon
  private :: incident_direct
  ! Diffuse solar rad incident on walls and road in urban canyon
  private :: incident_diffuse
  ! Solar radiation absorbed by road and both walls in urban canyon
  private :: net_solar
  ! Net longwave radiation for road and both walls in urban canyon
  private :: net_longwave

  type urban_t
    ! ratio of building height to street width
    real(rk8), pointer, contiguous :: canyon_hwr(:)
    ! weight of pervious road wrt total road
    real(rk8), pointer, contiguous :: wtroad_perv(:)
    ! height of urban roof (m)
    real(rk8), pointer, contiguous :: ht_roof(:)
    ! weight of roof with respect to landunit
    real(rk8), pointer, contiguous :: wtlunit_roof(:)
    ! height above road at which wind in canyon is to be computed (m)
    real(rk8), pointer, contiguous :: wind_hgt_canyon(:)
    ! roof emissivity
    real(rk8), pointer, contiguous :: em_roof(:)
    ! impervious road emissivity
    real(rk8), pointer, contiguous :: em_improad(:)
    ! pervious road emissivity
    real(rk8), pointer, contiguous :: em_perroad(:)
    ! wall emissivity
    real(rk8), pointer, contiguous :: em_wall(:)
    ! direct  roof albedo
    real(rk8), pointer, contiguous :: alb_roof_dir(:,:)
    ! diffuse roof albedo
    real(rk8), pointer, contiguous :: alb_roof_dif(:,:)
    ! direct  impervious road albedo
    real(rk8), pointer, contiguous :: alb_improad_dir(:,:)
    ! diffuse impervious road albedo
    real(rk8), pointer, contiguous :: alb_improad_dif(:,:)
    ! direct  pervious road albedo
    real(rk8), pointer, contiguous :: alb_perroad_dir(:,:)
    ! diffuse pervious road albedo
    real(rk8), pointer, contiguous :: alb_perroad_dif(:,:)
    ! direct  wall albedo
    real(rk8), pointer, contiguous :: alb_wall_dir(:,:)
    ! diffuse wall albedo
    real(rk8), pointer, contiguous :: alb_wall_dif(:,:)
  end type urban_t

  type (urban_t), private :: urban  ! urban for this processor

  ! seconds at local noon
  integer(ik4),  private, parameter :: noonsec   = isecspday / 2

  contains
  !
  ! Determine urban landunit component albedos
  !
  subroutine UrbanAlbedo (lbl, ubl, lbc, ubc, lbp, ubp, &
                          num_urbanl, filter_urbanl, &
                          num_urbanc, filter_urbanc, &
                          num_urbanp, filter_urbanp)
    use mod_clm_type, only : clm3
    use mod_clm_varcon, only : icol_roof, icol_sunwall, icol_shadewall, &
            icol_road_perv, icol_road_imperv, sb
    implicit none
    integer(ik4),  intent(in) :: lbl, ubl ! landunit-index bounds
    integer(ik4),  intent(in) :: lbc, ubc ! column-index bounds
    integer(ik4),  intent(in) :: lbp, ubp ! pft-index bounds
    integer(ik4), intent(in) :: num_urbanl ! number of urban landunits
    integer(ik4), intent(in) :: num_urbanc ! number of urban columns
    integer(ik4), intent(in) :: num_urbanp ! number of urban pfts
    integer(ik4), intent(in) :: filter_urbanl(ubl-lbl+1) ! urban landunit filter
    integer(ik4), intent(in) :: filter_urbanc(ubc-lbc+1) ! urban column filter
    integer(ik4), intent(in) :: filter_urbanp(ubp-lbp+1) ! urban pft filter

    integer(ik4), pointer, contiguous :: pgridcell(:) ! gridcell of corresponding pft
    integer(ik4), pointer, contiguous :: lgridcell(:) ! gridcell of corresponding landunit
    integer(ik4), pointer, contiguous :: clandunit(:) ! column's landunit
    integer(ik4), pointer, contiguous :: cgridcell(:) ! gridcell of corresponding column
    integer(ik4), pointer, contiguous :: coli(:)      ! beginning column index for landunit
    integer(ik4), pointer, contiguous :: colf(:)      ! ending column index for landunit
    integer(ik4), pointer, contiguous :: ctype(:)     ! column type
    integer(ik4), pointer, contiguous :: pcolumn(:)   ! column of corresponding pft
    real(rk8), pointer, contiguous :: czen(:)   ! cosine of solar zenith angle for each column
    real(rk8), pointer, contiguous :: lat(:)    ! latitude (radians)
    real(rk8), pointer, contiguous :: lon(:)    ! longitude (radians)
    ! fraction of ground covered by snow (0 to 1)
    real(rk8), pointer, contiguous :: frac_sno(:)

    real(rk8), pointer, contiguous :: albgrd(:,:)  ! ground albedo (direct)
    real(rk8), pointer, contiguous :: albgri(:,:)  ! ground albedo (diffuse)
    real(rk8), pointer, contiguous :: albd(:,:)    ! surface albedo (direct)
    real(rk8), pointer, contiguous :: albi(:,:)    ! surface albedo (diffuse)
    ! flux absorbed by veg per unit direct  flux
    real(rk8), pointer, contiguous :: fabd(:,:)
    ! flux absorbed by sunlit leaf per unit direct flux
    real(rk8), pointer, contiguous :: fabd_sun(:,:)
    ! flux absorbed by shaded leaf per unit direct flux
    real(rk8), pointer, contiguous :: fabd_sha(:,:)
    ! flux absorbed by veg per unit diffuse flux
    real(rk8), pointer, contiguous :: fabi(:,:)
    ! flux absorbed by sunlit leaf per unit diffuse flux
    real(rk8), pointer, contiguous :: fabi_sun(:,:)
    ! flux absorbed by shaded leaf per unit diffuse flux
    real(rk8), pointer, contiguous :: fabi_sha(:,:)
    ! down direct  flux below veg per unit dir flx
    real(rk8), pointer, contiguous :: ftdd(:,:)
    ! down diffuse flux below veg per unit dir flx
    real(rk8), pointer, contiguous :: ftid(:,:)
    ! down diffuse flux below veg per unit dif flx
    real(rk8), pointer, contiguous :: ftii(:,:)
    real(rk8), pointer, contiguous :: fsun(:)  ! sunlit fraction of canopy
    real(rk8), pointer, contiguous :: vf_sr(:) ! view factor of sky for road
    real(rk8), pointer, contiguous :: vf_wr(:) ! view factor of one wall for road
    real(rk8), pointer, contiguous :: vf_sw(:) ! view factor of sky for one wall
    real(rk8), pointer, contiguous :: vf_rw(:) ! view factor of road for one wall
    real(rk8), pointer, contiguous :: vf_ww(:) ! view factor of opposing wall for one wall
    ! direct  solar absorbed by roof per unit ground area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_roof_dir(:,:)
    ! diffuse solar absorbed by roof per unit ground area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_roof_dif(:,:)
    ! direct  solar absorbed by sunwall per unit wall area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_sunwall_dir(:,:)
    ! diffuse solar absorbed by sunwall per unit wall area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_sunwall_dif(:,:)
    ! direct solar absorbed by shadewall per unit wall area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_shadewall_dir(:,:)
    ! diffuse solar absorbed by shadewall per unit wall area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_shadewall_dif(:,:)
    ! direct solar absorbed by imperv road per unit grd area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_improad_dir(:,:)
    ! diffuse solar absorbed by imper road per unit grd area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_improad_dif(:,:)
    ! direct  solar absorbed by perv road per unit grd area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_perroad_dir(:,:)
    ! diffuse solar absorbed by perv road per unit grd area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_perroad_dif(:,:)

    ! cosine solar zenith angle
    real(rk8) :: coszen(num_urbanl)
    ! cosine solar zenith angle for next time step (pft level)
    real(rk8) :: coszen_pft(num_urbanp)
    ! solar zenith angle (radians)
    real(rk8) :: zen(num_urbanl)
    ! direct beam solar radiation on horizontal surface
    real(rk8) :: sdir(num_urbanl, numrad)
    ! diffuse solar radiation on horizontal surface
    real(rk8) :: sdif(num_urbanl, numrad)

    ! direct beam solar radiation incident on road
    real(rk8) :: sdir_road(num_urbanl, numrad)
    ! diffuse solar radiation incident on road
    real(rk8) :: sdif_road(num_urbanl, numrad)
    ! direct beam solar radiation (per unit wall area) incident on
    ! sunlit wall per unit incident flux
    real(rk8) :: sdir_sunwall(num_urbanl, numrad)
    ! diffuse solar radiation (per unit wall area) incident on
    ! sunlit wall per unit incident flux
    real(rk8) :: sdif_sunwall(num_urbanl, numrad)
    ! direct beam solar radiation (per unit wall area) incident on
    ! shaded wall per unit incident flux
    real(rk8) :: sdir_shadewall(num_urbanl, numrad)
    ! diffuse solar radiation (per unit wall area) incident on
    ! shaded wall per unit incident flux
    real(rk8) :: sdif_shadewall(num_urbanl, numrad)
    ! snow albedo for roof (direct)
    real(rk8) :: albsnd_roof(num_urbanl,numrad)
    ! snow albedo for roof (diffuse)
    real(rk8) :: albsni_roof(num_urbanl,numrad)
    ! snow albedo for impervious road (direct)
    real(rk8) :: albsnd_improad(num_urbanl,numrad)
    ! snow albedo for impervious road (diffuse)
    real(rk8) :: albsni_improad(num_urbanl,numrad)
    ! snow albedo for pervious road (direct)
    real(rk8) :: albsnd_perroad(num_urbanl,numrad)
    ! snow albedo for pervious road (diffuse)
    real(rk8) :: albsni_perroad(num_urbanl,numrad)

    integer(ik4)  :: fl,fp,fc,g,l,p,c,ib  ! indices
    ! 0=unit incoming direct; 1=unit incoming diffuse
    integer(ik4)  :: ic
    integer(ik4)  :: num_solar  ! counter
    ! direct roof albedo with snow effects
    real(rk8) :: alb_roof_dir_s(num_urbanl,numrad)
    ! diffuse roof albedo with snow effects
    real(rk8) :: alb_roof_dif_s(num_urbanl,numrad)
    ! direct impervious road albedo with snow effects
    real(rk8) :: alb_improad_dir_s(num_urbanl,numrad)
    ! direct pervious road albedo with snow effects
    real(rk8) :: alb_perroad_dir_s(num_urbanl,numrad)
    ! diffuse impervious road albedo with snow effects
    real(rk8) :: alb_improad_dif_s(num_urbanl,numrad)
    ! diffuse pervious road albedo with snow effects
    real(rk8) :: alb_perroad_dif_s(num_urbanl,numrad)
    ! direct  solar reflected by roof per unit ground area per unit incident flux
    real(rk8) :: sref_roof_dir(num_urbanl,numrad)
    ! diffuse solar reflected by roof per unit ground area per unit incident flux
    real(rk8) :: sref_roof_dif(num_urbanl,numrad)
    ! direct  solar reflected by sunwall per unit wall area per unit incident flux
    real(rk8) :: sref_sunwall_dir(num_urbanl,numrad)
    ! diffuse solar reflected by sunwall per unit wall area per unit incident flux
    real(rk8) :: sref_sunwall_dif(num_urbanl,numrad)
    ! direct solar reflected by shadewall per unit wall area per unit inc flux
    real(rk8) :: sref_shadewall_dir(num_urbanl,numrad)
    ! diffuse solar reflected by shadewall per unit wall area per unit inc flux
    real(rk8) :: sref_shadewall_dif(num_urbanl,numrad)
    ! direct solar reflected by imperv road per unit grd area per unit inc flux
    real(rk8) :: sref_improad_dir(num_urbanl,numrad)
    ! diffuse solar reflected by imperv road per unit grd area per unit inc flux
    real(rk8) :: sref_improad_dif(num_urbanl,numrad)
    ! direct solar reflected by perv road per unit grd area per unit inc flux
    real(rk8) :: sref_perroad_dir(num_urbanl,numrad)
    ! diffuse solar reflected by perv road per unit grd area per unit inc flux
    real(rk8) :: sref_perroad_dif(num_urbanl,numrad)
    ! ratio of building height to street width
    real(rk8), pointer, contiguous :: canyon_hwr(:)
    ! weight of pervious road wrt total road
    real(rk8), pointer, contiguous :: wtroad_perv(:)
    real(rk8), pointer, contiguous :: alb_roof_dir(:,:)     ! direct roof albedo
    real(rk8), pointer, contiguous :: alb_roof_dif(:,:)     ! diffuse roof albedo
    real(rk8), pointer, contiguous :: alb_improad_dir(:,:)  ! direct impervious road albedo
    real(rk8), pointer, contiguous :: alb_perroad_dir(:,:)  ! direct pervious road albedo
    real(rk8), pointer, contiguous :: alb_improad_dif(:,:)  ! diffuse imprevious road albedo
    real(rk8), pointer, contiguous :: alb_perroad_dif(:,:)  ! diffuse pervious road albedo
    real(rk8), pointer, contiguous :: alb_wall_dir(:,:)     ! direct wall albedo
    real(rk8), pointer, contiguous :: alb_wall_dif(:,:)     ! diffuse wall albedo

    ! Assign pointers into module urban

    canyon_hwr         => urban%canyon_hwr
    wtroad_perv        => urban%wtroad_perv
    alb_roof_dir       => urban%alb_roof_dir
    alb_roof_dif       => urban%alb_roof_dif
    alb_improad_dir    => urban%alb_improad_dir
    alb_improad_dif    => urban%alb_improad_dif
    alb_perroad_dir    => urban%alb_perroad_dir
    alb_perroad_dif    => urban%alb_perroad_dif
    alb_wall_dir       => urban%alb_wall_dir
    alb_wall_dif       => urban%alb_wall_dif

    ! Assign gridcell level pointers

    lat                => clm3%g%lat
    lon                => clm3%g%lon

    ! Assign landunit level pointer

    lgridcell          => clm3%g%l%gridcell
    coli               => clm3%g%l%coli
    colf               => clm3%g%l%colf
    vf_sr              => clm3%g%l%lps%vf_sr
    vf_wr              => clm3%g%l%lps%vf_wr
    vf_sw              => clm3%g%l%lps%vf_sw
    vf_rw              => clm3%g%l%lps%vf_rw
    vf_ww              => clm3%g%l%lps%vf_ww
    sabs_roof_dir      => clm3%g%l%lps%sabs_roof_dir
    sabs_roof_dif      => clm3%g%l%lps%sabs_roof_dif
    sabs_sunwall_dir   => clm3%g%l%lps%sabs_sunwall_dir
    sabs_sunwall_dif   => clm3%g%l%lps%sabs_sunwall_dif
    sabs_shadewall_dir => clm3%g%l%lps%sabs_shadewall_dir
    sabs_shadewall_dif => clm3%g%l%lps%sabs_shadewall_dif
    sabs_improad_dir   => clm3%g%l%lps%sabs_improad_dir
    sabs_improad_dif   => clm3%g%l%lps%sabs_improad_dif
    sabs_perroad_dir   => clm3%g%l%lps%sabs_perroad_dir
    sabs_perroad_dif   => clm3%g%l%lps%sabs_perroad_dif

    ! Assign column level pointers

    ctype              => clm3%g%l%c%itype
    albgrd             => clm3%g%l%c%cps%albgrd
    albgri             => clm3%g%l%c%cps%albgri
    frac_sno           => clm3%g%l%c%cps%frac_sno
    clandunit          => clm3%g%l%c%landunit
    cgridcell          => clm3%g%l%c%gridcell
    czen               => clm3%g%l%c%cps%coszen

    ! Assign pft  level pointers

    pgridcell          => clm3%g%l%c%p%gridcell
    pcolumn            => clm3%g%l%c%p%column
    albd               => clm3%g%l%c%p%pps%albd
    albi               => clm3%g%l%c%p%pps%albi
    fabd               => clm3%g%l%c%p%pps%fabd
    fabd_sun           => clm3%g%l%c%p%pps%fabd_sun
    fabd_sha           => clm3%g%l%c%p%pps%fabd_sha
    fabi               => clm3%g%l%c%p%pps%fabi
    fabi_sun           => clm3%g%l%c%p%pps%fabi_sun
    fabi_sha           => clm3%g%l%c%p%pps%fabi_sha
    ftdd               => clm3%g%l%c%p%pps%ftdd
    ftid               => clm3%g%l%c%p%pps%ftid
    ftii               => clm3%g%l%c%p%pps%ftii
    fsun               => clm3%g%l%c%p%pps%fsun


    ! --------------------------------------------------------------------
    ! Solar declination and cosine solar zenith angle and zenith angle for
    ! next time step
    ! --------------------------------------------------------------------

    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)
      g = lgridcell(l)
      ! Assumes coszen for each column are the same
      coszen(fl) = czen(coli(l))
      zen(fl)    = acos(coszen(fl))
    end do

    do concurrent ( fp = 1:num_urbanp )
      p = filter_urbanp(fp)
      g = pgridcell(p)
      c = pcolumn(p)
      coszen_pft(fp) = czen(c)
    end do

    ! --------------------------------------------------------------------------
    ! Initialize clmtype output since solar radiation is only done if coszen > 0
    ! --------------------------------------------------------------------------

    do concurrent ( fc = 1:num_urbanc, ib = 1:numrad )
      c = filter_urbanc(fc)

      albgrd(c,ib) = 0._rk8
      albgri(c,ib) = 0._rk8
    end do

    do concurrent ( fp = 1:num_urbanp, ib = 1:numrad )
      p = filter_urbanp(fp)
      g = pgridcell(p)
      albd(p,ib) = 1._rk8
      albi(p,ib) = 1._rk8
      fabd(p,ib) = 0._rk8
      fabd_sun(p,ib) = 0._rk8
      fabd_sha(p,ib) = 0._rk8
      fabi(p,ib) = 0._rk8
      fabi_sun(p,ib) = 0._rk8
      fabi_sha(p,ib) = 0._rk8
      if ( coszen_pft(fp) > 0._rk8 ) then
        ftdd(p,ib) = 1._rk8
      else
        ftdd(p,ib) = 0._rk8
      end if
      ftid(p,ib) = 0._rk8
      if ( coszen_pft(fp) > 0._rk8 ) then
        ftii(p,ib) = 1._rk8
      else
        ftii(p,ib) = 0._rk8
      end if
      if ( ib == 1 ) then
        fsun(p) = 0._rk8
      end if
    end do

    ! ------------
    ! Urban Code
    ! ------------

    num_solar = 0
#ifdef OPENACC
    do concurrent ( fl = 1:num_urbanl ) reduce(+:num_solar)
      if ( coszen(fl) > 0._rk8 ) num_solar = num_solar + 1
    end do
#else
    do fl = 1, num_urbanl
      if ( coszen(fl) > 0._rk8 ) num_solar = num_solar + 1
    end do
#endif

    ! Initialize urban components

    do concurrent ( fl = 1:num_urbanl, ib = 1:numrad )
      l = filter_urbanl(fl)
      sabs_roof_dir(l,ib)      = 0._rk8
      sabs_roof_dif(l,ib)      = 0._rk8
      sabs_sunwall_dir(l,ib)   = 0._rk8
      sabs_sunwall_dif(l,ib)   = 0._rk8
      sabs_shadewall_dir(l,ib) = 0._rk8
      sabs_shadewall_dif(l,ib) = 0._rk8
      sabs_improad_dir(l,ib)   = 0._rk8
      sabs_improad_dif(l,ib)   = 0._rk8
      sabs_perroad_dir(l,ib)   = 0._rk8
      sabs_perroad_dif(l,ib)   = 0._rk8
      sref_roof_dir(fl,ib)      = 1._rk8
      sref_roof_dif(fl,ib)      = 1._rk8
      sref_sunwall_dir(fl,ib)   = 1._rk8
      sref_sunwall_dif(fl,ib)   = 1._rk8
      sref_shadewall_dir(fl,ib) = 1._rk8
      sref_shadewall_dif(fl,ib) = 1._rk8
      sref_improad_dir(fl,ib)   = 1._rk8
      sref_improad_dif(fl,ib)   = 1._rk8
      sref_perroad_dir(fl,ib)   = 1._rk8
      sref_perroad_dif(fl,ib)   = 1._rk8
    end do

    ! View factors for road and one wall in urban canyon
    ! (depends only on canyon_hwr)

    if ( num_urbanl > 0 ) then
      call view_factor (lbl, ubl, num_urbanl, filter_urbanl, canyon_hwr)
    end if

    ! --------------------------------------------
    ! Only do the rest if all coszen are positive
    ! --------------------------------------------

    if ( num_solar > 0 ) then

      ! Set constants - solar fluxes are per unit incoming flux

      do concurrent ( fl = 1:num_urbanl, ib = 1:numrad )
        sdir(fl,ib) = 1._rk8
        sdif(fl,ib) = 1._rk8
      end do

      ! Incident direct beam radiation for
      ! (a) roof and (b) road and both walls in urban canyon

      if ( num_urbanl > 0 ) then
        call incident_direct (num_urbanl, canyon_hwr, &
                coszen, zen, sdir, sdir_road, sdir_sunwall, sdir_shadewall)
      end if

      ! Incident diffuse radiation for
      ! (a) roof and (b) road and both walls in urban canyon.

      if ( num_urbanl > 0 ) then
        call incident_diffuse (lbl, ubl, num_urbanl, filter_urbanl, &
                canyon_hwr, sdif, sdif_road, &
                sdif_sunwall, sdif_shadewall)
      end if

      ! Get snow albedos for roof and impervious and pervious road
      if ( num_urbanl > 0 ) then
        ic = 0
        call UrbanSnowAlbedo(lbl, ubl, num_urbanl, filter_urbanl, &
                coszen, ic, albsnd_roof, albsnd_improad, albsnd_perroad)
        ic = 1
        call UrbanSnowAlbedo(lbl, ubl, num_urbanl, filter_urbanl, &
                coszen, ic, albsni_roof, albsni_improad, albsni_perroad)
      end if

      ! Combine snow-free and snow albedos
      do concurrent ( fl = 1:num_urbanl, ib = 1:numrad )
        l = filter_urbanl(fl)
        !$acc loop seq
        do c = coli(l), colf(l)
          if ( ctype(c) == icol_roof ) then
            alb_roof_dir_s(fl,ib) = alb_roof_dir(fl,ib)*(1._rk8-frac_sno(c))  &
                                  + albsnd_roof(fl,ib)*frac_sno(c)
            alb_roof_dif_s(fl,ib) = alb_roof_dif(fl,ib)*(1._rk8-frac_sno(c))  &
                                  + albsni_roof(fl,ib)*frac_sno(c)
          else if ( ctype(c) == icol_road_imperv ) then
            alb_improad_dir_s(fl,ib) = &
                    alb_improad_dir(fl,ib)*(1._rk8-frac_sno(c)) + &
                    albsnd_improad(fl,ib)*frac_sno(c)
            alb_improad_dif_s(fl,ib) = &
                    alb_improad_dif(fl,ib)*(1._rk8-frac_sno(c)) + &
                    albsni_improad(fl,ib)*frac_sno(c)
          else if ( ctype(c) == icol_road_perv ) then
            alb_perroad_dir_s(fl,ib) = &
                    alb_perroad_dir(fl,ib)*(1._rk8-frac_sno(c)) + &
                    albsnd_perroad(fl,ib)*frac_sno(c)
            alb_perroad_dif_s(fl,ib) = &
                    alb_perroad_dif(fl,ib)*(1._rk8-frac_sno(c)) + &
                    albsni_perroad(fl,ib)*frac_sno(c)
          end if
        end do
      end do

      ! Reflected and absorbed solar radiation per unit incident radiation
      ! for road and both walls in urban canyon allowing for multiple reflection
      ! Reflected and absorbed solar radiation per unit incident radiation
      ! for roof

      if ( num_urbanl > 0 ) then
        call net_solar (lbl, ubl, num_urbanl, filter_urbanl, coszen, &
                canyon_hwr, wtroad_perv, sdir, sdif, &
                alb_improad_dir_s, alb_perroad_dir_s, &
                alb_wall_dir, alb_roof_dir_s, &
                alb_improad_dif_s, alb_perroad_dif_s, &
                alb_wall_dif, alb_roof_dif_s, &
                sdir_road, sdir_sunwall, sdir_shadewall,  &
                sdif_road, sdif_sunwall, sdif_shadewall,  &
                sref_improad_dir, sref_perroad_dir, sref_sunwall_dir, &
                sref_shadewall_dir, sref_roof_dir, &
                sref_improad_dif, sref_perroad_dif, sref_sunwall_dif, &
                sref_shadewall_dif, sref_roof_dif)
      end if

      ! --------------------------------------
      ! Map urban output to clmtype components
      ! --------------------------------------

      !  Set albgrd and albgri (ground albedos) and albd and
      ! albi (surface albedos)

      do concurrent ( fl = 1:num_urbanl, ib = 1:numrad )
        l = filter_urbanl(fl)
        !$acc loop seq
        do c = coli(l), colf(l)
          if ( ctype(c) == icol_roof ) then
            albgrd(c,ib) = sref_roof_dir(fl,ib)
            albgri(c,ib) = sref_roof_dif(fl,ib)
          else if ( ctype(c) == icol_sunwall ) then
            albgrd(c,ib) = sref_sunwall_dir(fl,ib)
            albgri(c,ib) = sref_sunwall_dif(fl,ib)
          else if ( ctype(c) == icol_shadewall ) then
            albgrd(c,ib) = sref_shadewall_dir(fl,ib)
            albgri(c,ib) = sref_shadewall_dif(fl,ib)
          else if ( ctype(c) == icol_road_perv ) then
            albgrd(c,ib) = sref_perroad_dir(fl,ib)
            albgri(c,ib) = sref_perroad_dif(fl,ib)
          else if ( ctype(c) == icol_road_imperv ) then
            albgrd(c,ib) = sref_improad_dir(fl,ib)
            albgri(c,ib) = sref_improad_dif(fl,ib)
          endif
        end do
      end do
      do concurrent ( fp = 1:num_urbanp, ib = 1:numrad )
        p = filter_urbanp(fp)
        c = pcolumn(p)
        albd(p,ib) = albgrd(c,ib)
        albi(p,ib) = albgri(c,ib)
      end do
    end if
  end subroutine UrbanAlbedo
  !
  ! Determine urban snow albedos
  !
  subroutine UrbanSnowAlbedo (lbl,ubl,num_urbanl,filter_urbanl,coszen,ind, &
                              albsn_roof,albsn_improad,albsn_perroad)
    use mod_clm_type, only : clm3
    use mod_clm_varcon, only : icol_roof, icol_road_perv, icol_road_imperv
    implicit none
    integer(ik4),  intent(in) :: lbl, ubl   ! landunit-index bounds
    integer(ik4), intent(in) :: num_urbanl  ! number of urban landunits
    ! urban landunit filter
    integer(ik4), intent(in) :: filter_urbanl(ubl-lbl+1)
    ! 0=direct beam, 1=diffuse radiation
    integer(ik4), intent(in) :: ind
    real(rk8), intent(in) :: coszen(num_urbanl)   ! cosine solar zenith angle
    ! roof snow albedo by waveband (assume 2 wavebands)
    real(rk8), intent(out):: albsn_roof(num_urbanl,2)
    ! impervious road snow albedo by waveband (assume 2 wavebands)
    real(rk8), intent(out):: albsn_improad(num_urbanl,2)
    ! pervious road snow albedo by waveband (assume 2 wavebands)
    real(rk8), intent(out):: albsn_perroad(num_urbanl,2)

    integer(ik4), pointer, contiguous :: coli(:)  ! beginning column index for landunit
    integer(ik4), pointer, contiguous :: colf(:)  ! ending column index for landunit
    real(rk8), pointer, contiguous :: h2osno(:)    ! snow water (mm H2O)
    integer(ik4), pointer, contiguous :: ctype(:) ! column type

    integer(ik4)  :: fl,c,l  ! indices
    !
    ! variables and constants for snow albedo calculation
    !
    ! These values are derived from Marshall (1989) assuming soot content
    ! of 1.5e-5 (three times what LSM uses globally).
    ! Note that snow age effects are ignored here.
    real(rk8), parameter :: snal0 = 0.66_rk8 ! vis albedo of urban snow
    real(rk8), parameter :: snal1 = 0.56_rk8 ! nir albedo of urban snow

    if ( ind == 0 ) continue
    if ( ind == 1 ) continue

    ! Assign local pointers to derived type members (landunit level)

    coli       => clm3%g%l%coli
    colf       => clm3%g%l%colf

    ! Assign local pointers to derived subtypes components (column-level)

    ctype      => clm3%g%l%c%itype
    h2osno     => clm3%g%l%c%cws%h2osno

    ! this code assumes that numrad = 2, with the following
    ! index values: 1 = visible, 2 = NIR

    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)
      do c = coli(l), colf(l)
        if ( coszen(fl) > 0._rk8 .and. h2osno(c) > 0._rk8 ) then
          if ( ctype(c) == icol_roof ) then
            albsn_roof(fl,1) = snal0
            albsn_roof(fl,2) = snal1
          else if ( ctype(c) == icol_road_imperv ) then
            albsn_improad(fl,1) = snal0
            albsn_improad(fl,2) = snal1
          else if ( ctype(c) == icol_road_perv ) then
            albsn_perroad(fl,1) = snal0
            albsn_perroad(fl,2) = snal1
          end if
        else
          if ( ctype(c) == icol_roof ) then
            albsn_roof(fl,1) = 0._rk8
            albsn_roof(fl,2) = 0._rk8
          else if ( ctype(c) == icol_road_imperv ) then
            albsn_improad(fl,1) = 0._rk8
            albsn_improad(fl,2) = 0._rk8
          else if ( ctype(c) == icol_road_perv ) then
            albsn_perroad(fl,1) = 0._rk8
            albsn_perroad(fl,2) = 0._rk8
          end if
        end if
      end do
    end do
  end subroutine UrbanSnowAlbedo
  !
  ! Solar fluxes absorbed and reflected by roof and canyon (walls, road).
  ! Also net and upward longwave fluxes.
  !
  subroutine UrbanRadiation (lbl, ubl, lbp, ubp, &
                             num_nourbanl, filter_nourbanl, &
                             num_urbanl, filter_urbanl, &
                             num_urbanp, filter_urbanp)
    use mod_clm_type, only : clm3
    use mod_clm_varcon, only : spval, icol_roof, icol_sunwall, icol_shadewall, &
              icol_road_perv, icol_road_imperv
    use mod_clm_varcon, only : tfrz  ! To use new constant..
    use mod_clm_atmlnd, only : clm_a2l
    implicit none
    integer(ik4),  intent(in) :: lbl, ubl  ! landunit-index bounds
    integer(ik4),  intent(in) :: lbp, ubp  ! pft-index bounds
    integer(ik4), intent(in) :: num_nourbanl ! number of non-urban landunits
    integer(ik4), intent(in) :: num_urbanl   ! number of urban landunits
    integer(ik4), intent(in) :: num_urbanp   ! number of urban pfts
    ! non-urban lnd filter
    integer(ik4), intent(in) :: filter_nourbanl(ubl-lbl+1)
    integer(ik4), intent(in) :: filter_urbanl(ubl-lbl+1) ! urban lnd filter
    integer(ik4), intent(in) :: filter_urbanp(ubp-lbp+1) ! urban pft filter

    ! ratio of building height to street width
    real(rk8), pointer, contiguous :: canyon_hwr(:)
    ! weight of pervious road wrt total road
    real(rk8), pointer, contiguous :: wtroad_perv(:)
    real(rk8), pointer, contiguous :: em_roof(:)     ! roof emissivity
    real(rk8), pointer, contiguous :: em_improad(:)  ! impervious road emissivity
    real(rk8), pointer, contiguous :: em_perroad(:)  ! pervious road emissivity
    real(rk8), pointer, contiguous :: em_wall(:)     ! wall emissivity

    integer(ik4), pointer, contiguous :: pgridcell(:)  ! gridcell of corresponding pft
    integer(ik4), pointer, contiguous :: pcolumn(:)    ! column of corresponding pft
    integer(ik4), pointer, contiguous :: lgridcell(:)  ! gridcell of corresponding landunit
    integer(ik4), pointer, contiguous :: ctype(:)      ! column type
    integer(ik4), pointer, contiguous :: coli(:)   ! beginning column index for landunit
    integer(ik4), pointer, contiguous :: colf(:)   ! ending column index for landunit
    integer(ik4), pointer, contiguous :: pfti(:)   ! beginning pfti index for landunit
    integer(ik4), pointer, contiguous :: pftf(:)   ! ending pftf index for landunit
    real(rk8), pointer, contiguous :: londeg(:)     ! longitude (degrees)
    ! downward infrared (longwave) radiation (W/m**2)
    real(rk8), pointer, contiguous :: forc_lwrad(:)
    ! direct beam radiation  (vis=forc_sols, nir=forc_soll ) (W/m**2)
    real(rk8), pointer, contiguous :: forc_solad(:,:)
    ! diffuse beam radiation (vis=forc_sols, nir=forc_soll ) (W/m**2)
    real(rk8), pointer, contiguous :: forc_solai(:,:)
    ! incident solar radiation (W/m**2)
    real(rk8), pointer, contiguous :: forc_solar(:)
    real(rk8), pointer, contiguous :: albd(:,:)    ! surface albedo (direct)
    real(rk8), pointer, contiguous :: albi(:,:)    ! surface albedo (diffuse)
    real(rk8), pointer, contiguous :: t_grnd(:)    ! ground temperature (K)
    ! fraction of ground covered by snow (0 to 1)
    real(rk8), pointer, contiguous :: frac_sno(:)
    ! 2 m height surface air temperature (K)
    real(rk8), pointer, contiguous :: t_ref2m(:)
    real(rk8), pointer, contiguous :: vf_sr(:)  ! view factor of sky for road
    real(rk8), pointer, contiguous :: vf_wr(:)  ! view factor of one wall for road
    real(rk8), pointer, contiguous :: vf_sw(:)  ! view factor of sky for one wall
    real(rk8), pointer, contiguous :: vf_rw(:)  ! view factor of road for one wall
    real(rk8), pointer, contiguous :: vf_ww(:)  ! view factor of opposing wall for one wall
    ! direct  solar absorbed by roof per unit ground area per unit incident flux
    real(rk8), pointer, contiguous :: sabs_roof_dir(:,:)
    ! diffuse solar absorbed by roof per unit ground area per unit incident flux
    real(rk8), pointer, contiguous :: sabs_roof_dif(:,:)
    ! direct  solar absorbed by sunwall per unit wall area per unit incident flx
    real(rk8), pointer, contiguous :: sabs_sunwall_dir(:,:)
    ! diffuse solar absorbed by sunwall per unit wall area per unit incident flx
    real(rk8), pointer, contiguous :: sabs_sunwall_dif(:,:)
    ! direct  solar absorbed by shadewall per unit wall area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_shadewall_dir(:,:)
    ! diffuse solar absorbed by shadewall per unit wall area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_shadewall_dif(:,:)
    ! direct solar absorbed by imperv road per unit grnd area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_improad_dir(:,:)
    ! diffuse solar absorbed by imperv road per unit grnd area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_improad_dif(:,:)
    ! direct solar absorbed by perv road per unit grnd area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_perroad_dir(:,:)
    ! diffuse solar absorbed by perv road per unit grnd area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_perroad_dif(:,:)

    ! solar radiation absorbed by ground (W/m**2)
    real(rk8), pointer, contiguous :: sabg(:)
    ! solar radiation absorbed by vegetation (W/m**2)
    real(rk8), pointer, contiguous :: sabv(:)
    ! solar radiation absorbed (total) (W/m**2)
    real(rk8), pointer, contiguous :: fsa(:)
    ! urban solar radiation absorbed (total) (W/m**2)
    real(rk8), pointer, contiguous :: fsa_u(:)
    ! solar radiation reflected (total) (W/m**2)
    real(rk8), pointer, contiguous :: fsr(:)
    ! incident direct beam vis solar radiation (W/m**2)
    real(rk8), pointer, contiguous :: fsds_vis_d(:)
    ! incident direct beam nir solar radiation (W/m**2)
    real(rk8), pointer, contiguous :: fsds_nir_d(:)
    ! incident diffuse vis solar radiation (W/m**2)
    real(rk8), pointer, contiguous :: fsds_vis_i(:)
    ! incident diffuse nir solar radiation (W/m**2)
    real(rk8), pointer, contiguous :: fsds_nir_i(:)
    ! reflected direct beam vis solar radiation (W/m**2)
    real(rk8), pointer, contiguous :: fsr_vis_d(:)
    ! reflected direct beam nir solar radiation (W/m**2)
    real(rk8), pointer, contiguous :: fsr_nir_d(:)
    ! reflected diffuse vis solar radiation (W/m**2)
    real(rk8), pointer, contiguous :: fsr_vis_i(:)
    ! reflected diffuse nir solar radiation (W/m**2)
    real(rk8), pointer, contiguous :: fsr_nir_i(:)
    ! incident direct beam vis solar rad at local noon (W/m**2)
    real(rk8), pointer, contiguous :: fsds_vis_d_ln(:)
    ! incident diffuse beam vis solar rad at local noon (W/m**2)
    real(rk8), pointer, contiguous :: fsds_vis_i_ln(:)
    ! absorbed par by vegetation at local noon (W/m**2)
    real(rk8), pointer, contiguous :: parveg_ln(:)
    ! incident direct beam nir solar rad at local noon (W/m**2)
    real(rk8), pointer, contiguous :: fsds_nir_d_ln(:)
    ! reflected direct beam vis solar rad at local noon (W/m**2)
    real(rk8), pointer, contiguous :: fsr_vis_d_ln(:)
    ! reflected direct beam nir solar rad at local noon (W/m**2)
    real(rk8), pointer, contiguous :: fsr_nir_d_ln(:)
    ! emitted infrared (longwave) radiation (W/m**2)
    real(rk8), pointer, contiguous :: eflx_lwrad_out(:)
    ! net infrared (longwave) rad (W/m**2) [+ = to atm]
    real(rk8), pointer, contiguous :: eflx_lwrad_net(:)
    ! urban net infrared (longwave) rad (W/m**2) [+ = to atm]
    real(rk8), pointer, contiguous :: eflx_lwrad_net_u(:)

    integer(ik4)  :: fp,fl,p,c,l,g  ! indices
    integer(ik4)  :: local_secp1    ! seconds into current date in local time
    real(rk8) :: dtime              ! land model time step (sec)
    integer(ik4)  :: secs           ! seconds into current date

    ! snow emissivity (should use value from Biogeophysics1)
    real(rk8), parameter :: snoem  = 0.97_rk8

    ! net (outgoing-incoming) longwave radiation (per unit
    ! ground area), roof (W/m**2)
    real(rk8) :: lwnet_roof(num_urbanl)
    ! net (outgoing-incoming) longwave radiation (per unit
    ! ground area), impervious road (W/m**2)
    real(rk8) :: lwnet_improad(num_urbanl)
    ! net (outgoing-incoming) longwave radiation (per unit
    ! ground area), pervious road (W/m**2)
    real(rk8) :: lwnet_perroad(num_urbanl)
    ! net (outgoing-incoming) longwave radiation (per unit
    ! wall area), sunlit wall (W/m**2)
    real(rk8) :: lwnet_sunwall(num_urbanl)
    ! net (outgoing-incoming) longwave radiation (per unit
    ! wall area), shaded wall (W/m**2)
    real(rk8) :: lwnet_shadewall(num_urbanl)
    ! net (outgoing-incoming) longwave radiation for canyon,
    ! per unit ground area (W/m**2)
    real(rk8) :: lwnet_canyon(num_urbanl)
    ! upward longwave radiation (per unit ground area), roof (W/m**2)
    real(rk8) :: lwup_roof(num_urbanl)
    ! upward longwave radiation (per unit ground area), impervious road (W/m**2)
    real(rk8) :: lwup_improad(num_urbanl)
    ! upward longwave radiation (per unit ground area), pervious road (W/m**2)
    real(rk8) :: lwup_perroad(num_urbanl)
    ! upward longwave radiation, (per unit wall area), sunlit wall (W/m**2)
    real(rk8) :: lwup_sunwall(num_urbanl)
    ! upward longwave radiation, (per unit wall area), shaded wall (W/m**2)
    real(rk8) :: lwup_shadewall(num_urbanl)
    ! upward longwave radiation for canyon, per unit ground area (W/m**2)
    real(rk8) :: lwup_canyon(num_urbanl)
    real(rk8) :: t_roof(num_urbanl)      ! roof temperature (K)
    real(rk8) :: t_improad(num_urbanl)   ! imppervious road temperature (K)
    real(rk8) :: t_perroad(num_urbanl)   ! pervious road temperature (K)
    real(rk8) :: t_sunwall(num_urbanl)   ! sunlit wall temperature (K)
    real(rk8) :: t_shadewall(num_urbanl) ! shaded wall temperature (K)
    ! atmospheric downward longwave radiation (W/m**2)
    real(rk8) :: lwdown(num_urbanl)
    ! roof emissivity with snow effects
    real(rk8) :: em_roof_s(num_urbanl)
    ! impervious road emissivity with snow effects
    real(rk8) :: em_improad_s(num_urbanl)
    ! pervious road emissivity with snow effects
    real(rk8) :: em_perroad_s(num_urbanl)

    ! Assign pointers into module urban

    if ( num_urbanl > 0 ) then
      canyon_hwr         => urban%canyon_hwr
      wtroad_perv        => urban%wtroad_perv
      em_roof            => urban%em_roof
      em_improad         => urban%em_improad
      em_perroad         => urban%em_perroad
      em_wall            => urban%em_wall
    else
      canyon_hwr         => null( )
      wtroad_perv        => null( )
      em_roof            => null( )
      em_improad         => null( )
      em_perroad         => null( )
      em_wall            => null( )
    end if

    ! Assign local pointers to multi-level derived type members (gridcell level)

    londeg        => clm3%g%londeg
    forc_solad    => clm_a2l%forc_solad
    forc_solai    => clm_a2l%forc_solai
    forc_solar    => clm_a2l%forc_solar
    forc_lwrad    => clm_a2l%forc_lwrad

    ! Assign local pointers to derived type members (landunit level)

    pfti           => clm3%g%l%pfti
    pftf           => clm3%g%l%pftf
    coli           => clm3%g%l%coli
    colf           => clm3%g%l%colf
    lgridcell      => clm3%g%l%gridcell
    vf_sr          => clm3%g%l%lps%vf_sr
    vf_wr          => clm3%g%l%lps%vf_wr
    vf_sw          => clm3%g%l%lps%vf_sw
    vf_rw          => clm3%g%l%lps%vf_rw
    vf_ww          => clm3%g%l%lps%vf_ww
    sabs_roof_dir      => clm3%g%l%lps%sabs_roof_dir
    sabs_roof_dif      => clm3%g%l%lps%sabs_roof_dif
    sabs_sunwall_dir   => clm3%g%l%lps%sabs_sunwall_dir
    sabs_sunwall_dif   => clm3%g%l%lps%sabs_sunwall_dif
    sabs_shadewall_dir => clm3%g%l%lps%sabs_shadewall_dir
    sabs_shadewall_dif => clm3%g%l%lps%sabs_shadewall_dif
    sabs_improad_dir   => clm3%g%l%lps%sabs_improad_dir
    sabs_improad_dif   => clm3%g%l%lps%sabs_improad_dif
    sabs_perroad_dir   => clm3%g%l%lps%sabs_perroad_dir
    sabs_perroad_dif   => clm3%g%l%lps%sabs_perroad_dif

    ! Assign local pointers to derived type members (column level)

    ctype          => clm3%g%l%c%itype
    t_grnd         => clm3%g%l%c%ces%t_grnd
    frac_sno       => clm3%g%l%c%cps%frac_sno

    ! Assign local pointers to derived type members (pft level)

    pgridcell      => clm3%g%l%c%p%gridcell
    pcolumn        => clm3%g%l%c%p%column
    albd           => clm3%g%l%c%p%pps%albd
    albi           => clm3%g%l%c%p%pps%albi
    sabg           => clm3%g%l%c%p%pef%sabg
    sabv           => clm3%g%l%c%p%pef%sabv
    fsa            => clm3%g%l%c%p%pef%fsa
    fsa_u          => clm3%g%l%c%p%pef%fsa_u
    fsr            => clm3%g%l%c%p%pef%fsr
    fsds_vis_d     => clm3%g%l%c%p%pef%fsds_vis_d
    fsds_nir_d     => clm3%g%l%c%p%pef%fsds_nir_d
    fsds_vis_i     => clm3%g%l%c%p%pef%fsds_vis_i
    fsds_nir_i     => clm3%g%l%c%p%pef%fsds_nir_i
    fsr_vis_d      => clm3%g%l%c%p%pef%fsr_vis_d
    fsr_nir_d      => clm3%g%l%c%p%pef%fsr_nir_d
    fsr_vis_i      => clm3%g%l%c%p%pef%fsr_vis_i
    fsr_nir_i      => clm3%g%l%c%p%pef%fsr_nir_i
    fsds_vis_d_ln  => clm3%g%l%c%p%pef%fsds_vis_d_ln
    fsds_nir_d_ln  => clm3%g%l%c%p%pef%fsds_nir_d_ln
    fsds_vis_i_ln  => clm3%g%l%c%p%pef%fsds_vis_i_ln
    parveg_ln      => clm3%g%l%c%p%pef%parveg_ln
    fsr_vis_d_ln   => clm3%g%l%c%p%pef%fsr_vis_d_ln
    fsr_nir_d_ln   => clm3%g%l%c%p%pef%fsr_nir_d_ln
    eflx_lwrad_out => clm3%g%l%c%p%pef%eflx_lwrad_out
    eflx_lwrad_net => clm3%g%l%c%p%pef%eflx_lwrad_net
    eflx_lwrad_net_u => clm3%g%l%c%p%pef%eflx_lwrad_net_u
    t_ref2m        => clm3%g%l%c%p%pes%t_ref2m

    ! Define fields that appear on the restart file for non-urban landunits

    do concurrent ( fl = 1:num_nourbanl )
      l = filter_nourbanl(fl)
      sabs_roof_dir(l,:) = spval
      sabs_roof_dif(l,:) = spval
      sabs_sunwall_dir(l,:) = spval
      sabs_sunwall_dif(l,:) = spval
      sabs_shadewall_dir(l,:) = spval
      sabs_shadewall_dif(l,:) = spval
      sabs_improad_dir(l,:) = spval
      sabs_improad_dif(l,:) = spval
      sabs_perroad_dir(l,:) = spval
      sabs_perroad_dif(l,:) = spval
      vf_sr(l) = spval
      vf_wr(l) = spval
      vf_sw(l) = spval
      vf_rw(l) = spval
      vf_ww(l) = spval
    end do

    ! Set input forcing fields
    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)
      g = lgridcell(l)

      ! Need to set the following temperatures to some defined value even if it
      ! does not appear in the urban landunit for the net_longwave computation

      t_roof(fl)      = 19._rk8 + tfrz
      t_sunwall(fl)   = 19._rk8 + tfrz
      t_shadewall(fl) = 19._rk8 + tfrz
      t_improad(fl)   = 19._rk8 + tfrz
      t_perroad(fl)   = 19._rk8 + tfrz

      ! Initial assignment of emissivity
      em_roof_s(fl) = em_roof(fl)
      em_improad_s(fl) = em_improad(fl)
      em_perroad_s(fl) = em_perroad(fl)

      ! Set urban temperatures and emissivity including snow effects.
      !$acc loop seq
      do c = coli(l),colf(l)
        if (ctype(c) == icol_roof       )  then
          t_roof(fl)      = t_grnd(c)
          em_roof_s(fl) = em_roof(fl)*(1._rk8-frac_sno(c)) + snoem*frac_sno(c)
        else if (ctype(c) == icol_road_imperv) then
          t_improad(fl)   = t_grnd(c)
          em_improad_s(fl) = em_improad(fl) * &
                  (1._rk8-frac_sno(c)) + snoem*frac_sno(c)
        else if (ctype(c) == icol_road_perv  ) then
          t_perroad(fl)   = t_grnd(c)
          em_perroad_s(fl) = em_perroad(fl) * &
                  (1._rk8-frac_sno(c)) + snoem*frac_sno(c)
        else if (ctype(c) == icol_sunwall    ) then
          t_sunwall(fl)   = t_grnd(c)
        else if (ctype(c) == icol_shadewall  ) then
          t_shadewall(fl) = t_grnd(c)
        end if
      end do
      lwdown(fl) = forc_lwrad(g)
    end do

    ! Net longwave radiation for road and both walls in urban canyon
    ! allowing for multiple re-emission

    if ( num_urbanl > 0 ) then
      call net_longwave (lbl, ubl, num_urbanl, filter_urbanl, canyon_hwr, &
              wtroad_perv, lwdown, em_roof_s, em_improad_s, em_perroad_s, &
              em_wall, t_roof, t_improad, t_perroad, t_sunwall, t_shadewall, &
              lwnet_roof, lwnet_improad, lwnet_perroad, lwnet_sunwall, &
              lwnet_shadewall, lwnet_canyon, lwup_roof, lwup_improad, &
              lwup_perroad, lwup_sunwall, lwup_shadewall, lwup_canyon)
    end if

    dtime = int(dtsrf,ik4)
    secs = int(nextdate%second_of_day,ik4)

    ! Determine clmtype variables needed for history output and
    ! communication with atm
    ! Loop over urban pfts

    do concurrent ( fp = 1:num_urbanp )
      p = filter_urbanp(fp)
      g = pgridcell(p)

      local_secp1 = int(secs + nint((londeg(g)/degpsec)/dtime)*dtime, ik4)
      local_secp1 = mod(local_secp1,isecspday)

      ! Solar incident

      fsds_vis_d(p) = forc_solad(g,1)
      fsds_nir_d(p) = forc_solad(g,2)
      fsds_vis_i(p) = forc_solai(g,1)
      fsds_nir_i(p) = forc_solai(g,2)
      ! Determine local noon incident solar
      if ( local_secp1 == noonsec ) then
        fsds_vis_d_ln(p) = forc_solad(g,1)
        fsds_nir_d_ln(p) = forc_solad(g,2)
        fsds_vis_i_ln(p) = forc_solai(g,1)
        parveg_ln(p)     = 0._rk8
      else
        fsds_vis_d_ln(p) = spval
        fsds_nir_d_ln(p) = spval
        fsds_vis_i_ln(p) = spval
        parveg_ln(p)     = spval
      end if

      ! Solar reflected
      ! per unit ground area (roof, road) and per unit wall area
      ! (sunwall, shadewall)

      fsr_vis_d(p) = albd(p,1) * forc_solad(g,1)
      fsr_nir_d(p) = albd(p,2) * forc_solad(g,2)
      fsr_vis_i(p) = albi(p,1) * forc_solai(g,1)
      fsr_nir_i(p) = albi(p,2) * forc_solai(g,2)

      ! Determine local noon reflected solar
      if ( local_secp1 == noonsec ) then
        fsr_vis_d_ln(p) = fsr_vis_d(p)
        fsr_nir_d_ln(p) = fsr_nir_d(p)
      else
        fsr_vis_d_ln(p) = spval
        fsr_nir_d_ln(p) = spval
      end if
      fsr(p) = fsr_vis_d(p) + fsr_nir_d(p) + fsr_vis_i(p) + fsr_nir_i(p)
    end do

    ! Loop over urban landunits

    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)
      g = lgridcell(l)

      ! Solar absorbed and longwave out and net
      ! per unit ground area (roof, road) and per unit wall area
      ! (sunwall, shadewall)
      ! Each urban pft has its own column - this is used in the logic below
      !$acc loop seq
      do p = pfti(l), pftf(l)
        c = pcolumn(p)
        if ( ctype(c) == icol_roof ) then
          eflx_lwrad_out(p) = lwup_roof(fl)
          eflx_lwrad_net(p) = lwnet_roof(fl)
          eflx_lwrad_net_u(p) = lwnet_roof(fl)
          sabg(p) = sabs_roof_dir(l,1)*forc_solad(g,1) + &
                    sabs_roof_dif(l,1)*forc_solai(g,1) + &
                    sabs_roof_dir(l,2)*forc_solad(g,2) + &
                    sabs_roof_dif(l,2)*forc_solai(g,2)
        else if ( ctype(c) == icol_sunwall ) then
          eflx_lwrad_out(p) = lwup_sunwall(fl)
          eflx_lwrad_net(p) = lwnet_sunwall(fl)
          eflx_lwrad_net_u(p) = lwnet_sunwall(fl)
          sabg(p) = sabs_sunwall_dir(l,1)*forc_solad(g,1) + &
                    sabs_sunwall_dif(l,1)*forc_solai(g,1) + &
                    sabs_sunwall_dir(l,2)*forc_solad(g,2) + &
                    sabs_sunwall_dif(l,2)*forc_solai(g,2)
        else if ( ctype(c) == icol_shadewall ) then
          eflx_lwrad_out(p) = lwup_shadewall(fl)
          eflx_lwrad_net(p) = lwnet_shadewall(fl)
          eflx_lwrad_net_u(p) = lwnet_shadewall(fl)
          sabg(p) = sabs_shadewall_dir(l,1)*forc_solad(g,1) + &
                    sabs_shadewall_dif(l,1)*forc_solai(g,1) + &
                    sabs_shadewall_dir(l,2)*forc_solad(g,2) + &
                    sabs_shadewall_dif(l,2)*forc_solai(g,2)
        else if ( ctype(c) == icol_road_perv ) then
          eflx_lwrad_out(p) = lwup_perroad(fl)
          eflx_lwrad_net(p) = lwnet_perroad(fl)
          eflx_lwrad_net_u(p) = lwnet_perroad(fl)
          sabg(p) = sabs_perroad_dir(l,1)*forc_solad(g,1) + &
                    sabs_perroad_dif(l,1)*forc_solai(g,1) + &
                    sabs_perroad_dir(l,2)*forc_solad(g,2) + &
                    sabs_perroad_dif(l,2)*forc_solai(g,2)
        else if ( ctype(c) == icol_road_imperv ) then
          eflx_lwrad_out(p) = lwup_improad(fl)
          eflx_lwrad_net(p) = lwnet_improad(fl)
          eflx_lwrad_net_u(p) = lwnet_improad(fl)
          sabg(p) = sabs_improad_dir(l,1)*forc_solad(g,1) + &
                    sabs_improad_dif(l,1)*forc_solai(g,1) + &
                    sabs_improad_dir(l,2)*forc_solad(g,2) + &
                    sabs_improad_dif(l,2)*forc_solai(g,2)
        end if
        sabv(p)   = 0._rk8
        fsa(p)    = sabv(p) + sabg(p)
        fsa_u(p)  = fsa(p)

      end do   ! end loop over urban pfts

    end do ! end loop over urban landunits

  end subroutine UrbanRadiation
  !
  ! View factors for road and one wall
  !                                                    WALL    |
  !              ROAD                                          |
  !                                                     wall   |
  !      -----\          /-----   -             -  |\----------/
  !          | \  vsr   / |       |         r   |  | \  vww   /   s
  !          |  \      /  |       h         o   w  |  \      /    k
  !    wall  |   \    /   | wall  |         a   |  |   \    /     y
  !          |vwr \  / vwr|       |         d   |  |vrw \  / vsw
  !          ------\/------       -             -  |-----\/-----
  !               road                                  wall   |
  !          <----- w ---->                                    |
  !                                                <---- h --->|
  !
  ! vsr = view factor of sky for road
  ! vrw = view factor of road for wall
  ! vwr = view factor of one wall for road
  ! vww = view factor of opposing wall for wall
  ! vsw = view factor of sky for wall
  ! vsr + vwr + vwr = 1
  ! vrw + vww + vsw = 1
  !
  ! Source:
  ! Masson, V. (2000)
  !   A physically-based scheme for the urban energy budget in
  !   atmospheric models. Boundary-Layer Meteorology 94:357-397
  !
  subroutine view_factor (lbl, ubl, num_urbanl, filter_urbanl, canyon_hwr)
    use mod_clm_type, only : clm3
    implicit none
    integer(ik4),  intent(in) :: lbl, ubl   ! landunit-index bounds
    integer(ik4), intent(in)  :: num_urbanl ! number of urban landunits
    ! urban landunit filter
    integer(ik4), intent(in)  :: filter_urbanl(ubl-lbl+1)
    ! ratio of building height to street width
    real(rk8), intent(in)  :: canyon_hwr(num_urbanl)

    real(rk8), pointer, contiguous :: vf_sr(:)  ! view factor of sky for road
    real(rk8), pointer, contiguous :: vf_wr(:)  ! view factor of one wall for road
    real(rk8), pointer, contiguous :: vf_sw(:)  ! view factor of sky for one wall
    real(rk8), pointer, contiguous :: vf_rw(:)  ! view factor of road for one wall
    real(rk8), pointer, contiguous :: vf_ww(:)  ! view factor of opposing wall for one wall

    integer(ik4) :: l, fl   ! indices
    real(rk8) :: vsum, rwsum(2)    ! sum of view factors for wall or road
    logical :: rwerr(2)

    ! Assign landunit level pointer

    vf_sr  => clm3%g%l%lps%vf_sr
    vf_wr  => clm3%g%l%lps%vf_wr
    vf_sw  => clm3%g%l%lps%vf_sw
    vf_rw  => clm3%g%l%lps%vf_rw
    vf_ww  => clm3%g%l%lps%vf_ww

    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)

      ! road -- sky view factor -> 1 as building height -> 0
      ! and -> 0 as building height -> infinity

      vf_sr(l) = sqrt(canyon_hwr(fl)**2 + 1._rk8) - canyon_hwr(fl)
      vf_wr(l) = 0.5_rk8 * (1._rk8 - vf_sr(l))

      ! one wall -- sky view factor -> 0.5 as building height -> 0
      ! and -> 0 as building height -> infinity

      vf_sw(l) = 0.5_rk8 * (canyon_hwr(fl) + &
                 1._rk8 - sqrt(canyon_hwr(fl)**2+1._rk8)) / canyon_hwr(fl)
      vf_rw(l) = vf_sw(l)
      vf_ww(l) = 1._rk8 - vf_sw(l) - vf_rw(l)
    end do

    ! error check -- make sure view factor sums to one for road and wall

    rwerr = .false.
    !$acc parallel loop gang vector copy(rwerr) copyout(rwsum)
    do fl = 1, num_urbanl
      l = filter_urbanl(fl)
      vsum = vf_sr(l) + 2._rk8*vf_wr(l)
      if ( abs(vsum-1._rk8) > 1.e-6_rk8 ) then
        rwerr(1) = .true.
        rwsum(1) = vsum
      end if
      vsum = vf_sw(l) + vf_rw(l) + vf_ww(l)
      if ( abs(vsum-1._rk8) > 1.e-6_rk8 ) then
        rwerr(2) = .true.
        rwsum(2) = vsum
      end if
    end do
    if ( rwerr(1) ) then
      write (stderr,*) 'urban road view factor error',rwsum(1)
      write (stderr,*) 'clm model is stopping'
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if
    if ( rwerr(2) ) then
      write (stderr,*) 'urban wall view factor error',rwsum(2)
      write (stderr,*) 'clm model is stopping'
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if
  end subroutine view_factor
  !
  ! Direct beam solar radiation incident on walls and road in urban canyon
  !
  !                           Sun
  !                            /
  !             roof          /
  !            ------        /---            -
  !                 |       / |              |
  !    sunlit wall  |      /  | shaded wall  h
  !                 |     /   |              |
  !                 -----/-----              -
  !                    road
  !                 <--- w --->
  !
  ! Method:
  ! Road          = Horizontal surface. Account for shading by wall.
  !                 Integrate over all canyon orientations
  ! Wall (sunlit) = Adjust horizontal radiation for 90 degree surface.
  !                 Account for shading by opposing wall.
  !                 Integrate over all canyon orientations
  ! Wall (shaded) = 0
  !
  ! Conservation check:
  !     Total incoming direct beam (sdir) = sdir_road +
  !                        (sdir_shadewall + sdir_sunwall)*canyon_hwr
  ! Multiplication by canyon_hwr scales wall fluxes (per unit wall area)
  ! to per unit ground area
  !
  ! Source: Masson, V. (2000)
  ! A physically-based scheme for the urban energy budget in
  ! atmospheric models. Boundary-Layer Meteorology 94:357-397
  !
  ! This analytical solution from Masson (2000) agrees with the numerical
  ! solution to within 0.6 W/m**2 for sdir = 1000 W/m**2 and for all H/W
  ! from 0.1 to 10 by 0.1 and all solar zenith angles from 1 to 90 deg by 1
  !
  subroutine incident_direct (num_urbanl, canyon_hwr, coszen, &
                  zen, sdir, sdir_road, sdir_sunwall, sdir_shadewall)
    use mod_clm_varcon, only : rpi
    implicit none
    integer(ik4), intent(in)  :: num_urbanl ! number of urban landunits
    ! ratio of building height to street width
    real(rk8), intent(in)  :: canyon_hwr(num_urbanl)
    ! cosine solar zenith angle
    real(rk8), intent(in)  :: coszen(num_urbanl)
    ! solar zenith angle (radians)
    real(rk8), intent(in)  :: zen(num_urbanl)
    ! direct beam solar radiation incident on horizontal surface
    real(rk8), intent(in)  :: sdir(num_urbanl, numrad)
    ! direct beam solar radiation incident on road per unit incident flux
    real(rk8), intent(out) :: sdir_road(num_urbanl, numrad)
    ! direct beam solar radiation (per unit wall area) incident on sunlit
    ! wall per unit incident flux
    real(rk8), intent(out) :: sdir_sunwall(num_urbanl, numrad)
    ! direct beam solar radiation (per unit wall area) incident on shaded
    ! wall per unit incident flux
    real(rk8), intent(out) :: sdir_shadewall(num_urbanl, numrad)

    integer(ik4)  :: l,i,ib             ! indices
    ! true => perform numerical check of analytical solution
    !KO logical  :: numchk = .true.
    ! true => perform numerical check of analytical solution
    logical  :: numchk = .false.
    ! critical canyon orientation for which road is no longer illuminated
    real(rk8) :: theta0(num_urbanl)
    real(rk8) :: tanzen(num_urbanl) ! tan(zenith angle)
    ! direct beam solar radiation (per unit ground area) incident on wall
    real(rk8) :: swall_projected
    real(rk8) :: err    ! energy conservation error
    real(rk8) :: err1   ! energy conservation error
    real(rk8) :: err2   ! energy conservation error
    real(rk8) :: sumr ! sum of sroad for each orientation (0 <= theta <= pi/2)
    real(rk8) :: sumw ! sum of swall for each orientation (0 <= theta <= pi/2)
    real(rk8) :: num  ! number of orientations
    real(rk8) :: theta ! canyon orientation relative to sun (0 <= theta <= pi/2)
    ! critical solar zenith angle for which sun begins to illuminate road
    real(rk8) :: zen0
    logical :: found1, found2

    do concurrent ( l = 1:num_urbanl )
      if ( coszen(l) > 0._rk8 ) then
        theta0(l) = asin(min( (1._rk8/(canyon_hwr(l) * &
                tan(max(zen(l),0.000001_rk8)))), 1._rk8 ))
        tanzen(l) = tan(zen(l))
      end if
    end do

    found1 = .false.
    found2 = .false.

    !$acc parallel loop collapse(2) gang vector copy(found1) copyout(err1)
    do ib = 1, numrad
      do l = 1, num_urbanl
        if ( coszen(l) > 0._rk8 ) then
          sdir_shadewall(l,ib) = 0._rk8

          ! incident solar radiation on wall and road integrated over all
          ! canyon orientations (0 <= theta <= pi/2)

          sdir_road(l,ib) = sdir(l,ib) * &
                  (2._rk8*theta0(l)/rpi - &
                   2.0_rk8/rpi*canyon_hwr(l)*tanzen(l)*(1._rk8-cos(theta0(l))))
          sdir_sunwall(l,ib) = 2._rk8 * sdir(l,ib) * ((1._rk8/canyon_hwr(l))* &
                  (0.5_rk8-theta0(l)/rpi) + &
                  (1._rk8/rpi)*tanzen(l)*(1._rk8-cos(theta0(l))))

          ! conservation check for road and wall. need to use wall fluxes
          ! converted to ground area

          swall_projected = (sdir_shadewall(l,ib) + &
                             sdir_sunwall(l,ib)) * canyon_hwr(l)
          err = sdir(l,ib) - (sdir_road(l,ib) + swall_projected)
          if ( abs(err) > 0.001_rk8 ) then
            found1 = .true.
            err1 = err
          end if
        else
          sdir_road(l,ib) = 0._rk8
          sdir_sunwall(l,ib) = 0._rk8
          sdir_shadewall(l,ib) = 0._rk8
        end if
      end do
    end do

    if ( found1 ) then
      write (stderr,*) &
              'urban direct beam solar radiation balance error',err1
      write (stderr,*) 'clm model is stopping'
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if

      ! numerical check of analytical solution
      ! sum sroad and swall over all canyon orientations (0 <= theta <= pi/2)

    if ( numchk ) then
      !$acc parallel loop collapse(2) gang vector copy(found1,found2) copyout(err1,err2)
      do ib = 1, numrad
        do l = 1, num_urbanl
          if ( coszen(l) > 0._rk8 ) then
            sumr = 0._rk8
            sumw = 0._rk8
            num  = 0._rk8
            !$acc loop seq
            do i = 1, 9000
              theta = i/100._rk8 * rpi/180._rk8
              zen0 = atan(1._rk8/(canyon_hwr(l)*sin(theta)))
              if ( zen(l) >= zen0 ) then
                sumr = sumr + 0._rk8
                sumw = sumw + sdir(l,ib) / canyon_hwr(l)
              else
                sumr = sumr + sdir(l,ib) * &
                        (1._rk8-canyon_hwr(l)*sin(theta)*tanzen(l))
                sumw = sumw + sdir(l,ib) * sin(theta)*tanzen(l)
              end if
              num = num + 1._rk8
            end do
            err = sumr/num - sdir_road(l,ib)
            if ( abs(err) > 0.0006_rk8 ) then
              found1 = .true.
              err1 = err
            end if
            err = sumw/num - sdir_sunwall(l,ib)
            if ( abs(err) > 0.0006_rk8 ) then
              found2 = .true.
              err2 = err
            end if
          end if
        end do
      end do

      if ( found1 ) then
        write (stderr,*) &
            'urban road incident direct beam solar radiation error', &
            err1
        call fatal(__FILE__,__LINE__,'clm now stopping')
      end if
      if ( found2 ) then
        write (stderr,*) &
            'urban wall incident direct beam solar radiation error', &
            err2
        call fatal(__FILE__,__LINE__,'clm now stopping')
      end if
    end if
  end subroutine incident_direct
  !
  ! Diffuse solar radiation incident on walls and road in urban canyon
  ! Conservation check: Total incoming diffuse
  ! (sdif) = sdif_road + (sdif_shadewall + sdif_sunwall)*canyon_hwr
  ! Multiplication by canyon_hwr scales wall fluxes (per unit wall area)
  ! to per unit ground area
  !
  subroutine incident_diffuse (lbl, ubl, num_urbanl, filter_urbanl, &
                    canyon_hwr, sdif, sdif_road, sdif_sunwall, sdif_shadewall)
    use mod_clm_type, only : clm3
    implicit none
    integer(ik4),  intent(in)  :: lbl, ubl   ! landunit-index bounds
    integer(ik4), intent(in)  :: num_urbanl  ! number of urban landunits
    ! urban landunit filter
    integer(ik4), intent(in)  :: filter_urbanl(ubl-lbl+1)
    ! ratio of building height to street width
    real(rk8), intent(in)  :: canyon_hwr(num_urbanl)
    ! diffuse solar radiation incident on horizontal surface
    real(rk8), intent(in)  :: sdif(num_urbanl, numrad)
    ! diffuse solar radiation incident on road
    real(rk8), intent(out) :: sdif_road(num_urbanl, numrad)
    ! diffuse solar radiation (per unit wall area) incident on sunlit wall
    real(rk8), intent(out) :: sdif_sunwall(num_urbanl, numrad)
    ! diffuse solar radiation (per unit wall area) incident on shaded wall
    real(rk8), intent(out) :: sdif_shadewall(num_urbanl, numrad)

    real(rk8), pointer, contiguous :: vf_sr(:)     ! view factor of sky for road
    real(rk8), pointer, contiguous :: vf_sw(:)     ! view factor of sky for one wall

    integer(ik4)  :: l, fl, ib       ! indices
    real(rk8) :: err ! energy conservation error (W/m**2)
    real(rk8) :: fnd_err
    ! diffuse solar radiation (per unit ground area) incident on wall (W/m**2)
    real(rk8) :: swall_projected
    logical :: found

    ! Assign landunit level pointer

    vf_sr              => clm3%g%l%lps%vf_sr
    vf_sw              => clm3%g%l%lps%vf_sw

    found = .false.
    !$acc parallel loop collapse(2) gang vector copy(found) copyout(fnd_err)
    do ib = 1, numrad
      ! diffuse solar and conservation check.
      ! need to convert wall fluxes to ground area
      do fl = 1, num_urbanl
        l = filter_urbanl(fl)
        sdif_road(fl,ib)      = sdif(fl,ib) * vf_sr(l)
        sdif_sunwall(fl,ib)   = sdif(fl,ib) * vf_sw(l)
        sdif_shadewall(fl,ib) = sdif(fl,ib) * vf_sw(l)

        swall_projected = (sdif_shadewall(fl,ib) + &
                           sdif_sunwall(fl,ib)) * canyon_hwr(fl)
        err = sdif(fl,ib) - (sdif_road(fl,ib) + swall_projected)
        if ( abs(err) > 0.001_rk8 ) then
          found = .true.
          fnd_err = err
        end if
      end do
    end do

    ! error check
    if ( found ) then
      write (stderr,*) 'urban diffuse solar radiation balance error',fnd_err
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if
  end subroutine incident_diffuse
  !
  ! Solar radiation absorbed by road and both walls in urban canyon allowing
  ! for multiple reflection.
  !
  subroutine net_solar (lbl, ubl, num_urbanl, filter_urbanl, coszen, &
                  canyon_hwr, wtroad_perv, sdir, sdif, alb_improad_dir, &
                  alb_perroad_dir, alb_wall_dir, alb_roof_dir, &
                  alb_improad_dif, alb_perroad_dif, alb_wall_dif, &
                  alb_roof_dif, sdir_road, sdir_sunwall, sdir_shadewall,  &
                  sdif_road, sdif_sunwall, sdif_shadewall,  &
                  sref_improad_dir, sref_perroad_dir, sref_sunwall_dir, &
                  sref_shadewall_dir, sref_roof_dir, &
                  sref_improad_dif, sref_perroad_dif, sref_sunwall_dif, &
                  sref_shadewall_dif, sref_roof_dif)
    use mod_clm_type, only : clm3
    implicit none
    integer(ik4),  intent(in)  :: lbl, ubl   ! landunit-index bounds
    integer(ik4), intent(in)  :: num_urbanl  ! number of urban landunits
    ! urban landunit filter
    integer(ik4), intent(in)  :: filter_urbanl(ubl-lbl+1)
    real(rk8), intent(in)  :: coszen(num_urbanl)  ! cosine solar zenith angle
    ! ratio of building height to street width
    real(rk8), intent(in)  :: canyon_hwr(num_urbanl)
    ! weight of pervious road wrt total road
    real(rk8), intent(in)  :: wtroad_perv(num_urbanl)
    ! direct beam solar radiation incident on horizontal surface
    real(rk8), intent(in)  :: sdir(num_urbanl, numrad)
    ! diffuse solar radiation on horizontal surface
    real(rk8), intent(in)  :: sdif(num_urbanl, numrad)
    ! direct impervious road albedo
    real(rk8), intent(in)  :: alb_improad_dir(num_urbanl, numrad)
    ! direct pervious road albedo
    real(rk8), intent(in)  :: alb_perroad_dir(num_urbanl, numrad)
    ! direct  wall albedo
    real(rk8), intent(in)  :: alb_wall_dir(num_urbanl, numrad)
    ! direct  roof albedo
    real(rk8), intent(in)  :: alb_roof_dir(num_urbanl, numrad)
    ! diffuse impervious road albedo
    real(rk8), intent(in)  :: alb_improad_dif(num_urbanl, numrad)
    ! diffuse pervious road albedo
    real(rk8), intent(in)  :: alb_perroad_dif(num_urbanl, numrad)
    ! diffuse wall albedo
    real(rk8), intent(in)  :: alb_wall_dif(num_urbanl, numrad)
    ! diffuse roof albedo
    real(rk8), intent(in)  :: alb_roof_dif(num_urbanl, numrad)
    ! direct beam solar radiation incident on road per unit incident flux
    real(rk8), intent(in)  :: sdir_road(num_urbanl, numrad)
    ! direct beam solar radiation (per unit wall area) incident on sunlit
    ! wall per unit incident flux
    real(rk8), intent(in)  :: sdir_sunwall(num_urbanl, numrad)
    ! direct beam solar radiation (per unit wall area) incident on shaded
    ! wall per unit incident flux
    real(rk8), intent(in)  :: sdir_shadewall(num_urbanl, numrad)
    real(rk8), intent(in)  :: sdif_road(num_urbanl, numrad)
    ! diffuse solar radiation incident on road per unit incident flux
    ! diffuse solar radiation (per unit wall area) incident on sunlit
    ! wall per unit incident flux
    real(rk8), intent(in)  :: sdif_sunwall(num_urbanl, numrad)
    ! diffuse solar radiation (per unit wall area) incident on shaded
    ! wall per unit incident flux
    real(rk8), intent(in)  :: sdif_shadewall(num_urbanl, numrad)
    ! direct  solar rad reflected by impervious road (per unit ground area)
    ! per unit incident flux
    real(rk8), intent(inout) :: sref_improad_dir(num_urbanl, numrad)
    ! direct  solar rad reflected by pervious road (per unit ground area)
    ! per unit incident flux
    real(rk8), intent(inout) :: sref_perroad_dir(num_urbanl, numrad)
    ! diffuse solar rad reflected by impervious road (per unit ground area)
    ! per unit incident flux
    real(rk8), intent(inout) :: sref_improad_dif(num_urbanl, numrad)
    ! diffuse solar rad reflected by pervious road (per unit ground area)
    ! per unit incident flux
    real(rk8), intent(inout) :: sref_perroad_dif(num_urbanl, numrad)
    ! direct solar  rad reflected by sunwall (per unit wall area)
    ! per unit incident flux
    real(rk8), intent(inout) :: sref_sunwall_dir(num_urbanl, numrad)
    ! diffuse solar rad reflected by sunwall (per unit wall area)
    ! per unit incident flux
    real(rk8), intent(inout) :: sref_sunwall_dif(num_urbanl, numrad)
    ! direct solar  rad reflected by shadewall (per unit wall area)
    ! per unit incident flux
    real(rk8), intent(inout) :: sref_shadewall_dir(num_urbanl, numrad)
    ! diffuse solar rad reflected by shadewall (per unit wall area)
    ! per unit incident flux
    real(rk8), intent(inout) :: sref_shadewall_dif(num_urbanl, numrad)
    ! direct  solar rad reflected by roof (per unit ground area)
    ! per unit incident flux
    real(rk8), intent(inout) :: sref_roof_dir(num_urbanl, numrad)
    ! diffuse solar rad reflected by roof (per unit ground area)
    ! per unit incident flux
    real(rk8), intent(inout) :: sref_roof_dif(num_urbanl, numrad)

    real(rk8), pointer, contiguous :: vf_sr(:) ! view factor of sky for road
    real(rk8), pointer, contiguous :: vf_wr(:) ! view factor of one wall for road
    real(rk8), pointer, contiguous :: vf_sw(:) ! view factor of sky for one wall
    real(rk8), pointer, contiguous :: vf_rw(:) ! view factor of road for one wall
    real(rk8), pointer, contiguous :: vf_ww(:) ! view factor of opposing wall for one wall
    ! direct  solar absorbed by roof per unit ground area per unit incid flux
    real(rk8), pointer, contiguous :: sabs_roof_dir(:,:)
    ! diffuse solar absorbed by roof per unit ground area per unit incid flux
    real(rk8), pointer, contiguous :: sabs_roof_dif(:,:)
    ! direct  solar absorbed by sunwall per unit wall area per unit inci flux
    real(rk8), pointer, contiguous :: sabs_sunwall_dir(:,:)
    ! diffuse solar absorbed by sunwall per unit wall area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_sunwall_dif(:,:)
    ! direct  solar absorbed by shadewall per unit wall area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_shadewall_dir(:,:)
    ! diffuse solar absorbed by shadewall per unit wall area per unit inc flux
    real(rk8), pointer, contiguous :: sabs_shadewall_dif(:,:)
    ! direct solar absorbed by impervious road per unit ground
    ! area per unit incident flux
    real(rk8), pointer, contiguous :: sabs_improad_dir(:,:)
    ! diffuse solar absorbed by impervious road per unit ground area
    ! per unit incident flux
    real(rk8), pointer, contiguous :: sabs_improad_dif(:,:)
    ! direct solar absorbed by pervious road per unit ground area
    ! per unit incident flux
    real(rk8), pointer, contiguous :: sabs_perroad_dir(:,:)
    ! diffuse solar absorbed by pervious road per unit ground area
    ! per unit incident flux
    real(rk8), pointer, contiguous :: sabs_perroad_dif(:,:)

    ! weight of impervious road wrt total road
    real(rk8) :: wtroad_imperv(num_urbanl)
    ! direct solar rad absorbed by canyon per unit incident flux
    real(rk8) :: sabs_canyon_dir(num_urbanl)
    ! diffuse solar rad absorbed by canyon per unit incident flux
    real(rk8) :: sabs_canyon_dif(num_urbanl)
    ! direct solar reflected by canyon per unit incident flux
    real(rk8) :: sref_canyon_dir(num_urbanl)
    ! diffuse solar reflected by canyon per unit incident flux
    real(rk8) :: sref_canyon_dif(num_urbanl)

    ! absorbed direct solar for impervious road after "n"
    ! reflections per unit incident flux
    real(rk8) :: improad_a_dir(num_urbanl)
    ! absorbed diffuse solar for impervious road after "n"
    ! reflections per unit incident flux
    real(rk8) :: improad_a_dif(num_urbanl)
    ! reflected direct solar for impervious road after "n"
    ! reflections per unit incident flux
    real(rk8) :: improad_r_dir(num_urbanl)
    ! reflected diffuse solar for impervious road after "n"
    ! reflections per unit incident flux
    real(rk8) :: improad_r_dif(num_urbanl)
    ! improad_r_dir to sky per unit incident flux
    real(rk8) :: improad_r_sky_dir(num_urbanl)
    ! improad_r_dir to sunlit wall per unit incident flux
    real(rk8) :: improad_r_sunwall_dir(num_urbanl)
    ! improad_r_dir to shaded wall per unit incident flux
    real(rk8) :: improad_r_shadewall_dir(num_urbanl)
    ! improad_r_dif to sky per unit incident flux
    real(rk8) :: improad_r_sky_dif(num_urbanl)
    ! improad_r_dif to sunlit wall per unit incident flux
    real(rk8) :: improad_r_sunwall_dif(num_urbanl)
    ! improad_r_dif to shaded wall per unit incident flux
    real(rk8) :: improad_r_shadewall_dif(num_urbanl)

    ! absorbed direct solar for pervious road after "n"
    ! reflections per unit incident flux
    real(rk8) :: perroad_a_dir(num_urbanl)
    ! absorbed diffuse solar for pervious road after "n"
    ! reflections per unit incident flux
    real(rk8) :: perroad_a_dif(num_urbanl)
    ! reflected direct solar for pervious road after "n"
    ! reflections per unit incident flux
    real(rk8) :: perroad_r_dir(num_urbanl)
    ! reflected diffuse solar for pervious road after "n"
    ! reflections per unit incident flux
    real(rk8) :: perroad_r_dif(num_urbanl)
    ! perroad_r_dir to sky per unit incident flux
    real(rk8) :: perroad_r_sky_dir(num_urbanl)
    ! perroad_r_dir to sunlit wall per unit incident flux
    real(rk8) :: perroad_r_sunwall_dir(num_urbanl)
    ! perroad_r_dir to shaded wall per unit incident flux
    real(rk8) :: perroad_r_shadewall_dir(num_urbanl)
    ! perroad_r_dif to sky per unit incident flux
    real(rk8) :: perroad_r_sky_dif(num_urbanl)
    ! perroad_r_dif to sunlit wall per unit incident flux
    real(rk8) :: perroad_r_sunwall_dif(num_urbanl)
    ! perroad_r_dif to shaded wall per unit incident flux
    real(rk8) :: perroad_r_shadewall_dif(num_urbanl)

    ! absorbed direct solar for total road after "n"
    ! reflections per unit incident flux
    real(rk8) :: road_a_dir(num_urbanl)
    ! absorbed diffuse solar for total road after "n"
    ! reflections per unit incident flux
    real(rk8) :: road_a_dif(num_urbanl)
    ! reflected direct solar for total road after "n"
    ! reflections per unit incident flux
    real(rk8) :: road_r_dir(num_urbanl)
    ! reflected diffuse solar for total road after "n"
    ! reflections per unit incident flux
    real(rk8) :: road_r_dif(num_urbanl)
    ! road_r_dir to sky per unit incident flux
    real(rk8) :: road_r_sky_dir(num_urbanl)
    ! road_r_dir to sunlit wall per unit incident flux
    real(rk8) :: road_r_sunwall_dir(num_urbanl)
    ! road_r_dir to shaded wall per unit incident flux
    real(rk8) :: road_r_shadewall_dir(num_urbanl)
    ! road_r_dif to sky per unit incident flux
    real(rk8) :: road_r_sky_dif(num_urbanl)
    ! road_r_dif to sunlit wall per unit incident flux
    real(rk8) :: road_r_sunwall_dif(num_urbanl)
    ! road_r_dif to shaded wall per unit incident flux
    real(rk8) :: road_r_shadewall_dif(num_urbanl)

    ! absorbed direct solar for sunlit wall (per unit wall area)
    ! after "n" reflections per unit incident flux
    real(rk8) :: sunwall_a_dir(num_urbanl)
    ! absorbed diffuse solar for sunlit wall (per unit wall area)
    ! after "n" reflections per unit incident flux
    real(rk8) :: sunwall_a_dif(num_urbanl)
    ! reflected direct solar for sunlit wall (per unit wall area)
    ! after "n" reflections per unit incident flux
    real(rk8) :: sunwall_r_dir(num_urbanl)
    ! reflected diffuse solar for sunlit wall (per unit wall area)
    ! after "n" reflections per unit incident flux
    real(rk8) :: sunwall_r_dif(num_urbanl)
    ! sunwall_r_dir to sky per unit incident flux
    real(rk8) :: sunwall_r_sky_dir(num_urbanl)
    ! sunwall_r_dir to road per unit incident flux
    real(rk8) :: sunwall_r_road_dir(num_urbanl)
    ! sunwall_r_dir to opposing (shaded) wall per unit incident flux
    real(rk8) :: sunwall_r_shadewall_dir(num_urbanl)
    ! sunwall_r_dif to sky per unit incident flux
    real(rk8) :: sunwall_r_sky_dif(num_urbanl)
    ! sunwall_r_dif to road per unit incident flux
    real(rk8) :: sunwall_r_road_dif(num_urbanl)
    ! sunwall_r_dif to opposing (shaded) wall per unit incident flux
    real(rk8) :: sunwall_r_shadewall_dif(num_urbanl)

    ! absorbed direct solar for shaded wall (per unit wall area)
    ! after "n" reflections per unit incident flux
    real(rk8) :: shadewall_a_dir(num_urbanl)
    ! absorbed diffuse solar for shaded wall (per unit wall area)
    ! after "n" reflections per unit incident flux
    real(rk8) :: shadewall_a_dif(num_urbanl)
    ! reflected direct solar for shaded wall (per unit wall area)
    ! after "n" reflections per unit incident flux
    real(rk8) :: shadewall_r_dir(num_urbanl)
    ! reflected diffuse solar for shaded wall (per unit wall area)
    ! after "n" reflections per unit incident flux
    real(rk8) :: shadewall_r_dif(num_urbanl)
    ! shadewall_r_dir to sky per unit incident flux
    real(rk8) :: shadewall_r_sky_dir(num_urbanl)
    ! shadewall_r_dir to road per unit incident flux
    real(rk8) :: shadewall_r_road_dir(num_urbanl)
    ! shadewall_r_dir to opposing (sunlit) wall per unit incident flux
    real(rk8) :: shadewall_r_sunwall_dir(num_urbanl)
    ! shadewall_r_dif to sky per unit incident flux
    real(rk8) :: shadewall_r_sky_dif(num_urbanl)
    ! shadewall_r_dif to road per unit incident flux
    real(rk8) :: shadewall_r_road_dif(num_urbanl)
    ! shadewall_r_dif to opposing (sunlit) wall per unit incident flux
    real(rk8) :: shadewall_r_sunwall_dif(num_urbanl)

    real(rk8) :: canyon_alb_dir(num_urbanl) ! direct canyon albedo
    real(rk8) :: canyon_alb_dif(num_urbanl) ! diffuse canyon albedo

    real(rk8) :: stot(num_urbanl)           ! sum of radiative terms
    real(rk8) :: stot_dir(num_urbanl)       ! sum of direct radiative terms
    real(rk8) :: stot_dif(num_urbanl)       ! sum of diffuse radiative terms

    integer(ik4)  :: l,fl,ib            ! indices
    integer(ik4)  :: iter_dir,iter_dif  ! iteration counter
    real(rk8) :: crit                   ! convergence criterion
    real(rk8) :: err                    ! energy conservation error
    integer(ik4), parameter :: niters = 50  ! number of interations
    real(rk8), parameter :: errcrit  = 0.00001_rk8     ! error criteria
    logical :: fnd1, fnd2, fnd3
    integer(ik4) :: f_l, f_fl, f_ib
    real(rk8) :: f_err

    ! Assign landunit level pointer

    vf_sr              => clm3%g%l%lps%vf_sr
    vf_wr              => clm3%g%l%lps%vf_wr
    vf_sw              => clm3%g%l%lps%vf_sw
    vf_rw              => clm3%g%l%lps%vf_rw
    vf_ww              => clm3%g%l%lps%vf_ww
    sabs_roof_dir      => clm3%g%l%lps%sabs_roof_dir
    sabs_roof_dif      => clm3%g%l%lps%sabs_roof_dif
    sabs_sunwall_dir   => clm3%g%l%lps%sabs_sunwall_dir
    sabs_sunwall_dif   => clm3%g%l%lps%sabs_sunwall_dif
    sabs_shadewall_dir => clm3%g%l%lps%sabs_shadewall_dir
    sabs_shadewall_dif => clm3%g%l%lps%sabs_shadewall_dif
    sabs_improad_dir   => clm3%g%l%lps%sabs_improad_dir
    sabs_improad_dif   => clm3%g%l%lps%sabs_improad_dif
    sabs_perroad_dir   => clm3%g%l%lps%sabs_perroad_dir
    sabs_perroad_dif   => clm3%g%l%lps%sabs_perroad_dif

    ! Calculate impervious road

    do concurrent ( l = 1:num_urbanl )
      wtroad_imperv(l) = 1._rk8 - wtroad_perv(l)
    end do

    fnd1 = .false.
    fnd2 = .false.
    fnd3 = .false.
    f_l = -1
    f_fl = -1
    f_ib = -1
    f_err = 0._rk8

    do ib = 1, numrad
      do concurrent ( fl = 1:num_urbanl )
        if ( coszen(fl) > 0._rk8 ) then
          l = filter_urbanl(fl)

          ! initial absorption and reflection for road and both walls.
          ! distribute reflected radiation to sky, road, and walls
          ! according to appropriate view factor. radiation reflected to
          ! road and walls will undergo multiple reflections within the canyon.
          ! do separately for direct beam and diffuse radiation.

          ! direct beam

          road_a_dir(fl) = 0.0_rk8
          road_r_dir(fl) = 0.0_rk8
          if ( wtroad_imperv(fl) > 0.0_rk8 ) then
            improad_a_dir(fl) = (1._rk8-alb_improad_dir(fl,ib)) * sdir_road(fl,ib)
            improad_r_dir(fl) = alb_improad_dir(fl,ib)  * sdir_road(fl,ib)
            improad_r_sky_dir(fl) = improad_r_dir(fl) * vf_sr(l)
            improad_r_sunwall_dir(fl) = improad_r_dir(fl) * vf_wr(l)
            improad_r_shadewall_dir(fl) = improad_r_dir(fl) * vf_wr(l)
            road_a_dir(fl) = road_a_dir(fl) + &
                    improad_a_dir(fl)*wtroad_imperv(fl)
            road_r_dir(fl) = road_r_dir(fl) + &
                    improad_r_dir(fl)*wtroad_imperv(fl)
          end if

          if ( wtroad_perv(fl) > 0.0_rk8 ) then
            perroad_a_dir(fl) = (1._rk8-alb_perroad_dir(fl,ib)) * sdir_road(fl,ib)
            perroad_r_dir(fl) = alb_perroad_dir(fl,ib)  * sdir_road(fl,ib)
            perroad_r_sky_dir(fl) = perroad_r_dir(fl) * vf_sr(l)
            perroad_r_sunwall_dir(fl) = perroad_r_dir(fl) * vf_wr(l)
            perroad_r_shadewall_dir(fl) = perroad_r_dir(fl) * vf_wr(l)
            road_a_dir(fl) = road_a_dir(fl) + perroad_a_dir(fl)*wtroad_perv(fl)
            road_r_dir(fl) = road_r_dir(fl) + perroad_r_dir(fl)*wtroad_perv(fl)
          end if

          road_r_sky_dir(fl) = road_r_dir(fl) * vf_sr(l)
          road_r_sunwall_dir(fl) = road_r_dir(fl) * vf_wr(l)
          road_r_shadewall_dir(fl) = road_r_dir(fl) * vf_wr(l)

          sunwall_a_dir(fl) = (1._rk8-alb_wall_dir(fl,ib)) * sdir_sunwall(fl,ib)
          sunwall_r_dir(fl) = alb_wall_dir(fl,ib)  * sdir_sunwall(fl,ib)
          sunwall_r_sky_dir(fl) = sunwall_r_dir(fl) * vf_sw(l)
          sunwall_r_road_dir(fl) = sunwall_r_dir(fl) * vf_rw(l)
          sunwall_r_shadewall_dir(fl) = sunwall_r_dir(fl) * vf_ww(l)

          shadewall_a_dir(fl) = (1._rk8-alb_wall_dir(fl,ib)) * &
                  sdir_shadewall(fl,ib)
          shadewall_r_dir(fl) = alb_wall_dir(fl,ib)  * sdir_shadewall(fl,ib)
          shadewall_r_sky_dir(fl) = shadewall_r_dir(fl) * vf_sw(l)
          shadewall_r_road_dir(fl) = shadewall_r_dir(fl) * vf_rw(l)
          shadewall_r_sunwall_dir(fl) = shadewall_r_dir(fl) * vf_ww(l)

          ! diffuse

          road_a_dif(fl) = 0.0_rk8
          road_r_dif(fl) = 0.0_rk8
          if ( wtroad_imperv(fl) > 0.0_rk8 ) then
            improad_a_dif(fl) = (1._rk8-alb_improad_dif(fl,ib)) * sdif_road(fl,ib)
            improad_r_dif(fl) = alb_improad_dif(fl,ib)  * sdif_road(fl,ib)
            improad_r_sky_dif(fl) = improad_r_dif(fl) * vf_sr(l)
            improad_r_sunwall_dif(fl) = improad_r_dif(fl) * vf_wr(l)
            improad_r_shadewall_dif(fl) = improad_r_dif(fl) * vf_wr(l)
            road_a_dif(fl) = road_a_dif(fl) + &
                    improad_a_dif(fl)*wtroad_imperv(fl)
            road_r_dif(fl) = road_r_dif(fl) + &
                    improad_r_dif(fl)*wtroad_imperv(fl)
          end if

          if ( wtroad_perv(fl) > 0.0_rk8 ) then
            perroad_a_dif(fl) = (1._rk8-alb_perroad_dif(fl,ib)) * sdif_road(fl,ib)
            perroad_r_dif(fl) = alb_perroad_dif(fl,ib)  * sdif_road(fl,ib)
            perroad_r_sky_dif(fl) = perroad_r_dif(fl) * vf_sr(l)
            perroad_r_sunwall_dif(fl) = perroad_r_dif(fl) * vf_wr(l)
            perroad_r_shadewall_dif(fl) = perroad_r_dif(fl) * vf_wr(l)
            road_a_dif(fl) = road_a_dif(fl) + perroad_a_dif(fl)*wtroad_perv(fl)
            road_r_dif(fl) = road_r_dif(fl) + perroad_r_dif(fl)*wtroad_perv(fl)
          end if

          road_r_sky_dif(fl) = road_r_dif(fl) * vf_sr(l)
          road_r_sunwall_dif(fl) = road_r_dif(fl) * vf_wr(l)
          road_r_shadewall_dif(fl) = road_r_dif(fl) * vf_wr(l)

          sunwall_a_dif(fl) = (1._rk8-alb_wall_dif(fl,ib)) * sdif_sunwall(fl,ib)
          sunwall_r_dif(fl) = alb_wall_dif(fl,ib)  * sdif_sunwall(fl,ib)
          sunwall_r_sky_dif(fl) = sunwall_r_dif(fl) * vf_sw(l)
          sunwall_r_road_dif(fl) = sunwall_r_dif(fl) * vf_rw(l)
          sunwall_r_shadewall_dif(fl) = sunwall_r_dif(fl) * vf_ww(l)

          shadewall_a_dif(fl) = (1._rk8-alb_wall_dif(fl,ib)) * &
                  sdif_shadewall(fl,ib)
          shadewall_r_dif(fl) = alb_wall_dif(fl,ib)  * sdif_shadewall(fl,ib)
          shadewall_r_sky_dif(fl) = shadewall_r_dif(fl) * vf_sw(l)
          shadewall_r_road_dif(fl) = shadewall_r_dif(fl) * vf_rw(l)
          shadewall_r_sunwall_dif(fl) = shadewall_r_dif(fl) * vf_ww(l)

          ! initialize sum of direct and diffuse solar absorption and
          ! reflection for road and both walls

          if ( wtroad_imperv(fl) > 0.0_rk8 ) then
            sabs_improad_dir(l,ib) = improad_a_dir(fl)
          end if
          if ( wtroad_perv(fl) > 0.0_rk8 ) then
            sabs_perroad_dir(l,ib) = perroad_a_dir(fl)
          end if
          sabs_sunwall_dir(l,ib) = sunwall_a_dir(fl)
          sabs_shadewall_dir(l,ib) = shadewall_a_dir(fl)

          if ( wtroad_imperv(fl) > 0.0_rk8 ) then
            sabs_improad_dif(l,ib)   = improad_a_dif(fl)
          end if
          if ( wtroad_perv(fl) > 0.0_rk8 ) then
            sabs_perroad_dif(l,ib) = perroad_a_dif(fl)
          end if
          sabs_sunwall_dif(l,ib) = sunwall_a_dif(fl)
          sabs_shadewall_dif(l,ib) = shadewall_a_dif(fl)

          if ( wtroad_imperv(fl) > 0.0_rk8 ) then
            sref_improad_dir(fl,ib) = improad_r_sky_dir(fl)
          end if
          if ( wtroad_perv(fl) > 0.0_rk8 ) then
            sref_perroad_dir(fl,ib) = perroad_r_sky_dir(fl)
          end if
          sref_sunwall_dir(fl,ib)   = sunwall_r_sky_dir(fl)
          sref_shadewall_dir(fl,ib) = shadewall_r_sky_dir(fl)

          if ( wtroad_imperv(fl) > 0.0_rk8 ) then
            sref_improad_dif(fl,ib) = improad_r_sky_dif(fl)
          end if
          if ( wtroad_perv(fl) > 0.0_rk8 ) then
            sref_perroad_dif(fl,ib) = perroad_r_sky_dif(fl)
          end if
          sref_sunwall_dif(fl,ib)   = sunwall_r_sky_dif(fl)
          sref_shadewall_dif(fl,ib) = shadewall_r_sky_dif(fl)
        end if
      end do

      ! absorption and reflection for walls and road with multiple reflections
      ! (i.e., absorb and reflect initial reflection in canyon and allow for
      ! subsequent scattering)
      !
      ! (1) absorption and reflection of scattered solar radiation
      !   road: reflected fluxes from walls need to be projected to ground area
      !   wall: reflected flux from road needs to be projected to wall area
      !
      ! (2) add absorbed radiation for ith reflection to total absorbed
      !
      ! (3) distribute reflected radiation to sky, road, and walls according
      !   to view factors
      !
      ! (4) add solar reflection to sky for ith reflection to total reflection
      !
      ! (5) stop iteration when absorption for ith reflection is less than
      !   some nominal amount. Small convergence criteria is required to
      !   ensure solar radiation is conserved
      !
      ! do separately for direct beam and diffuse

      !$acc parallel loop gang vector copy(fnd1,fnd2,fnd3) copyout(f_l,f_fl,f_ib,f_err)
      do fl = 1, num_urbanl
        if ( coszen(fl) > 0._rk8 ) then
          l = filter_urbanl(fl)

          ! reflected direct beam

          do iter_dir = 1, niters
            ! step (1)

            stot(fl) = (sunwall_r_road_dir(fl) + &
                         shadewall_r_road_dir(fl))*canyon_hwr(fl)

            road_a_dir(fl) = 0.0_rk8
            road_r_dir(fl) = 0.0_rk8
            if ( wtroad_imperv(fl) > 0.0_rk8 ) then
              improad_a_dir(fl) = (1._rk8-alb_improad_dir(fl,ib)) * stot(fl)
              improad_r_dir(fl) = alb_improad_dir(fl,ib)  * stot(fl)
              road_a_dir(fl) = road_a_dir(fl) + &
                      improad_a_dir(fl)*wtroad_imperv(fl)
              road_r_dir(fl) = road_r_dir(fl) + &
                      improad_r_dir(fl)*wtroad_imperv(fl)
            end if
            if ( wtroad_perv(fl) > 0.0_rk8 ) then
              perroad_a_dir(fl) = (1._rk8-alb_perroad_dir(fl,ib)) * stot(fl)
              perroad_r_dir(fl) = alb_perroad_dir(fl,ib)  * stot(fl)
              road_a_dir(fl) = road_a_dir(fl) + &
                      perroad_a_dir(fl)*wtroad_perv(fl)
              road_r_dir(fl) = road_r_dir(fl) + &
                      perroad_r_dir(fl)*wtroad_perv(fl)
            end if

            stot(fl) = road_r_sunwall_dir(fl)/canyon_hwr(fl) + &
                     shadewall_r_sunwall_dir(fl)
            sunwall_a_dir(fl) = (1._rk8-alb_wall_dir(fl,ib)) * stot(fl)
            sunwall_r_dir(fl) = alb_wall_dir(fl,ib)  * stot(fl)

            stot(fl) = road_r_shadewall_dir(fl)/canyon_hwr(fl) + &
                     sunwall_r_shadewall_dir(fl)
            shadewall_a_dir(fl) = (1._rk8-alb_wall_dir(fl,ib)) * stot(fl)
            shadewall_r_dir(fl) = alb_wall_dir(fl,ib)  * stot(fl)

            ! step (2)

            if ( wtroad_imperv(fl) > 0.0_rk8 ) then
              sabs_improad_dir(l,ib) = sabs_improad_dir(l,ib) + &
                      improad_a_dir(fl)
            end if
            if ( wtroad_perv(fl)   > 0.0_rk8 ) then
              sabs_perroad_dir(l,ib) = sabs_perroad_dir(l,ib) + &
                      perroad_a_dir(fl)
            end if
            sabs_sunwall_dir(l,ib) = sabs_sunwall_dir(l,ib) + sunwall_a_dir(fl)
            sabs_shadewall_dir(l,ib) = sabs_shadewall_dir(l,ib) + &
                     shadewall_a_dir(fl)

            ! step (3)

            if ( wtroad_imperv(fl) > 0.0_rk8 ) then
              improad_r_sky_dir(fl)       = improad_r_dir(fl) * vf_sr(l)
              improad_r_sunwall_dir(fl)   = improad_r_dir(fl) * vf_wr(l)
              improad_r_shadewall_dir(fl) = improad_r_dir(fl) * vf_wr(l)
            end if

            if ( wtroad_perv(fl)   > 0.0_rk8 ) then
              perroad_r_sky_dir(fl)       = perroad_r_dir(fl) * vf_sr(l)
              perroad_r_sunwall_dir(fl)   = perroad_r_dir(fl) * vf_wr(l)
              perroad_r_shadewall_dir(fl) = perroad_r_dir(fl) * vf_wr(l)
            end if

            road_r_sky_dir(fl)          = road_r_dir(fl) * vf_sr(l)
            road_r_sunwall_dir(fl)      = road_r_dir(fl) * vf_wr(l)
            road_r_shadewall_dir(fl)    = road_r_dir(fl) * vf_wr(l)

            sunwall_r_sky_dir(fl)       = sunwall_r_dir(fl) * vf_sw(l)
            sunwall_r_road_dir(fl)      = sunwall_r_dir(fl) * vf_rw(l)
            sunwall_r_shadewall_dir(fl) = sunwall_r_dir(fl) * vf_ww(l)

            shadewall_r_sky_dir(fl)     = shadewall_r_dir(fl) * vf_sw(l)
            shadewall_r_road_dir(fl)    = shadewall_r_dir(fl) * vf_rw(l)
            shadewall_r_sunwall_dir(fl) = shadewall_r_dir(fl) * vf_ww(l)

            ! step (4)

            if ( wtroad_imperv(fl) > 0.0_rk8 ) then
              sref_improad_dir(fl,ib) = sref_improad_dir(fl,ib) + &
                       improad_r_sky_dir(fl)
            end if
            if ( wtroad_perv(fl) > 0.0_rk8 ) then
              sref_perroad_dir(fl,ib) = sref_perroad_dir(fl,ib) + &
                       perroad_r_sky_dir(fl)
            end if
            sref_sunwall_dir(fl,ib) = sref_sunwall_dir(fl,ib) + &
                     sunwall_r_sky_dir(fl)
            sref_shadewall_dir(fl,ib) = sref_shadewall_dir(fl,ib) + &
                     shadewall_r_sky_dir(fl)

            ! step (5)

            crit = max(road_a_dir(fl), sunwall_a_dir(fl), shadewall_a_dir(fl))
            if (crit < errcrit) exit
          end do
          if ( iter_dir >= niters ) then
            fnd1 = .true.
          endif

          ! reflected diffuse

          do iter_dif = 1, niters
            ! step (1)

            stot(fl) = (sunwall_r_road_dif(fl) + &
                    shadewall_r_road_dif(fl))*canyon_hwr(fl)
            road_a_dif(fl)    = 0.0_rk8
            road_r_dif(fl)    = 0.0_rk8
            if ( wtroad_imperv(fl) > 0.0_rk8 ) then
              improad_a_dif(fl) = (1._rk8-alb_improad_dif(fl,ib)) * stot(fl)
              improad_r_dif(fl) = alb_improad_dif(fl,ib)  * stot(fl)
              road_a_dif(fl) = road_a_dif(fl) + &
                     improad_a_dif(fl)*wtroad_imperv(fl)
              road_r_dif(fl) = road_r_dif(fl) + &
                     improad_r_dif(fl)*wtroad_imperv(fl)
            end if
            if ( wtroad_perv(fl)   > 0.0_rk8 ) then
              perroad_a_dif(fl) = (1._rk8-alb_perroad_dif(fl,ib)) * stot(fl)
              perroad_r_dif(fl) = alb_perroad_dif(fl,ib)  * stot(fl)
              road_a_dif(fl) = road_a_dif(fl) + &
                      perroad_a_dif(fl)*wtroad_perv(fl)
              road_r_dif(fl) = road_r_dif(fl) + &
                      perroad_r_dif(fl)*wtroad_perv(fl)
            end if

            stot(fl) = road_r_sunwall_dif(fl)/canyon_hwr(fl) + &
                    shadewall_r_sunwall_dif(fl)
            sunwall_a_dif(fl) = (1._rk8-alb_wall_dif(fl,ib)) * stot(fl)
            sunwall_r_dif(fl) = alb_wall_dif(fl,ib)  * stot(fl)

            stot(fl) = road_r_shadewall_dif(fl)/canyon_hwr(fl) + &
                    sunwall_r_shadewall_dif(fl)
            shadewall_a_dif(fl) = (1._rk8-alb_wall_dif(fl,ib)) * stot(fl)
            shadewall_r_dif(fl) = alb_wall_dif(fl,ib) * stot(fl)

            ! step (2)

            if ( wtroad_imperv(fl) > 0.0_rk8 ) then
              sabs_improad_dif(l,ib) = sabs_improad_dif(l,ib) + improad_a_dif(fl)
            end if
            if ( wtroad_perv(fl) > 0.0_rk8 ) then
              sabs_perroad_dif(l,ib) = sabs_perroad_dif(l,ib) + perroad_a_dif(fl)
            end if
            sabs_sunwall_dif(l,ib) = sabs_sunwall_dif(l,ib) + sunwall_a_dif(fl)
            sabs_shadewall_dif(l,ib) = sabs_shadewall_dif(l,ib) + &
                     shadewall_a_dif(fl)

            ! step (3)

            if ( wtroad_imperv(fl) > 0.0_rk8 ) then
              improad_r_sky_dif(fl)       = improad_r_dif(fl) * vf_sr(l)
              improad_r_sunwall_dif(fl)   = improad_r_dif(fl) * vf_wr(l)
              improad_r_shadewall_dif(fl) = improad_r_dif(fl) * vf_wr(l)
            end if

            if ( wtroad_perv(fl)   > 0.0_rk8 ) then
              perroad_r_sky_dif(fl)       = perroad_r_dif(fl) * vf_sr(l)
              perroad_r_sunwall_dif(fl)   = perroad_r_dif(fl) * vf_wr(l)
              perroad_r_shadewall_dif(fl) = perroad_r_dif(fl) * vf_wr(l)
            end if

            road_r_sky_dif(fl)          = road_r_dif(fl) * vf_sr(l)
            road_r_sunwall_dif(fl)      = road_r_dif(fl) * vf_wr(l)
            road_r_shadewall_dif(fl)    = road_r_dif(fl) * vf_wr(l)

            sunwall_r_sky_dif(fl)       = sunwall_r_dif(fl) * vf_sw(l)
            sunwall_r_road_dif(fl)      = sunwall_r_dif(fl) * vf_rw(l)
            sunwall_r_shadewall_dif(fl) = sunwall_r_dif(fl) * vf_ww(l)

            shadewall_r_sky_dif(fl)     = shadewall_r_dif(fl) * vf_sw(l)
            shadewall_r_road_dif(fl)    = shadewall_r_dif(fl) * vf_rw(l)
            shadewall_r_sunwall_dif(fl) = shadewall_r_dif(fl) * vf_ww(l)

            ! step (4)

            if ( wtroad_imperv(fl) > 0.0_rk8 ) then
              sref_improad_dif(fl,ib) = sref_improad_dif(fl,ib) + &
                       improad_r_sky_dif(fl)
            end if
            if ( wtroad_perv(fl) > 0.0_rk8 ) then
              sref_perroad_dif(fl,ib) = sref_perroad_dif(fl,ib) + &
                       perroad_r_sky_dif(fl)
            end if
            sref_sunwall_dif(fl,ib) = sref_sunwall_dif(fl,ib) + &
                    sunwall_r_sky_dif(fl)
            sref_shadewall_dif(fl,ib) = sref_shadewall_dif(fl,ib) + &
                    shadewall_r_sky_dif(fl)

            ! step (5)

            crit = max(road_a_dif(fl), sunwall_a_dif(fl), shadewall_a_dif(fl))
            if ( crit < errcrit ) exit
          end do
          if ( iter_dif >= niters ) then
            fnd2 = .true.
          endif

          ! total reflected by canyon - sum of solar reflection to sky
          ! from canyon.
          ! project wall fluxes to horizontal surface

          sref_canyon_dir(fl) = 0.0_rk8
          sref_canyon_dif(fl) = 0.0_rk8
          if ( wtroad_imperv(fl) > 0.0_rk8 ) then
            sref_canyon_dir(fl) = sref_canyon_dir(fl) + &
                   sref_improad_dir(fl,ib)*wtroad_imperv(fl)
            sref_canyon_dif(fl) = sref_canyon_dif(fl) + &
                   sref_improad_dif(fl,ib)*wtroad_imperv(fl)
          end if
          if ( wtroad_perv(fl) > 0.0_rk8 ) then
            sref_canyon_dir(fl) = sref_canyon_dir(fl) + &
                     sref_perroad_dir(fl,ib)*wtroad_perv(fl)
            sref_canyon_dif(fl) = sref_canyon_dif(fl) + &
                     sref_perroad_dif(fl,ib)*wtroad_perv(fl)
          end if
          sref_canyon_dir(fl) = sref_canyon_dir(fl) + &
                  (sref_sunwall_dir(fl,ib) + sref_shadewall_dir(fl,ib)) * &
                  canyon_hwr(fl)
          sref_canyon_dif(fl) = sref_canyon_dif(fl) + &
                  (sref_sunwall_dif(fl,ib) + sref_shadewall_dif(fl,ib)) * &
                  canyon_hwr(fl)

          ! total absorbed by canyon. project wall fluxes to horizontal surface

          sabs_canyon_dir(fl) = 0.0_rk8
          sabs_canyon_dif(fl) = 0.0_rk8
          if ( wtroad_imperv(fl) > 0.0_rk8 ) then
            sabs_canyon_dir(fl) = sabs_canyon_dir(fl) + &
                     sabs_improad_dir(l,ib)*wtroad_imperv(fl)
            sabs_canyon_dif(fl) = sabs_canyon_dif(fl) + &
                     sabs_improad_dif(l,ib)*wtroad_imperv(fl)
          end if
          if ( wtroad_perv(fl) > 0.0_rk8 ) then
            sabs_canyon_dir(fl) = sabs_canyon_dir(fl) + &
                     sabs_perroad_dir(l,ib)*wtroad_perv(fl)
            sabs_canyon_dif(fl) = sabs_canyon_dif(fl) + &
                     sabs_perroad_dif(l,ib)*wtroad_perv(fl)
          end if
          sabs_canyon_dir(fl) = sabs_canyon_dir(fl) + &
                  (sabs_sunwall_dir(l,ib) + sabs_shadewall_dir(l,ib)) * &
                  canyon_hwr(fl)
          sabs_canyon_dif(fl) = sabs_canyon_dif(fl) + &
                  (sabs_sunwall_dif(l,ib) + sabs_shadewall_dif(l,ib)) * &
                  canyon_hwr(fl)

          ! conservation check. note: previous conservation checks confirm
          ! partioning of total direct beam and diffuse radiation from
          ! atmosphere to road and walls is conserved as
          ! sdir (from atmosphere) = sdir_road + &
          !          (sdir_sunwall + sdir_shadewall)*canyon_hwr
          ! sdif (from atmosphere) = sdif_road + &
          !          (sdif_sunwall + sdif_shadewall)*canyon_hwr

          stot_dir(fl) = sdir_road(fl,ib) + &
                 (sdir_sunwall(fl,ib) + sdir_shadewall(fl,ib))*canyon_hwr(fl)
          stot_dif(fl) = sdif_road(fl,ib) + &
                 (sdif_sunwall(fl,ib) + sdif_shadewall(fl,ib))*canyon_hwr(fl)

          err = stot_dir(fl) + stot_dif(fl) - &
                  (sabs_canyon_dir(fl) + sabs_canyon_dif(fl) + &
                   sref_canyon_dir(fl) + sref_canyon_dif(fl))
          if ( abs(err) > 0.001_rk8 ) then
            fnd3 = .true.
            f_l = l
            f_fl = fl
            f_ib = ib
            f_err = err
          end if

          ! canyon albedo

          canyon_alb_dif(fl) = sref_canyon_dif(fl) / max(stot_dif(fl),1.e-6_rk8)
          canyon_alb_dir(fl) = sref_canyon_dir(fl) / max(stot_dir(fl),1.e-6_rk8)
        end if
      end do   ! end of landunit loop

      if ( fnd1 ) then
        write (stderr,*) 'urban net solar radiation error:'
        write (stderr,*) '            no convergence, direct beam'
        call fatal(__FILE__,__LINE__,'clm now stopping')
      end if
      if ( fnd2 ) then
        write (stderr,*) 'urban net solar radiation error: '
        write (stderr,*) '             no convergence, diffuse'
        call fatal(__FILE__,__LINE__,'clm now stopping')
      end if
      if ( fnd3 ) then
        write(stderr,*) &
          'urban net solar radiation balance error for ib=',f_ib,' err= ',f_err
        write(stderr,*)' l= ',f_l,' ib= ',f_ib
        write(stderr,*)' stot_dir        = ',stot_dir(f_fl)
        write(stderr,*)' stot_dif        = ',stot_dif(f_fl)
        write(stderr,*)' sabs_canyon_dir = ',sabs_canyon_dir(f_fl)
        write(stderr,*)' sabs_canyon_dif = ',sabs_canyon_dif(f_fl)
        write(stderr,*)' sref_canyon_dir = ',sref_canyon_dir(f_fl)
        write(stderr,*)' sref_canyon_dif = ',sref_canyon_dir(f_fl)
        call fatal(__FILE__,__LINE__,'clm now stopping')
      end if

      ! Refected and absorbed solar radiation per unit incident
      ! radiation for roof

      do concurrent ( fl = 1:num_urbanl )
        if (coszen(fl) > 0._rk8) then
          l = filter_urbanl(fl)
          sref_roof_dir(fl,ib) = alb_roof_dir(fl,ib) * sdir(fl,ib)
          sref_roof_dif(fl,ib) = alb_roof_dif(fl,ib) * sdif(fl,ib)
          sabs_roof_dir(l,ib) = sdir(fl,ib) - sref_roof_dir(fl,ib)
          sabs_roof_dif(l,ib) = sdif(fl,ib) - sref_roof_dif(fl,ib)
        end if
      end do
    end do   ! end of radiation band loop
  end subroutine net_solar
  !
  ! Net longwave radiation for road and both walls in urban canyon allowing for
  ! multiple reflection. Also net longwave radiation for urban roof.
  !
  subroutine net_longwave (lbl, ubl, num_urbanl, filter_urbanl, canyon_hwr, &
                  wtroad_perv, lwdown, em_roof, em_improad, em_perroad, &
                  em_wall, t_roof, t_improad, t_perroad, t_sunwall, &
                  t_shadewall, lwnet_roof, lwnet_improad, lwnet_perroad, &
                  lwnet_sunwall, lwnet_shadewall, lwnet_canyon, &
                  lwup_roof, lwup_improad, lwup_perroad, lwup_sunwall, &
                  lwup_shadewall, lwup_canyon)
    use mod_clm_varcon, only : sb
    use mod_clm_type, only : clm3
    implicit none
    integer(ik4), intent(in)  :: num_urbanl  ! number of urban landunits
    integer(ik4),  intent(in)  :: lbl, ubl   ! landunit-index bounds
    ! urban landunit filter
    integer(ik4), intent(in)  :: filter_urbanl(ubl-lbl+1)
    ! ratio of building height to street width
    real(rk8), intent(in)  :: canyon_hwr(num_urbanl)
    ! weight of pervious road wrt total road
    real(rk8), intent(in)  :: wtroad_perv(num_urbanl)

    ! atmospheric longwave radiation (W/m**2)
    real(rk8), intent(in)  :: lwdown(num_urbanl)
    ! roof emissivity
    real(rk8), intent(in)  :: em_roof(num_urbanl)
    ! impervious road emissivity
    real(rk8), intent(in)  :: em_improad(num_urbanl)
    ! pervious road emissivity
    real(rk8), intent(in)  :: em_perroad(num_urbanl)
    ! wall emissivity
    real(rk8), intent(in)  :: em_wall(num_urbanl)

    ! roof temperature (K)
    real(rk8), intent(in)  :: t_roof(num_urbanl)
    ! impervious road temperature (K)
    real(rk8), intent(in)  :: t_improad(num_urbanl)
    ! ervious road temperature (K)
    real(rk8), intent(in)  :: t_perroad(num_urbanl)
    ! sunlit wall temperature (K)
    real(rk8), intent(in)  :: t_sunwall(num_urbanl)
    ! shaded wall temperature (K)
    real(rk8), intent(in)  :: t_shadewall(num_urbanl)

    ! net (outgoing-incoming) longwave radiation, roof (W/m**2)
    real(rk8), intent(out) :: lwnet_roof(num_urbanl)
    ! net (outgoing-incoming) longwave radiation, impervious road (W/m**2)
    real(rk8), intent(out) :: lwnet_improad(num_urbanl)
    ! net (outgoing-incoming) longwave radiation, pervious road (W/m**2)
    real(rk8), intent(out) :: lwnet_perroad(num_urbanl)
    ! net (outgoing-incoming) longwave radiation (per unit wall area),
    ! sunlit wall (W/m**2)
    real(rk8), intent(out) :: lwnet_sunwall(num_urbanl)
    ! net (outgoing-incoming) longwave radiation (per unit wall area),
    ! shaded wall (W/m**2)
    real(rk8), intent(out) :: lwnet_shadewall(num_urbanl)
    ! net (outgoing-incoming) longwave radiation for canyon,
    ! per unit ground area (W/m**2)
    real(rk8), intent(out) :: lwnet_canyon(num_urbanl)

    ! upward longwave radiation, roof (W/m**2)
    real(rk8), intent(out) :: lwup_roof(num_urbanl)
    ! upward longwave radiation, impervious road (W/m**2)
    real(rk8), intent(out) :: lwup_improad(num_urbanl)
    ! upward longwave radiation, pervious road (W/m**2)
    real(rk8), intent(out) :: lwup_perroad(num_urbanl)
    ! upward longwave radiation (per unit wall area), sunlit wall (W/m**2)
    real(rk8), intent(out) :: lwup_sunwall(num_urbanl)
    ! upward longwave radiation (per unit wall area), shaded wall (W/m**2)
    real(rk8), intent(out) :: lwup_shadewall(num_urbanl)
    ! upward longwave radiation for canyon, per unit ground area (W/m**2)
    real(rk8), intent(out) :: lwup_canyon(num_urbanl)

    real(rk8), pointer, contiguous :: vf_sr(:) ! view factor of sky for road
    real(rk8), pointer, contiguous :: vf_wr(:) ! view factor of one wall for road
    real(rk8), pointer, contiguous :: vf_sw(:) ! view factor of sky for one wall
    real(rk8), pointer, contiguous :: vf_rw(:) ! view factor of road for one wall
    real(rk8), pointer, contiguous :: vf_ww(:) ! view factor of opposing wall for one wall

    ! atmospheric longwave radiation for total road (W/m**2)
    real(rk8) :: lwdown_road(num_urbanl)
    ! atmospheric longwave radiation (per unit wall area)
    ! for sunlit wall (W/m**2)
    real(rk8) :: lwdown_sunwall(num_urbanl)
    ! atmospheric longwave radiation (per unit wall area)
    ! for shaded wall (W/m**2)
    real(rk8) :: lwdown_shadewall(num_urbanl)
    ! incoming longwave radiation (W/m**2)
    real(rk8) :: lwtot(num_urbanl)

    ! absorbed longwave for improad (W/m**2)
    real(rk8) :: improad_a(num_urbanl)
    ! reflected longwave for improad (W/m**2)
    real(rk8) :: improad_r(num_urbanl)
    ! improad_r to sky (W/m**2)
    real(rk8) :: improad_r_sky(num_urbanl)
    ! improad_r to sunlit wall (W/m**2)
    real(rk8) :: improad_r_sunwall(num_urbanl)
    ! improad_r to shaded wall (W/m**2)
    real(rk8) :: improad_r_shadewall(num_urbanl)
    ! emitted longwave for improad (W/m**2)
    real(rk8) :: improad_e(num_urbanl)
    ! improad_e to sky (W/m**2)
    real(rk8) :: improad_e_sky(num_urbanl)
    ! improad_e to sunlit wall (W/m**2)
    real(rk8) :: improad_e_sunwall(num_urbanl)
    ! improad_e to shaded wall (W/m**2)
    real(rk8) :: improad_e_shadewall(num_urbanl)

    ! absorbed longwave for perroad (W/m**2)
    real(rk8) :: perroad_a(num_urbanl)
    ! reflected longwave for perroad (W/m**2)
    real(rk8) :: perroad_r(num_urbanl)
    ! perroad_r to sky (W/m**2)
    real(rk8) :: perroad_r_sky(num_urbanl)
    ! perroad_r to sunlit wall (W/m**2)
    real(rk8) :: perroad_r_sunwall(num_urbanl)
    ! perroad_r to shaded wall (W/m**2)
    real(rk8) :: perroad_r_shadewall(num_urbanl)
    ! emitted longwave for perroad (W/m**2)
    real(rk8) :: perroad_e(num_urbanl)
    ! perroad_e to sky (W/m**2)
    real(rk8) :: perroad_e_sky(num_urbanl)
    ! perroad_e to sunlit wall (W/m**2)
    real(rk8) :: perroad_e_sunwall(num_urbanl)
    ! perroad_e to shaded wall (W/m**2)
    real(rk8) :: perroad_e_shadewall(num_urbanl)

    ! absorbed longwave for total road (W/m**2)
    real(rk8) :: road_a(num_urbanl)
    ! reflected longwave for total road (W/m**2)
    real(rk8) :: road_r(num_urbanl)
    ! total road_r to sky (W/m**2)
    real(rk8) :: road_r_sky(num_urbanl)
    ! total road_r to sunlit wall (W/m**2)
    real(rk8) :: road_r_sunwall(num_urbanl)
    ! total road_r to shaded wall (W/m**2)
    real(rk8) :: road_r_shadewall(num_urbanl)
    ! emitted longwave for total road (W/m**2)
    real(rk8) :: road_e(num_urbanl)
    ! total road_e to sky (W/m**2)
    real(rk8) :: road_e_sky(num_urbanl)
    ! total road_e to sunlit wall (W/m**2)
    real(rk8) :: road_e_sunwall(num_urbanl)
    ! total road_e to shaded wall (W/m**2)
    real(rk8) :: road_e_shadewall(num_urbanl)

    ! absorbed longwave (per unit wall area) for sunlit wall (W/m**2)
    real(rk8) :: sunwall_a(num_urbanl)
    ! reflected longwave (per unit wall area) for sunlit wall (W/m**2)
    real(rk8) :: sunwall_r(num_urbanl)
    ! sunwall_r to sky (W/m**2)
    real(rk8) :: sunwall_r_sky(num_urbanl)
    ! sunwall_r to road (W/m**2)
    real(rk8) :: sunwall_r_road(num_urbanl)
    ! sunwall_r to opposing (shaded) wall (W/m**2)
    real(rk8) :: sunwall_r_shadewall(num_urbanl)
    ! emitted longwave (per unit wall area) for sunlit wall (W/m**2)
    real(rk8) :: sunwall_e(num_urbanl)
    ! sunwall_e to sky (W/m**2)
    real(rk8) :: sunwall_e_sky(num_urbanl)
    ! sunwall_e to road (W/m**2)
    real(rk8) :: sunwall_e_road(num_urbanl)
    ! sunwall_e to opposing (shaded) wall (W/m**2)
    real(rk8) :: sunwall_e_shadewall(num_urbanl)

    ! absorbed longwave (per unit wall area) for shaded wall (W/m**2)
    real(rk8) :: shadewall_a(num_urbanl)
    ! reflected longwave (per unit wall area) for shaded wall (W/m**2)
    real(rk8) :: shadewall_r(num_urbanl)
    ! shadewall_r to sky (W/m**2)
    real(rk8) :: shadewall_r_sky(num_urbanl)
    ! shadewall_r to road (W/m**2)
    real(rk8) :: shadewall_r_road(num_urbanl)
    ! shadewall_r to opposing (sunlit) wall (W/m**2)
    real(rk8) :: shadewall_r_sunwall(num_urbanl)
    ! emitted longwave (per unit wall area) for shaded wall (W/m**2)
    real(rk8) :: shadewall_e(num_urbanl)
    ! shadewall_e to sky (W/m**2)
    real(rk8) :: shadewall_e_sky(num_urbanl)
    ! shadewall_e to road (W/m**2)
    real(rk8) :: shadewall_e_road(num_urbanl)
    ! shadewall_e to opposing (sunlit) wall (W/m**2)
    real(rk8) :: shadewall_e_sunwall(num_urbanl)
    integer(ik4)  :: l,fl,iter    ! indices
    integer(ik4), parameter :: niters = 50  ! number of interations
    real(rk8) :: crit                   ! convergence criterion (W/m**2)
    real(rk8) :: err                    ! energy conservation error (W/m**2)
    ! weight of impervious road wrt total road
    real(rk8) :: wtroad_imperv(num_urbanl)
    logical :: found(2)
    real(rk8) :: found_err(2)

    ! Assign landunit level pointer

    vf_sr => clm3%g%l%lps%vf_sr
    vf_wr => clm3%g%l%lps%vf_wr
    vf_sw => clm3%g%l%lps%vf_sw
    vf_rw => clm3%g%l%lps%vf_rw
    vf_ww => clm3%g%l%lps%vf_ww

    ! Calculate impervious road

    do concurrent ( l = 1:num_urbanl )
      wtroad_imperv(l) = 1._rk8 - wtroad_perv(l)
    end do

    found = .false.
    !$acc parallel loop gang vector copy(found) copyout(found_err)
    do fl = 1,num_urbanl
      l = filter_urbanl(fl)
      ! atmospheric longwave radiation incident on walls and road in
      ! urban canyon.
      ! check for conservation (need to convert wall fluxes to ground area).
      ! lwdown (from atmosphere) = lwdown_road + &
      !          (lwdown_sunwall + lwdown_shadewall)*canyon_hwr
      lwdown_road(fl)      = lwdown(fl) * vf_sr(l)
      lwdown_sunwall(fl)   = lwdown(fl) * vf_sw(l)
      lwdown_shadewall(fl) = lwdown(fl) * vf_sw(l)
      err = lwdown(fl) - (lwdown_road(fl) + &
              (lwdown_shadewall(fl) + lwdown_sunwall(fl))*canyon_hwr(fl))
      if ( abs(err) > 0.10_rk8 ) then
        found(1) = .true.
        found_err(1) = err
      end if
    end do
    if ( found(1) ) then
      write (stderr,*) &
            'urban incident atmospheric longwave radiation balance error',found_err(1)
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if

    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)

      ! initial absorption, reflection, and emission for road and both walls.
      ! distribute reflected and emitted radiation to sky, road, and walls
      ! according to appropriate view factor. radiation reflected to road
      ! and walls will undergo multiple reflections within the canyon.

      road_a(fl)              = 0.0_rk8
      road_r(fl)              = 0.0_rk8
      road_e(fl)              = 0.0_rk8
      if ( wtroad_imperv(fl) > 0.0_rk8 ) then
        improad_a(fl)           =     em_improad(fl)  * lwdown_road(fl)
        improad_r(fl)           = (1._rk8-em_improad(fl)) * lwdown_road(fl)
        improad_r_sky(fl)       = improad_r(fl) * vf_sr(l)
        improad_r_sunwall(fl)   = improad_r(fl) * vf_wr(l)
        improad_r_shadewall(fl) = improad_r(fl) * vf_wr(l)
        improad_e(fl)           = em_improad(fl) * sb * (t_improad(fl)**4)
        improad_e_sky(fl)       = improad_e(fl) * vf_sr(l)
        improad_e_sunwall(fl)   = improad_e(fl) * vf_wr(l)
        improad_e_shadewall(fl) = improad_e(fl) * vf_wr(l)
        road_a(fl)              = road_a(fl) + improad_a(fl)*wtroad_imperv(fl)
        road_r(fl)              = road_r(fl) + improad_r(fl)*wtroad_imperv(fl)
        road_e(fl)              = road_e(fl) + improad_e(fl)*wtroad_imperv(fl)
      end if

      if ( wtroad_perv(fl)   > 0.0_rk8 ) then
        perroad_a(fl)           =     em_perroad(fl)  * lwdown_road(fl)
        perroad_r(fl)           = (1._rk8-em_perroad(fl)) * lwdown_road(fl)
        perroad_r_sky(fl)       = perroad_r(fl) * vf_sr(l)
        perroad_r_sunwall(fl)   = perroad_r(fl) * vf_wr(l)
        perroad_r_shadewall(fl) = perroad_r(fl) * vf_wr(l)
        perroad_e(fl)           = em_perroad(fl) * sb * (t_perroad(fl)**4)
        perroad_e_sky(fl)       = perroad_e(fl) * vf_sr(l)
        perroad_e_sunwall(fl)   = perroad_e(fl) * vf_wr(l)
        perroad_e_shadewall(fl) = perroad_e(fl) * vf_wr(l)
        road_a(fl)              = road_a(fl) + perroad_a(fl)*wtroad_perv(fl)
        road_r(fl)              = road_r(fl) + perroad_r(fl)*wtroad_perv(fl)
        road_e(fl)              = road_e(fl) + perroad_e(fl)*wtroad_perv(fl)
      end if

      road_r_sky(fl)          = road_r(fl) * vf_sr(l)
      road_r_sunwall(fl)      = road_r(fl) * vf_wr(l)
      road_r_shadewall(fl)    = road_r(fl) * vf_wr(l)
      road_e_sky(fl)          = road_e(fl) * vf_sr(l)
      road_e_sunwall(fl)      = road_e(fl) * vf_wr(l)
      road_e_shadewall(fl)    = road_e(fl) * vf_wr(l)

      sunwall_a(fl)           = em_wall(fl) * lwdown_sunwall(fl)
      sunwall_r(fl)           = (1._rk8-em_wall(fl)) * lwdown_sunwall(fl)
      sunwall_r_sky(fl)       = sunwall_r(fl) * vf_sw(l)
      sunwall_r_road(fl)      = sunwall_r(fl) * vf_rw(l)
      sunwall_r_shadewall(fl) = sunwall_r(fl) * vf_ww(l)
      sunwall_e(fl)           = em_wall(fl) * sb * (t_sunwall(fl)**4)
      sunwall_e_sky(fl)       = sunwall_e(fl) * vf_sw(l)
      sunwall_e_road(fl)      = sunwall_e(fl) * vf_rw(l)
      sunwall_e_shadewall(fl) = sunwall_e(fl) * vf_ww(l)

      shadewall_a(fl)         = em_wall(fl) * lwdown_shadewall(fl)
      shadewall_r(fl)         = (1._rk8-em_wall(fl)) * lwdown_shadewall(fl)
      shadewall_r_sky(fl)     = shadewall_r(fl) * vf_sw(l)
      shadewall_r_road(fl)    = shadewall_r(fl) * vf_rw(l)
      shadewall_r_sunwall(fl) = shadewall_r(fl) * vf_ww(l)
      shadewall_e(fl)         = em_wall(fl) * sb * (t_shadewall(fl)**4)
      shadewall_e_sky(fl)     = shadewall_e(fl) * vf_sw(l)
      shadewall_e_road(fl)    = shadewall_e(fl) * vf_rw(l)
      shadewall_e_sunwall(fl) = shadewall_e(fl) * vf_ww(l)

      ! initialize sum of net and upward longwave radiation for road
      ! and both walls

      if ( wtroad_imperv(fl) > 0.0_rk8 ) then
        lwnet_improad(fl)   = improad_e(fl)   - improad_a(fl)
      end if
      if ( wtroad_perv(fl)   > 0.0_rk8 ) then
        lwnet_perroad(fl)   = perroad_e(fl)   - perroad_a(fl)
      end if
      lwnet_sunwall(fl)   = sunwall_e(fl)   - sunwall_a(fl)
      lwnet_shadewall(fl) = shadewall_e(fl) - shadewall_a(fl)

      if ( wtroad_imperv(fl) > 0.0_rk8 ) then
        lwup_improad(fl)   = improad_r_sky(fl)   + improad_e_sky(fl)
      end if
      if ( wtroad_perv(fl)   > 0.0_rk8 ) then
        lwup_perroad(fl)   = perroad_r_sky(fl)   + perroad_e_sky(fl)
      end if
      lwup_sunwall(fl)   = sunwall_r_sky(fl)   + sunwall_e_sky(fl)
      lwup_shadewall(fl) = shadewall_r_sky(fl) + shadewall_e_sky(fl)
    end do

    ! now account for absorption and reflection within canyon of fluxes
    ! from road and walls allowing for multiple reflections
    !
    ! (1) absorption and reflection.
    !   note: emission from road and walls absorbed by walls and roads
    !         only occurs in first iteration. zero out for later iterations.
    !
    !     road: fluxes from walls need to be projected to ground area
    !     wall: fluxes from road need to be projected to wall area
    !
    ! (2) add net longwave for ith reflection to total net longwave
    !
    ! (3) distribute reflected radiation to sky, road, and walls according
    !    to view factors
    !
    ! (4) add upward longwave radiation to sky from road and walls for ith
    !    reflection to total
    !
    ! (5) stop iteration when absorption for ith reflection is less than some
    !    nominal amount.
    !    small convergence criteria is required to ensure radiation is conserved
    found = .false.
    !$acc parallel loop gang vector copy(found) copyout(found_err)
    do fl = 1, num_urbanl
      l = filter_urbanl(fl)
      do iter = 1, niters
        ! step (1)

        lwtot(fl) =  (sunwall_r_road(fl) + sunwall_e_road(fl)  &
                  + shadewall_r_road(fl) + shadewall_e_road(fl))*canyon_hwr(fl)
        road_a(fl)    = 0.0_rk8
        road_r(fl)    = 0.0_rk8
        if ( wtroad_imperv(fl) > 0.0_rk8 ) then
          improad_r(fl) = (1._rk8-em_improad(fl)) * lwtot(fl)
          improad_a(fl) = em_improad(fl)  * lwtot(fl)
          road_a(fl)    = road_a(fl) + improad_a(fl)*wtroad_imperv(fl)
          road_r(fl)    = road_r(fl) + improad_r(fl)*wtroad_imperv(fl)
        end if
        if ( wtroad_perv(fl)   > 0.0_rk8 ) then
          perroad_r(fl) = (1._rk8-em_perroad(fl)) * lwtot(fl)
          perroad_a(fl) = em_perroad(fl)  * lwtot(fl)
          road_a(fl)    = road_a(fl) + perroad_a(fl)*wtroad_perv(fl)
          road_r(fl)    = road_r(fl) + perroad_r(fl)*wtroad_perv(fl)
        end if

        lwtot(fl) = (road_r_sunwall(fl) + road_e_sunwall(fl))/canyon_hwr(fl) &
                  + (shadewall_r_sunwall(fl) + shadewall_e_sunwall(fl))
        sunwall_a(fl) =     em_wall(fl)  * lwtot(fl)
        sunwall_r(fl) = (1._rk8-em_wall(fl)) * lwtot(fl)

        lwtot(fl) = (road_r_shadewall(fl) + &
                road_e_shadewall(fl))/canyon_hwr(fl) + &
                (sunwall_r_shadewall(fl) + sunwall_e_shadewall(fl))
        shadewall_a(fl) =     em_wall(fl)  * lwtot(fl)
        shadewall_r(fl) = (1._rk8-em_wall(fl)) * lwtot(fl)

        sunwall_e_road(fl)      = 0._rk8
        shadewall_e_road(fl)    = 0._rk8
        road_e_sunwall(fl)      = 0._rk8
        shadewall_e_sunwall(fl) = 0._rk8
        road_e_shadewall(fl)    = 0._rk8
        sunwall_e_shadewall(fl) = 0._rk8

        ! step (2)

        if ( wtroad_imperv(fl) > 0.0_rk8 ) then
          lwnet_improad(fl) = lwnet_improad(fl)   - improad_a(fl)
        end if
        if ( wtroad_perv(fl)   > 0.0_rk8 ) then
          lwnet_perroad(fl) = lwnet_perroad(fl)   - perroad_a(fl)
        end if
        lwnet_sunwall(fl)   = lwnet_sunwall(fl)   - sunwall_a(fl)
        lwnet_shadewall(fl) = lwnet_shadewall(fl) - shadewall_a(fl)

        ! step (3)

        if ( wtroad_imperv(fl) > 0.0_rk8 ) then
          improad_r_sky(fl)       = improad_r(fl) * vf_sr(l)
          improad_r_sunwall(fl)   = improad_r(fl) * vf_wr(l)
          improad_r_shadewall(fl) = improad_r(fl) * vf_wr(l)
        end if

        if ( wtroad_perv(fl)   > 0.0_rk8 ) then
          perroad_r_sky(fl)       = perroad_r(fl) * vf_sr(l)
          perroad_r_sunwall(fl)   = perroad_r(fl) * vf_wr(l)
          perroad_r_shadewall(fl) = perroad_r(fl) * vf_wr(l)
        end if

        road_r_sky(fl)          = road_r(fl) * vf_sr(l)
        road_r_sunwall(fl)      = road_r(fl) * vf_wr(l)
        road_r_shadewall(fl)    = road_r(fl) * vf_wr(l)

        sunwall_r_sky(fl)       = sunwall_r(fl) * vf_sw(l)
        sunwall_r_road(fl)      = sunwall_r(fl) * vf_rw(l)
        sunwall_r_shadewall(fl) = sunwall_r(fl) * vf_ww(l)

        shadewall_r_sky(fl)     = shadewall_r(fl) * vf_sw(l)
        shadewall_r_road(fl)    = shadewall_r(fl) * vf_rw(l)
        shadewall_r_sunwall(fl) = shadewall_r(fl) * vf_ww(l)

        ! step (4)

        if ( wtroad_imperv(fl) > 0.0_rk8 ) then
          lwup_improad(fl) = lwup_improad(fl) + improad_r_sky(fl)
        end if
        if ( wtroad_perv(fl)   > 0.0_rk8 ) then
          lwup_perroad(fl) = lwup_perroad(fl) + perroad_r_sky(fl)
        end if
        lwup_sunwall(fl)   = lwup_sunwall(fl)   + sunwall_r_sky(fl)
        lwup_shadewall(fl) = lwup_shadewall(fl) + shadewall_r_sky(fl)

        ! step (5)

        crit = max(road_a(fl), sunwall_a(fl), shadewall_a(fl))
        if ( crit < .001_rk8 ) exit
      end do
      if ( iter >= niters ) then
        found(1) = .true.
        found_err(1) = crit
      end if

      ! total net longwave radiation for canyon.
      ! project wall fluxes to horizontal surface

      lwnet_canyon(fl) = 0.0_rk8
      if ( wtroad_imperv(fl) > 0.0_rk8 ) then
        lwnet_canyon(fl) = lwnet_canyon(fl) + &
                lwnet_improad(fl)*wtroad_imperv(fl)
      end if
      if ( wtroad_perv(fl) > 0.0_rk8 ) then
        lwnet_canyon(fl) = lwnet_canyon(fl) + lwnet_perroad(fl)*wtroad_perv(fl)
      end if
      lwnet_canyon(fl) = lwnet_canyon(fl) + &
              (lwnet_sunwall(fl) + lwnet_shadewall(fl))*canyon_hwr(fl)

      ! total emitted longwave for canyon. project wall fluxes to horizontal

      lwup_canyon(fl) = 0.0_rk8
      if ( wtroad_imperv(fl) > 0.0_rk8 ) then
        lwup_canyon(fl) = lwup_canyon(fl) + lwup_improad(fl)*wtroad_imperv(fl)
      end if
      if ( wtroad_perv(fl) > 0.0_rk8 ) then
        lwup_canyon(fl) = lwup_canyon(fl) + lwup_perroad(fl)*wtroad_perv(fl)
      end if
      lwup_canyon(fl) = lwup_canyon(fl) + &
              (lwup_sunwall(fl) + lwup_shadewall(fl))*canyon_hwr(fl)

      ! conservation check. note: previous conservation check confirms
      ! partioning of incident atmospheric longwave radiation to road
      ! and walls is conserved as
      ! lwdown (from atmosphere) = lwdown_improad + &
      !   lwdown_perroad + (lwdown_sunwall + lwdown_shadewall)*canyon_hwr

      err = lwnet_canyon(fl) - (lwup_canyon(fl) - lwdown(fl))
      if ( abs(err) > .10_rk8 ) then
        found(2) = .true.
        found_err(2) = err
      end if
    end do

    if( found(1) ) then
      write (stderr,*) 'urban net longwave radiation error: no convergence'
      write (stderr,*) 'Critical = ',found_err(1), ' > 0.001 !'
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if
    if( found(2) ) then
      write (stderr,*) 'urban net longwave radiation balance error',found_err(2)
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if

    ! Net longwave radiation for roof

    do concurrent ( l = 1:num_urbanl )
      lwup_roof(l) = em_roof(l)*sb*(t_roof(l)**4) + (1._rk8-em_roof(l))*lwdown(l)
      lwnet_roof(l) = lwup_roof(l) - lwdown(l)
    end do
  end subroutine net_longwave
  !
  ! Initialize urban surface dataset variables
  !
  subroutine UrbanClumpInit()
    use mod_clm_type, only : clm3
    use mod_clm_varcon, only : icol_roof, icol_sunwall, &
            icol_shadewall, icol_road_perv, icol_road_imperv, udens_base
    use mod_clm_filter, only : filter
    use mod_clm_urbaninput, only : urbinp
    implicit none

    integer(ik4), pointer, contiguous :: coli(:)  ! beginning column index for landunit
    integer(ik4), pointer, contiguous :: colf(:)  ! ending column index for landunit
    integer(ik4), pointer, contiguous :: lgridcell(:) ! gridcell of corresponding landunit
    integer(ik4), pointer, contiguous :: ctype(:)     ! column type
    integer(ik4), pointer, contiguous :: udenstype(:) ! urban density type

    integer(ik4) :: fl,ib,l,c,g   ! indices
    integer(ik4) :: num_urbanl    ! number of urban landunits
    integer(ik4) :: ier           ! error status
    integer(ik4) :: dindx         ! urban density type index

    ! Assign local pointers to derived type members (landunit-level)

    coli         => clm3%g%l%coli
    colf         => clm3%g%l%colf
    lgridcell    => clm3%g%l%gridcell
    udenstype    => clm3%g%l%udenstype

    ! Assign local pointers to derived type members (column-level)

    ctype      => clm3%g%l%c%itype

    ! Determine number of urban landunits

    num_urbanl = filter%num_urbanl

    ! Consistency check for urban columns

    do fl = 1, num_urbanl
      l = filter%urbanl(fl)
      do c = coli(l), colf(l)
        if ( ctype(c) /= icol_roof .and.  &
             ctype(c) /= icol_sunwall .and. ctype(c) /= icol_shadewall .and. &
             ctype(c) /= icol_road_perv .and. ctype(c) /= icol_road_imperv) then
          write(stderr,*)'error in urban column types for landunit = ',l
                write(stderr,*)'ctype= ',ctype(c)
                call fatal(__FILE__,__LINE__,'clm now stopping')
        end if
      end do
    end do

    ! Allocate memory for urban components

    if (num_urbanl > 0) then
      allocate( urban%canyon_hwr        (num_urbanl),        &
                urban%wtroad_perv       (num_urbanl),        &
                urban%ht_roof           (num_urbanl),        &
                urban%wtlunit_roof      (num_urbanl),        &
                urban%wind_hgt_canyon   (num_urbanl),        &
                urban%em_roof           (num_urbanl),        &
                urban%em_improad        (num_urbanl),        &
                urban%em_perroad        (num_urbanl),        &
                urban%em_wall           (num_urbanl),        &
                urban%alb_roof_dir      (num_urbanl,numrad), &
                urban%alb_roof_dif      (num_urbanl,numrad), &
                urban%alb_improad_dir   (num_urbanl,numrad), &
                urban%alb_perroad_dir   (num_urbanl,numrad), &
                urban%alb_improad_dif   (num_urbanl,numrad), &
                urban%alb_perroad_dif   (num_urbanl,numrad), &
                urban%alb_wall_dir      (num_urbanl,numrad), &
                urban%alb_wall_dif      (num_urbanl,numrad), stat=ier )
      if (ier /= 0) then
        write(stderr,*)'UrbanClumpInit: allocation error for urban derived type'
        call fatal(__FILE__,__LINE__,'clm now stopping')
      end if
    end if

    ! Set constants in derived type values for urban

    do fl = 1, num_urbanl
      l = filter%urbanl(fl)
      g = clm3%g%l%gridcell(l)
      dindx = udenstype(l) - udens_base
      urban%canyon_hwr     (fl) = urbinp%canyon_hwr     (g,dindx)
      urban%wtroad_perv    (fl) = urbinp%wtroad_perv    (g,dindx)
      urban%ht_roof        (fl) = urbinp%ht_roof        (g,dindx)
      urban%wtlunit_roof   (fl) = urbinp%wtlunit_roof   (g,dindx)
      urban%wind_hgt_canyon(fl) = urbinp%wind_hgt_canyon(g,dindx)
      do ib = 1, numrad
        urban%alb_roof_dir   (fl,ib) = urbinp%alb_roof_dir   (g,dindx,ib)
        urban%alb_roof_dif   (fl,ib) = urbinp%alb_roof_dif   (g,dindx,ib)
        urban%alb_improad_dir(fl,ib) = urbinp%alb_improad_dir(g,dindx,ib)
        urban%alb_perroad_dir(fl,ib) = urbinp%alb_perroad_dir(g,dindx,ib)
        urban%alb_improad_dif(fl,ib) = urbinp%alb_improad_dif(g,dindx,ib)
        urban%alb_perroad_dif(fl,ib) = urbinp%alb_perroad_dif(g,dindx,ib)
        urban%alb_wall_dir   (fl,ib) = urbinp%alb_wall_dir   (g,dindx,ib)
        urban%alb_wall_dif   (fl,ib) = urbinp%alb_wall_dif   (g,dindx,ib)
      end do
      urban%em_roof   (fl) = urbinp%em_roof   (g,dindx)
      urban%em_improad(fl) = urbinp%em_improad(g,dindx)
      urban%em_perroad(fl) = urbinp%em_perroad(g,dindx)
      urban%em_wall   (fl) = urbinp%em_wall   (g,dindx)
    end do
  end subroutine UrbanClumpInit
  !
  ! Turbulent and momentum fluxes from urban canyon (consisting of roof,
  ! sunwall, shadewall, pervious and impervious road).
  !
  subroutine UrbanFluxes (lbp, ubp, lbl, ubl, lbc, ubc, &
                          num_nourbanl, filter_nourbanl, &
                          num_urbanl, filter_urbanl, &
                          num_urbanp, filter_urbanp)
    use mod_clm_type, only : clm3
    use mod_clm_varcon, only : cpair, vkc, spval, icol_roof, icol_sunwall, &
             icol_shadewall, icol_road_perv, icol_road_imperv, &
             grav, pondmx_urban, rpi, rgas, &
             ht_wasteheat_factor, ac_wasteheat_factor, &
             wasteheat_limit
    use mod_clm_frictionvelocity, only : FrictionVelocity, zetamaxstable
    use mod_clm_qsat, only : QSat
    use mod_clm_varpar, only : maxpatch_urb, nlevurb, nlevgrnd
    use mod_clm_atmlnd, only : clm_a2l
    implicit none
    integer(ik4), intent(in)  :: lbp, ubp    ! pft-index bounds
    integer(ik4), intent(in)  :: lbl, ubl    ! landunit-index bounds
    integer(ik4), intent(in)  :: lbc, ubc    ! column-index bounds
    integer(ik4), intent(in) :: num_nourbanl ! number of non-urban landunits
    ! non-urban landunit filter
    integer(ik4), intent(in) :: filter_nourbanl(ubl-lbl+1)
    ! number of urban landunits
    integer(ik4), intent(in) :: num_urbanl
    ! urban landunit filter
    integer(ik4), intent(in) :: filter_urbanl(ubl-lbl+1)
    ! number of urban pfts
    integer(ik4), intent(in) :: num_urbanp
    ! urban pft filter
    integer(ik4), intent(in) :: filter_urbanp(ubp-lbp+1)

    ! height of urban roof (m)
    real(rk8), pointer, contiguous :: ht_roof(:)
    ! weight of roof with respect to landunit
    real(rk8), pointer, contiguous :: wtlunit_roof(:)
    ! ratio of building height to street width
    real(rk8), pointer, contiguous :: canyon_hwr(:)
    ! weight of pervious road wrt total road
    real(rk8), pointer, contiguous :: wtroad_perv(:)
    ! height above road at which wind in canyon is to be computed (m)
    real(rk8), pointer, contiguous :: wind_hgt_canyon(:)

    ! atmospheric wind speed in east direction (m/s)
    real(rk8), pointer, contiguous :: forc_u(:)
    ! atmospheric wind speed in north direction (m/s)
    real(rk8), pointer, contiguous :: forc_v(:)
    ! density (kg/m**3)
    real(rk8), pointer, contiguous :: forc_rho(:)
    ! observational height of wind at pft-level (m)
    real(rk8), pointer, contiguous :: forc_hgt_u_pft(:)
    ! observational height of temperature at pft-level (m)
    real(rk8), pointer, contiguous :: forc_hgt_t_pft(:)
    real(rk8), pointer, contiguous :: forc_q(:)    ! atmospheric specific humidity (kg/kg)
    real(rk8), pointer, contiguous :: forc_t(:)    ! atmospheric temperature (K)
    real(rk8), pointer, contiguous :: forc_th(:)   ! atmospheric potential temperature (K)
    real(rk8), pointer, contiguous :: forc_pbot(:) ! atmospheric pressure (Pa)

    ! momentum roughness length of urban landunit (m)
    real(rk8), pointer, contiguous :: z_0_town(:)
    ! displacement height of urban landunit (m)
    real(rk8), pointer, contiguous :: z_d_town(:)

    integer(ik4), pointer, contiguous :: pgridcell(:)  ! gridcell of corresponding pft
    integer(ik4), pointer, contiguous :: pcolumn(:)    ! column of corresponding pft
    integer(ik4), pointer, contiguous :: lgridcell(:)  ! gridcell of corresponding landunit
    integer(ik4), pointer, contiguous :: plandunit(:)  ! pft's landunit index
    integer(ik4), pointer, contiguous :: ctype(:)      ! column type
    ! beginning column index for landunit
    integer(ik4), pointer, contiguous :: coli(:)
    integer(ik4), pointer, contiguous :: colf(:)   ! ending column index for landunit
    integer(ik4), pointer, contiguous :: pfti(:)   ! beginning pft index for landunit
    integer(ik4), pointer, contiguous :: pftf(:)   ! ending pft index for landunit

    real(rk8), pointer, contiguous :: taf(:)  ! urban canopy air temperature (K)
    real(rk8), pointer, contiguous :: qaf(:)  ! urban canopy air specific humidity (kg/kg)
    integer(ik4), pointer, contiguous :: npfts(:) ! landunit's number of pfts (columns)
    real(rk8), pointer, contiguous :: t_grnd(:)    ! ground surface temperature (K)
    real(rk8), pointer, contiguous :: qg(:)   ! specific humidity at ground surface (kg/kg)
    ! latent heat of evaporation (/sublimation) (J/kg)
    real(rk8), pointer, contiguous :: htvp(:)
    ! temperature derivative of "qg"
    real(rk8), pointer, contiguous :: dqgdT(:)
    ! traffic sensible heat flux (W/m**2)
    real(rk8), pointer, contiguous :: eflx_traffic(:)
    ! multiplicative urban traffic factor for sensible heat flux
    real(rk8), pointer, contiguous :: eflx_traffic_factor(:)
    ! sensible heat flux from urban heating/cooling sources
    ! of waste heat (W/m**2)
    real(rk8), pointer, contiguous :: eflx_wasteheat(:)
    ! sensible heat flux put back into canyon due to removal by AC (W/m**2)
    real(rk8), pointer, contiguous :: eflx_heat_from_ac(:)
    real(rk8), pointer, contiguous :: t_soisno(:,:)     ! soil temperature (K)
    ! urban air conditioning flux (W/m**2)
    real(rk8), pointer, contiguous :: eflx_urban_ac(:)
    real(rk8), pointer, contiguous :: eflx_urban_heat(:) ! urban heating flux (W/m**2)
    real(rk8), pointer, contiguous :: londeg(:)          ! longitude (degrees)
    real(rk8), pointer, contiguous :: h2osoi_ice(:,:)    ! ice lens (kg/m2)
    real(rk8), pointer, contiguous :: h2osoi_liq(:,:)    ! liquid water (kg/m2)
    ! fraction of ground covered by snow (0 to 1)
    real(rk8), pointer, contiguous :: frac_sno(:)
    real(rk8), pointer, contiguous :: snow_depth(:)   ! snow height (m)
    real(rk8), pointer, contiguous :: h2osno(:)       ! snow water (mm H2O)
    integer(ik4), pointer, contiguous :: snl(:)      ! number of snow layers
    ! effective fraction of roots in each soil layer for urban pervious road
    real(rk8), pointer, contiguous :: rootr_road_perv(:,:)
    ! Urban factor that reduces ground saturated specific humidity (-)
    real(rk8), pointer, contiguous :: soilalpha_u(:)

    ! downward longwave radiation below the canopy (W/m**2)
    real(rk8), pointer, contiguous :: dlrad(:)
    ! upward longwave radiation above the canopy (W/m**2)
    real(rk8), pointer, contiguous :: ulrad(:)
    ! deriv, of soil sensible heat flux wrt soil temp (W/m**2/K)
    real(rk8), pointer, contiguous :: cgrnds(:)
    ! deriv of soil latent heat flux wrt soil temp (W/m**2/K)
    real(rk8), pointer, contiguous :: cgrndl(:)
    ! deriv. of soil energy flux wrt to soil temp (W/m**2/K)
    real(rk8), pointer, contiguous :: cgrnd(:)
    ! Friction Velocity (m/s)
    real(rk8), pointer, contiguous :: ustarp(:)
    ! wind (shear) stress: e-w (kg/m/s**2)
    real(rk8), pointer, contiguous :: taux(:)
    ! wind (shear) stress: n-s (kg/m/s**2)
    real(rk8), pointer, contiguous :: tauy(:)
    ! sensible heat flux from ground (W/m**2) [+ to atm]
    real(rk8), pointer, contiguous :: eflx_sh_grnd(:)
    ! total sensible heat flux (W/m**2) [+ to atm]
    real(rk8), pointer, contiguous :: eflx_sh_tot(:)
    ! urban total sensible heat flux (W/m**2) [+ to atm]
    real(rk8), pointer, contiguous :: eflx_sh_tot_u(:)
    ! soil evaporation (mm H2O/s) (+ = to atm)
    real(rk8), pointer, contiguous :: qflx_evap_soi(:)
    ! vegetation transpiration (mm H2O/s) (+ = to atm)
    real(rk8), pointer, contiguous :: qflx_tran_veg(:)
    ! vegetation evaporation (mm H2O/s) (+ = to atm)
    real(rk8), pointer, contiguous :: qflx_evap_veg(:)
    ! qflx_evap_soi + qflx_evap_can + qflx_tran_veg
    real(rk8), pointer, contiguous :: qflx_evap_tot(:)
    ! 2 m height surface air temperature (K)
    real(rk8), pointer, contiguous :: t_ref2m(:)
    ! 2 m height surface specific humidity (kg/kg)
    real(rk8), pointer, contiguous :: q_ref2m(:)
    ! Urban 2 m height surface air temperature (K)
    real(rk8), pointer, contiguous :: t_ref2m_u(:)
    real(rk8), pointer, contiguous :: t_veg(:) ! vegetation temperature (K)
    real(rk8), pointer, contiguous :: ram1(:)  ! aerodynamical resistance (s/m)
    real(rk8), pointer, contiguous :: rah1(:)  ! thermal resistance (s/m)
    real(rk8), pointer, contiguous :: br1(:)   ! bulk Richardson number
    ! effective fraction of roots in each soil layer
    real(rk8), pointer, contiguous :: rootr(:,:)
    ! sunlit leaf photosynthesis (umol CO2 /m**2/ s)
    real(rk8), pointer, contiguous :: psnsun(:)
    ! shaded leaf photosynthesis (umol CO2 /m**2/ s)
    real(rk8), pointer, contiguous :: psnsha(:)
    ! internal building temperature (K)
    real(rk8), pointer, contiguous :: t_building(:)
    ! 2 m height surface relative humidity (%)
    real(rk8), pointer, contiguous :: rh_ref2m(:)
    ! Urban 2 m height surface relative humidity (%)
    real(rk8), pointer, contiguous :: rh_ref2m_u(:)
    ! sensible heat flux from snow (W/m**2) [+ to atm]
    real(rk8), pointer, contiguous :: eflx_sh_snow(:)
    ! sensible heat flux from soil (W/m**2) [+ to atm]
    real(rk8), pointer, contiguous :: eflx_sh_soil(:)
    ! sensible heat flux from soil (W/m**2) [+ to atm]
    real(rk8), pointer, contiguous :: eflx_sh_h2osfc(:)

    character(len=*), parameter :: sub="UrbanFluxes"
    integer(ik4)  :: fl,f,p,c,l,g,j,pi     ! indices

    ! wind at canyon top (m/s)
    real(rk8) :: canyontop_wind(num_urbanl)
    ! u-component of wind speed inside canyon (m/s)
    real(rk8) :: canyon_u_wind(num_urbanl)
    ! net wind speed inside canyon (m/s)
    real(rk8) :: canyon_wind(num_urbanl)
    ! resistance to heat and moisture transfer from canyon road/walls
    ! to canyon air (s/m)
    real(rk8) :: canyon_resistance(num_urbanl)

    real(rk8) :: ur(lbl:ubl)    ! wind speed at reference height (m/s)
    real(rk8) :: ustar(lbl:ubl) ! friction velocity (m/s)
    real(rk8) :: ramu(lbl:ubl)  ! aerodynamic resistance (s/m)
    real(rk8) :: rahu(lbl:ubl)  ! thermal resistance (s/m)
    real(rk8) :: bru(lbl:ubl)   ! bulk Richardson number
    real(rk8) :: rawu(lbl:ubl)  ! moisture resistance (s/m)
    real(rk8) :: temp1(lbl:ubl) ! relation for potential temperature profile
    ! relation for potential temperature profile applied at 2-m
    real(rk8) :: temp12m(lbl:ubl)
    real(rk8) :: temp2(lbl:ubl) ! relation for specific humidity profile
    ! relation for specific humidity profile applied at 2-m
    real(rk8) :: temp22m(lbl:ubl)
    ! intermediate variable (forc_t+0.0098*forc_hgt_t)
    real(rk8) :: thm_g(lbl:ubl)
    real(rk8) :: thv_g(lbl:ubl) ! virtual potential temperature (K)
    ! diff of virtual temp. between ref. height and surface
    real(rk8) :: dth(lbl:ubl)
    ! diff of humidity between ref. height and surface
    real(rk8) :: dqh(lbl:ubl)
    ! Temperature and humidity differences for one canyon surface.
    real(rk8) :: dth_surface, dqh_surface
    ! reference height "minus" zero displacement height (m)
    real(rk8) :: zldis(lbl:ubl)
    ! wind speed including the stablity effect (m/s)
    real(rk8) :: um(lbl:ubl)
    real(rk8) :: obu(lbl:ubl)       ! Monin-Obukhov length (m)
    real(rk8) :: taf_numer(lbl:ubl) ! numerator of taf equation (K m/s)
    real(rk8) :: taf_denom(lbl:ubl) ! denominator of taf equation (m/s)
    real(rk8) :: qaf_numer(lbl:ubl) ! numerator of qaf equation (kg m/kg s)
    real(rk8) :: qaf_denom(lbl:ubl) ! denominator of qaf equation (m/s)
    ! sensible heat conductance for urban air to atmospheric air (m/s)
    real(rk8) :: wtas(lbl:ubl)
    ! latent heat conductance for urban air to atmospheric air (m/s)
    real(rk8) :: wtaq(lbl:ubl)
    ! sum of wtas, wtus_roof, wtus_road_perv, wtus_road_imperv,
    ! wtus_sunwall, wtus_shadewall
    real(rk8) :: wts_sum(lbl:ubl)
    ! sum of wtaq, wtuq_roof, wtuq_road_perv, wtuq_road_imperv,
    ! wtuq_sunwall, wtuq_shadewall
    real(rk8) :: wtq_sum(lbl:ubl)
    real(rk8) :: beta(lbl:ubl)  ! coefficient of convective velocity
    real(rk8) :: zii(lbl:ubl)   ! convective boundary layer height (m)

    real(rk8) :: fm(lbl:ubl) ! needed for BGC only to diagnose 10m wind speed

    ! sensible heat conductance for urban columns (m/s)
    real(rk8) :: wtus(lbc:ubc)
    ! latent heat conductance for urban columns (m/s)
    real(rk8) :: wtuq(lbc:ubc)

    integer(ik4)  :: iter  ! iteration index
    ! diff of vir. poten. temp. between ref. height and surface
    real(rk8) :: dthv
    real(rk8) :: tstar    ! temperature scaling parameter
    real(rk8) :: qstar    ! moisture scaling parameter
    real(rk8) :: thvstar  ! virtual potential temperature scaling parameter
    ! sensible heat conductance for roof (not scaled) (m/s)
    real(rk8) :: wtus_roof(lbl:ubl)
    ! latent heat conductance for roof (not scaled) (m/s)
    real(rk8) :: wtuq_roof(lbl:ubl)
    ! sensible heat conductance for pervious road (not scaled) (m/s)
    real(rk8) :: wtus_road_perv(lbl:ubl)
    ! latent heat conductance for pervious road (not scaled) (m/s)
    real(rk8) :: wtuq_road_perv(lbl:ubl)
    ! sensible heat conductance for impervious road (not scaled) (m/s)
    real(rk8) :: wtus_road_imperv(lbl:ubl)
    ! latent heat conductance for impervious road (not scaled) (m/s)
    real(rk8) :: wtuq_road_imperv(lbl:ubl)
    ! sensible heat conductance for sunwall (not scaled) (m/s)
    real(rk8) :: wtus_sunwall(lbl:ubl)
    ! latent heat conductance for sunwall (not scaled) (m/s)
    real(rk8) :: wtuq_sunwall(lbl:ubl)
    ! sensible heat conductance for shadewall (not scaled) (m/s)
    real(rk8) :: wtus_shadewall(lbl:ubl)
    ! latent heat conductance for shadewall (not scaled) (m/s)
    real(rk8) :: wtuq_shadewall(lbl:ubl)
    ! temperature of inner layer of sunwall (K)
    real(rk8) :: t_sunwall_innerl(lbl:ubl)
    ! temperature of inner layer of shadewall (K)
    real(rk8) :: t_shadewall_innerl(lbl:ubl)
    ! temperature of inner layer of roof (K)
    real(rk8) :: t_roof_innerl(lbl:ubl)
    real(rk8) :: lngth_roof   ! length of roof (m)
    real(rk8) :: wc     ! convective velocity (m/s)
    real(rk8) :: zeta   ! dimensionless height used in Monin-Obukhov theory
    ! upper limit of zeta in stable conditions
    real(rk8) :: zetamax
    ! scaled sensible heat flux from ground (W/m**2) [+ to atm]
    real(rk8) :: eflx_sh_grnd_scale(lbp:ubp)
    ! scaled soil evaporation (mm H2O/s) (+ = to atm)
    real(rk8) :: qflx_evap_soi_scale(lbp:ubp)
    ! sensible heat flux from urban heating/cooling sources of
    ! waste heat for roof (W/m**2)
    real(rk8) :: eflx_wasteheat_roof(lbl:ubl)
    ! sensible heat flux from urban heating/cooling sources of
    ! waste heat for sunwall (W/m**2)
    real(rk8) :: eflx_wasteheat_sunwall(lbl:ubl)
    ! sensible heat flux from urban heating/cooling sources of
    ! waste heat for shadewall (W/m**2)
    real(rk8) :: eflx_wasteheat_shadewall(lbl:ubl)
    ! sensible heat flux put back into canyon due to heat removal
    ! by AC for roof (W/m**2)
    real(rk8) :: eflx_heat_from_ac_roof(lbl:ubl)
    ! sensible heat flux put back into canyon due to heat removal
    ! by AC for sunwall (W/m**2)
    real(rk8) :: eflx_heat_from_ac_sunwall(lbl:ubl)
    ! sensible heat flux put back into canyon due to heat removal
    ! by AC for shadewall (W/m**2)
    real(rk8) :: eflx_heat_from_ac_shadewall(lbl:ubl)
    ! total sensible heat flux for error check (W/m**2)
    real(rk8) :: eflx(lbl:ubl)
    ! total water vapor flux for error check (kg/m**2/s)
    real(rk8) :: qflx(lbl:ubl)
    ! sum of scaled sensible heat fluxes for urban columns
    ! for error check (W/m**2)
    real(rk8) :: eflx_scale(lbl:ubl)
    ! sum of scaled water vapor fluxes for urban columns
    ! for error check (kg/m**2/s)
    real(rk8) :: qflx_scale(lbl:ubl)
    ! sensible heat flux error (W/m**2)
    real(rk8) :: eflx_err(lbl:ubl)
    ! water vapor flux error (kg/m**2/s)
    real(rk8) :: qflx_err(lbl:ubl)
    ! fraction of roof surface that is wet (-)
    real(rk8) :: fwet_roof
    ! fraction of impervious road surface that is wet (-)
    real(rk8) :: fwet_road_imperv

    ! maximum number of iterations for surface temperature
    integer(ik4), parameter  :: niters = 3
    ! seconds into current date in local time (sec)
    integer(ik4)  :: local_secp1(lbl:ubl)
    real(rk8) :: dtime  ! land model time step (sec)
    ! calendar info for current time step
    integer(ik4)  :: secs
    logical  :: found   ! flag in search loop
    ! index of first found in search loop
    integer(ik4)  :: indexl
    real(rk8) :: z_d_town_loc(lbl:ubl)  ! temporary copy
    real(rk8) :: z_0_town_loc(lbl:ubl)  ! temporary copy
    ! Dry adiabatic lapse rate (K/m)
    real(rk8), parameter :: lapse_rate = 0.0098_rk8
    ! 2 m height surface saturated vapor pressure [Pa]
    real(rk8) :: e_ref2m
    ! derivative of 2 m height surface saturated vapor pressure on t_ref2m
    real(rk8) :: de2mdT
    ! 2 m height surface saturated specific humidity [kg/kg]
    real(rk8) :: qsat_ref2m
    ! derivative of 2 m height surface saturated specific humidity on t_ref2m
    real(rk8) :: dqsat2mdT
    ! logicals to avoid trim
    logical :: urb_wh_on, urb_hc_on
    ! Error found flags and indexes (last valid ones)
    logical :: found_h, found_r, loutofrange
    integer :: lerr_h, lerr_r, flerr_r, cerr

    ! Assign pointers into module urban

    if ( num_urbanl > 0 )then
      ht_roof            => urban%ht_roof
      wtlunit_roof       => urban%wtlunit_roof
      canyon_hwr         => urban%canyon_hwr
      wtroad_perv        => urban%wtroad_perv
      wind_hgt_canyon    => urban%wind_hgt_canyon
    else
      ht_roof            => null( )
      wtlunit_roof       => null( )
      canyon_hwr         => null( )
      wtroad_perv        => null( )
      wind_hgt_canyon    => null( )
    end if

    ! Assign local pointers to multi-level derived type members (gridcell level)

    forc_t     => clm_a2l%forc_t
    forc_th    => clm_a2l%forc_th
    forc_u     => clm_a2l%forc_u
    forc_v     => clm_a2l%forc_v
    forc_rho   => clm_a2l%forc_rho
    forc_q     => clm_a2l%forc_q
    forc_pbot  => clm_a2l%forc_pbot
    londeg     => clm3%g%londeg

    ! Assign local pointers to derived type members (landunit level)

    pfti                => clm3%g%l%pfti
    pftf                => clm3%g%l%pftf
    coli                => clm3%g%l%coli
    colf                => clm3%g%l%colf
    lgridcell           => clm3%g%l%gridcell
    z_0_town            => clm3%g%l%z_0_town
    z_d_town            => clm3%g%l%z_d_town
    taf                 => clm3%g%l%lps%taf
    qaf                 => clm3%g%l%lps%qaf
    npfts               => clm3%g%l%npfts
    eflx_traffic        => clm3%g%l%lef%eflx_traffic
    eflx_traffic_factor => clm3%g%l%lef%eflx_traffic_factor
    eflx_wasteheat      => clm3%g%l%lef%eflx_wasteheat
    eflx_heat_from_ac   => clm3%g%l%lef%eflx_heat_from_ac
    t_building          => clm3%g%l%lps%t_building

    ! Assign local pointers to derived type members (column level)

    ctype              => clm3%g%l%c%itype
    t_grnd             => clm3%g%l%c%ces%t_grnd
    qg                 => clm3%g%l%c%cws%qg
    htvp               => clm3%g%l%c%cps%htvp
    dqgdT              => clm3%g%l%c%cws%dqgdT
    t_soisno           => clm3%g%l%c%ces%t_soisno
    eflx_urban_ac      => clm3%g%l%c%cef%eflx_urban_ac
    eflx_urban_heat    => clm3%g%l%c%cef%eflx_urban_heat
    h2osoi_ice         => clm3%g%l%c%cws%h2osoi_ice
    h2osoi_liq         => clm3%g%l%c%cws%h2osoi_liq
    frac_sno           => clm3%g%l%c%cps%frac_sno
    snow_depth         => clm3%g%l%c%cps%snow_depth
    h2osno             => clm3%g%l%c%cws%h2osno
    snl                => clm3%g%l%c%cps%snl
    rootr_road_perv    => clm3%g%l%c%cps%rootr_road_perv
    soilalpha_u        => clm3%g%l%c%cws%soilalpha_u

    ! Assign local pointers to derived type members (pft level)

    pgridcell      => clm3%g%l%c%p%gridcell
    pcolumn        => clm3%g%l%c%p%column
    plandunit      => clm3%g%l%c%p%landunit
    ram1           => clm3%g%l%c%p%pps%ram1
    rah1           => clm3%g%l%c%p%pps%rah1
    br1            => clm3%g%l%c%p%pps%br1
    dlrad          => clm3%g%l%c%p%pef%dlrad
    ulrad          => clm3%g%l%c%p%pef%ulrad
    cgrnds         => clm3%g%l%c%p%pef%cgrnds
    cgrndl         => clm3%g%l%c%p%pef%cgrndl
    cgrnd          => clm3%g%l%c%p%pef%cgrnd
    ustarp         => clm3%g%l%c%p%pmf%ustar
    taux           => clm3%g%l%c%p%pmf%taux
    tauy           => clm3%g%l%c%p%pmf%tauy
    eflx_sh_grnd   => clm3%g%l%c%p%pef%eflx_sh_grnd
    eflx_sh_tot    => clm3%g%l%c%p%pef%eflx_sh_tot
    eflx_sh_tot_u  => clm3%g%l%c%p%pef%eflx_sh_tot_u
    qflx_evap_soi  => clm3%g%l%c%p%pwf%qflx_evap_soi
    qflx_tran_veg  => clm3%g%l%c%p%pwf%qflx_tran_veg
    qflx_evap_veg  => clm3%g%l%c%p%pwf%qflx_evap_veg
    qflx_evap_tot  => clm3%g%l%c%p%pwf%qflx_evap_tot
    t_ref2m        => clm3%g%l%c%p%pes%t_ref2m
    q_ref2m        => clm3%g%l%c%p%pes%q_ref2m
    t_ref2m_u      => clm3%g%l%c%p%pes%t_ref2m_u
    t_veg          => clm3%g%l%c%p%pes%t_veg
    rootr          => clm3%g%l%c%p%pps%rootr
    psnsun         => clm3%g%l%c%p%pcf%psnsun
    psnsha         => clm3%g%l%c%p%pcf%psnsha
    forc_hgt_u_pft => clm3%g%l%c%p%pps%forc_hgt_u_pft
    forc_hgt_t_pft => clm3%g%l%c%p%pps%forc_hgt_t_pft
    forc_hgt_u_pft => clm3%g%l%c%p%pps%forc_hgt_u_pft
    forc_hgt_t_pft => clm3%g%l%c%p%pps%forc_hgt_t_pft
    rh_ref2m       => clm3%g%l%c%p%pes%rh_ref2m
    rh_ref2m_u     => clm3%g%l%c%p%pes%rh_ref2m_u

    eflx_sh_snow   => clm3%g%l%c%p%pef%eflx_sh_snow
    eflx_sh_soil   => clm3%g%l%c%p%pef%eflx_sh_soil
    eflx_sh_h2osfc => clm3%g%l%c%p%pef%eflx_sh_h2osfc

    ! Define fields that appear on the restart file for non-urban landunits

    do concurrent ( fl = 1:num_nourbanl )
      l = filter_nourbanl(fl)
      taf(l) = spval
      qaf(l) = spval
    end do

    ! Set constants (same as in Biogeophysics1Mod)
    ! Should be set to the same values as in Biogeophysics1Mod
    !$acc kernels
    beta(lbl:ubl) = 1._rk8
    ! Should be set to the same values as in Biogeophysics1Mod
    zii(lbl:ubl)  = 1000._rk8
    !$acc end kernels

    ! Get current date
    dtime = int(dtsrf,ik4)
    secs = int(nextdate%second_of_day,ik4)

    ! Compute canyontop wind using Masson (2000)

    found_h = .false.
    found_r = .false.
    !$acc parallel loop gang vector copy(found_h,found_r) &
    !$acc          copyout(flerr_r,lerr_r,lerr_h)
    do fl = 1, num_urbanl
      l = filter_urbanl(fl)
      g = lgridcell(l)

      local_secp1(l) = int(secs + nint((londeg(g)/degpsec)/dtime)*dtime, ik4)
      local_secp1(l) = mod(local_secp1(l),isecspday)

      ! Error checks

      if (ht_roof(fl) - z_d_town(l) <= z_0_town(l)) then
        found_r = .true.
        flerr_r = fl
        lerr_r = l
      end if
      if (forc_hgt_u_pft(pfti(l)) - z_d_town(l) <= z_0_town(l)) then
        found_h = .true.
        lerr_h = l
      end if

      ! Magnitude of atmospheric wind

      ur(l) = max(1.0_rk8,sqrt(forc_u(g)*forc_u(g)+forc_v(g)*forc_v(g)))

      ! Canyon top wind

      canyontop_wind(fl) = ur(l) * &
             log( (ht_roof(fl)-z_d_town(l)) / z_0_town(l) ) / &
             log( (forc_hgt_u_pft(pfti(l))-z_d_town(l)) / z_0_town(l) )

      ! U component of canyon wind

      if (canyon_hwr(fl) < 0.5_rk8) then  ! isolated roughness flow
        canyon_u_wind(fl) = canyontop_wind(fl) * exp( -0.5_rk8*canyon_hwr(fl)* &
             (1._rk8-(wind_hgt_canyon(fl)/ht_roof(fl))) )
      else if (canyon_hwr(fl) < 1.0_rk8) then ! wake interference flow
        canyon_u_wind(fl) = canyontop_wind(fl) * (1._rk8+2._rk8*(2._rk8/rpi - 1._rk8)* &
             (ht_roof(fl)/(ht_roof(fl)/canyon_hwr(fl)) - 0.5_rk8)) * &
             exp(-0.5_rk8*canyon_hwr(fl)*(1._rk8-(wind_hgt_canyon(fl)/ht_roof(fl))))
      else  ! skimming flow
        canyon_u_wind(fl) = canyontop_wind(fl) * (2._rk8/rpi) * &
             exp(-0.5_rk8*canyon_hwr(fl)*(1._rk8-(wind_hgt_canyon(fl)/ht_roof(fl))))
      end if
    end do

    if ( found_r ) then
      !$acc update host(ht_roof,z_d_town,z_0_town)
      write (stderr,*) 'aerodynamic parameter error in UrbanFluxes'
      write (stderr,*) 'h_r - z_d <= z_0'
      write (stderr,*) 'ht_roof, z_d_town, z_0_town: ', &
              ht_roof(flerr_r), z_d_town(lerr_r), z_0_town(lerr_r)
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if

    if ( found_h ) then
      !$acc update host(forc_hgt_u_pft,pfti,z_d_town,z_0_town)
      write (stderr,*) 'aerodynamic parameter error in UrbanFluxes'
      write (stderr,*) 'h_u - z_d <= z_0'
      write (stderr,*) 'forc_hgt_u_pft, z_d_town, z_0_town: ', &
              forc_hgt_u_pft(pfti(lerr_h)), z_d_town(lerr_h), z_0_town(lerr_h)
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if

    zetamax = zetamaxstable

    ! Compute fluxes - Follows CLM approach for bare soils (Oleson et al 2004)
    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)
      g = lgridcell(l)

      thm_g(l) = forc_t(g) + lapse_rate*forc_hgt_t_pft(pfti(l))
      thv_g(l) = forc_th(g)*(1._rk8+0.61_rk8*forc_q(g))
      dth(l)   = thm_g(l)-taf(l)
      dqh(l)   = forc_q(g)-qaf(l)
      dthv     = dth(l)*(1._rk8+0.61_rk8*forc_q(g))+0.61_rk8*forc_th(g)*dqh(l)
      zldis(l) = forc_hgt_u_pft(pfti(l)) - z_d_town(l)

      ! Initialize Monin-Obukhov length and wind speed including
      ! convective velocity

      call MoninObukIni_new(ur(l), thv_g(l), dthv, zldis(l), &
                        z_0_town(l), zetamax, um(l), bru(l), obu(l))

    end do

    ! Initialize conductances
    !$acc kernels
    wtus_roof(lbl:ubl)        = 0._rk8
    wtus_road_perv(lbl:ubl)   = 0._rk8
    wtus_road_imperv(lbl:ubl) = 0._rk8
    wtus_sunwall(lbl:ubl)     = 0._rk8
    wtus_shadewall(lbl:ubl)   = 0._rk8
    wtuq_roof(lbl:ubl)        = 0._rk8
    wtuq_road_perv(lbl:ubl)   = 0._rk8
    wtuq_road_imperv(lbl:ubl) = 0._rk8
    wtuq_sunwall(lbl:ubl)     = 0._rk8
    wtuq_shadewall(lbl:ubl)   = 0._rk8
    !$acc end kernels

    ! Make copies so that array sections are not passed in function calls
    ! to friction velocity

    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)
      z_d_town_loc(l) = z_d_town(l)
      z_0_town_loc(l) = z_0_town(l)
    end do

    ! Start stability iteration

    do iter = 1, niters

      ! Get friction velocity, relation for potential
      ! temperature and humidity profiles of surface boundary layer.

      if ( num_urbanl > 0 ) then
        call FrictionVelocity(lbl, ubl, num_urbanl, filter_urbanl, &
                  z_d_town_loc, z_0_town_loc, z_0_town_loc, z_0_town_loc, &
                  obu, iter, ur, um, ustar, temp1, temp2, temp12m, &
                  temp22m, fm, landunit_index=.true.)
      end if

      do concurrent ( fl = 1:num_urbanl )
        l = filter_urbanl(fl)
        g = lgridcell(l)

        ! Determine aerodynamic resistance to fluxes from urban canopy air to
        ! atmosphere

        ramu(l) = 1._rk8/(ustar(l)*ustar(l)/um(l))
        rahu(l) = 1._rk8/(temp1(l)*ustar(l))
        rawu(l) = 1._rk8/(temp2(l)*ustar(l))

        ! Determine magnitude of canyon wind by using horizontal wind determined
        ! previously and vertical wind from friction velocity (Masson 2000)

        canyon_wind(fl) = sqrt(canyon_u_wind(fl)**2._rk8 + ustar(l)**2._rk8)

        ! Determine canyon_resistance (currently this single resistance
        ! determines the resistance from urban surfaces (roof, pervious
        ! and impervious road, sunlit and shaded walls) to urban canopy air,
        ! since it is only dependent on wind speed
        ! Also from Masson 2000.

        canyon_resistance(fl) = cpair * forc_rho(g) / &
                (11.8_rk8 + 4.2_rk8*canyon_wind(fl))

      end do

      ! This is the first term in the equation solutions for urban canopy
      ! air temperature and specific humidity (numerator) and is a landunit
      ! quantity
      do concurrent ( fl = 1:num_urbanl )
        l = filter_urbanl(fl)
        g = lgridcell(l)

        taf_numer(l) = thm_g(l)/rahu(l)
        taf_denom(l) = 1._rk8/rahu(l)
        qaf_numer(l) = forc_q(g)/rawu(l)
        qaf_denom(l) = 1._rk8/rawu(l)

        ! First term needed for derivative of heat fluxes
        wtas(l) = 1._rk8/rahu(l)
        wtaq(l) = 1._rk8/rawu(l)

      end do

      ! Gather other terms for other urban columns for numerator and
      ! denominator of equations for urban canopy air temperature and
      ! specific humidity

      urb_wh_on = .false.
      urb_hc_on = .false.
      if (trim(urban_hac) == urban_wasteheat_on) urb_wh_on = .true.
      if (trim(urban_hac) == urban_hac_on ) urb_hc_on = .true.

      loutofrange = .false.
#ifdef STDPAR_FIXED
      do concurrent ( fl = 1:num_urbanl ) shared(loutofrange,cerr)
#else
      !$acc parallel loop gang vector copy(loutofrange) copyout(cerr)
      do fl = 1, num_urbanl
#endif
        l = filter_urbanl(fl)
        !$acc loop seq
        do pi = 1, maxpatch_urb
          if ( pi <= npfts(l) ) then
            c = coli(l) + pi - 1

            if (ctype(c) == icol_roof) then

              ! scaled sensible heat conductance
              wtus(c) = wtlunit_roof(fl)/canyon_resistance(fl)
              ! unscaled sensible heat conductance
              wtus_roof(l) = 1._rk8/canyon_resistance(fl)

              if (snow_depth(c) > 0._rk8) then
                fwet_roof = min(snow_depth(c)/0.05_rk8, 1._rk8)
              else
                fwet_roof = (max(0._rk8,h2osoi_liq(c,1) + &
                        h2osoi_ice(c,1))/pondmx_urban)**0.666666666666_rk8
                fwet_roof = min(fwet_roof,1._rk8)
              end if
              if (qaf(l) > qg(c)) then
                fwet_roof = 1._rk8
              end if
              ! scaled latent heat conductance
              wtuq(c)      = fwet_roof*(wtlunit_roof(fl)/canyon_resistance(fl))
              ! unscaled latent heat conductance
              wtuq_roof(l) = fwet_roof*(1._rk8/canyon_resistance(fl))

              ! wasteheat from heating/cooling
              if ( urb_wh_on ) then
                eflx_wasteheat_roof(l) = ac_wasteheat_factor * &
                        eflx_urban_ac(c) + &
                        ht_wasteheat_factor * eflx_urban_heat(c)
              else
                eflx_wasteheat_roof(l) = 0._rk8
              end if

              ! If air conditioning on, always replace heat removed with
              ! heat into canyon
              if ( urb_hc_on .or. urb_wh_on ) then
                eflx_heat_from_ac_roof(l) = abs(eflx_urban_ac(c))
              else
                eflx_heat_from_ac_roof(l) = 0._rk8
              end if

            else if (ctype(c) == icol_road_perv) then

              ! scaled sensible heat conductance
              wtus(c) = wtroad_perv(fl) * &
                      (1._rk8-wtlunit_roof(fl))/canyon_resistance(fl)
              ! unscaled sensible heat conductance
              if (wtroad_perv(fl) > 0._rk8) then
                wtus_road_perv(l) = 1._rk8/canyon_resistance(fl)
              else
                wtus_road_perv(l) = 0._rk8
              end if

              ! scaled latent heat conductance
              wtuq(c) = wtroad_perv(fl) * &
                      (1._rk8-wtlunit_roof(fl))/canyon_resistance(fl)
              ! unscaled latent heat conductance
              if (wtroad_perv(fl) > 0._rk8) then
                wtuq_road_perv(l) = 1._rk8/canyon_resistance(fl)
              else
                wtuq_road_perv(l) = 0._rk8
              end if

            else if (ctype(c) == icol_road_imperv) then

              ! scaled sensible heat conductance
              wtus(c) = (1._rk8-wtroad_perv(fl)) * &
                      (1._rk8-wtlunit_roof(fl))/canyon_resistance(fl)
              ! unscaled sensible heat conductance
              if ((1._rk8-wtroad_perv(fl)) > 0._rk8) then
                wtus_road_imperv(l) = 1._rk8/canyon_resistance(fl)
              else
                wtus_road_imperv(l) = 0._rk8
              end if

              if (snow_depth(c) > 0._rk8) then
                fwet_road_imperv = min(snow_depth(c)/0.05_rk8, 1._rk8)
              else
                fwet_road_imperv = (max(0._rk8, h2osoi_liq(c,1) + &
                        h2osoi_ice(c,1))/pondmx_urban)**0.666666666666_rk8
                fwet_road_imperv = min(fwet_road_imperv,1._rk8)
              end if
              if (qaf(l) > qg(c)) then
                fwet_road_imperv = 1._rk8
              end if
              ! scaled latent heat conductance
              wtuq(c) = fwet_road_imperv * &
                      (1._rk8-wtroad_perv(fl))*(1._rk8-wtlunit_roof(fl)) / &
                      canyon_resistance(fl)
              ! unscaled latent heat conductance
              if ((1._rk8-wtroad_perv(fl)) > 0._rk8) then
                wtuq_road_imperv(l) = fwet_road_imperv * &
                        (1._rk8/canyon_resistance(fl))
              else
                wtuq_road_imperv(l) = 0._rk8
              end if

            else if (ctype(c) == icol_sunwall) then

              ! scaled sensible heat conductance
              wtus(c) = canyon_hwr(fl) * &
                      (1._rk8-wtlunit_roof(fl))/canyon_resistance(fl)
              ! unscaled sensible heat conductance
              wtus_sunwall(l) = 1._rk8/canyon_resistance(fl)

              ! scaled latent heat conductance
              wtuq(c)         = 0._rk8
              ! unscaled latent heat conductance
              wtuq_sunwall(l) = 0._rk8

              ! wasteheat from heating/cooling
              if ( urb_wh_on ) then
                eflx_wasteheat_sunwall(l) = ac_wasteheat_factor * &
                        eflx_urban_ac(c) + &
                        ht_wasteheat_factor * eflx_urban_heat(c)
              else
                eflx_wasteheat_sunwall(l) = 0._rk8
              end if

              ! If air conditioning on, always replace heat removed
              ! with heat into canyon
              if ( urb_hc_on .or. urb_wh_on ) then
                eflx_heat_from_ac_sunwall(l) = abs(eflx_urban_ac(c))
              else
                eflx_heat_from_ac_sunwall(l) = 0._rk8
              end if

            else if (ctype(c) == icol_shadewall) then

              ! scaled sensible heat conductance
              wtus(c) = canyon_hwr(fl) * &
                      (1._rk8-wtlunit_roof(fl))/canyon_resistance(fl)
              ! unscaled sensible heat conductance
              wtus_shadewall(l) = 1._rk8/canyon_resistance(fl)

              ! scaled latent heat conductance
              wtuq(c)           = 0._rk8
              ! unscaled latent heat conductance
              wtuq_shadewall(l) = 0._rk8

              ! wasteheat from heating/cooling
              if ( urb_wh_on ) then
                eflx_wasteheat_shadewall(l) = ac_wasteheat_factor * &
                        eflx_urban_ac(c) + &
                        ht_wasteheat_factor * eflx_urban_heat(c)
              else
                eflx_wasteheat_shadewall(l) = 0._rk8
              end if

              ! If air conditioning on, always replace heat removed
              ! with heat into canyon
              if ( urb_hc_on .or. urb_wh_on ) then
                eflx_heat_from_ac_shadewall(l) = abs(eflx_urban_ac(c))
              else
                eflx_heat_from_ac_shadewall(l) = 0._rk8
              end if
            else
              loutofrange = .true.
              cerr = c
            end if
            taf_numer(l) = taf_numer(l) + t_grnd(c)*wtus(c)
            taf_denom(l) = taf_denom(l) + wtus(c)
            qaf_numer(l) = qaf_numer(l) + qg(c)*wtuq(c)
            qaf_denom(l) = qaf_denom(l) + wtuq(c)
          end if
        end do
      end do

      if ( loutofrange ) then
        !$acc update host(ctype)
        write(stderr,*) 'c, ctype = ', cerr, ctype(cerr)
        write(stderr,*) 'Column indices for: '
        write(stderr,*) 'shadewall,sunwall,road_imperv,road_perv,roof: '
        write(stderr,*) icol_shadewall,icol_sunwall,icol_road_imperv, &
                        icol_road_perv, icol_roof
        call fatal(__FILE__,__LINE__,sub//':: ERROR, ctype out of range' )
      end if

      ! Calculate new urban canopy air temperature and specific humidity

      do concurrent ( fl = 1:num_urbanl )
        l = filter_urbanl(fl)
        g = lgridcell(l)

        ! Total waste heat and heat from AC is sum of heat for walls and roofs
        ! accounting for different surface areas
        eflx_wasteheat(l) = wtlunit_roof(fl)*eflx_wasteheat_roof(l) + &
            (1._rk8-wtlunit_roof(fl))*(canyon_hwr(fl)* &
            (eflx_wasteheat_sunwall(l) + eflx_wasteheat_shadewall(l)))

        ! Limit wasteheat to ensure that we don't get any unrealistically strong
        ! positive feedbacks due to AC in a warmer climate
        eflx_wasteheat(l) = min(eflx_wasteheat(l),wasteheat_limit)

        eflx_heat_from_ac(l) = wtlunit_roof(fl)*eflx_heat_from_ac_roof(l) + &
            (1._rk8-wtlunit_roof(fl))*(canyon_hwr(fl)* &
            (eflx_heat_from_ac_sunwall(l) + eflx_heat_from_ac_shadewall(l)))

        ! Calculate traffic heat flux
        ! Only comes from impervious road
        eflx_traffic(l) = (1._rk8-wtlunit_roof(fl))*(1._rk8-wtroad_perv(fl))* &
                          eflx_traffic_factor(l)

        taf(l) = taf_numer(l)/taf_denom(l)
        qaf(l) = qaf_numer(l)/qaf_denom(l)

        wts_sum(l) = wtas(l) + wtus_roof(l) + wtus_road_perv(l) + &
                     wtus_road_imperv(l) + wtus_sunwall(l) + wtus_shadewall(l)

        wtq_sum(l) = wtaq(l) + wtuq_roof(l) + wtuq_road_perv(l) + &
                     wtuq_road_imperv(l) + wtuq_sunwall(l) + wtuq_shadewall(l)

      end do

      ! This section of code is not required if niters = 1
      ! Determine stability using new taf and qaf
      ! TODO: Some of these constants replicate what is in FrictionVelocity
      ! and BareGround fluxes should consildate. EBK
      do concurrent ( fl = 1:num_urbanl )
        l = filter_urbanl(fl)
        g = lgridcell(l)

        dth(l) = thm_g(l)-taf(l)
        dqh(l) = forc_q(g)-qaf(l)
        tstar = temp1(l)*dth(l)
        qstar = temp2(l)*dqh(l)
        thvstar = tstar*(1._rk8+0.61_rk8*forc_q(g)) + 0.61_rk8*forc_th(g)*qstar
        zeta = zldis(l)*vkc*grav*thvstar/(ustar(l)**2*thv_g(l))

        if (zeta >= 0._rk8) then                   !stable
          zeta = min(zetamax,max(zeta,0.01_rk8))
          um(l) = max(ur(l),0.1_rk8)
        else                                      !unstable
          zeta = max(-100._rk8,min(zeta,-0.01_rk8))
          wc = beta(l)*(-grav*ustar(l)*thvstar*zii(l)/thv_g(l))**0.333_rk8
          um(l) = sqrt(ur(l)*ur(l) + wc*wc)
        end if

        obu(l) = zldis(l)/zeta
      end do
    end do   ! end iteration

    ! Determine fluxes from canyon surfaces

#ifdef STDPAR
    do concurrent ( f = 1:num_urbanp ) local(p,c,g,l,dth_surface,dqh_surface)
#else
    do concurrent ( f = 1:num_urbanp )
#endif
      p = filter_urbanp(f)
      c = pcolumn(p)
      g = pgridcell(p)
      l = plandunit(p)

      ram1(p) = ramu(l)  !pass value to global variable
      rah1(p) = rahu(l)  !pass value to global variable
      br1(p)  = bru(l)   !pass value to global variable

      ! Upward and downward canopy longwave are zero

      ulrad(p)  = 0._rk8
      dlrad(p)  = 0._rk8

      ! Derivative of sensible and latent heat fluxes with respect to
      ! ground temperature

      if (ctype(c) == icol_roof) then
        cgrnds(p) = forc_rho(g) * cpair * (wtas(l) + wtus_road_perv(l) +  &
                    wtus_road_imperv(l) + wtus_sunwall(l) + &
                    wtus_shadewall(l)) * (wtus_roof(l)/wts_sum(l))
        cgrndl(p) = forc_rho(g) * (wtaq(l) + wtuq_road_perv(l) +  &
                    wtuq_road_imperv(l) + wtuq_sunwall(l) + &
                    wtuq_shadewall(l)) * (wtuq_roof(l)/wtq_sum(l))*dqgdT(c)
      else if (ctype(c) == icol_road_perv) then
        cgrnds(p) = forc_rho(g) * cpair * (wtas(l) + wtus_roof(l) +  &
                    wtus_road_imperv(l) + wtus_sunwall(l) + &
                    wtus_shadewall(l)) * (wtus_road_perv(l)/wts_sum(l))
        cgrndl(p) = forc_rho(g) * (wtaq(l) + wtuq_roof(l) +  &
                    wtuq_road_imperv(l) + wtuq_sunwall(l) + &
                    wtuq_shadewall(l)) * (wtuq_road_perv(l)/wtq_sum(l))*dqgdT(c)
      else if (ctype(c) == icol_road_imperv) then
        cgrnds(p) = forc_rho(g) * cpair * (wtas(l) + wtus_roof(l) +  &
                    wtus_road_perv(l) + wtus_sunwall(l) + wtus_shadewall(l)) * &
                    (wtus_road_imperv(l)/wts_sum(l))
        cgrndl(p) = forc_rho(g) * (wtaq(l) + wtuq_roof(l) +  &
                    wtuq_road_perv(l) + wtuq_sunwall(l) + wtuq_shadewall(l)) * &
                    (wtuq_road_imperv(l)/wtq_sum(l))*dqgdT(c)
      else if (ctype(c) == icol_sunwall) then
        cgrnds(p) = forc_rho(g) * cpair * (wtas(l) + wtus_roof(l) +  &
                    wtus_road_perv(l) + wtus_road_imperv(l) + &
                    wtus_shadewall(l)) * (wtus_sunwall(l)/wts_sum(l))
        cgrndl(p) = 0._rk8
      else if (ctype(c) == icol_shadewall) then
        cgrnds(p) = forc_rho(g) * cpair * (wtas(l) + wtus_roof(l) +  &
                    wtus_road_perv(l) + wtus_road_imperv(l) + &
                    wtus_sunwall(l)) * (wtus_shadewall(l)/wts_sum(l))
        cgrndl(p) = 0._rk8
      end if
      cgrnd(p)  = cgrnds(p) + cgrndl(p)*htvp(c)

      ! Surface fluxes of momentum, sensible and latent heat

      ustarp(p) = ustar(l)
      taux(p) = -forc_rho(g)*forc_u(g)/ramu(l)
      tauy(p) = -forc_rho(g)*forc_v(g)/ramu(l)

      ! Use new canopy air temperature
      dth_surface = taf(l) - t_grnd(c)

      if (ctype(c) == icol_roof) then
        eflx_sh_grnd(p)  = -forc_rho(g)*cpair*wtus_roof(l)*dth_surface
        eflx_sh_snow(p)  = 0._rk8
        eflx_sh_soil(p)  = 0._rk8
        eflx_sh_h2osfc(p)= 0._rk8
      else if (ctype(c) == icol_road_perv) then
        eflx_sh_grnd(p)  = -forc_rho(g)*cpair*wtus_road_perv(l)*dth_surface
        eflx_sh_snow(p)  = 0._rk8
        eflx_sh_soil(p)  = 0._rk8
        eflx_sh_h2osfc(p)= 0._rk8
      else if (ctype(c) == icol_road_imperv) then
        eflx_sh_grnd(p)  = -forc_rho(g)*cpair*wtus_road_imperv(l)*dth_surface
        eflx_sh_snow(p)  = 0._rk8
        eflx_sh_soil(p)  = 0._rk8
        eflx_sh_h2osfc(p)= 0._rk8
      else if (ctype(c) == icol_sunwall) then
        eflx_sh_grnd(p)  = -forc_rho(g)*cpair*wtus_sunwall(l)*dth_surface
        eflx_sh_snow(p)  = 0._rk8
        eflx_sh_soil(p)  = 0._rk8
        eflx_sh_h2osfc(p)= 0._rk8
      else if (ctype(c) == icol_shadewall) then
        eflx_sh_grnd(p)  = -forc_rho(g)*cpair*wtus_shadewall(l)*dth_surface
        eflx_sh_snow(p)  = 0._rk8
        eflx_sh_soil(p)  = 0._rk8
        eflx_sh_h2osfc(p)= 0._rk8
      end if

      eflx_sh_tot(p)   = eflx_sh_grnd(p)
      eflx_sh_tot_u(p) = eflx_sh_tot(p)

      dqh_surface = qaf(l) - qg(c)

      if (ctype(c) == icol_roof) then
        qflx_evap_soi(p) = -forc_rho(g)*wtuq_roof(l)*dqh_surface
      else if (ctype(c) == icol_road_perv) then
        ! Evaporation assigned to soil term if dew or snow
        ! or if no liquid water available in soil column
        if (dqh_surface > 0._rk8 .or. frac_sno(c) > 0._rk8 .or. &
            soilalpha_u(c) <= 0._rk8) then
          qflx_evap_soi(p) = -forc_rho(g)*wtuq_road_perv(l)*dqh_surface
          qflx_tran_veg(p) = 0._rk8
          ! Otherwise, evaporation assigned to transpiration term
        else
          qflx_evap_soi(p) = 0._rk8
          qflx_tran_veg(p) = -forc_rho(g)*wtuq_road_perv(l)*dqh_surface
        end if
        qflx_evap_veg(p) = qflx_tran_veg(p)
      else if (ctype(c) == icol_road_imperv) then
        qflx_evap_soi(p) = -forc_rho(g)*wtuq_road_imperv(l)*dqh_surface
      else if (ctype(c) == icol_sunwall) then
        qflx_evap_soi(p) = 0._rk8
      else if (ctype(c) == icol_shadewall) then
        qflx_evap_soi(p) = 0._rk8
      end if

      ! SCALED sensible and latent heat flux for error check
      eflx_sh_grnd_scale(p)  = -forc_rho(g)*cpair*wtus(c)*dth_surface
      qflx_evap_soi_scale(p) = -forc_rho(g)*wtuq(c)*dqh_surface

    end do

    ! Check to see that total sensible and latent heat equal the sum of
    ! the scaled heat fluxes above
    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)
      g = lgridcell(l)
      eflx(l)       = -(forc_rho(g)*cpair/rahu(l))*(thm_g(l) - taf(l))
      qflx(l)       = -(forc_rho(g)/rawu(l))*(forc_q(g) - qaf(l))
      eflx_scale(l) = 0.0_rk8
      qflx_scale(l) = 0.0_rk8
      !$acc loop seq
      do p = pfti(l), pftf(l)
        eflx_scale(l) = eflx_scale(l) + eflx_sh_grnd_scale(p)
        qflx_scale(l) = qflx_scale(l) + qflx_evap_soi_scale(p)
      end do
      eflx_err(l)   = eflx_scale(l) - eflx(l)
      qflx_err(l)   = qflx_scale(l) - qflx(l)
    end do

    found = .false.
    !$acc parallel loop gang vector copy(found) copyout(indexl)
    do fl = 1, num_urbanl
      l = filter_urbanl(fl)
      if (abs(eflx_err(l)) > 0.01_rk8) then
        found = .true.
        indexl = l
#ifndef OPENACC
        exit
#endif
      end if
    end do

    if ( found ) then
      !$acc update host(eflx_err,eflx_scale,eflx_sh_grnd_scale,pfti,pftf,eflx)
      write(stderr,*)'WARNING:  Total sensible heat does not equal &
              &sum of scaled heat fluxes for urban columns ',&
            ' at ',trim(rcmtimer%str( )),' indexl= ',indexl, &
            ' eflx_err= ',eflx_err(indexl)
      if (abs(eflx_err(indexl)) > .01_rk8) then
        write(stderr,*)'error is greater than .01 W/m**2'
        write(stderr,*)'eflx_scale    = ',eflx_scale(indexl)
        write(stderr,*)'eflx_sh_grnd_scale: ', &
                eflx_sh_grnd_scale(pfti(indexl):pftf(indexl))
        write(stderr,*)'eflx          = ',eflx(indexl)
        call fatal(__FILE__,__LINE__,'clm now stopping')
      end if
    end if

    found = .false.
    !$acc parallel loop gang vector copy(found) copyout(indexl)
    do fl = 1, num_urbanl
      l = filter_urbanl(fl)
      ! 4.e-9 kg/m**2/s = 0.01 W/m**2
      if (abs(qflx_err(l)) > 4.e-9_rk8) then
        found = .true.
        indexl = l
      end if
    end do
    if ( found ) then
      !$acc update host(qflx_err,qflx_scale,qflx)
      write(stderr,*)'WARNING:  Total water vapor flux does not equal &
              &sum of scaled water vapor fluxes for urban columns ',&
            ' at ',trim(rcmtimer%str( )),' indexl= ',indexl, &
            ' qflx_err= ',qflx_err(indexl)
      if (abs(qflx_err(indexl)) > 4.e-9_rk8) then
        write(stderr,*)'error is greater than 4.e-9 kg/m**2/s'
        write(stderr,*)'qflx_scale    = ',qflx_scale(indexl)
        write(stderr,*)'qflx          = ',qflx(indexl)
        call fatal(__FILE__,__LINE__,'clm now stopping')
      end if
    end if

    ! Gather terms required to determine internal building temperature

    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)
      !$acc loop seq
      do pi = 1, maxpatch_urb
        if ( pi <= npfts(l) ) then
          c = coli(l) + pi - 1
          if (ctype(c) == icol_roof) then
            t_roof_innerl(l) = t_soisno(c,nlevurb)
          else if (ctype(c) == icol_sunwall) then
            t_sunwall_innerl(l) = t_soisno(c,nlevurb)
          else if (ctype(c) == icol_shadewall) then
            t_shadewall_innerl(l) = t_soisno(c,nlevurb)
          end if
        end if
      end do
    end do

    ! Calculate internal building temperature
    do concurrent ( fl = 1:num_urbanl )
      l = filter_urbanl(fl)

      lngth_roof = (ht_roof(fl)/canyon_hwr(fl)) * &
              wtlunit_roof(fl)/(1._rk8-wtlunit_roof(fl))
      t_building(l) = (ht_roof(fl)*(t_shadewall_innerl(l) + &
              t_sunwall_innerl(l)) + &
              lngth_roof*t_roof_innerl(l))/(2._rk8*ht_roof(fl)+lngth_roof)
    end do

    ! No roots for urban except for pervious road

    do concurrent ( f = 1:num_urbanp, j = 1:nlevgrnd )
      p = filter_urbanp(f)
      c = pcolumn(p)
      if (ctype(c) == icol_road_perv) then
        rootr(p,j) = rootr_road_perv(c,j)
      else
        rootr(p,j) = 0._rk8
      end if
    end do

#ifdef STDPAR
    do concurrent ( f = 1:num_urbanp ) &
        local(e_ref2m,de2mdT,qsat_ref2m,dqsat2mdT)
#else
    do concurrent ( f = 1:num_urbanp )
#endif
      p = filter_urbanp(f)
      c = pcolumn(p)
      g = pgridcell(p)
      l = plandunit(p)

      ! Use urban canopy air temperature and specific humidity to represent
      ! 2-m temperature and humidity

      t_ref2m(p) = taf(l)
      q_ref2m(p) = qaf(l)
      t_ref2m_u(p) = taf(l)

      ! 2 m height relative humidity

      call QSat(t_ref2m(p),forc_pbot(g),e_ref2m,de2mdT,qsat_ref2m,dqsat2mdT)
      rh_ref2m(p) = min(100._rk8, q_ref2m(p) / qsat_ref2m * 100._rk8)
      rh_ref2m_u(p) = rh_ref2m(p)

      ! Variables needed by history tape

      t_veg(p) = forc_t(g)

      ! Add the following to avoid NaN

      psnsun(p)  = 0._rk8
      psnsha(p)  = 0._rk8
    end do

  end subroutine UrbanFluxes

  pure subroutine MoninObukIni_new (ur, thv, dthv, zldis, z0m, zetamax, &
                                    um, rib, obu)
    !$acc routine seq
    use mod_clm_varcon, only : grav
    implicit none
    ! wind speed at reference height [m/s]
    real(rk8), intent(in)  :: ur
    ! virtual potential temperature (kelvin)
    real(rk8), intent(in)  :: thv
    ! diff of vir. poten. temp. between ref. height and surface
    real(rk8), intent(in)  :: dthv
    ! reference height "minus" zero displacement heght [m]
    real(rk8), intent(in)  :: zldis
    ! roughness length, momentum [m]
    real(rk8), intent(in)  :: z0m
    ! upper limit of zeta in stable conditions
    real(rk8), intent(in)  :: zetamax
    ! wind speed including the stability effect [m/s]
    real(rk8), intent(out) :: um
    ! bulk Richardson number
    real(rk8), intent(out) :: rib
    ! monin-obukhov length (m)
    real(rk8), intent(out) :: obu

    real(rk8) :: wc    ! convective velocity [m/s]
    real(rk8) :: zeta  ! dimensionless height used in Monin-Obukhov theory

    ! Initial values of u* and convective velocity

    wc = 0.5_rk8
    if ( dthv >= 0._rk8 ) then
      um = max(ur,0.1_rk8)
    else
      um = sqrt(ur*ur+wc*wc)
    end if
    rib = grav*zldis*dthv/(thv*um*um)
#if (defined PERGRO)
    rib = 0._rk8
#endif
    if ( rib >= 0._rk8 ) then
      ! neutral or stable
      zeta = rib*log(zldis/z0m)/(1._rk8-5._rk8*min(rib,0.19_rk8))
      zeta = min(zetamax,max(zeta,0.01_rk8 ))
    else
      ! unstable
      zeta = rib*log(zldis/z0m)
      zeta = max(-100._rk8,min(zeta,-0.01_rk8 ))
    end if
    obu = zldis/zeta
  end subroutine MoninObukIni_new

end module mod_clm_urban
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
