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

module mod_rad_interface

  use mod_intkinds, only : ik4
  use mod_dynparam, only : ici1, ici2, idynamic, inpglob, jci1, jci2, kz, &
    kzp1, mo_lcap, mo_ztop, myid, nspi, pthsep, ptop
  use mod_constants, only : d_10, d_r1000
  use mod_stdio, only : stdout
  use mod_mppparam, only : italk
  use mod_date, only : rcm_time_and_date, assignment(=), operator(+), &
    operator(-), operator(/=), operator(<), operator(<=), operator(==), &
    operator(>), operator(>=)
  use mod_memutil, only : assignpnt, getmem
  use mod_runparams, only : ccm_h2otab, ichem, iclimaaer, icosp, irrtm, &
    rrtm_extend, scenario
  use mod_regcm_types, only : exp_data3d, mod_2_rad, rad_2_mod
  use mod_ipcc_scenario, only : set_scenario
  use mod_stdatm, only : n_hreflev, n_hrehlev, n_prehlev, stdhlevf, stdhlevh, &
    stdplevh
  use mod_rad_common, only : absemin, gasabsnxt, gasabstot, gasemstot, &
    kclimf, kclimh, ktf, kth, o3prof, taucldsp
  use mod_rad_colmod3, only : allocate_mod_rad_colmod3, colmod3
  use mod_rad_colmod3, only : colmod3_tables
  use mod_rad_radiation, only : radae_init
  use mod_rrtmg_driver, only : allocate_mod_rad_rrtmg, rrtmg_driver
  use mod_rad_o3blk, only : allocate_mod_rad_o3blk, o3data
  use mod_rad_o3blk, only : read_o3data, close_o3data
  use mod_rad_aerosol, only : allocate_mod_rad_aerosol
  use mod_rad_aerosol, only : init_aeroppdata, read_aeroppdata
  use mod_rad_aerosol, only : read_aerclima, close_aerclima
  use mod_rad_aerosol, only : cmip6_plume_profile
  use mod_rad_aerosol, only : aerclima_ntr, aerclima_nbin
  use mod_rad_outrad, only : allocate_mod_rad_outrad
  use mod_rad_cosp, only : allocate_mod_rad_cosp, cosp_driver

  implicit none

  private

  ! Procedures
  public :: allocate_radiation
  public :: init_radiation
  public :: radiation
  public :: aerclima_ntr, aerclima_nbin
  public :: updateaerosol
  public :: updateaeropp
  public :: updateaeropp_cmip6
  public :: closeaerosol
  public :: inito3
  public :: updateo3
  public :: closeo3
  public :: export_data_from_rad

  ! Procedures exported from internal modules
  public :: set_scenario

  ! Data
  public :: o3prof
  public :: gasabsnxt
  public :: gasabstot
  public :: gasemstot
  public :: absemin
  public :: rebuild_radiation_tables
  public :: taucldsp

  type(mod_2_rad) :: m2r
  type(rad_2_mod) :: r2m

  contains

  subroutine allocate_radiation
    implicit none
    integer(ik4) :: k

    ! Define here the total number of vertical levels, including standard
    ! atmosphere hat replace kz by kth, kzp1 by ktf

    kth = kz
    ktf = kzp1

    if ( irrtm == 1 ) then
      ! The uncapped Moloch coordinate already reaches zero pressure
      if ( rrtm_extend .and. (idynamic /= 3 .or. mo_lcap) ) then
        if ( idynamic /= 3 ) then
          do k = 1, n_prehlev
            kclimh = k
            if ( ptop*d_10 > stdplevh(k) ) exit
          end do
          kth = n_prehlev - kclimh + 1 + kz
          ktf = kth + 1
          kclimf = kclimh + 1
        else
          do k = 1, n_hrehlev
            kclimh = k
            if ( mo_ztop*d_r1000 < stdhlevh(k) ) exit
          end do
          kth  = n_hrehlev - kclimh + 1 + kz
          do k = 1, n_hreflev
            kclimf = k
            if ( mo_ztop*d_r1000 < stdhlevf(k) ) exit
          end do
          ktf  = n_hreflev - kclimf + 1 + kzp1
        end if
      else
        kth = kz
        ktf = kzp1
      end if
      if ( myid == italk ) then
        write(stdout,*) 'Total number of the half RRTM levels is ', kth
        write(stdout,*) 'Total number of the full RRTM levels is ', ktf
      end if
    end if

    call getmem(o3prof,jci1,jci2,ici1,ici2,1,kzp1,'rad:o3prof')
    call allocate_mod_rad_aerosol
    call allocate_mod_rad_o3blk
    call allocate_mod_rad_outrad
    if ( icosp > 0 ) call allocate_mod_rad_cosp
    if ( irrtm == 1 ) then
      call allocate_mod_rad_rrtmg
    else
      call allocate_mod_rad_colmod3
      call getmem(gasabsnxt,jci1,jci2,ici1,ici2,1,kz,1,4,'rad:gasabsnxt')
      call getmem(gasabstot,jci1,jci2,ici1,ici2,1,kzp1,1,kzp1,'rad:gasabstot')
      call getmem(gasemstot,jci1,jci2,ici1,ici2,1,kzp1,'rad:gasemstot')
      call getmem(absemin,jci1,jci2,ici1,ici2,1,10*kz+3,'rad:absemin')
    end if
    if ( ichem == 1 .or. iclimaaer == 1 ) then
      call getmem(taucldsp,jci1,jci2,ici1,ici2,0,kz,1,nspi,'rad:taucldsp')
    end if
  end subroutine allocate_radiation

  subroutine init_radiation
    use mod_atm_interface, only : albvl, albvs, aldifl, aldifs, aldirl, &
      aldirs, atm0, atms, cldfra, cldlwc, coszrs, emiss, flw, flwd, fsw, &
      heatrt, mddom, nhbh0, nhbh1, ptrop, sabveg, sfs, sinc, solis, solvl, &
      solvld, solvs, solvsd, totcf
    implicit none
    ! Set pipings from atm_interface to radiation I/O data types

    ! INPUT
    call assignpnt(atms%tb3d,m2r%tatms)
    call assignpnt(atms%qxb3d,m2r%qxatms)
    call assignpnt(atms%rhb3d,m2r%rhatms)
    call assignpnt(atms%rhob3d,m2r%rhoatms)
    call assignpnt(atms%chib3d,m2r%chiatms)
    call assignpnt(atms%pb3d,m2r%phatms)
    call assignpnt(atms%pf3d,m2r%pfatms)
    call assignpnt(atms%za,m2r%za)
    call assignpnt(atms%dzq,m2r%deltaz)
    call assignpnt(atms%zq,m2r%zq)
    call assignpnt(atms%ps2d,m2r%psatms)
    call assignpnt(sfs%tgbb,m2r%tg)
    call assignpnt(mddom%xlat,m2r%xlat)
    call assignpnt(mddom%xlon,m2r%xlon)
    call assignpnt(mddom%ht,m2r%ht)
    call assignpnt(mddom%ldmsk,m2r%ldmsk)
    call assignpnt(coszrs,m2r%coszrs)
    call assignpnt(aldirs,m2r%aldirs)
    call assignpnt(aldifs,m2r%aldifs)
    call assignpnt(aldirl,m2r%aldirl)
    call assignpnt(aldifl,m2r%aldifl)
    call assignpnt(albvs,m2r%albvs)
    call assignpnt(albvl,m2r%albvl)
    call assignpnt(emiss,m2r%emiss)
    call assignpnt(cldfra,m2r%cldfrc)
    call assignpnt(cldlwc,m2r%cldlwc)
    call assignpnt(ptrop,m2r%ptrop)
    if ( idynamic == 2 ) then
      if ( ichem == 1 .or. iclimaaer == 1 ) then
        call assignpnt(atm0%ps,m2r%ps0)
        call assignpnt(nhbh0%ps,m2r%bps0)
        call assignpnt(nhbh1%ps,m2r%bps1)
        call assignpnt(nhbh0%tvirt,m2r%btv0)
        call assignpnt(nhbh1%tvirt,m2r%btv1)
      end if
    else if ( idynamic == 3 ) then
      if ( ichem == 1 .or. iclimaaer == 1 ) then
        call assignpnt(nhbh0%ps,m2r%bps0)
        call assignpnt(nhbh1%ps,m2r%bps1)
        call assignpnt(nhbh0%tvirt,m2r%btv0)
        call assignpnt(nhbh1%tvirt,m2r%btv1)
      end if
    end if
    ! OUTPUT
    call assignpnt(solis,r2m%solis)
    call assignpnt(sabveg,r2m%sabveg)
    call assignpnt(sinc,r2m%sinc)
    call assignpnt(solvs,r2m%solvs)
    call assignpnt(solvsd,r2m%solvsd)
    call assignpnt(solvl,r2m%solvl)
    call assignpnt(solvld,r2m%solvld)
    call assignpnt(fsw,r2m%fsw)
    call assignpnt(flw,r2m%flw)
    call assignpnt(flwd,r2m%flwd)
    call assignpnt(totcf,r2m%totcf)
    call assignpnt(heatrt,r2m%heatrt)
    !
    ! CCM water vapour long wave from the CAM tables (before the
    ! absorptivity/emissivity tables are rebuilt on restart)
    !
    if ( irrtm == 0 .and. ccm_h2otab ) then
      call radae_init(trim(inpglob)//pthsep//'CCM'//pthsep// &
                      'abs_ems_factors_fastvx.c030508.nc')
    end if
  end subroutine init_radiation
  !
  ! On restart, rebuild the absorptivity/emissivity tables of the CCM
  ! long wave from the inputs of their last update (absemin).
  !
  subroutine rebuild_radiation_tables
    implicit none
    if ( irrtm == 0 ) then
      call colmod3_tables(m2r)
    end if
  end subroutine rebuild_radiation_tables

  subroutine radiation(iyear,imonth,iday,loutrad,labsem)
    implicit none
    integer(ik4), intent(in) :: iyear, imonth, iday
    logical, intent(in) :: loutrad
    logical, intent(in) :: labsem
    if ( irrtm == 1 ) then
      call rrtmg_driver(iyear,imonth,iday,loutrad,m2r,r2m)
    else
      call colmod3(iyear,imonth,loutrad,labsem,m2r,r2m)
    end if
    ! Satellite simulators on the cloud seen by the radiation
    if ( icosp > 0 ) call cosp_driver(m2r)
  end subroutine radiation

  subroutine inito3
    implicit none
    call o3data(m2r)
  end subroutine inito3

  subroutine updateaerosol(idatex)
    implicit none
    type (rcm_time_and_date), intent(in) :: idatex
    call read_aerclima(idatex,m2r)
  end subroutine updateaerosol

  subroutine closeaerosol
    implicit none
    call close_aerclima
  end subroutine closeaerosol

  subroutine updateo3(idatex,scenario)
    implicit none
    type (rcm_time_and_date), intent(in) :: idatex
    character(len=8), intent(in) :: scenario
    call read_o3data(idatex,m2r)
  end subroutine updateo3

  subroutine updateaeropp(idatex)
    implicit none
    type (rcm_time_and_date), intent(in) :: idatex
    call read_aeroppdata(idatex,m2r)
  end subroutine updateaeropp

  subroutine updateaeropp_cmip6(idatex)
    implicit none
    type (rcm_time_and_date), intent(in) :: idatex
    call cmip6_plume_profile(idatex,m2r)
  end subroutine updateaeropp_cmip6

  subroutine closeo3
    implicit none
    call close_o3data
  end subroutine closeo3

  subroutine export_data_from_rad(expfie)
    implicit none
    type(exp_data3d), intent(inout) :: expfie
    integer(ik4) :: k, j, i
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      expfie%cldfrc(j,i,k) = m2r%cldfrc(j,i,k)
      expfie%cldlwc(j,i,k) = m2r%cldlwc(j,i,k)
    end do
  end subroutine export_data_from_rad

end module mod_rad_interface

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
