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

module mod_rad_outrad

  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_constants, only : d_zero, dlowval_r8, smissval
  use mod_dynparam, only : ici1, ici2, ifopt, ifrad, jci1, jci2, kz, kzm1
  use mod_rad_common, only : kth
  use mod_runparams, only : iaerosol, iclimaaer, iclimao3, idirect, irrtm, &
    rcmtimer, rnrad_for_optfrq, rnrad_for_radfrq
  use mod_outvars, only : opt_aassrlrf_out, opt_aastalrf_out, &
    opt_aastoarf_out, opt_aastsrrf_out, opt_acssrlrf_out, opt_acstalrf_out, &
    opt_acstoarf_out, opt_acstsrrf_out, opt_aext8_out, opt_agfu8_out, &
    opt_aod_out, opt_assa8_out, opt_deltaz_out, rad_cld_out, rad_clrls_out, &
    rad_clrlt_out, rad_clrss_out, rad_clrst_out, rad_clwp_out, rad_frla_out, &
    rad_frsa_out, rad_higcl_out, rad_lowcl_out, rad_lwout_out, rad_midcl_out, &
    rad_o3_out, rad_qrl_out, rad_qrs_out, rad_solin_out, rad_solout_out, &
    rad_tauci_out, rad_taucl_out
  use mod_regcm_types, only : mod_2_rad, rad_2_mod

  implicit none

  private

  ! Fluxes (1-9) and high, mid, low cloud fractions (10-12) of the last
  ! radiation call, in use until the next one
  integer(ik4), parameter :: ncurflx = 12
  real(rk8), allocatable, dimension(:,:) :: curflx
  ! Profiles of the last radiation call, in use until the next one:
  ! cloud fraction, cloud liquid water path, shortwave and longwave
  ! heating rates and ozone
  integer(ik4), parameter :: ncur3d = 5
  integer(ik4), parameter :: icur_cld = 1, icur_clwp = 2, icur_qrs = 3, &
                             icur_qrl = 4, icur_o3 = 5
  real(rk8), allocatable, dimension(:,:,:) :: cur3d

  public :: allocate_mod_rad_outrad, radout, accumulate_rad_fluxes
  ! Fluxes of the last radiation call (read by the single column test)
  public :: curflx

  integer(ik4) :: nj

  contains

  subroutine allocate_mod_rad_outrad
    implicit none
    nj = jci2-jci1+1
  end subroutine allocate_mod_rad_outrad

  subroutine radout(lout,solin,solout,frsa,clrst,clrss,qrs,lwout,        &
                    frla,clrlt,clrls,qrl,slwd,sols,soll,solsd,solld,     &
                    totcf,cld,clwp,abv,sol,aeradfo,                      &
                    aeradfos,aerlwfo,aerlwfos,tauxar3d,tauasc3d,gtota3d, &
                    deltaz,o3,outtaucl,outtauci,asaeradfo,asaeradfos,    &
                    asaerlwfo,asaerlwfos,r2m,m2r)
    implicit none
    !
    ! copy radiation output quantities to model buffer
    !
    ! change units of the radiative fluxes from cgs to mks
    !
    ! compute the total radiative heat flux at the surface for
    ! the surface temperature computation
    !
    !     input/output arguments
    !
    ! solin  - instantaneous incident solar
    ! solout - outgoing short wave flux
    ! frsa   - surface absorbed solar flux
    ! clrst  - clear sky total column abs solar flux
    ! clrss  - clear sky surface absorbed solar flux
    ! qrs    - solar heating rate
    ! lwout  - outgoing lw flux
    ! frla   - longwave cooling of surface (up-dwn flx)
    ! clrlt  - clr sky net up flx top of model (up-dwn f
    ! clrls  - clr sky lw cooling of srf (up-dwn flx)
    ! qrl    - longwave cooling rate
    ! slwd   - surface longwave down flux
    ! cld    - cloud fractional cover
    ! clwp   - cloud liquid water path
    ! soll   - Downward solar rad onto surface (lw direct)
    ! solld  - Downward solar rad onto surface (lw diffuse)
    ! sols   - Downward solar rad onto surface (sw direct)
    ! solsd  - Downward solar rad onto surface (sw diffuse)
    !
    logical, intent(in) :: lout ! Preapre data for outfile
    real(rk8), pointer, contiguous, dimension(:), &
      intent(inout) :: clrls, clrlt,  &
           clrss, clrst, lwout, frla, frsa, solout, slwd, solin,   &
           soll, solld, sols, solsd, totcf,                         &
           abv, sol, aeradfo, aeradfos, aerlwfo, aerlwfos
    real(rk8), pointer, contiguous, dimension(:,:), &
      intent(inout) :: cld, clwp, qrl, qrs, deltaz, o3
    real(rk8), pointer, contiguous, dimension(:,:,:), &
      intent(inout) :: outtaucl, outtauci, tauxar3d, tauasc3d, gtota3d
    real(rk8), pointer, contiguous, dimension(:), &
      intent(inout) :: asaeradfo, asaeradfos, asaerlwfo, asaerlwfos
    type(mod_2_rad), intent(in) :: m2r
    type(rad_2_mod), intent(inout) :: r2m

    integer(ik4) :: i, j, k, n
    integer(ik4) :: kh1, kh2, km1, km2, kl1, kl2
    integer(ik4) :: visband
    real(rk8) :: hif, mif, lof
    !
    ! total heating rate in deg/s
    !
    if ( irrtm == 1 ) then
      do concurrent ( j=jci1:jci2, i=ici1:ici2, k = 1:kz )
        n = (j-jci1)+(i-ici1)*nj+1
        r2m%heatrt(j,i,k) = real(qrs(n,k) + qrl(n,k),rkx)
      end do
    else
      do concurrent ( j=jci1:jci2, i=ici1:ici2, k = 1:kz )
        n = (j-jci1)+(i-ici1)*nj+1
        r2m%heatrt(j,i,k) = real(qrs(k,n) + qrl(k,n),rkx)
      end do
    end if

    do concurrent ( j=jci1:jci2, i=ici1:ici2)
      n = (j-jci1)+(i-ici1)*nj+1
      !
      ! surface absorbed solar flux in watts/m2
      ! net up longwave flux at the surface
      !
      r2m%totcf(j,i) = real(totcf(n),rkx)
      r2m%solis(j,i) = real(sol(n),rkx)
      r2m%fsw(j,i)   = real(frsa(n),rkx)
      r2m%flw(j,i)   = real(frla(n),rkx)
      r2m%flwd(j,i)  = real(slwd(n),rkx)
      !
      ! for coupling with bats
      !
      ! for now assume sabveg (solar absorbed by vegetation) is equal
      ! to frsa (solar absorbed by surface). possible problems are
      ! over sparsely vegetated areas in which vegetation and ground
      ! albedo are significantly different
      !
      r2m%sabveg(j,i) = real(abv(n),rkx)
      r2m%solvs(j,i)  = real(sols(n),rkx)
      r2m%solvsd(j,i) = real(solsd(n),rkx)
      r2m%solvl(j,i)  = real(soll(n),rkx)
      r2m%solvld(j,i) = real(solld(n),rkx)
      r2m%sinc(j,i)   = real(soll(n) + sols(n) + solsd(n) + solld(n),rkx)
    end do

    if ( ifrad ) then
      if ( .not. allocated(curflx) ) then
        allocate(curflx(size(frsa),ncurflx))
      end if
    end if
    if ( ifopt ) then
      rnrad_for_optfrq = rnrad_for_optfrq + 1.0_rkx
    end if

    if ( ifrad .and. associated(rad_higcl_out) .and. &
                     associated(rad_midcl_out) .and. &
                     associated(rad_lowcl_out) ) then
      kh1 = 2
      kl2 = kz
      do concurrent ( j=jci1:jci2, i=ici1:ici2)
        n = (j-jci1)+(i-ici1)*nj+1
        hif = 1.001_rk8
        mif = 1.001_rk8
        lof = 1.001_rk8
        kh2 = 2
        km1 = 2
        km2 = 2
        kl1 = 2
        do k = 2, kzm1
          if ( m2r%phatms(j,i,k) <= 44000.0_rk8 ) then
            kh2 = k
            km1 = k+1
          else if ( m2r%phatms(j,i,k) > 44000.0_rk8 .and. &
                    m2r%phatms(j,i,k) <= 68000.0_rk8 ) then
            km2 = k
            kl1 = k+1
          end if
        end do
        do k = kh1, kh2
          hif = hif * &
            (1.001_rk8 - max(m2r%cldfrc(j,i,k-1),m2r%cldfrc(j,i,k))) / &
                 (1.001_rk8 - m2r%cldfrc(j,i,k-1))
        end do
        do k = km1, km2
          mif = mif * &
            (1.001_rk8 - max(m2r%cldfrc(j,i,k-1),m2r%cldfrc(j,i,k))) / &
                 (1.001_rk8 - m2r%cldfrc(j,i,k-1))
        end do
        do k = kl1, kl2
          lof = lof * &
            (1.001_rk8 - max(m2r%cldfrc(j,i,k-1),m2r%cldfrc(j,i,k))) / &
                 (1.001_rk8 - m2r%cldfrc(j,i,k-1))
        end do
        curflx(n,10) = max(0.0_rk8,min(1.0_rk8,(1.001_rk8-hif)))
        curflx(n,11) = max(0.0_rk8,min(1.0_rk8,(1.001_rk8-mif)))
        curflx(n,12) = max(0.0_rk8,min(1.0_rk8,(1.001_rk8-lof)))
      end do
    end if

    !
    ! The fluxes and cloud fractions are kept until the next radiation
    ! call: the RAD output means are accumulated at every surface step
    ! (accumulate_rad_fluxes), as the time means of the fields used by the
    ! model.
    !
    if ( ifrad ) then
      if ( .not. allocated(cur3d) ) then
        allocate(cur3d(size(frsa),kz,ncur3d))
        cur3d(:,:,:) = 0.0_rk8
      end if
      call store3d(cld,icur_cld)
      call store3d(clwp,icur_clwp,cld,1.0e-3_rk8)
      call store3d(qrs,icur_qrs)
      call store3d(qrl,icur_qrl)
      if ( iclimao3 > 0 ) call store3d(o3,icur_o3)
      curflx(:,1) = frsa(:)
      curflx(:,2) = frla(:)
      curflx(:,3) = clrst(:)
      curflx(:,4) = clrss(:)
      curflx(:,5) = clrlt(:)
      curflx(:,6) = clrls(:)
      curflx(:,7) = solin(:)
      curflx(:,8) = solout(:)
      curflx(:,9) = lwout(:)
    end if

    if ( rcmtimer%start( ) ) return

    if ( ifopt .and. (iaerosol == 1 .or. iclimaaer >= 0) ) then
      ! when outputing aerosol properties, back to extinction m-1, ssa, and g
      if ( irrtm == 1 ) then
        visband = 10
        call copy4d_div(tauxar3d,opt_aext8_out,visband,deltaz,kth-kz+1,kth)
        ! Include the top radiation levels in integrated AOD
        ! (strato contribution) outputs
        ! Note that the stratospheric radiation hat is not visible in
        ! the oppt profiles
        call copy2d_integrate_from3(tauxar3d,opt_aod_out,visband,1,kth)
        call copy4d(tauasc3d,opt_assa8_out,visband,kth-kz+1,kth)
        call copy4d(gtota3d,opt_agfu8_out,visband,kth-kz+1,kth)
      else
        visband = 8
        call copy4d_div(tauxar3d,opt_aext8_out,visband,deltaz,1,kz)
        call copy2d_integrate_from3(tauxar3d,opt_aod_out,visband,0,kzm1)
        call copy4d_div2(tauasc3d,opt_assa8_out,visband,tauxar3d,1,kz)
        call copy4d_div2(gtota3d,opt_agfu8_out,visband,tauasc3d,1,kz)
      end if

      call copy4d2(deltaz,opt_deltaz_out)
      if ( idirect > 0 .or. iclimaaer >= 0 ) then
        call copy2d_add(aeradfo,opt_acstoarf_out)
        call copy2d_add(aeradfos,opt_acstsrrf_out)
        if ( associated(asaeradfo) )  &
          call copy2d_add(asaeradfo,opt_aastoarf_out)
        if ( associated(asaeradfos) ) &
          call copy2d_add(asaeradfos,opt_aastsrrf_out)
        call copy2d_add(aerlwfo,opt_acstalrf_out)
        call copy2d_add(aerlwfos,opt_acssrlrf_out)
        if ( associated(asaerlwfo) )  &
          call copy2d_add(asaerlwfo,opt_aastalrf_out)
        if ( associated(asaerlwfos) ) &
          call copy2d_add(asaerlwfos,opt_aassrlrf_out)
      end if
    end if

    if ( ifrad ) then
      if ( lout ) then
        if ( associated(rad_taucl_out) ) then
          call copy4d1(outtaucl,rad_taucl_out,4)
        end if
        if ( associated(rad_tauci_out) ) then
          call copy4d1(outtauci,rad_tauci_out,4)
        end if
      end if
    end if

  end subroutine radout

  subroutine copy2d_integrate_from3(a,b,l,ki,kl)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:,:,:) :: a
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:) :: b
    integer(ik4), intent(in) :: l, kl, ki
    integer(ik4) :: i, j, k, n
    if ( associated(b) ) then
      do concurrent ( j=jci1:jci2, i=ici1:ici2 )
        b(j,i) = d_zero
      end do
      if ( irrtm == 1 ) then
        do concurrent ( j=jci1:jci2, i=ici1:ici2 )
          n = (j-jci1)+(i-ici1)*nj+1
          do k = ki, kl
            b(j,i) = real(b(j,i) + a(n,k,l),rkx)
          end do
        end do
      else
        do concurrent ( j=jci1:jci2, i=ici1:ici2 )
          n = (j-jci1)+(i-ici1)*nj+1
          do k = ki, kl
            b(j,i) = real(b(j,i) + a(k,n,l),rkx)
          end do
        end do
      end if
    end if
  end subroutine copy2d_integrate_from3

  subroutine copy4d(a,b,l,ki,kl)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:,:,:) :: a
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:,:) :: b
    integer(ik4), intent(in) :: l, ki, kl
    integer(ik4) :: i, j, k, n, kk
    if ( associated(b) ) then
      if ( irrtm == 1 ) then
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k=ki:kl )
          kk = (k-ki)+1
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,kk) = real(a(n,k,l),rkx)
        end do
      else
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k=ki:kl )
          kk = (k-ki)+1
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,kk) = real(a(n,k,l),rkx)
        end do
      end if
    end if
  end subroutine copy4d

  subroutine copy4d1(a,b,nl)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:,:,:) :: a
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:,:,:) :: b
    integer(ik4), intent(in) :: nl
    integer(ik4) :: i, j, l, k, n
    if ( associated(b) ) then
      if ( irrtm == 1 ) then
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k = 1:kz, l = 1:nl )
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,k,l) = real(a(n,k,l),rkx)
        end do
      else
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k = 1:kz, l = 1:nl)
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,k,l) = real(a(k,l,n),rkx)
        end do
      end if
    end if
  end subroutine copy4d1

  subroutine copy4d2(a,b)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:,:) :: a
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:,:) :: b
    integer(ik4) :: i, j, k, n
    if ( associated(b) ) then
      if ( irrtm == 1 ) then
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k = 1:kz )
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,k) = real(a(n,k),rkx)
        end do
      else
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k = 1:kz )
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,k) = real(a(k,n),rkx)
        end do
      end if
    end if
  end subroutine copy4d2

  subroutine copy4d_mult(a,b,l,c)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:,:,:) :: a
    real(rk8), pointer, contiguous, intent(in), dimension(:,:) :: c
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:,:) :: b
    integer(ik4), intent(in) :: l
    integer(ik4) :: i, j, k, n
    if ( associated(b) ) then
      if ( irrtm == 1 ) then
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k = 1:kz )
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,k) = real(a(n,k,l) * c(n,k),rkx)
        end do
      else
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k = 1:kz )
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,k) = real(a(k,l,n) * c(k,n),rkx)
        end do
      end if
    end if
  end subroutine copy4d_mult

  subroutine copy4d_div(a,b,l,c,ki,kl)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:,:,:) :: a
    real(rk8), pointer, contiguous, intent(in), dimension(:,:) :: c
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:,:) :: b
    integer(ik4), intent(in) :: l, ki, kl
    integer(ik4) :: i, j, k, n, kk
    if ( associated(b) ) then
      if ( irrtm == 1 ) then
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k=ki:kl )
          kk = (k-ki)+1
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,kk) = real(a(n,k,l) / c(n,kk),rkx)
        end do
      else
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k=ki:kl )
          kk = (k-ki)+1
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,kk) = real(a(k,n,l) / c(kk,n),rkx)
        end do
      end if
    end if
  end subroutine copy4d_div

  subroutine copy4d_div2(a,b,l,c,ki,kl)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:,:,:) :: a
    real(rk8), pointer, contiguous, intent(in), dimension(:,:,:) :: c
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:,:) :: b
    integer(ik4), intent(in) :: l, ki, kl
    integer(ik4) :: i, j, k, n, kk
    if ( associated(b) ) then
      if ( irrtm == 1 ) then
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k=ki:kl )
          kk = (k-ki)+1
          n = (j-jci1)+(i-ici1)*nj+1
          if ( abs(c(n,k,l)) > dlowval_r8 ) then
            b(j,i,kk) = real(a(n,k,l) / c(n,k,l),rkx)
          else
            b(j,i,kk) = smissval
          end if
        end do
      else
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k=ki:kl )
          kk = (k-ki)+1
          n = (j-jci1)+(i-ici1)*nj+1
          if ( abs(c(k,n,l)) > dlowval_r8 ) then
            b(j,i,kk) = real(a(k,n,l) / c(k,n,l),rkx)
          else
            b(j,i,kk) = smissval
          end if
        end do
      end if
    end if
  end subroutine copy4d_div2

  !
  ! Add the radiative fluxes and cloud fractions in use to the RAD output
  ! means: called at every
  ! surface step, so that the means are time means over the output interval
  ! whatever the radiation time step.
  !
  subroutine accumulate_rad_fluxes
    implicit none
    if ( .not. ifrad .or. .not. allocated(curflx) ) return
    call add_cur(1,rad_frsa_out)
    call add_cur(2,rad_frla_out)
    call add_cur(3,rad_clrst_out)
    call add_cur(4,rad_clrss_out)
    call add_cur(5,rad_clrlt_out)
    call add_cur(6,rad_clrls_out)
    call add_cur(7,rad_solin_out)
    call add_cur(8,rad_solout_out)
    call add_cur(9,rad_lwout_out)
    call add_cur(10,rad_higcl_out)
    call add_cur(11,rad_midcl_out)
    call add_cur(12,rad_lowcl_out)
    if ( allocated(cur3d) ) then
      call add_cur3(icur_cld,rad_cld_out)
      call add_cur3(icur_clwp,rad_clwp_out)
      call add_cur3(icur_qrs,rad_qrs_out)
      call add_cur3(icur_qrl,rad_qrl_out)
      call add_cur3(icur_o3,rad_o3_out)
    end if
    rnrad_for_radfrq = rnrad_for_radfrq + 1.0_rkx
  end subroutine accumulate_rad_fluxes

  subroutine add_cur3(l,b)
    implicit none
    integer(ik4), intent(in) :: l
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:,:) :: b
    integer(ik4) :: i, j, k, n
    if ( associated(b) ) then
      do concurrent ( j=jci1:jci2, i=ici1:ici2, k=1:kz )
        n = (j-jci1)+(i-ici1)*nj+1
        b(j,i,k) = real(b(j,i,k) + cur3d(n,k,l),rkx)
      end do
    end if
  end subroutine add_cur3
  !
  ! Keep a profile of the radiation call, optionally times a second one
  ! and a factor; the radiation schemes order the packed arrays as
  ! (point,level) for RRTMG and (level,point) for the CCM scheme.
  !
  subroutine store3d(a,l,c,fac)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:,:) :: a
    integer(ik4), intent(in) :: l
    real(rk8), pointer, contiguous, intent(in), dimension(:,:), &
      optional :: c
    real(rk8), intent(in), optional :: fac
    integer(ik4) :: k, n
    real(rk8) :: f
    f = 1.0_rk8
    if ( present(fac) ) f = fac
    if ( irrtm == 1 ) then
      do concurrent ( n = 1:size(cur3d,1), k = 1:kz )
        cur3d(n,k,l) = a(n,k) * f
      end do
      if ( present(c) ) then
        do concurrent ( n = 1:size(cur3d,1), k = 1:kz )
          cur3d(n,k,l) = cur3d(n,k,l) * c(n,k)
        end do
      end if
    else
      do concurrent ( n = 1:size(cur3d,1), k = 1:kz )
        cur3d(n,k,l) = a(k,n) * f
      end do
      if ( present(c) ) then
        do concurrent ( n = 1:size(cur3d,1), k = 1:kz )
          cur3d(n,k,l) = cur3d(n,k,l) * c(k,n)
        end do
      end if
    end if
  end subroutine store3d

  subroutine add_cur(k,b)
    implicit none
    integer(ik4), intent(in) :: k
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:) :: b
    integer(ik4) :: i, j, n
    if ( associated(b) ) then
      do concurrent ( j=jci1:jci2, i=ici1:ici2 )
        n = (j-jci1)+(i-ici1)*nj+1
        b(j,i) = real(b(j,i) + curflx(n,k),rkx)
      end do
    end if
  end subroutine add_cur

  subroutine copy2d_add(a,b)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:) :: a
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:) :: b
    integer(ik4) :: i, j, n
    if ( associated(b) ) then
      do concurrent ( j=jci1:jci2, i=ici1:ici2 )
        n = (j-jci1)+(i-ici1)*nj+1
        b(j,i) = real(b(j,i) + a(n),rkx)
      end do
    end if
  end subroutine copy2d_add

  subroutine copy3d_add(a,b)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:,:) :: a
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:,:) :: b
    integer(ik4) :: i, j, k, n
    if ( associated(b) ) then
      if ( irrtm == 1 ) then
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k=1:kz )
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,k) = real(b(j,i,k) + a(n,k),rkx)
        end do
      else
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k=1:kz )
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,k) = real(b(j,i,k) + a(k,n),rkx)
        end do
      end if
    end if
  end subroutine copy3d_add

  subroutine copy4d_add(a,b,l)
    implicit none
    real(rk8), pointer, contiguous, intent(in), dimension(:,:,:) :: a
    real(rkx), pointer, contiguous, intent(inout), dimension(:,:,:) :: b
    integer(ik4), intent(in) :: l
    integer(ik4) :: i, j, k, n
    if ( associated(b) ) then
      if ( irrtm == 1 ) then
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k=1:kz )
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,k) = real(b(j,i,k) + a(n,k,l),rkx)
        end do
      else
        do concurrent ( j=jci1:jci2, i=ici1:ici2, k=1:kz )
          n = (j-jci1)+(i-ici1)*nj+1
          b(j,i,k) = real(b(j,i,k) + a(k,l,n),rkx)
        end do
      end if
    end if
  end subroutine copy4d_add

end module mod_rad_outrad
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
