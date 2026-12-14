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
! Link atmospheric model and cumulus schemes
!
module mod_cu_interface
  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_constants, only : d_half, d_one, d_zero
  use mod_stdio, only : stdout
  use mod_dynparam, only : debug_level, ici1, ici2, idi1, idi1ga, idi2, &
    idi2ga, idynamic, iout1, iout2, jci1, jci2, jdi1, jdi1ga, jdi2, jdi2ga, &
    jout1, jout2, kz, myid, ntr
  use mod_runparams, only : clfrcv, dt, dtcum, dtsec, ichem, icup, icup_lnd, &
    icup_ocn, ipptls, iqc, iqi, iqv, isocean, nqx, pc_physic, icldfrac, &
    lcuforcing, &
    pc_total, rcmtimer, syncro_cum
  use mod_memutil, only : assignpnt, getmem
  use mod_regcm_types, only : cum_2_mod, mod_2_cum
  use mod_mppparam, only : exchange_lrbt, uvcross2dot, uvdot2cross, italk
  use mod_mppparam, only : tenxtouvten, uvtentotenx
  use mod_mppparam, only : reproducible_sumall, minall, maxall

  use mod_cu_common, only : cuscheme, total_precip_points, &
      init_mod_cumulus
  use mod_cu_common, only : cu_uten, cu_vten, cu_tten, cu_qten, &
      cu_prate, cu_ktop, cu_kbot, cu_cldfrc, cu_qdetr, cu_raincc, cu_qdetrl, &
      cu_convpr, cu_chiten, avg_ww, cu_srate, cu_cldlwc, cu_adetr, &
      cu_mfcon, cu_cfero
  use mod_cu_tiedtke, only : allocate_mod_cu_tiedtke, tiedtkedrv, &
      pmean, nmctop
  use mod_cu_em, only : allocate_mod_cu_em, cupemandrv, cbmf2d, qcov_emanuel
  use mod_cu_grell, only : allocate_mod_cu_grell, cuparan, qcov_grell
  use mod_cu_kf, only : allocate_mod_cu_kf, kf_lutab, kfdrv
  use mod_cu_shallow, only : shallcu

  implicit none

  private

  public :: allocate_cumulus
  public :: init_cumulus
  public :: cumulus, shallow_convection
  public :: cucloud

  public :: cuscheme
  public :: cbmf2d
  public :: avg_ww
  public :: total_precip_points
  public :: cu_cldfrc

  type(mod_2_cum) :: m2c
  type(cum_2_mod) :: c2m

  real(rkx), pointer, contiguous, dimension(:,:,:) :: utenx => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: vtenx => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: utend => null( )
  real(rkx), pointer, contiguous, dimension(:,:,:) :: vtend => null( )

  contains

  subroutine allocate_cumulus
    implicit none
    call getmem(cuscheme,jci1,jci2,ici1,ici2,'cumulus:cuscheme')
    if ( any(icup == 2) .or. any(icup == 4) .or. any(icup == 5) ) then
      if ( idynamic /= 3 ) then
        call getmem(utend,jdi1ga,jdi2ga,idi1ga,idi2ga,1,kz,'cu_interface:utend')
        call getmem(vtend,jdi1ga,jdi2ga,idi1ga,idi2ga,1,kz,'cu_interface:vtend')
        call getmem(utenx,jci1,jci2,ici1,ici2,1,kz,'cu_interface:utenx')
        call getmem(vtenx,jci1,jci2,ici1,ici2,1,kz,'cu_interface:vtenx')
      end if
    end if
  end subroutine allocate_cumulus

  subroutine init_cumulus
    use mod_atm_interface, only : aten, atm1, atm2, atms, ccn, cldfra, &
      cldlwc, convpr, crrate, heatrt, icumbot, icumtop, ktrop, mddom, mo_atm, &
      pptc, q_detr, qdot, rain_cc, sfs, sptc, zpbl, a_detr, mfcon, cfero, &
      cutdyn, cuqdyn, cutpbl, cuqpbl, q_detrl
    implicit none
    integer(ik4) :: i, j
    ! Scheme of each point, from the land categories of the domain: the
    ! schemes allocate the space for their own points only
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      if ( isocean(mddom%lndcat(j,i)) ) then
        cuscheme(j,i) = icup_ocn
      else
        cuscheme(j,i) = icup_lnd
      end if
    end do
    if ( any(icup == 2) ) then
      call allocate_mod_cu_grell
    end if
    if ( any(icup == 4) ) then
      call allocate_mod_cu_em
    end if
    if ( any(icup == 5) ) then
      call allocate_mod_cu_tiedtke
    end if
    if ( any(icup == 6) ) then
      call allocate_mod_cu_kf
      call kf_lutab
    end if
    ! INPUT
    call assignpnt(mddom%ht,m2c%ht)
    call assignpnt(mddom%ldmsk,m2c%ldmsk)
    call assignpnt(sfs%psb,m2c%psb)
    call assignpnt(sfs%psa,m2c%psa)
    call assignpnt(sfs%psdotb,m2c%psdotb)
    call assignpnt(atms%za,m2c%zas)
    call assignpnt(atms%zq,m2c%zfs)
    call assignpnt(atms%dzq,m2c%dzq)
    call assignpnt(atms%ps2d,m2c%psf)
    call assignpnt(atms%pb3d,m2c%pas)
    call assignpnt(atms%pf3d,m2c%pasf)
    call assignpnt(atms%tb3d,m2c%tas)
    call assignpnt(atms%ubx3d,m2c%uas)
    call assignpnt(atms%vbx3d,m2c%vas)
    call assignpnt(atms%wpx3d,m2c%wpas)
    call assignpnt(atms%wb3d,m2c%was)
    if ( idynamic == 3 ) then
      call assignpnt(mo_atm%tke,m2c%tkeas)
      call assignpnt(mo_atm%qx,m2c%qq1,iqv)
    else
      call assignpnt(atm2%tke,m2c%tkeas) ! Not coupled here.
      call assignpnt(atm1%qx,m2c%qq1,iqv)
    end if
    call assignpnt(atms%qsb3d,m2c%qsas)
    call assignpnt(atms%qxb3d,m2c%qxas)
    call assignpnt(atms%rhob3d,m2c%rhoas)
    call assignpnt(atms%chib3d,m2c%chias)
    call assignpnt(qdot,m2c%qdot)
    call assignpnt(sfs%qfx,m2c%qfx)
    call assignpnt(sfs%hfx,m2c%hfx)
    call assignpnt(sfs%ustar,m2c%ustar)
    call assignpnt(zpbl,m2c%zpbl)
    call assignpnt(ktrop,m2c%ktrop)
    call assignpnt(ccn,m2c%ccn)
    call assignpnt(heatrt,m2c%heatrt)
    if ( lcuforcing ) then
      call assignpnt(cutdyn,m2c%tdyn)
      call assignpnt(cuqdyn,m2c%qdyn)
      call assignpnt(cutpbl,m2c%tpbl)
      call assignpnt(cuqpbl,m2c%qpbl)
    end if
    ! Pass dynamic tendencies as input.
    if ( idynamic == 3 ) then
      call assignpnt(mo_atm%tten,m2c%tten)
      call assignpnt(mo_atm%qxten,m2c%qxten)
      call assignpnt(mo_atm%uten,m2c%uten)
      call assignpnt(mo_atm%vten,m2c%vten)
      if ( ichem == 1 ) call assignpnt(mo_atm%chiten,m2c%chiten)
      call assignpnt(mo_atm%tten,c2m%tten)
      call assignpnt(mo_atm%qxten,c2m%qxten)
      call assignpnt(mo_atm%uten,c2m%uten)
      call assignpnt(mo_atm%vten,c2m%vten)
      if ( ichem == 1 ) call assignpnt(mo_atm%chiten,c2m%chiten)
    else
      call assignpnt(utenx,m2c%uten)
      call assignpnt(vtenx,m2c%vten)
      call assignpnt(aten%t,m2c%tten,pc_physic)
      call assignpnt(aten%qx,m2c%qxten,pc_physic)
      if ( ichem == 1 ) call assignpnt(aten%chi,m2c%chiten,pc_physic)
      ! OUTPUT
      call assignpnt(aten%t,c2m%tten,pc_physic)
      call assignpnt(aten%u,c2m%uten,pc_physic)
      call assignpnt(aten%v,c2m%vten,pc_physic)
      call assignpnt(aten%qx,c2m%qxten,pc_physic)
      if ( ichem == 1 ) call assignpnt(aten%chi,c2m%chiten,pc_physic)
    end if
    call assignpnt(sfs%rainc,c2m%rainc)
    call assignpnt(pptc,c2m%pcratec)
    call assignpnt(sptc,c2m%sratec)
    call assignpnt(cldfra,c2m%cldfrc)
    call assignpnt(cldlwc,c2m%cldlwc)
    call assignpnt(icumtop,c2m%kcumtop)
    call assignpnt(icumbot,c2m%kcumbot)
    if ( ichem == 1 ) call assignpnt(convpr,c2m%convpr)
    call assignpnt(q_detr,c2m%q_detr)
    call assignpnt(q_detrl,c2m%q_detrl)
    if ( icldfrac == 8 ) then
      call assignpnt(a_detr,c2m%a_detr)
      call assignpnt(mfcon,c2m%mfcon)
      call assignpnt(cfero,c2m%cfero)
    end if
    call assignpnt(rain_cc,c2m%rain_cc)
    call assignpnt(crrate,c2m%trrate)
    call init_mod_cumulus
  end subroutine init_cumulus

  subroutine cucloud
    implicit none
    integer(ik4) :: i, j, k
    if ( all(icup == 0) ) return
    do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
      c2m%cldfrc(j,i,k) = min(cu_cldfrc(j,i,k),clfrcv)
      c2m%cldlwc(j,i,k) = cu_cldlwc(j,i,k)
    end do
  end subroutine cucloud

  subroutine cumulus
    use mod_atm_interface, only : aten
    implicit none
    integer(ik4) :: i, j, k, n
    real(rkx) :: ijs, w1
    real(rk8), dimension(kz) :: psum

    if ( any(icup == 6) ) then
      w1 = d_one/real(max(int(max(dtcum,900.0_rkx)/dtsec),1),rkx)
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        if ( cuscheme(j,i) == 6 ) then
          avg_ww(j,i,k) = (d_one - w1) * avg_ww(j,i,k) + &
                            w1 * d_half * (m2c%was(j,i,k)+m2c%was(j,i,k+1))
        end if
      end do
    end if

    if ( any(icup == 5) ) then
      w1 = d_one/real(max(int(max(dtcum,900.0_rkx)/dtsec),1),rkx)
      do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
        if ( cuscheme(j,i) == 5 ) then
          avg_ww(j,i,k) = (d_one-w1)*avg_ww(j,i,k) + w1*m2c%wpas(j,i,k)
        end if
      end do
    end if

    ! Skip first timestep

    if ( rcmtimer%integrating( ) ) then

      if ( syncro_cum%act( ) ) then

        if ( debug_level > 3 .and. myid == italk ) then
          write(stdout,*) 'Calling cumulus scheme at ',trim(rcmtimer%str())
        end if

        !$acc kernels
        cu_prate(:,:) = d_zero
        !$acc end kernels
        if ( any(icup == 5) ) then
          !$acc kernels
          cu_srate(:,:) = d_zero
          !$acc end kernels
        end if
        !$acc kernels
        cu_ktop(:,:) = 0
        cu_kbot(:,:) = 0
        cu_tten(:,:,:) = d_zero
        !$acc end kernels
        if ( any(icup == 2) .or. any(icup == 4) .or. any(icup == 5) ) then
          !$acc kernels
          cu_uten(:,:,:) = d_zero
          cu_vten(:,:,:) = d_zero
          !$acc end kernels
          if ( any(icup == 5) ) then
            if ( idynamic /= 3 ) then
              do concurrent ( j = jdi1:jdi2, i = idi1:idi2, k = 1:kz )
                utend(j,i,k) = aten%u(j,i,k,pc_physic)/m2c%psdotb(j,i)
                vtend(j,i,k) = aten%v(j,i,k,pc_physic)/m2c%psdotb(j,i)
              end do
              call uvdot2cross(utend,vtend,utenx,vtenx)
            end if
          end if
        end if
        !$acc kernels
        cu_qten(:,:,:,:) = d_zero
        cu_cldfrc(:,:,:) = d_zero
        cu_cldlwc(:,:,:) = d_zero
        !$acc end kernels
        if ( ichem == 1 ) then
          !$acc kernels
          cu_chiten(:,:,:,:) = d_zero
          cu_convpr(:,:,:) = d_zero
          !$acc end kernels
        end if
        if ( any(icup == 5) ) then
          ! Domain mean pressure profile: sum of the layer pressures over
          ! the processors, divided by the number of internal points.
          ijs = real((jout2-jout1+1)*(iout2-iout1+1),rkx)
          call reproducible_sumall(m2c%pas,jci1,jci2,ici1,ici2,psum)
          do concurrent ( k = 1:kz )
            pmean(k) = real(psum(k),rkx)/ijs
          end do
          !$acc kernels
          cu_raincc(:,:,:) = d_zero
          !$acc end kernels
        end if
        if ( any(icup == 5) .or. any(icup == 4) .or. any(icup == 2) .or. &
             any(icup == 6) ) then
          !$acc kernels
          cu_qdetr(:,:,:) = d_zero
          !$acc end kernels
          if ( associated(cu_qdetrl) ) then
            !$acc kernels
            cu_qdetrl(:,:,:) = d_zero
            !$acc end kernels
          end if
        end if
        if ( (any(icup == 5) .or. any(icup == 6)) .and. icldfrac == 8 ) then
          !$acc kernels
          cu_adetr(:,:,:) = d_zero
          cu_mfcon(:,:,:) = d_zero
          cu_cfero(:,:) = d_one
          !$acc end kernels
        end if

        total_precip_points = 0
        if ( icup_lnd == icup_ocn ) then
          select case ( icup_lnd )
            case (2)
              call cuparan(m2c)
            case (4)
              call cupemandrv(m2c)
            case (5)
              call tiedtkedrv(m2c)
            case (6)
              call kfdrv(m2c)
          end select
        else
          select case ( icup_lnd )
            case (2)
              call cuparan(m2c)
            case (4)
              call cupemandrv(m2c)
            case (5)
              call tiedtkedrv(m2c)
            case (6)
              call kfdrv(m2c)
          end select
          select case ( icup_ocn )
            case (2)
              call cuparan(m2c)
            case (4)
              call cupemandrv(m2c)
            case (5)
              call tiedtkedrv(m2c)
            case (6)
              call kfdrv(m2c)
          end select
        end if

        ! Update output wind cumulus tendencies (cross to dot points)

        if ( any(icup == 5) .or. any(icup == 4) .or. any(icup == 2) ) then
          if ( idynamic /= 3 ) then
            call uvcross2dot(cu_uten,cu_vten,utend,vtend)
          end if
        end if

        ! Restart the sums of the forcing tendencies for the next call
        if ( lcuforcing ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            m2c%tdyn(j,i,k) = d_zero
            m2c%qdyn(j,i,k) = d_zero
            m2c%tpbl(j,i,k) = d_zero
            m2c%qpbl(j,i,k) = d_zero
          end do
        end if

        if ( ipptls == 2 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            if ( cuscheme(j,i) == 5 .or. cuscheme(j,i) == 2 ) then
              cu_qten(j,i,k,iqc) = d_zero
              cu_qten(j,i,k,iqi) = d_zero
            end if
          end do
        end if

      end if

      ! Sum cumulus tendencies

      do concurrent ( j = jci1:jci2, i = ici1:ici2 )
        c2m%pcratec(j,i) = c2m%pcratec(j,i) + cu_prate(j,i)
        c2m%trrate(j,i) = cu_prate(j,i)
        c2m%rainc(j,i) = c2m%rainc(j,i) + cu_prate(j,i) * dtsec
        c2m%kcumtop(j,i) = cu_ktop(j,i)
        c2m%kcumbot(j,i) = cu_kbot(j,i)
      end do

      if ( any(icup == 5) ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2 )
          c2m%sratec(j,i) = c2m%sratec(j,i) + cu_srate(j,i)
        end do
      end if

      if ( idynamic == 3 ) then

        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          c2m%tten(j,i,k) = c2m%tten(j,i,k) + cu_tten(j,i,k)
        end do

        if ( any(icup == 5) .or. any(icup == 4) .or. any(icup == 2) ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
            c2m%uten(j,i,k) = c2m%uten(j,i,k) + cu_uten(j,i,k)
            c2m%vten(j,i,k) = c2m%vten(j,i,k) + cu_vten(j,i,k)
          end do
        end if

        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:nqx )
          c2m%qxten(j,i,k,n) = c2m%qxten(j,i,k,n) + cu_qten(j,i,k,n)
        end do

        if ( ichem == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:ntr )
            c2m%chiten(j,i,k,n) = c2m%chiten(j,i,k,n) + cu_chiten(j,i,k,n)
          end do
        end if

      else

        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          c2m%tten(j,i,k) = c2m%tten(j,i,k) + cu_tten(j,i,k) * m2c%psb(j,i)
        end do

        if ( any(icup == 5) .or. any(icup == 4) .or. any(icup == 2) ) then
          do concurrent ( j = jdi1:jdi2, i = idi1:idi2, k = 1:kz )
            c2m%uten(j,i,k) = c2m%uten(j,i,k) + utend(j,i,k)*m2c%psdotb(j,i)
            c2m%vten(j,i,k) = c2m%vten(j,i,k) + vtend(j,i,k)*m2c%psdotb(j,i)
          end do
        end if

        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:nqx )
          c2m%qxten(j,i,k,n) = c2m%qxten(j,i,k,n) + &
                              cu_qten(j,i,k,n) * m2c%psb(j,i)
        end do

        if ( ichem == 1 ) then
          do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz, n = 1:ntr )
            c2m%chiten(j,i,k,n) = c2m%chiten(j,i,k,n) + &
                                   cu_chiten(j,i,k,n) * m2c%psb(j,i)
          end do
        end if
      end if

      if ( ichem == 1 ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          c2m%convpr(j,i,k) = cu_convpr(j,i,k)
        end do
      end if

      ! Convective condensate detrained by Tiedtke, Emanuel, Grell and
      ! Kain-Fritsch: a source term of the NoTo microphysics
      if ( ipptls == 2 .and. &
           (any(icup == 5) .or. any(icup == 4) .or. any(icup == 2) .or. &
            any(icup == 6)) ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          c2m%q_detr(j,i,k) = cu_qdetr(j,i,k) * dt
        end do
        ! Liquid part from the updraft of Tiedtke, Kain-Fritsch and Grell
        ! negative for Emanuel, and the microphysics splits the phases
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          if ( cuscheme(j,i) == 5 .or. cuscheme(j,i) == 6 .or. &
               cuscheme(j,i) == 2 ) then
            c2m%q_detrl(j,i,k) = cu_qdetrl(j,i,k) * dt
          else
            c2m%q_detrl(j,i,k) = -d_one
          end if
        end do
      end if
      ! Prognostic cloud fraction: cover detrained over the step and net
      ! convective mass flux. Tiedtke gives the updraft condensate and
      ! Kain-Fritsch the detrained mass; for Emanuel and Grell the detrained
      ! condensate is spread on a cover with an assumed in-cloud water
      ! (qcov_grell, qcov_emanuel). No source from the other schemes.
      if ( icldfrac == 8 ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          if ( cuscheme(j,i) == 5 ) then
            c2m%a_detr(j,i,k) = cu_adetr(j,i,k) * dt
            c2m%mfcon(j,i,k) = cu_mfcon(j,i,k)
            c2m%cfero(j,i) = cu_cfero(j,i)
          else if ( cuscheme(j,i) == 6 ) then
            c2m%a_detr(j,i,k) = cu_adetr(j,i,k) * dt
            c2m%mfcon(j,i,k) = d_zero
            c2m%cfero(j,i) = d_one
          else if ( cuscheme(j,i) == 2 ) then
            c2m%a_detr(j,i,k) = cu_qdetr(j,i,k) * dt / qcov_grell
            c2m%mfcon(j,i,k) = d_zero
            c2m%cfero(j,i) = d_one
          else if ( cuscheme(j,i) == 4 ) then
            c2m%a_detr(j,i,k) = cu_qdetr(j,i,k) * dt / qcov_emanuel
            c2m%mfcon(j,i,k) = d_zero
            c2m%cfero(j,i) = d_one
          else
            c2m%a_detr(j,i,k) = d_zero
            c2m%mfcon(j,i,k) = d_zero
            c2m%cfero(j,i) = d_one
          end if
        end do
      end if
      if ( any(icup == 5) ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          c2m%rain_cc(j,i,k) = cu_raincc(j,i,k)
        end do
      end if
    end if
  end subroutine cumulus

  subroutine shallow_convection
    use mod_atm_interface, only : aten, mo_atm
    implicit none
    integer(ik4) :: i, j, k

    if ( rcmtimer%integrating( ) ) then

      call shallcu(m2c)

      if ( idynamic == 3 ) then
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          mo_atm%tten(j,i,k) = mo_atm%tten(j,i,k) + cu_tten(j,i,k)
          mo_atm%qxten(j,i,k,iqv) = mo_atm%qxten(j,i,k,iqv) + cu_qten(j,i,k,iqv)
        end do
      else
        do concurrent ( j = jci1:jci2, i = ici1:ici2, k = 1:kz )
          aten%t(j,i,k,pc_total) = aten%t(j,i,k,pc_total) + &
                          cu_tten(j,i,k) * m2c%psb(j,i)
          aten%qx(j,i,k,iqv,pc_total) = aten%qx(j,i,k,iqv,pc_total) + &
                          cu_qten(j,i,k,iqv) * m2c%psb(j,i)
        end do
      end if

    end if
  end subroutine shallow_convection

end module mod_cu_interface

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
