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

module mod_grid

  use mod_intkinds, only : ik4
  use mod_realkinds, only : rkx
  use mod_constants, only : d_half
  use mod_memutil, only : getmem
  use mod_nchelper, only : closefile, openfile_withname, read_var2d_static
  use mod_domain, only : read_domain, read_reference_surface_temp
  use mod_nhinterp, only : nhbase, nhsetup
  use mod_zita, only : md_zeta_h, model_zitah, sigmazita
  use mod_projections, only : regcm_projection
  implicit none

  private

  real(rkx), public, pointer, contiguous, dimension(:,:) :: xlat
  real(rkx), public, pointer, contiguous, dimension(:,:) :: xlon
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: xlat_bnds
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: xlon_bnds
  real(rkx), public, pointer, contiguous, dimension(:,:) :: dlat
  real(rkx), public, pointer, contiguous, dimension(:,:) :: dlon
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: dlat_bnds
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: dlon_bnds
  real(rkx), public, pointer, contiguous, dimension(:,:) :: ulat
  real(rkx), public, pointer, contiguous, dimension(:,:) :: ulon
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: ulat_bnds
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: ulon_bnds
  real(rkx), public, pointer, contiguous, dimension(:,:) :: vlat
  real(rkx), public, pointer, contiguous, dimension(:,:) :: vlon
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: vlat_bnds
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: vlon_bnds
  real(rkx), public, pointer, contiguous, dimension(:,:) :: topogm
  real(rkx), public, pointer, contiguous, dimension(:,:) :: mask
  real(rkx), public, pointer, contiguous, dimension(:,:) :: topou
  real(rkx), public, pointer, contiguous, dimension(:,:) :: topov
  real(rkx), public, pointer, contiguous, dimension(:,:) :: landuse
  real(rkx), public, pointer, contiguous, dimension(:,:) :: msfx
  real(rkx), public, pointer, contiguous, dimension(:,:) :: msfd
  real(rkx), public, pointer, contiguous, dimension(:,:) :: msfu
  real(rkx), public, pointer, contiguous, dimension(:,:) :: msfv
  real(rkx), public, pointer, contiguous, dimension(:,:) :: pa
  real(rkx), public, pointer, contiguous, dimension(:,:) :: tlayer
  real(rkx), public, pointer, contiguous, dimension(:,:) :: za
  real(rkx), public, pointer, contiguous, dimension(:) :: sigmah
  real(rkx), public, pointer, contiguous, dimension(:) :: sigmaf
  real(rkx), public, pointer, contiguous, dimension(:) :: dsigma
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: pr0
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: t0
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: rho0
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: z0
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: zetau
  real(rkx), public, pointer, contiguous, dimension(:,:,:) :: zetav
  real(rkx), public, pointer, contiguous, dimension(:,:) :: ps0

  real(rkx), public :: delx
  integer(ik4), public :: i0, i1, j0, j1
  real(rkx), public :: lat0, lat1, lon0, lon1, ts0

  type(regcm_projection), public :: pju, pjv, pjd

  public :: init_grid, init_hgrid

  contains

  subroutine init_hgrid(nx,ny,nz)
    implicit none
    integer(ik4), intent(in) :: nx, ny, nz
    call getmem(xlat,1,nx,1,ny,'mod_grid:xlat')
    call getmem(xlon,1,nx,1,ny,'mod_grid:xlon')
    call getmem(topogm,1,nx,1,ny,'mod_grid:topogm')
    call getmem(mask,1,nx,1,ny,'mod_grid:mask')
    call getmem(sigmaf,1,nz+1,'mod_grid:sigmaf')
    call getmem(sigmah,1,nz,'mod_grid:sigmah')
    call getmem(xlat_bnds,1,4,1,nx,1,ny,'mod_grid:xlat_bnds')
    call getmem(xlon_bnds,1,4,1,nx,1,ny,'mod_grid:xlon_bnds')
    call read_domain_hinfo
  end subroutine init_hgrid

  subroutine init_grid(nx,ny,nz)
    use mod_dynparam, only : idynamic
    implicit none
    integer(ik4), intent(in) :: nx, ny, nz
    call getmem(xlat,1,nx,1,ny,'mod_grid:xlat')
    call getmem(xlon,1,nx,1,ny,'mod_grid:xlon')
    call getmem(xlat_bnds,1,4,1,nx,1,ny,'mod_grid:xlat_bnds')
    call getmem(xlon_bnds,1,4,1,nx,1,ny,'mod_grid:xlon_bnds')
    if ( idynamic == 3 ) then
      call getmem(ulat,1,nx,1,ny,'mod_grid:ulat')
      call getmem(ulon,1,nx,1,ny,'mod_grid:ulon')
      call getmem(ulat_bnds,1,4,1,nx,1,ny,'mod_grid:ulat_bnds')
      call getmem(ulon_bnds,1,4,1,nx,1,ny,'mod_grid:ulon_bnds')
      call getmem(vlat,1,nx,1,ny,'mod_grid:vlat')
      call getmem(vlon,1,nx,1,ny,'mod_grid:vlon')
      call getmem(vlat_bnds,1,4,1,nx,1,ny,'mod_grid:vlat_bnds')
      call getmem(vlon_bnds,1,4,1,nx,1,ny,'mod_grid:vlon_bnds')
      call getmem(topou,1,nx,1,ny,'mod_grid:topou')
      call getmem(topov,1,nx,1,ny,'mod_grid:topov')
    else
      call getmem(dlat,1,nx,1,ny,'mod_grid:dlat')
      call getmem(dlon,1,nx,1,ny,'mod_grid:dlon')
      call getmem(dlat_bnds,1,4,1,nx,1,ny,'mod_grid:dlat_bnds')
      call getmem(dlon_bnds,1,4,1,nx,1,ny,'mod_grid:dlon_bnds')
    end if
    call getmem(topogm,1,nx,1,ny,'mod_grid:topogm')
    call getmem(mask,1,nx,1,ny,'mod_grid:mask')
    call getmem(landuse,1,nx,1,ny,'mod_grid:landuse')
    call getmem(pa,1,nx,1,ny,'mod_grid:pa')
    call getmem(tlayer,1,nx,1,ny,'mod_grid:tlayer')
    call getmem(za,1,nx,1,ny,'mod_grid:za')
    call getmem(sigmah,1,nz,'mod_grid:sigmah')
    call getmem(sigmaf,1,nz+1,'mod_grid:sigmaf')
    call getmem(dsigma,1,nz,'mod_write:dsigma')
    if ( idynamic == 2 ) then
      call getmem(msfx,1,nx,1,ny,'mod_write:msfx')
      call getmem(msfd,1,nx,1,ny,'mod_write:msfd')
      call getmem(ps0,1,nx,1,ny,'mod_write:ps0')
      call getmem(pr0,1,nx,1,ny,1,nz,'mod_write:pr0')
      call getmem(rho0,1,nx,1,ny,1,nz,'mod_write:rho0')
      call getmem(z0,1,nx,1,ny,1,nz,'mod_write:z0')
      call getmem(t0,1,nx,1,ny,1,nz,'mod_write:t0')
    else if ( idynamic == 3 ) then
      call getmem(z0,1,nx,1,ny,1,nz,'mod_write:z0')
      call getmem(zetau,1,nx,1,ny,1,nz,'mod_write:zetau')
      call getmem(zetav,1,nx,1,ny,1,nz,'mod_write:zetav')
      call getmem(msfx,1,nx,1,ny,'mod_write:msfx')
      call getmem(msfu,1,nx,1,ny,'mod_write:msfu')
      call getmem(msfv,1,nx,1,ny,'mod_write:msfv')
    end if
    call read_domain_info
  end subroutine init_grid

  subroutine read_domain_hinfo
    use mod_dynparam, only : dirter, domname, kz, pthsep
    implicit none
    integer(ik4) :: incin
    character(len=256) :: fname
    integer(ik4) :: k
    fname = trim(dirter)//pthsep//trim(domname)//'_DOMAIN000.nc'
    call openfile_withname(fname,incin)
    call read_domain(incin,sigmaf,xlat,xlon,ht=topogm,mask=mask, &
                     xlat_bnds=xlat_bnds,xlon_bnds=xlon_bnds)
    call closefile(incin)
    do k = 1, kz
      sigmah(k) = d_half*(sigmaf(k+1)+sigmaf(k))
    end do
  end subroutine read_domain_hinfo

  subroutine read_domain_info
    use mod_dynparam, only : base_state_pressure, dirter, domname, idynamic, &
      iy, jx, kz, logp_lrate, mo_a0, mo_h, mo_ztop, pthsep, ptop
    implicit none
    integer(ik4) :: incin
    character(len=256) :: fname
    integer(ik4) :: i, j, k
    real(rkx), dimension(kz) :: zitah
    fname = trim(dirter)//pthsep//trim(domname)//'_DOMAIN000.nc'
    call openfile_withname(fname,incin)
    if ( idynamic == 2 ) then
      call read_domain(incin,sigmaf,xlat,xlon,dlat,dlon,ht=topogm,   &
                       mask=mask,lndcat=landuse,msfx=msfx,msfd=msfd, &
                       xlat_bnds=xlat_bnds,xlon_bnds=xlon_bnds,      &
                       dlat_bnds=dlat_bnds,dlon_bnds=dlon_bnds)
      call read_reference_surface_temp(incin,ts0)
      call nhsetup(ptop,base_state_pressure,logp_lrate,ts0)
      do k = 1, kz
        sigmah(k) = d_half*(sigmaf(k+1)+sigmaf(k))
        dsigma(k) = (sigmaf(k+1)-sigmaf(k))
      end do
    else if ( idynamic == 3 ) then
      call read_domain(incin,sigmaf,xlat,xlon,ulat=ulat,ulon=ulon, &
                       vlat=vlat,vlon=vlon,ht=topogm,mask=mask,    &
                       lndcat=landuse,topou=topou,topov=topov,     &
                       xlat_bnds=xlat_bnds,xlon_bnds=xlon_bnds,    &
                       ulat_bnds=ulat_bnds,ulon_bnds=ulon_bnds,    &
                       vlat_bnds=vlat_bnds,vlon_bnds=vlon_bnds)
      call read_var2d_static(incin,'xmap',msfx)
      call read_var2d_static(incin,'umap',msfu)
      call read_var2d_static(incin,'vmap',msfv)
      call model_zitah(zitah,mo_ztop,mo_h)
      sigmah = sigmazita(zitah,mo_ztop)
      do k = 1, kz
        do i = 1, iy
          do j = 1, jx
            z0(j,i,k) = md_zeta_h(zitah(k),topogm(j,i),mo_ztop,mo_h,mo_a0)
            zetau(j,i,k) = md_zeta_h(zitah(k),topou(j,i),mo_ztop,mo_h,mo_a0)
            zetav(j,i,k) = md_zeta_h(zitah(k),topov(j,i),mo_ztop,mo_h,mo_a0)
          end do
        end do
        dsigma(k) = (sigmaf(k+1)-sigmaf(k))
      end do
    else
      call read_domain(incin,sigmaf,xlat,xlon,dlat,dlon,ht=topogm,   &
                       mask=mask,lndcat=landuse,xlat_bnds=xlat_bnds, &
                       xlon_bnds=xlon_bnds,dlat_bnds=dlat_bnds,      &
                       dlon_bnds=dlon_bnds)
      do k = 1, kz
        sigmah(k) = d_half*(sigmaf(k+1)+sigmaf(k))
        dsigma(k) = (sigmaf(k+1)-sigmaf(k))
      end do
    end if
    call closefile(incin)
    if ( idynamic == 2 ) then
      call nhbase(1,iy,1,jx,kz,sigmah,topogm,ps0,pr0,t0,rho0,z0)
    end if
  end subroutine read_domain_info

end module mod_grid
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
