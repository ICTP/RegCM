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

module mod_cmip7

  use mod_intkinds, only : ik4
  use mod_realkinds, only : rkx
  use mod_cmip7_helper, only : cmip7_2d_var, cmip7_3d_var, cmip7_error, &
    cmip7_ghg_plev
  use mod_message, only : die
  use mod_date, only : gregorian, noleap, y360, rcm_time_and_date, &
    split_idate, tochar, yeardayfrac, assignment(=), operator(+), &
    operator(-), operator(/=), operator(<), operator(<=), operator(==), &
    operator(>), operator(>=)
  use mod_stdio, only : stderr, stdout
  use mod_dynparam, only : cmip7_model, dattyp, dayspy, dirglob, domname, &
    globidate1, globidate2, i_band, i_crm, ical, idynamic, iy, jx, kz, &
    pthsep, ptop
  use mod_memutil, only : getmem
  use mod_grid, only : dlat, dlon, pa, pjd, pju, pjv, sigmah, tlayer, topogm, &
    topou, topov, ulat, ulon, vlat, vlon, xlat, xlon, z0, za, zetau, zetav
  use mod_kdinterp, only : h_interpolate_cont, h_interpolator, &
    h_interpolator_create, h_interpolator_destroy
  use mod_write, only : pd4, ps4, q4, t4, ts4, u4, v4
  use mod_vectutil, only : crs2dot, ucrs2dot, vcrs2dot
  use mod_mksst, only : readsst
  use mod_humid, only : sph2mxr
  use mod_hgt, only : height, htsig, psig
  use mod_constants, only : ep1
  use mod_vertint, only : intgtb, intlin, intlog, intpsn, intv1, intv2, &
    intv3, intz1, intz3, intzps
  use netcdf
  use mod_cmip7_ecea, only : co2_file_ecea, read_2d_ecea, read_3d_ecea, &
    read_fx_ecea, read_co2_ecea
  use mod_cmip7_cccma, only : co2_file_cccma, read_2d_cccma, read_3d_cccma, &
    read_fx_cccma, read_co2_cccma
  use mod_cmip7_cnrm, only : ghg_file_cnrm, read_2d_cnrm, read_3d_cnrm, &
    read_fx_cnrm, read_ghg_cnrm
  use mod_cmip7_ukesm, only : ghg_file_ukesm, read_2d_ukesm, read_3d_ukesm, &
    read_fx_ukesm, read_ghg_ukesm

  implicit none

  private

  public :: init_cmip7, get_cmip7, conclude_cmip7

  ! Pressure levels to interpolate to if dataset is on model sigma levels.
  integer(ik4), parameter :: nipl = 41
  real(rkx), target, dimension(nipl) :: fplev = &
     [ 1030.0_rkx,1020.0_rkx,1010.0_rkx,1000.0_rkx, 975.0_rkx, 950.0_rkx, &
        925.0_rkx, 900.0_rkx, 875.0_rkx, 850.0_rkx, 825.0_rkx, 800.0_rkx, &
        775.0_rkx, 750.0_rkx, 700.0_rkx, 650.0_rkx, 600.0_rkx, 550.0_rkx, &
        500.0_rkx, 450.0_rkx, 425.0_rkx, 400.0_rkx, 350.0_rkx, 300.0_rkx, &
        250.0_rkx, 225.0_rkx, 200.0_rkx, 175.0_rkx, 150.0_rkx, 125.0_rkx, &
        100.0_rkx,  70.0_rkx,  50.0_rkx,  30.0_rkx,  20.0_rkx,  10.0_rkx, &
          7.0_rkx,   5.0_rkx,   3.0_rkx,   2.0_rkx,   1.0_rkx ]

  type(cmip7_2d_var), pointer :: orog => null( )
  type(cmip7_2d_var), pointer :: ps => null( )
  type(cmip7_3d_var), pointer :: ta => null( )
  type(cmip7_3d_var), pointer :: qa => null( )
  type(cmip7_3d_var), pointer :: ua => null( )
  type(cmip7_3d_var), pointer :: va => null( )
  type(cmip7_3d_var), pointer :: zg => null( )

  real(rkx), dimension(:), pointer, contiguous :: sigmar
  real(rkx) :: pss, pst

  real(rkx), dimension(:,:,:), pointer, contiguous :: pa_in, zp_in
  real(rkx), dimension(:,:,:), pointer, contiguous :: tv_in
  real(rkx), dimension(:,:,:), pointer, contiguous :: tvar
  real(rkx), dimension(:,:,:), pointer, contiguous :: uvar
  real(rkx), dimension(:,:,:), pointer, contiguous :: vvar
  real(rkx), dimension(:,:,:), pointer, contiguous :: qvar
  real(rkx), dimension(:,:,:), pointer, contiguous :: zvar

  real(rkx), dimension(:,:,:), pointer, contiguous :: tah
  real(rkx), dimension(:,:,:), pointer, contiguous :: uah
  real(rkx), dimension(:,:,:), pointer, contiguous :: vah
  real(rkx), dimension(:,:,:), pointer, contiguous :: qah
  real(rkx), dimension(:,:,:), pointer, contiguous :: zgh

  real(rkx), pointer, contiguous, dimension(:,:,:) :: dv, du
  real(rkx), pointer, contiguous, dimension(:,:,:) :: hv, hu

  integer(ik4) :: nkin

  logical, parameter :: only_coord = .true.

  contains

    subroutine init_cmip7(idate)
      implicit none
      type(rcm_time_and_date), intent(in) :: idate
      integer(ik4) :: k
      select case (cmip7_model)
        case ( 'EC-Earth3-ESM-1-1' )
          allocate(ps,ua,va,ta,qa,zg,orog)
          ps%vname = 'ps'
          ua%vname = 'ua'
          va%vname = 'va'
          ta%vname = 'ta'
          qa%vname = 'hus'
          zg%vname = 'zg'
          orog%vname = 'orog'
          call read_fx_ecea(orog)
          if ( idynamic == 3 ) then
            allocate(orog%hint(3))
            call h_interpolator_create(orog%hint(1),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, xlat, xlon)
            call h_interpolator_create(orog%hint(2),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, ulat, ulon)
            call h_interpolator_create(orog%hint(3),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, vlat, vlon)
          else
            allocate(orog%hint(2))
            call h_interpolator_create(orog%hint(1),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, xlat, xlon)
            call h_interpolator_create(orog%hint(2),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, dlat, dlon)
          end if
          ps%hint => orog%hint
          ta%hint => orog%hint
          ua%hint => orog%hint
          va%hint => orog%hint
          qa%hint => orog%hint
          zg%hint => orog%hint
          ps%hcoord => orog%hcoord
          ta%hcoord => orog%hcoord
          ua%hcoord => orog%hcoord
          va%hcoord => orog%hcoord
          qa%hcoord => orog%hcoord
          zg%hcoord => orog%hcoord
          call read_2d_ecea(idate,ps,only_coord)
          call read_3d_ecea(idate,ta,only_coord)
          ua%vcoord => ta%vcoord
          va%vcoord => ta%vcoord
          qa%vcoord => ta%vcoord
          call read_3d_ecea(idate,ua,only_coord)
          call read_3d_ecea(idate,va,only_coord)
          call read_3d_ecea(idate,qa,only_coord)
          nkin = nipl
          call getmem(sigmar,1,nkin,'cmip7:ecea:sigmar')
          do k = 1, nkin
            sigmar(k) = (fplev(k)-fplev(nkin))/(fplev(1)-fplev(nkin))
          end do
          pss = (fplev(1)-fplev(nkin))/10.0_rkx
          pst = fplev(nkin)/10.0_rkx
          call getmem(pa_in,1,ta%ni,1,ta%nj,1,ta%nk,'cmip7:ecea:pa_in')
          call getmem(zp_in,1,ta%ni,1,ta%nj,1,ta%nk,'cmip7:ecea:zp_in')
          call getmem(tvar,1,ta%ni,1,ta%nj,1,nkin,'cmip7:ecea:tvar')
          call getmem(uvar,1,ua%ni,1,ua%nj,1,nkin,'cmip7:ecea:uvar')
          call getmem(vvar,1,va%ni,1,va%nj,1,nkin,'cmip7:ecea:vvar')
          call getmem(qvar,1,qa%ni,1,qa%nj,1,nkin,'cmip7:ecea:qvar')
          call getmem(zvar,1,ta%ni,1,ta%nj,1,nkin,'cmip7:ecea:zvar')
          call getmem(tah,1,jx,1,iy,1,nkin,'cmip7:ecea:tah')
          call getmem(qah,1,jx,1,iy,1,nkin,'cmip7:ecea:qah')
          call getmem(uah,1,jx,1,iy,1,nkin,'cmip7:ecea:uah')
          call getmem(vah,1,jx,1,iy,1,nkin,'cmip7:ecea:vah')
          call getmem(zgh,1,jx,1,iy,1,nkin,'cmip7:ecea:zgh')
        case ( 'CanESM5-1' )
          if ( ical /= noleap ) then
            write(stderr,*) 'CanESM5-1 requires noleap calendar.'
            call die(__FILE__,'Calendar mismatch',1)
          end if
          allocate(ps,ua,va,ta,qa,zg,orog)
          ps%vname = 'ps'
          ua%vname = 'ua'
          va%vname = 'va'
          ta%vname = 'ta'
          qa%vname = 'hus'
          zg%vname = 'zg'
          orog%vname = 'orog'
          call read_fx_cccma(orog)
          if ( idynamic == 3 ) then
            allocate(orog%hint(3))
            call h_interpolator_create(orog%hint(1),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, xlat, xlon)
            call h_interpolator_create(orog%hint(2),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, ulat, ulon)
            call h_interpolator_create(orog%hint(3),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, vlat, vlon)
          else
            allocate(orog%hint(2))
            call h_interpolator_create(orog%hint(1),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, xlat, xlon)
            call h_interpolator_create(orog%hint(2),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, dlat, dlon)
          end if
          ps%hint => orog%hint
          ta%hint => orog%hint
          ua%hint => orog%hint
          va%hint => orog%hint
          qa%hint => orog%hint
          zg%hint => orog%hint
          ps%hcoord => orog%hcoord
          ta%hcoord => orog%hcoord
          ua%hcoord => orog%hcoord
          va%hcoord => orog%hcoord
          qa%hcoord => orog%hcoord
          zg%hcoord => orog%hcoord
          call read_2d_cccma(idate,ps,only_coord)
          call read_3d_cccma(idate,ta,only_coord)
          ua%vcoord => ta%vcoord
          va%vcoord => ta%vcoord
          qa%vcoord => ta%vcoord
          call read_3d_cccma(idate,ua,only_coord)
          call read_3d_cccma(idate,va,only_coord)
          call read_3d_cccma(idate,qa,only_coord)
          nkin = nipl
          call getmem(sigmar,1,nkin,'cmip7:cccma:sigmar')
          do k = 1, nkin
            sigmar(k) = (fplev(k)-fplev(nkin))/(fplev(1)-fplev(nkin))
          end do
          pss = (fplev(1)-fplev(nkin))/10.0_rkx
          pst = fplev(nkin)/10.0_rkx
          call getmem(pa_in,1,ta%ni,1,ta%nj,1,ta%nk,'cmip7:cccma:pa_in')
          call getmem(zp_in,1,ta%ni,1,ta%nj,1,ta%nk,'cmip7:cccma:zp_in')
          call getmem(tvar,1,ta%ni,1,ta%nj,1,nkin,'cmip7:cccma:tvar')
          call getmem(uvar,1,ua%ni,1,ua%nj,1,nkin,'cmip7:cccma:uvar')
          call getmem(vvar,1,va%ni,1,va%nj,1,nkin,'cmip7:cccma:vvar')
          call getmem(qvar,1,qa%ni,1,qa%nj,1,nkin,'cmip7:cccma:qvar')
          call getmem(zvar,1,ta%ni,1,ta%nj,1,nkin,'cmip7:cccma:zvar')
          call getmem(tah,1,jx,1,iy,1,nkin,'cmip7:cccma:tah')
          call getmem(qah,1,jx,1,iy,1,nkin,'cmip7:cccma:qah')
          call getmem(uah,1,jx,1,iy,1,nkin,'cmip7:cccma:uah')
          call getmem(vah,1,jx,1,iy,1,nkin,'cmip7:cccma:vah')
          call getmem(zgh,1,jx,1,iy,1,nkin,'cmip7:cccma:zgh')
        case ( 'CNRM-ESM2-1e' )
          if ( ical /= gregorian ) then
            write(stderr,*) 'CanESM5-1 requires gregorian calendar.'
            call die(__FILE__,'Calendar mismatch',1)
          end if
          allocate(ps,ua,va,ta,qa,zg,orog)
          ps%vname = 'ps'
          ua%vname = 'ua'
          va%vname = 'va'
          ta%vname = 'ta'
          qa%vname = 'hus'
          zg%vname = 'zg'
          orog%vname = 'orog'
          call read_fx_cnrm(orog)
          if ( idynamic == 3 ) then
            allocate(orog%hint(3))
            call h_interpolator_create(orog%hint(1),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, xlat, xlon)
            call h_interpolator_create(orog%hint(2),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, ulat, ulon)
            call h_interpolator_create(orog%hint(3),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, vlat, vlon)
          else
            allocate(orog%hint(2))
            call h_interpolator_create(orog%hint(1),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, xlat, xlon)
            call h_interpolator_create(orog%hint(2),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, dlat, dlon)
          end if
          ps%hint => orog%hint
          ta%hint => orog%hint
          ua%hint => orog%hint
          va%hint => orog%hint
          qa%hint => orog%hint
          zg%hint => orog%hint
          ps%hcoord => orog%hcoord
          ta%hcoord => orog%hcoord
          ua%hcoord => orog%hcoord
          va%hcoord => orog%hcoord
          qa%hcoord => orog%hcoord
          zg%hcoord => orog%hcoord
          call read_2d_cnrm(idate,ps,only_coord)
          call read_3d_cnrm(idate,ta,only_coord)
          ua%vcoord => ta%vcoord
          va%vcoord => ta%vcoord
          qa%vcoord => ta%vcoord
          call read_3d_cnrm(idate,ua,only_coord)
          call read_3d_cnrm(idate,va,only_coord)
          call read_3d_cnrm(idate,qa,only_coord)
          nkin = nipl
          call getmem(sigmar,1,nkin,'cmip7:cnrm:sigmar')
          do k = 1, nkin
            sigmar(k) = (fplev(k)-fplev(nkin))/(fplev(1)-fplev(nkin))
          end do
          pss = (fplev(1)-fplev(nkin))/10.0_rkx
          pst = fplev(nkin)/10.0_rkx
          call getmem(pa_in,1,ta%ni,1,ta%nj,1,ta%nk,'cmip7:cnrm:pa_in')
          call getmem(zp_in,1,ta%ni,1,ta%nj,1,ta%nk,'cmip7:cnrm:zp_in')
          call getmem(tvar,1,ta%ni,1,ta%nj,1,nkin,'cmip7:cnrm:tvar')
          call getmem(uvar,1,ua%ni,1,ua%nj,1,nkin,'cmip7:cnrm:uvar')
          call getmem(vvar,1,va%ni,1,va%nj,1,nkin,'cmip7:cnrm:vvar')
          call getmem(qvar,1,qa%ni,1,qa%nj,1,nkin,'cmip7:cnrm:qvar')
          call getmem(zvar,1,ta%ni,1,ta%nj,1,nkin,'cmip7:cnrm:zvar')
          call getmem(tah,1,jx,1,iy,1,nkin,'cmip7:cnrm:tah')
          call getmem(qah,1,jx,1,iy,1,nkin,'cmip7:cnrm:qah')
          call getmem(uah,1,jx,1,iy,1,nkin,'cmip7:cnrm:uah')
          call getmem(vah,1,jx,1,iy,1,nkin,'cmip7:cnrm:vah')
          call getmem(zgh,1,jx,1,iy,1,nkin,'cmip7:cnrm:zgh')
        case ( 'UKESM1-3-LL' )
          if ( ical /= y360 ) then
            write(stderr,*) 'CanESM5-1 requires 360_day calendar.'
            call die(__FILE__,'Calendar mismatch',1)
          end if
          allocate(ps,ua,va,ta,qa,zg,orog)
          ps%vname = 'ps'
          ua%vname = 'ua'
          va%vname = 'va'
          ta%vname = 'ta'
          qa%vname = 'hus'
          zg%vname = 'zg'
          orog%vname = 'orog'
          call read_fx_ukesm(orog)
          if ( idynamic == 3 ) then
            allocate(orog%hint(3))
            call h_interpolator_create(orog%hint(1),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, xlat, xlon)
            call h_interpolator_create(orog%hint(2),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, ulat, ulon)
            call h_interpolator_create(orog%hint(3),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, vlat, vlon)
          else
            allocate(orog%hint(2))
            call h_interpolator_create(orog%hint(1),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, xlat, xlon)
            call h_interpolator_create(orog%hint(2),orog%hcoord%lat1d, &
              orog%hcoord%lon1d, dlat, dlon)
          end if
          ps%hint => orog%hint
          ta%hint => orog%hint
          ua%hint => orog%hint
          va%hint => orog%hint
          qa%hint => orog%hint
          zg%hint => orog%hint
          ps%hcoord => orog%hcoord
          ta%hcoord => orog%hcoord
          ua%hcoord => orog%hcoord
          va%hcoord => orog%hcoord
          qa%hcoord => orog%hcoord
          zg%hcoord => orog%hcoord
          call read_2d_ukesm(idate,ps,only_coord)
          call read_3d_ukesm(idate,ta,only_coord)
          ua%vcoord => ta%vcoord
          va%vcoord => ta%vcoord
          qa%vcoord => ta%vcoord
          call read_3d_ukesm(idate,ua,only_coord)
          call read_3d_ukesm(idate,va,only_coord)
          call read_3d_ukesm(idate,qa,only_coord)
          nkin = nipl
          call getmem(sigmar,1,nkin,'cmip7:ukesm:sigmar')
          do k = 1, nkin
            sigmar(k) = (fplev(k)-fplev(nkin))/(fplev(1)-fplev(nkin))
          end do
          pss = (fplev(1)-fplev(nkin))/10.0_rkx
          pst = fplev(nkin)/10.0_rkx
          call getmem(pa_in,1,ta%ni,1,ta%nj,1,ta%nk,'cmip7:ukesm:pa_in')
          call getmem(zp_in,1,ta%ni,1,ta%nj,1,ta%nk,'cmip7:ukesm:zp_in')
          call getmem(tv_in,1,ta%ni,1,ta%nj,1,ta%nk,'cmip7:ukesm:tv_in')
          ! Height of the hybrid height levels, z = a + b * orog
          do k = 1, ta%nk
            zp_in(:,:,k) = ta%vcoord%ak(k) + ta%vcoord%bk(k) * orog%var(:,:)
          end do
          call getmem(tvar,1,ta%ni,1,ta%nj,1,nkin,'cmip7:ukesm:tvar')
          call getmem(uvar,1,ua%ni,1,ua%nj,1,nkin,'cmip7:ukesm:uvar')
          call getmem(vvar,1,va%ni,1,va%nj,1,nkin,'cmip7:ukesm:vvar')
          call getmem(qvar,1,qa%ni,1,qa%nj,1,nkin,'cmip7:ukesm:qvar')
          call getmem(zvar,1,ta%ni,1,ta%nj,1,nkin,'cmip7:ukesm:zvar')
          call getmem(tah,1,jx,1,iy,1,nkin,'cmip7:ukesm:tah')
          call getmem(qah,1,jx,1,iy,1,nkin,'cmip7:ukesm:qah')
          call getmem(uah,1,jx,1,iy,1,nkin,'cmip7:ukesm:uah')
          call getmem(vah,1,jx,1,iy,1,nkin,'cmip7:ukesm:vah')
          call getmem(zgh,1,jx,1,iy,1,nkin,'cmip7:ukesm:zgh')
        case default
          call die(__FILE__,'Unsupported cmi76 model. Stop at line ',__LINE__)
      end select

      if ( idynamic == 3 ) then
        call getmem(du,1,jx,1,iy,1,nkin,'cmip7:du')
        call getmem(dv,1,jx,1,iy,1,nkin,'cmip7:dv')
        call getmem(hu,1,jx,1,iy,1,nkin,'cmip7:hu')
        call getmem(hv,1,jx,1,iy,1,nkin,'cmip7:hv')
      end if

      call write_cmip7_ghg( )

      write (stdout,*) 'Read in Static fields OK'
    end subroutine init_cmip7

    subroutine get_cmip7(idate)
      implicit none
      type(rcm_time_and_date), intent(in) :: idate
      integer(ik4) :: i, j, k

      if ( dattyp == 'CMIP7' ) then
        select case (cmip7_model)
          case ( 'EC-Earth3-ESM-1-1' )
!$OMP SECTIONS
!$OMP SECTION
            call read_2d_ecea(idate,ps)
!$OMP SECTION
            call read_3d_ecea(idate,ua)
!$OMP SECTION
            call read_3d_ecea(idate,va)
!$OMP SECTION
            call read_3d_ecea(idate,ta)
!$OMP SECTION
            call read_3d_ecea(idate,qa)
!$OMP END SECTIONS
            call sph2mxr(qa%var,qa%ni,qa%nj,qa%nk)
            do k = 1, ta%nk
              do j = 1, ta%nj
                do i = 1, ta%ni
                  pa_in(i,j,k) = ta%vcoord%ak(k) + ta%vcoord%bk(k) * ps%var(i,j)
                end do
              end do
            end do
            pa_in = pa_in * 0.01_rkx
!$OMP SECTIONS
!$OMP SECTION
            call intlin(uvar,ua%var,pa_in,ua%ni,ua%nj,ua%nk,fplev,nkin)
!$OMP SECTION
            call intlin(vvar,va%var,pa_in,va%ni,va%nj,va%nk,fplev,nkin)
!$OMP SECTION
            call intlog(tvar,ta%var,pa_in,ta%ni,ta%nj,ta%nk,fplev,nkin)
!$OMP SECTION
            call intlin(qvar,qa%var,pa_in,qa%ni,qa%nj,qa%nk,fplev,nkin)
!$OMP END SECTIONS
            ps%var = ps%var * 0.01_rkx
            call htsig(zp_in,ta%var,pa_in,qa%var,ps%var,orog%var)
            call height(zvar,zp_in,ta%var,ps%var,pa_in,orog%var, &
                        ta%ni,ta%nj,ta%nk,fplev,nkin)
          case ( 'CanESM5-1' )
!$OMP SECTIONS
!$OMP SECTION
            call read_2d_cccma(idate,ps)
!$OMP SECTION
            call read_3d_cccma(idate,ua)
!$OMP SECTION
            call read_3d_cccma(idate,va)
!$OMP SECTION
            call read_3d_cccma(idate,ta)
!$OMP SECTION
            call read_3d_cccma(idate,qa)
!$OMP END SECTIONS
            call sph2mxr(qa%var,qa%ni,qa%nj,qa%nk)
            do k = 1, ta%nk
              do j = 1, ta%nj
                do i = 1, ta%ni
                  pa_in(i,j,k) = ta%vcoord%ak(k) + ta%vcoord%bk(k) * ps%var(i,j)
                end do
              end do
            end do
            pa_in = pa_in * 0.01_rkx
!$OMP SECTIONS
!$OMP SECTION
            call intlin(uvar,ua%var,pa_in,ua%ni,ua%nj,ua%nk,fplev,nkin)
!$OMP SECTION
            call intlin(vvar,va%var,pa_in,va%ni,va%nj,va%nk,fplev,nkin)
!$OMP SECTION
            call intlog(tvar,ta%var,pa_in,ta%ni,ta%nj,ta%nk,fplev,nkin)
!$OMP SECTION
            call intlin(qvar,qa%var,pa_in,qa%ni,qa%nj,qa%nk,fplev,nkin)
!$OMP END SECTIONS
            ps%var = ps%var * 0.01_rkx
            call htsig(zp_in,ta%var,pa_in,qa%var,ps%var,orog%var)
            call height(zvar,zp_in,ta%var,ps%var,pa_in,orog%var, &
                        ta%ni,ta%nj,ta%nk,fplev,nkin)
          case ( 'CNRM-ESM2-1e' )
!$OMP SECTIONS
!$OMP SECTION
            call read_2d_cnrm(idate,ps)
!$OMP SECTION
            call read_3d_cnrm(idate,ua)
!$OMP SECTION
            call read_3d_cnrm(idate,va)
!$OMP SECTION
            call read_3d_cnrm(idate,ta)
!$OMP SECTION
            call read_3d_cnrm(idate,qa)
!$OMP END SECTIONS
            ! The spectral model specific humidity has small negative
            ! values close to the surface.
            qa%var = max(qa%var,0.0_rkx)
            call sph2mxr(qa%var,qa%ni,qa%nj,qa%nk)
            do k = 1, ta%nk
              do j = 1, ta%nj
                do i = 1, ta%ni
                  pa_in(i,j,k) = ta%vcoord%ak(k) + ta%vcoord%bk(k) * ps%var(i,j)
                end do
              end do
            end do
            pa_in = pa_in * 0.01_rkx
!$OMP SECTIONS
!$OMP SECTION
            call intlin(uvar,ua%var,pa_in,ua%ni,ua%nj,ua%nk,fplev,nkin)
!$OMP SECTION
            call intlin(vvar,va%var,pa_in,va%ni,va%nj,va%nk,fplev,nkin)
!$OMP SECTION
            call intlog(tvar,ta%var,pa_in,ta%ni,ta%nj,ta%nk,fplev,nkin)
!$OMP SECTION
            call intlin(qvar,qa%var,pa_in,qa%ni,qa%nj,qa%nk,fplev,nkin)
!$OMP END SECTIONS
            ps%var = ps%var * 0.01_rkx
            call htsig(zp_in,ta%var,pa_in,qa%var,ps%var,orog%var)
            call height(zvar,zp_in,ta%var,ps%var,pa_in,orog%var, &
                        ta%ni,ta%nj,ta%nk,fplev,nkin)
          case ( 'UKESM1-3-LL' )
!$OMP SECTIONS
!$OMP SECTION
            call read_2d_ukesm(idate,ps)
!$OMP SECTION
            call read_3d_ukesm(idate,ua)
!$OMP SECTION
            call read_3d_ukesm(idate,va)
!$OMP SECTION
            call read_3d_ukesm(idate,ta)
!$OMP SECTION
            call read_3d_ukesm(idate,qa)
!$OMP END SECTIONS
            ! Pressure on the height levels from the hydrostatic relation
            ! with the virtual temperature, upward from the surface.
            do k = 1, ta%nk
              do j = 1, ta%nj
                do i = 1, ta%ni
                  tv_in(i,j,k) = ta%var(i,j,k) * (1.0_rkx + ep1*qa%var(i,j,k))
                end do
              end do
            end do
            call psig(tv_in,zp_in,pa_in,ps%var,orog%var,ta%ni,ta%nj,ta%nk)
            call sph2mxr(qa%var,qa%ni,qa%nj,qa%nk)
            pa_in = pa_in * 0.01_rkx
!$OMP SECTIONS
!$OMP SECTION
            call intlin(uvar,ua%var,pa_in,ua%ni,ua%nj,ua%nk,fplev,nkin)
!$OMP SECTION
            call intlin(vvar,va%var,pa_in,va%ni,va%nj,va%nk,fplev,nkin)
!$OMP SECTION
            call intlog(tvar,ta%var,pa_in,ta%ni,ta%nj,ta%nk,fplev,nkin)
!$OMP SECTION
            call intlin(qvar,qa%var,pa_in,qa%ni,qa%nj,qa%nk,fplev,nkin)
!$OMP END SECTIONS
            ps%var = ps%var * 0.01_rkx
            call height(zvar,zp_in,ta%var,ps%var,pa_in,orog%var, &
                        ta%ni,ta%nj,ta%nk,fplev,nkin)
          case default
            call die(__FILE__,'Unsupported cmip7 model. Stop at line ',__LINE__)
        end select
      end if

      write (stdout,*) 'Read in fields at Date: ', tochar(idate)

!$OMP SECTIONS
!$OMP SECTION
      call h_interpolate_cont(ta%hint(1),tvar,tah)
!$OMP SECTION
      call h_interpolate_cont(qa%hint(1),qvar,qah)
!$OMP SECTION
      call h_interpolate_cont(ta%hint(1),zvar,zgh)
!$OMP END SECTIONS
      if ( idynamic == 3 ) then
!$OMP SECTIONS
!$OMP SECTION
        call h_interpolate_cont(ua%hint(2),uvar,uah)
!$OMP SECTION
        call h_interpolate_cont(ua%hint(2),vvar,dv)
!$OMP SECTION
        call h_interpolate_cont(ua%hint(3),uvar,du)
!$OMP SECTION
        call h_interpolate_cont(ua%hint(3),vvar,vah)
        call pju%wind_rotate(uah,dv)
        call pjv%wind_rotate(du,vah)
!$OMP END SECTIONS
      else
!$OMP SECTIONS
!$OMP SECTION
        call h_interpolate_cont(ua%hint(2),uvar,uah)
!$OMP SECTION
        call h_interpolate_cont(ua%hint(2),vvar,vah)
        call pjd%wind_rotate(uah,vah)
!$OMP END SECTIONS
      end if

      if ( idynamic == 3 ) then
        call ucrs2dot(hu,zgh,jx,iy,nkin,i_band)
        call vcrs2dot(hv,zgh,jx,iy,nkin,i_crm)
        call intzps(ps4,topogm,tah,zgh,pss,sigmar,pst, &
                    xlat,yeardayfrac(idate),dayspy,jx,iy,nkin)
        call intz3(ts4,tah,zgh,topogm,0.6_rkx,0.5_rkx,0.85_rkx,jx,iy,nkin)
      else
        call intgtb(pa,za,tlayer,topogm,tah,zgh,pss,sigmar,pst,jx,iy,nkin)
        call intpsn(ps4,topogm,pa,za,tlayer,ptop,jx,iy)
        call crs2dot(pd4,ps4,jx,iy,i_band,i_crm)
        call intv3(ts4,tah,ps4,pss,sigmar,ptop,pst,jx,iy,nkin)
      end if

      call readsst(ts4,idate)

      if ( idynamic == 3 ) then
!$OMP SECTIONS
!$OMP SECTION
        call intz1(u4,uah,zetau,hu,topou,jx,iy,kz,nkin,0.6_rkx,0.2_rkx,0.2_rkx)
!$OMP SECTION
        call intz1(v4,vah,zetav,hv,topov,jx,iy,kz,nkin,0.6_rkx,0.2_rkx,0.2_rkx)
!$OMP SECTION
        call intz1(t4,tah,z0,zgh,topogm,jx,iy,kz,nkin,0.6_rkx,0.5_rkx,0.85_rkx)
!$OMP SECTION
        call intz1(q4,qah,z0,zgh,topogm,jx,iy,kz,nkin,0.7_rkx,0.4_rkx,0.7_rkx)
!$OMP END SECTIONS
      else
!$OMP SECTIONS
!$OMP SECTION
        call intv1(u4,uah,pd4,sigmah,pss,sigmar,ptop,pst,jx,iy,kz,nkin,1)
!$OMP SECTION
        call intv1(v4,vah,pd4,sigmah,pss,sigmar,ptop,pst,jx,iy,kz,nkin,1)
!$OMP SECTION
        call intv2(t4,tah,ps4,sigmah,pss,sigmar,ptop,pst,jx,iy,kz,nkin)
!$OMP SECTION
        call intv1(q4,qah,ps4,sigmah,pss,sigmar,ptop,pst,jx,iy,kz,nkin,1)
!$OMP END SECTIONS
      end if
    end subroutine get_cmip7

    !
    ! Greenhouse gases of the GCM for the months of the run, one file for
    ! each month with the name of the ICBC files, domname_GHG.yyyymm0100.nc,
    ! read by the model (mod_ipcc_scenario) in place of the scenario values,
    ! with the dimensions of the GCM data:
    !   EC-Earth3-ESM-1-1  CO2 global mean near surface  (time)
    !   CanESM5-1          CO2 on 19 pressure levels     (jx,iy,plev,time)
    !   CNRM-ESM2-1e       CO2, CH4, N2O on the model levels, written on
    !                      40 pressure levels            (jx,iy,plev,time)
    !   UKESM1-3-LL        CO2, CH4 on the model levels, written on 40
    !                      pressure levels               (jx,iy,plev,time)
    ! The horizontal fields are interpolated on the model cross points.
    ! A gas without the data of all the months is not written, and the
    ! model takes it from the scenario. If no gas is written, the files of
    ! these months from a previous icbc are removed.
    !
    subroutine write_cmip7_ghg( )
      implicit none
      integer(ik4), parameter :: mxgas = 3
      character(len=1024) :: filename
      character(len=3), dimension(mxgas) :: gname
      character(len=48), dimension(mxgas) :: glong
      logical, dimension(mxgas) :: lgas
      integer(ik4), dimension(mxgas) :: ivgas
      real(rkx), dimension(mxgas) :: vmin, vmax
      type(cmip7_3d_var), dimension(mxgas) :: gv
      integer(ik4) :: ngas, ig, ig1, nmon, n, y, m, y1, m1, y2, m2, d, h, nk
      integer(ik4) :: istatus, ncid, idtim, idlev, idjx, idiy, ivdat, ivlev
      integer(ik4) :: ivlat, ivlon
      logical :: lgrid, lexist
      real(rkx), dimension(1) :: val
      real(rkx), pointer, contiguous, dimension(:,:,:) :: gh => null( )
      real(rkx), allocatable, dimension(:) :: plev
      type(h_interpolator) :: hint

      gname(1) = 'co2'
      glong(1) = 'Mole fraction of carbon dioxide in air'
      ngas = 1
      lgrid = .true.
      select case (cmip7_model)
        case ( 'EC-Earth3-ESM-1-1' )
          lgrid = .false.
        case ( 'CanESM5-1' )
          continue
        case ( 'CNRM-ESM2-1e' )
          ngas = 3
          gname(2) = 'ch4'
          glong(2) = 'Mole fraction of methane in air'
          gname(3) = 'n2o'
          glong(3) = 'Mole fraction of nitrous oxide in air'
        case ( 'UKESM1-3-LL' )
          ngas = 2
          gname(2) = 'ch4'
          glong(2) = 'Mole fraction of methane in air'
        case default
          write (stdout,*) 'No GCM greenhouse gases for ', trim(cmip7_model)
          return
      end select
      call split_idate(globidate1,y1,m1,d,h)
      call split_idate(globidate2,y2,m2,d,h)
      nmon = (y2-y1)*12 + m2 - m1 + 1
      do ig = 1, ngas
        lgas(ig) = .true.
        y = y1
        m = m1
        do n = 1, nmon
          filename = gas_file(ig,y)
          lexist = .false.
          if ( len_trim(filename) > 0 ) then
            inquire(file=filename,exist=lexist)
          end if
          if ( .not. lexist ) then
            write (stdout,*) 'No GCM ', gname(ig), ' for ', y, m, ': ', &
              trim(filename)
            write (stdout,*) 'The model will take it from the scenario.'
            lgas(ig) = .false.
            exit
          end if
          call next_month(y,m)
        end do
      end do
      if ( .not. any(lgas(1:ngas)) ) then
        y = y1
        m = m1
        do n = 1, nmon
          call remove_ghg(ghg_file(y,m))
          call next_month(y,m)
        end do
        return
      end if
      ig1 = findloc(lgas(1:ngas),.true.,1)

      nk = 1
      if ( lgrid ) then
        do ig = 1, ngas
          gv(ig)%vname = gname(ig)
        end do
        call read_gas(ig1,y1,m1)
        if ( cmip7_model == 'CanESM5-1' ) then
          plev = gv(ig1)%vcoord%plev
        else
          plev = cmip7_ghg_plev
        end if
        nk = size(plev)
        call h_interpolator_create(hint,gv(ig1)%hcoord%lat1d, &
                                   gv(ig1)%hcoord%lon1d,xlat,xlon)
        call getmem(gh,1,jx,1,iy,1,nk,'cmip7:gh')
      end if

      vmin = huge(1.0_rkx)
      vmax = -huge(1.0_rkx)
      y = y1
      m = m1
      do n = 1, nmon
        filename = ghg_file(y,m)
        call create_ghg(filename)
        istatus = nf90_put_var(ncid,ivdat,[y*100+m],[1],[1])
        call cmip7_error(istatus,__FILE__,__LINE__,'Error write date')
        do ig = 1, ngas
          if ( .not. lgas(ig) ) cycle
          if ( lgrid ) then
            call read_gas(ig,y,m)
            call h_interpolate_cont(hint,gv(ig)%var,gh)
            istatus = nf90_put_var(ncid,ivgas(ig),gh, &
                                   [1,1,1,1],[jx,iy,nk,1])
            vmin(ig) = min(vmin(ig),minval(gh))
            vmax(ig) = max(vmax(ig),maxval(gh))
          else
            call read_co2_ecea(y,m,val)
            istatus = nf90_put_var(ncid,ivgas(ig),val,[1],[1])
            vmin(ig) = min(vmin(ig),val(1))
            vmax(ig) = max(vmax(ig),val(1))
          end if
          call cmip7_error(istatus,__FILE__,__LINE__,'Error write gas')
        end do
        istatus = nf90_close(ncid)
        call cmip7_error(istatus,__FILE__,__LINE__, &
          'Error close '//trim(filename))
        call next_month(y,m)
      end do
      if ( lgrid ) then
        do ig = 1, ngas
          if ( gv(ig)%ncid /= -1 ) then
            istatus = nf90_close(gv(ig)%ncid)
            call cmip7_error(istatus,__FILE__,__LINE__,'Error close gas')
          end if
        end do
        call h_interpolator_destroy(hint)
      end if
      do ig = 1, ngas
        if ( .not. lgas(ig) ) cycle
        write (stdout,'(a,a,a,i0.4,i0.2,a,i0.4,i0.2,a,g12.6,a,g12.6)') &
          ' GCM ', gname(ig), ' written for ', y1, m1, '-', y2, m2, &
          ' range ', vmin(ig), ' - ', vmax(ig)
      end do

      contains

        subroutine next_month(yy,mm)
          implicit none
          integer(ik4), intent(inout) :: yy, mm
          mm = mm + 1
          if ( mm > 12 ) then
            mm = 1
            yy = yy + 1
          end if
        end subroutine next_month

        character(len=1024) function ghg_file(yy,mm) result(fname)
          implicit none
          integer(ik4), intent(in) :: yy, mm
          write (fname,'(a,i0.4,i0.2,a)') trim(dirglob)//pthsep// &
            trim(domname)//'_GHG.', yy, mm, '0100.nc'
        end function ghg_file

        !
        ! Remove a file written by a previous icbc. The ones without the
        ! source_model attribute are not written here and are kept.
        !
        subroutine remove_ghg(fname)
          implicit none
          character(len=*), intent(in) :: fname
          character(len=256) :: source
          integer(ik4) :: iunit, ierr, nc
          logical :: lfile
          inquire(file=fname,exist=lfile)
          if ( .not. lfile ) return
          ierr = nf90_open(fname,nf90_nowrite,nc)
          if ( ierr == nf90_noerr ) then
            source = ''
            ierr = nf90_get_att(nc,nf90_global,'source_model',source)
            istatus = nf90_close(nc)
          end if
          if ( ierr /= nf90_noerr ) then
            write (stdout,*) 'Not written by icbc, the model will use ', &
              trim(fname)
            return
          end if
          open(newunit=iunit,file=fname,status='old',iostat=ierr)
          if ( ierr == 0 ) close(iunit,status='delete',iostat=ierr)
          if ( ierr /= 0 ) then
            call die('cmip7','Cannot remove the old file '//trim(fname),1)
          end if
          write (stdout,*) 'Removed the old file ', trim(fname)
        end subroutine remove_ghg

        !
        ! Create the file of one month, with the coordinates
        !
        subroutine create_ghg(fname)
          implicit none
          character(len=*), intent(in) :: fname
          istatus = nf90_create(fname,ior(nf90_clobber,nf90_netcdf4),ncid)
          call cmip7_error(istatus,__FILE__,__LINE__, &
            'Error create '//trim(fname))
          istatus = nf90_def_dim(ncid,'time',1,idtim)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error define time dim')
          istatus = nf90_def_var(ncid,'date',nf90_int,idtim,ivdat)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error define date var')
          istatus = nf90_put_att(ncid,ivdat,'long_name','Year and month')
          call cmip7_error(istatus,__FILE__,__LINE__,'Error date attribute')
          istatus = nf90_put_att(ncid,ivdat,'units','yyyymm')
          call cmip7_error(istatus,__FILE__,__LINE__,'Error date attribute')
          ! Coordinates of the model cross points, for the gridded gases and
          ! to place the file on a map
          istatus = nf90_def_dim(ncid,'jx',jx,idjx)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error define jx dim')
          istatus = nf90_def_dim(ncid,'iy',iy,idiy)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error define iy dim')
          istatus = nf90_def_var(ncid,'xlat',nf90_float,[idjx,idiy],ivlat)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error define xlat var')
          istatus = nf90_put_att(ncid,ivlat,'long_name','Latitude')
          call cmip7_error(istatus,__FILE__,__LINE__,'Error xlat attribute')
          istatus = nf90_put_att(ncid,ivlat,'standard_name','latitude')
          call cmip7_error(istatus,__FILE__,__LINE__,'Error xlat attribute')
          istatus = nf90_put_att(ncid,ivlat,'units','degrees_north')
          call cmip7_error(istatus,__FILE__,__LINE__,'Error xlat attribute')
          istatus = nf90_def_var(ncid,'xlon',nf90_float,[idjx,idiy],ivlon)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error define xlon var')
          istatus = nf90_put_att(ncid,ivlon,'long_name','Longitude')
          call cmip7_error(istatus,__FILE__,__LINE__,'Error xlon attribute')
          istatus = nf90_put_att(ncid,ivlon,'standard_name','longitude')
          call cmip7_error(istatus,__FILE__,__LINE__,'Error xlon attribute')
          istatus = nf90_put_att(ncid,ivlon,'units','degrees_east')
          call cmip7_error(istatus,__FILE__,__LINE__,'Error xlon attribute')
          if ( lgrid ) then
            istatus = nf90_def_dim(ncid,'plev',nk,idlev)
            call cmip7_error(istatus,__FILE__,__LINE__,'Error define plev dim')
            istatus = nf90_def_var(ncid,'plev',nf90_double,idlev,ivlev)
            call cmip7_error(istatus,__FILE__,__LINE__,'Error define plev var')
            istatus = nf90_put_att(ncid,ivlev,'units','Pa')
            call cmip7_error(istatus,__FILE__,__LINE__,'Error plev attribute')
          end if
          do ig = 1, ngas
            if ( .not. lgas(ig) ) cycle
            if ( lgrid ) then
              istatus = nf90_def_var(ncid,gname(ig),nf90_float, &
                                     [idjx,idiy,idlev,idtim],ivgas(ig))
              call cmip7_error(istatus,__FILE__,__LINE__,'Error define gas')
              istatus = nf90_def_var_deflate(ncid,ivgas(ig),1,1,1)
              call cmip7_error(istatus,__FILE__,__LINE__,'Error gas deflate')
              istatus = nf90_put_att(ncid,ivgas(ig),'coordinates','xlat xlon')
              call cmip7_error(istatus,__FILE__,__LINE__,'Error gas attribute')
            else
              istatus = nf90_def_var(ncid,gname(ig),nf90_double,idtim,ivgas(ig))
              call cmip7_error(istatus,__FILE__,__LINE__,'Error define gas')
            end if
            istatus = nf90_put_att(ncid,ivgas(ig),'long_name',trim(glong(ig)))
            call cmip7_error(istatus,__FILE__,__LINE__,'Error gas attribute')
            if ( gname(ig) == 'co2' ) then
              istatus = nf90_put_att(ncid,ivgas(ig),'units','ppm')
            else
              istatus = nf90_put_att(ncid,ivgas(ig),'units','ppb')
            end if
            call cmip7_error(istatus,__FILE__,__LINE__,'Error gas attribute')
          end do
          istatus = nf90_put_att(ncid,nf90_global,'source_model',cmip7_model)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error global attribute')
          istatus = nf90_enddef(ncid)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error enddef')
          istatus = nf90_put_var(ncid,ivlat,xlat)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error write xlat')
          istatus = nf90_put_var(ncid,ivlon,xlon)
          call cmip7_error(istatus,__FILE__,__LINE__,'Error write xlon')
          if ( lgrid ) then
            istatus = nf90_put_var(ncid,ivlev,plev)
            call cmip7_error(istatus,__FILE__,__LINE__,'Error write plev')
          end if
        end subroutine create_ghg

        character(len=1024) function gas_file(igas,yy) result(fname)
          implicit none
          integer(ik4), intent(in) :: igas, yy
          select case (cmip7_model)
            case ( 'EC-Earth3-ESM-1-1' )
              fname = co2_file_ecea(yy)
            case ( 'CanESM5-1' )
              fname = co2_file_cccma(yy)
            case ( 'CNRM-ESM2-1e' )
              fname = ghg_file_cnrm(gname(igas),yy)
            case default
              fname = ghg_file_ukesm(gname(igas),yy)
          end select
        end function gas_file

        subroutine read_gas(igas,yy,mm)
          implicit none
          integer(ik4), intent(in) :: igas, yy, mm
          select case (cmip7_model)
            case ( 'CanESM5-1' )
              call read_co2_cccma(yy,mm,gv(igas))
            case ( 'CNRM-ESM2-1e' )
              call read_ghg_cnrm(yy,mm,gv(igas),cmip7_ghg_plev)
            case default
              call read_ghg_ukesm(yy,mm,gv(igas),cmip7_ghg_plev)
          end select
        end subroutine read_gas

    end subroutine write_cmip7_ghg

    subroutine conclude_cmip7( )
      implicit none
      if ( idynamic == 3 ) then
        call h_interpolator_destroy(orog%hint(1))
        call h_interpolator_destroy(orog%hint(2))
        call h_interpolator_destroy(orog%hint(3))
      else
        call h_interpolator_destroy(orog%hint(1))
        call h_interpolator_destroy(orog%hint(2))
      end if
      deallocate(orog%hint)
    end subroutine conclude_cmip7

end module mod_cmip7

! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
