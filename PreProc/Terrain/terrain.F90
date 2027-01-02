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

#ifdef PNETCDF
subroutine myabort
  use mod_stdio, only : stderr
  use mpi_f08
  implicit none
  integer :: ierr
  write(stderr,*) ' Execution terminated because of runtime error'
  call mpi_abort(mpi_comm_self,1,ierr)
end subroutine myabort
#else
subroutine myabort
  implicit none
  error stop ' Execution terminated because of runtime error'
end subroutine myabort
#endif

program terrain

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                                      !
!   TERRAIN is the first component of the REGional Climate Modeling    !
!   (RegCM) system version 4.0 and used to access archived terrain     !
!   height and landuse charactistics data at regular latitude-         !
!   longititude intervals and interpolate to the mesoscale grid for    !
!   a specified map projection.                                        !
!                                                                      !
!                                     PWC group, Abdus Salam ICTP      !
!                                                   May. 27, 2006      !
!                                                                      !
!   The authors wish to acknowledge the authors of NCAR MM4/5          !
!   terrain codes, their works is our code base.                       !
!                                                                      !
!       MM4 terrain code: A. Mcnab, T. Tarbell and N. Seaman           !
!                         C. Larkin and N. Seaman  (before 1986)       !
!       MM5 terrain code: Yong-Run Guo and Sue Chen  10/21/1993        !
!                                                                      !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!  In the present version of RegCM, all the variables, which directly
!  related to map factors, are just calculated and stored in TERRAIN
!  for later use.
!
!  This program reads terrain height data from :
!
!      GTOPO or GMTED 30s DEM in NetCDF format
!      GLCC V2 BATS           in NetCDF format
!      SOIL ZOBLER            in NetCDF format
!      ETOPO BATHYM           in NetCDF format
!
!  and analyzes heights and landuse values to a given grid.
!
!---------------------------------------------------------------------
  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_dynparam, only : base_state_pressure, clat, clon, debug_level, &
    dirter, domname, ds, dsmax, dsmin, h2ohgt, h2opct, i_band, idynamic, &
    initparam, inpter, iproj, ismthlev, iy, iysg, jx, jxsg, kz, kzp1, &
    lakedpth, lclm45lake, lhypsometric, logp_lrate, lresamp, mo_a0, mo_h, &
    mo_ztop, nsg, &
    nsmthbdy, ntex, plat, plon, pthsep, ptop, roidem, smthbdy, tersrc, &
    texsrc, truelath, truelatl, xcone
  use mod_date, only : assignment(=), operator(+), operator(-), &
    operator(/=), operator(<), operator(<=), operator(==), operator(>), &
    operator(>=)
  use mod_constants, only : d_10, d_half, d_one, d_r100, d_zero, degrad, &
    egrav, lrate, rk8, rkx, rovg, stdp, stdpmb, stdt, tzero
  use mod_maps, only : ak, bk, coriol, coriol_s, dlat, dlat_bnds, &
    dlat_bnds_s, dlat_s, dlon, dlon_bnds, dlon_bnds_s, dlon_s, dmap, dmap_s, &
    dpth, dpth_s, fmz, fmz_s, frac_tex, frac_tex_s, htgrid, htgrid_s, ik4, &
    lndout, lndout_s, mask, mask_s, memory_destroy, memory_init, pr0, pr0_s, &
    prepare_grid, prepare_subgrid, ps0, ps0_s, relmem, rho0, rho0_s, rk8, &
    rkx, sigma, slope, slope_s, t0, t0_s, texout, texout_s, topostd, &
    topostd_s, topou, topou_s, topov, topov_s, ulat, ulat_bnds, ulat_bnds_s, &
    ulat_s, ulnd, ulnd_s, ulon, ulon_bnds, ulon_bnds_s, ulon_s, umap, umap_s, &
    vlat, vlat_bnds, vlat_bnds_s, vlat_s, vlnd, vlnd_s, vlon, vlon_bnds, &
    vlon_bnds_s, vlon_s, vmap, vmap_s, xlat, xlat_bnds, xlat_bnds_s, xlat_s, &
    xlon, xlon_bnds, xlon_bnds_s, xlon_s, xmap, xmap_s, z0, z0_s, zeta, &
    zeta_s, zetau, zetau_s, zetav, zetav_s, zita
  use mod_smooth, only : smtdsmt, smth121, smthtr
  use mod_maputils, only : anyprojparams, corpar, get_coord_bounds, getcoord, &
    mappar, regcm_projection
  use mod_intldtr, only : grdlnma, grdlnmn, grdltma, grdltmn, interp, mxmnll, &
    nlatin, nlonin, puddlefilter, topostats, topoquantiles, &
    hypsometric_subgrid
  use mod_rdldtr, only : read_ncglob
  use mod_write, only : domain_datafile, setup_outvars, write_domain
  use mod_header, only : header
  use mod_stdio, only : stderr, stdout
  use mod_message, only : die, viz_clear, viz_done, viz_init, viz_plot
  use mod_memutil, only : memory_destroy, memory_init, relmem
  use mod_sigma, only : init_sigma, sigma_coordinate
  use mod_nhinterp, only : base_state_temperature, nhbase, nhsetup
  use mod_stdatm, only : istdatm_tempk, stdatm_val
  use mod_zita, only : md_ak, md_bk, md_fmz_h, md_zeta_h, model_zitaf, &
    sigmazita
#ifdef PNETCDF
  use mpi_f08
#endif

  implicit none
  character(len=256) :: namelistfile, prgname
  integer(ik4) :: i, j, k, ierr, ism
  real(rkx) :: clong, dsnsg
  integer(ik4) :: ntypec, ntypec_s
  real(rkx), pointer, contiguous, dimension(:,:) :: values
  real(rkx), allocatable, dimension(:,:) :: hq_s
  real(rkx) :: psig, psig1, zsig, pstar, tsig
  real(rkx) :: ts0, ptrop
  !type(globalfile) :: gfile
  type(domain_datafile) :: df


  ! You should nor modify those, but it may help with "difficult" domains
  ! to obtain better representation of topography and landuse

  ! RESAMPLING METHODS if lresamp === true
  ! 1 : mean of values
  ! 2 : median of values
  ! 3 : most present for classes
  ! 4 : mean of central 50% after median filtering

  integer(ik4), parameter :: topo_resamp_method = 4
  integer(ik4), parameter :: class_resamp_method = 3

  ! INTERPOLATION METHODS
  ! 1 : bilinear interpolation
  ! 2 : bicubic interpolation
  ! 3 : nearest neighbour interpolation
  ! 4 : most represented class
  ! 5 : percent of most represented classes
  ! 6 : distance weigth with roidem radius in ds units

  integer(ik4), parameter :: topo_interp_method = 6
  integer(ik4), parameter :: class_interp_method = 4
  integer(ik4), parameter :: percent_interp_method = 5

  type(regcm_projection) :: pjx, pjd, pju, pjv
  type(anyprojparams) :: pjpara

#ifdef PNETCDF
  call mpi_init(ierr)
#endif

  call header(1)
  !
  ! Read input global namelist
  !
  call get_command_argument(0,value=prgname)
  call get_command_argument(1,value=namelistfile)
  call initparam(namelistfile, ierr)
  if ( ierr/=0 ) then
    write (stderr,*) 'Parameter initialization not completed'
    write (stderr,*) 'Usage : '
    write (stderr,*) '          ', trim(prgname), ' regcm.in'
    write (stderr,*) ' '
    write (stderr,*) 'Check argument and namelist syntax'
    call die('terrain')
  end if

  call memory_init

  call prepare_grid(jx,iy,kz,ntex,idynamic)
  if ( nsg>1 ) then
    call prepare_subgrid(jxsg,iysg,kz,ntex,idynamic)
  end if
  call setup_outvars

  if ( idynamic < 3 ) then
    call init_sigma(kz,dsmax,dsmin)
    sigma(:) = sigma_coordinate(:)
  else if ( idynamic == 3 ) then
    call model_zitaf(zita,mo_ztop,mo_h)
    sigma = sigmazita(zita,mo_ztop)
    ak = md_ak(zita,mo_ztop,mo_h)
    bk = md_bk(zita,mo_ztop,mo_a0)
  else
    write(stderr, *) 'UNKNOWN DYNAMICAL CORE'
  end if

  if ( idynamic == 2 ) then
    write(stdout, *) 'Using non hydrostatic parameters'
    write(stdout, '(a,f10.2)') ' base_state_pressure    = ', base_state_pressure
    write(stdout, '(a,f10.2)') ' logp_lrate             = ', logp_lrate
  end if

  if ( idynamic == 3 ) then
    write(stdout, *) 'Using non hydrostatic Moloch dynamic'
  else
    if ( iproj == 'ROTLLR' ) then
    write (stderr,*) 'Temporary fix:'
    write (stderr,*) 'Rotated Longitude/Latitude projection supported only&
                    & by MOLOCH'
    write (stderr,*) 'Either change iproj or use idynamic=3 in &
                    &coreparam (MOLOCH)'
    call die('terrain')
    end if
  end if

  clong = clon
  if ( clong>180. ) clong = clong - 360.
  if ( clong<=-180. ) clong = clong + 360.

  pjpara%pcode = iproj
  pjpara%clat = clat
  pjpara%clon = clon
  pjpara%plat = plat
  pjpara%plon = plon
  pjpara%trlat1 = truelatl
  pjpara%trlat2 = truelath
  pjpara%rotparam = .false.

  if ( nsg > 1 ) then
    write (stdout,*) ' '
    write (stdout,*) 'Doing Horizontal Subgrid with following parameters'
    write (stdout,*) 'iy     = ', iysg
    write (stdout,*) 'jx     = ', jxsg
    write (stdout,*) 'kz     = ', kz
    write (stdout,*) 'ds     = ', ds/nsg
    write (stdout,*) 'clat   = ', clat
    write (stdout,*) 'clon   = ', clong
    write (stdout,*) 'iproj  = ', iproj
    dsnsg = (ds/real(nsg,rkx))
    write(stdout,*) 'Subgrid setup done'

    pjpara%ds = dsnsg*1000.0_rk8
    pjpara%nlon = jxsg
    pjpara%nlat = iysg
    pjpara%nsub = nsg
    pjpara%staggerx = .false.
    pjpara%staggery = .false.
    call getcoord(pjpara,xlon_s,xlat_s,pjx,jxsg,iysg)
    call get_coord_bounds(pjx,xlon_bnds_s,xlat_bnds_s,jxsg,iysg)
    if ( idynamic == 3 ) then
      pjpara%staggerx = .true.
      pjpara%staggery = .false.
      call getcoord(pjpara,ulon_s,ulat_s,pju,jxsg,iysg)
      call get_coord_bounds(pju,ulon_bnds_s,ulat_bnds_s,jxsg,iysg)
      pjpara%staggerx = .false.
      pjpara%staggery = .true.
      call getcoord(pjpara,vlon_s,vlat_s,pjv,jxsg,iysg)
      call get_coord_bounds(pjv,vlon_bnds_s,vlat_bnds_s,jxsg,iysg)
      pjpara%staggerx = .true.
      pjpara%staggery = .true.
      call getcoord(pjpara,dlon_s,dlat_s,pjd,jxsg,iysg)
      call get_coord_bounds(pjd,dlon_bnds_s,dlat_bnds_s,jxsg,iysg)
    else
      pjpara%staggerx = .true.
      pjpara%staggery = .true.
      call getcoord(pjpara,dlon_s,dlat_s,pjd,jxsg,iysg)
      call get_coord_bounds(pjd,dlon_bnds_s,dlat_bnds_s,jxsg,iysg)
    end if

    if ( idynamic == 3 ) then
      call mappar(pjx,xlat_s,xlon_s,xmap_s)
      call mappar(pju,ulat_s,ulon_s,umap_s)
      call mappar(pjv,vlat_s,vlon_s,vmap_s)
      call corpar(xlat_s,coriol_s)
    else
      call mappar(pjx,xlat_s,xlon_s,xmap_s)
      call mappar(pjd,dlat_s,dlon_s,dmap_s)
      call corpar(dlat_s,coriol_s)
    end if

    xcone = real(pjx%conefac( ),rkx)
    write(stdout,*) 'Subgrid Geo mapping done'

    !
    ! reduce the search area for the domain
    !
    call mxmnll(jxsg,iysg,xlon_s,xlat_s,i_band)
    write(stdout,*) 'Determined Subgrid coordinate range'

    if ( lresamp ) then
      ntypec_s = int(dsnsg/6.0_rkx)
      if ( ntypec_s > 0 ) then
        do while ( mod(3600,ntypec_s*60) /= 0 .and. ntypec_s > 1 )
          ntypec_s = ntypec_s - 1
        end do
      end if
    else
      ntypec_s = 0
    end if
    if ( ntypec_s > 0 ) then
      write(stdout,*) 'Using resampling at ', ntypec_s, ' minutes.'
    else
      write(stdout,*) 'No resampling used.'
    end if
    call read_ncglob(trim(inpter)//pthsep//'SURFACE'//              &
                     pthsep//trim(tersrc)//'_DEM_30s.nc','z',       &
                     ntypec_s,topo_resamp_method,i_band,            &
                     xlat_s,xlon_s,grdlnma,grdlnmn,grdltma,grdltmn, &
                     nlatin,nlonin,values)
    write(stdout,*)'Static DEM data successfully read in'
    call interp(dsnsg,jxsg,iysg,xlat_s,xlon_s,htgrid_s, &
                values,topo_interp_method,rdem=roidem)
    if ( idynamic == 3 ) then
      call interp(dsnsg,jxsg,iysg,ulat_s,ulon_s,topou_s, &
                  values,topo_interp_method,rdem=roidem)
      call interp(dsnsg,jxsg,iysg,vlat_s,vlon_s,topov_s, &
                  values,topo_interp_method,rdem=roidem)
    end if
    ! Slope and elevation spread for the land model, from the full
    ! resolution DEM
    if ( ntypec_s > 0 ) then
      call relmem(values)
      call read_ncglob(trim(inpter)//pthsep//'SURFACE'//              &
                       pthsep//trim(tersrc)//'_DEM_30s.nc','z',       &
                       0,topo_resamp_method,i_band,                   &
                       xlat_s,xlon_s,grdlnma,grdlnmn,grdltma,grdltmn, &
                       nlatin,nlonin,values)
    end if
    call topostats(dsnsg,jxsg,iysg,xlat_s,xlon_s,values,slope_s,topostd_s)
    if ( lhypsometric ) then
      ! Elevation quantiles of the DEM in each cell for the land points
      allocate(hq_s(jxsg,iysg))
      call topoquantiles(ds,nsg,jxsg,iysg,xlat_s,xlon_s,values,hq_s)
    end if
    call relmem(values)
    write(stdout,*)'Interpolated DEM on SUBGRID'

    call read_ncglob(trim(inpter)//pthsep//'SURFACE'//              &
                     pthsep//'GLCC_BATS_30s.nc','landcover',        &
                     ntypec_s,class_resamp_method,i_band,           &
                     xlat_s,xlon_s,grdlnma,grdlnmn,grdltma,grdltmn, &
                     nlatin,nlonin,values)
    write(stdout,*)'Static landcover BATS data successfully read in'
    call interp(dsnsg,jxsg,iysg,xlat_s,xlon_s,lndout_s,values, &
                class_interp_method,ibnty=1,h2opct=h2opct,rdem=roidem)
    call puddlefilter(jxsg,iysg,lndout_s)
    if ( idynamic == 3 ) then
      call interp(dsnsg,jxsg,iysg,ulat_s,ulon_s,ulnd_s,values, &
                  class_interp_method,ibnty=1,h2opct=h2opct,rdem=roidem)
      call puddlefilter(jxsg,iysg,ulnd_s)
      call interp(dsnsg,jxsg,iysg,vlat_s,vlon_s,vlnd_s,values, &
                  class_interp_method,ibnty=1,h2opct=h2opct,rdem=roidem)
      call puddlefilter(jxsg,iysg,vlnd_s)
    end if
    call relmem(values)
    write(stdout,*)'Interpolated landcover on SUBGRID'

    call read_ncglob(trim(inpter)//pthsep//'SURFACE'//                &
                     pthsep//trim(texsrc)//'_SOIL_30s.nc','soiltype', &
                     ntypec_s,class_resamp_method,i_band,             &
                     xlat_s,xlon_s,grdlnma,grdlnmn,grdltma,grdltmn,   &
                     nlatin,nlonin,values)
    write(stdout,*)'Static texture data successfully read in'
    call interp(dsnsg,jxsg,iysg,xlat_s,xlon_s,texout_s,values, &
                class_interp_method,ibnty=2,h2opct=h2opct,rdem=roidem)
!$OMP PARALLEL DO
    do i = 1, ntex
      call interp(dsnsg,jxsg,iysg,xlat_s,xlon_s,frac_tex_s(:,:,i),values, &
                  percent_interp_method,ival=i,rdem=roidem)
    end do
!$OMP END PARALLEL DO
    call relmem(values)
    write(stdout,*)'Interpolated texture on SUBGRID'

    if ( lakedpth ) then
      call read_ncglob(trim(inpter)//pthsep//'SURFACE'//              &
                       pthsep//'ETOPO_BTM_30s.nc','z',                &
                       ntypec_s,topo_resamp_method,i_band,            &
                       xlat_s,xlon_s,grdlnma,grdlnmn,grdltma,grdltmn, &
                       nlatin,nlonin,values)
      write(stdout,*)'Static bathymetry data successfully read in'
      call interp(dsnsg,jxsg,iysg,xlat_s,xlon_s,dpth_s,values, &
                  topo_interp_method,rdem=roidem)
      call relmem(values)
      write(stdout,*)'Interpolated bathymetry on SUBGRID'
    end if

  end if
  !
  ! set up the parameters and constants
  !
  write (stdout,*) ' '
  write (stdout,*) 'Doing Horizontal Grid with following parameters'
  write (stdout,*) 'iy     = ', iy
  write (stdout,*) 'jx     = ', jx
  write (stdout,*) 'kz     = ', kz
  write (stdout,*) 'ds     = ', ds
  write (stdout,*) 'clat   = ', clat
  write (stdout,*) 'clon   = ', clong
  write (stdout,*) 'iproj  = ', iproj
  write(stdout,*) 'Grid setup done'
  !
  ! calling the map projection subroutine
  !
  pjpara%ds = ds*1000.0_rk8
  pjpara%nlon = jx
  pjpara%nlat = iy
  pjpara%nsub = 1
  pjpara%staggerx = .false.
  pjpara%staggery = .false.
  call getcoord(pjpara,xlon,xlat,pjx,jx,iy)
  call get_coord_bounds(pjx,xlon_bnds,xlat_bnds,jx,iy)
  if ( idynamic == 3 ) then
    pjpara%staggerx = .true.
    pjpara%staggery = .false.
    call getcoord(pjpara,ulon,ulat,pju,jx,iy)
    call get_coord_bounds(pju,ulon_bnds,ulat_bnds,jx,iy)
    pjpara%staggerx = .false.
    pjpara%staggery = .true.
    call getcoord(pjpara,vlon,vlat,pjv,jx,iy)
    call get_coord_bounds(pjv,vlon_bnds,vlat_bnds,jx,iy)
    pjpara%staggerx = .true.
    pjpara%staggery = .true.
    call getcoord(pjpara,dlon,dlat,pjd,jx,iy)
    call get_coord_bounds(pjd,dlon_bnds,dlat_bnds,jx,iy)
  else
    pjpara%staggerx = .true.
    pjpara%staggery = .true.
    call getcoord(pjpara,dlon,dlat,pjd,jx,iy)
    call get_coord_bounds(pjd,dlon_bnds,dlat_bnds,jx,iy)
  end if

  if ( idynamic == 3 ) then
    call mappar(pjx,xlat,xlon,xmap)
    call mappar(pju,ulat,ulon,umap)
    call mappar(pjv,vlat,vlon,vmap)
    call corpar(xlat,coriol)
  else
    call mappar(pjx,xlat,xlon,xmap)
    call mappar(pjd,dlat,dlon,dmap)
    call corpar(dlat,coriol)
  end if

  xcone = real(pjx%conefac( ),rkx)
  write(stdout,*) 'Geo mapping done'

  !
  ! reduce the search area for the domain
  !
  call mxmnll(jx,iy,xlon,xlat,i_band)
  write(stdout,*)'Determined Grid coordinate range'

  if ( lresamp ) then
    ntypec = int(ds/6.0_rkx)
    if ( ntypec > 0 ) then
      do while ( mod(3600,ntypec*60) /= 0 .and. ntypec > 1 )
        ntypec = ntypec - 1
      end do
    end if
  else
    ntypec = 0
  end if
  if ( ntypec > 0 ) then
    write(stdout,*) 'Using resampling at ', ntypec, ' minutes.'
  else
    write(stdout,*) 'No resampling used.'
  end if

  !call gfopen(gfile,trim(inpter)//pthsep//'SURFACE'//        &
  !            pthsep//trim(tersrc)//'_DEM_30s.nc',xlat,xlon, &
  !            ds,roidem,i_band)
  !call gfread(gfile,'z',htgrid,d_zero)
  !call gfclose(gfile)
  call read_ncglob(trim(inpter)//pthsep//'SURFACE'//          &
                   pthsep//trim(tersrc)//'_DEM_30s.nc','z',   &
                   ntypec,topo_resamp_method,i_band,          &
                   xlat,xlon,grdlnma,grdlnmn,grdltma,grdltmn, &
                   nlatin,nlonin,values)
  write(stdout,*)'Static DEM data successfully read in'
  call interp(ds,jx,iy,xlat,xlon,htgrid,values, &
              topo_interp_method,rdem=roidem)
  if ( idynamic == 3 ) then
    call interp(ds,jx,iy,ulat,ulon,topou,values, &
                topo_interp_method,rdem=roidem)
    call interp(ds,jx,iy,vlat,vlon,topov,values, &
                topo_interp_method,rdem=roidem)
  end if
  ! Slope and elevation spread for the land model, from the full
  ! resolution DEM
  if ( ntypec > 0 ) then
    call relmem(values)
    call read_ncglob(trim(inpter)//pthsep//'SURFACE'//          &
                     pthsep//trim(tersrc)//'_DEM_30s.nc','z',   &
                     0,topo_resamp_method,i_band,               &
                     xlat,xlon,grdlnma,grdlnmn,grdltma,grdltmn, &
                     nlatin,nlonin,values)
  end if
  call topostats(ds,jx,iy,xlat,xlon,values,slope,topostd)
  call relmem(values)
  write(stdout,*)'Interpolated DEM on model GRID'

  !call gfopen(gfile,trim(inpter)//pthsep//'SURFACE'//  &
  !            pthsep//'GLCC_BATS_30s.nc', xlat,xlon,   &
  !            ds,roidem,i_band)
  !call gfread(gfile,'landcover',lndout,15,h2opct,d_zero)
  !call gfclose(gfile)
  call read_ncglob(trim(inpter)//pthsep//'SURFACE'//          &
                   pthsep//'GLCC_BATS_30s.nc','landcover',    &
                   ntypec,class_resamp_method,i_band,         &
                   xlat,xlon,grdlnma,grdlnmn,grdltma,grdltmn, &
                   nlatin,nlonin,values)
  write(stdout,*)'Static landcover BATS data successfully read in'
  call interp(ds,jx,iy,xlat,xlon,lndout,values, &
              class_interp_method,ibnty=1,h2opct=h2opct,rdem=roidem)
  call puddlefilter(jx,iy,lndout)
  if ( idynamic == 3 ) then
    call interp(ds,jx,iy,ulat,ulon,ulnd,values, &
                class_interp_method,ibnty=1,h2opct=h2opct,rdem=roidem)
    call puddlefilter(jx,iy,ulnd)
    call interp(ds,jx,iy,vlat,vlon,vlnd,values, &
                class_interp_method,ibnty=1,h2opct=h2opct,rdem=roidem)
    call puddlefilter(jx,iy,vlnd)
  end if
  call relmem(values)
  write(stdout,*)'Interpolated landcover on model GRID'
  call read_ncglob(trim(inpter)//pthsep//'SURFACE'//          &
                   pthsep//trim(texsrc)//'_SOIL_30s.nc',      &
                   'soiltype',ntypec,class_resamp_method,     &
                   i_band,xlat,xlon,grdlnma,grdlnmn,grdltma,  &
                   grdltmn,nlatin,nlonin,values)
  write(stdout,*)'Static texture data successfully read in'
  call interp(ds,jx,iy,xlat,xlon,texout,values, &
              class_interp_method,ibnty=2,h2opct=h2opct,rdem=roidem)
!$OMP PARALLEL DO
  do i = 1, ntex
    call interp(ds,jx,iy,xlat,xlon,frac_tex(:,:,i),values, &
                percent_interp_method,ival=i,rdem=roidem)
  end do
!$OMP END PARALLEL DO
  call relmem(values)
  write(stdout,*)'Interpolated texture on model GRID'

  if ( lakedpth ) then
    call read_ncglob(trim(inpter)//pthsep//'SURFACE'//        &
                   pthsep//'ETOPO_BTM_30s.nc','z',            &
                   ntypec,topo_resamp_method,i_band,          &
                   xlat,xlon,grdlnma,grdlnmn,grdltma,grdltmn, &
                   nlatin,nlonin,values)
    write(stdout,*)'Static bathymetry data successfully read in'
    call interp(ds,jx,iy,xlat,xlon,dpth,values, &
                topo_interp_method,rdem=roidem)
    call relmem(values)
    write(stdout,*)'Interpolated bathymetry on model GRID'
  end if

#ifdef CLM45
  if ( lclm45lake ) then
    where ( lndout > 13.5_rkx .and. lndout < 14.5_rkx )
      lndout = 8.0_rkx
    end where
    if ( idynamic == 3 ) then
      where ( ulnd > 13.5_rkx .and. ulnd < 14.5_rkx )
        ulnd = 8.0_rkx
      end where
      where ( vlnd > 13.5_rkx .and. vlnd < 14.5_rkx )
        vlnd = 8.0_rkx
      end where
    end if
  end if
#endif
  where ( lndout > 14.5_rkx .and. lndout < 15.5_rkx .and. htgrid < 0.0_rkx )
    htgrid = 0.0_rkx
  end where
  if ( idynamic == 3 ) then
    where ( ulnd > 14.5_rkx .and. ulnd < 15.5_rkx .and. topou < 0.0_rkx )
      topou = 0.0_rkx
    end where
    where ( vlnd > 14.5_rkx .and. vlnd < 15.5_rkx .and. topov < 0.0_rkx )
      topov = 0.0_rkx
    end where
  end if
  where ( lndout > 13.5_rkx .and. lndout < 15.5_rkx )
    mask = 0.0_rkx
  elsewhere
    mask = 2.0_rkx
  end where
  if (lakedpth) then
    where ( mask > 1.0 )
      dpth = 0.0_rkx
    end where
    where (mask < 1.0_rkx .and. dpth < 2.0_rkx)
      dpth = 2.0_rkx
    end where
  end if

  ! Preliminary heavy smoothing of boundaries
  if ( smthbdy ) call smthtr(htgrid,jx,iy,nsmthbdy)
  ! Grell smoothing to eliminate 2 delx wave
  call smtdsmt(htgrid,jx,iy)
  ! Smoothing using 1-2-1 smoother
  do ism = 1, ismthlev
    call smth121(htgrid,jx,iy)
  end do
  if ( .not. h2ohgt ) then
    where ( lndout > 14.5_rkx .and. &
            lndout < 15.5_rkx .and. &
            htgrid > 0.0_rkx )
      htgrid = 0.0_rkx
    end where
  end if
  if ( idynamic == 3 ) then
    ! Preliminary heavy smoothing of boundaries
    if ( smthbdy ) call smthtr(topou,jx,iy,nsmthbdy)
    if ( smthbdy ) call smthtr(topov,jx,iy,nsmthbdy)
    ! Grell smoothing to eliminate 2 delx wave
    call smtdsmt(topou,jx,iy)
    call smtdsmt(topov,jx,iy)
    ! Smoothing using 1-2-1 smoother
    do ism = 1, ismthlev
      call smth121(topou,jx,iy)
      call smth121(topov,jx,iy)
    end do
    if ( .not. h2ohgt ) then
      where ( ulnd > 14.5_rkx .and. ulnd < 15.5_rkx .and. &
              topou > 0.0_rkx )
        topou = 0.0_rkx
      end where
      where ( vlnd > 14.5_rkx .and. vlnd < 15.5_rkx .and. &
              topov > 0.0_rkx )
        topov = 0.0_rkx
      end where
    end if
  end if

  if ( idynamic == 3 ) then
  end if

  if ( nsg > 1 ) then
#ifdef CLM45
    if ( lclm45lake ) then
      where ( lndout_s > 13.5_rkx .and. lndout_s < 14.5_rkx )
        lndout_s = 8.0_rkx
      end where
      if ( idynamic == 3 ) then
        where ( ulnd_s > 13.5_rkx .and. ulnd_s < 14.5_rkx )
          ulnd_s = 8.0_rkx
        end where
        where ( vlnd_s > 13.5_rkx .and. vlnd_s < 14.5_rkx )
          vlnd_s = 8.0_rkx
        end where
      end if
    end if
#endif
    where ( lndout_s > 14.5_rkx .and. &
            lndout_s < 15.5_rkx .and. &
            htgrid_s < 0.0_rkx )
      htgrid_s = 0.0_rkx
    end where
    if ( idynamic == 3 ) then
      where ( ulnd_s > 14.5_rkx .and. ulnd_s < 15.5_rkx .and. &
              topou_s < 0.0_rkx )
        topou_s = 0.0_rkx
      end where
      where ( vlnd_s > 14.5_rkx .and. vlnd_s < 15.5_rkx .and. &
              topov_s < 0.0_rkx )
        topov_s = 0.0_rkx
      end where
    end if

    where ( lndout_s > 13.5_rkx .and. lndout_s < 15.5_rkx )
      mask_s = 0.0_rkx
    elsewhere
      mask_s = 2.0_rkx
    end where
    if (lakedpth) then
      where ( mask_s > 1.0_rkx )
        dpth_s = 0.0_rkx
      end where
      where ( mask_s < 1.0_rkx .and. dpth_s < 2.0_rkx )
        dpth_s = 2.0_rkx
      end where
    end if

    ! Same smoothing as on the main grid
    ! Preliminary heavy smoothing of boundaries
    if ( smthbdy ) call smthtr(htgrid_s,jxsg,iysg,nsmthbdy*nsg)
    ! Grell smoothing to eliminate 2 delx wave
    call smtdsmt(htgrid_s,jxsg,iysg)
    ! Smoothing using 1-2-1 smoother
    do ism = 1, ismthlev
      call smth121(htgrid_s,jxsg,iysg)
    end do
    if ( .not. h2ohgt ) then
      where ( lndout_s > 14.5_rkx .and. &
              lndout_s < 15.5_rkx .and. &
              htgrid_s > 0.0_rkx)
        htgrid_s = 0.0_rkx
      end where
    end if
    if ( lhypsometric ) then
      call hypsometric_subgrid(nsg,jxsg,iysg,mask_s,hq_s,htgrid_s)
      deallocate(hq_s)
      write(stdout,*) 'Hypsometric subgrid land heights'
    end if
    if ( idynamic == 3 ) then
      if ( smthbdy ) call smthtr(topou_s,jxsg,iysg,nsmthbdy*nsg)
      if ( smthbdy ) call smthtr(topov_s,jxsg,iysg,nsmthbdy*nsg)
      call smtdsmt(topou_s,jxsg,iysg)
      call smtdsmt(topov_s,jxsg,iysg)
      do ism = 1, ismthlev
        call smth121(topou_s,jxsg,iysg)
        call smth121(topov_s,jxsg,iysg)
      end do
      if ( .not. h2ohgt ) then
        where ( ulnd_s > 14.5_rkx .and. ulnd_s < 15.5_rkx .and. &
                topou_s > 0.0_rkx )
          topou_s = 0.0_rkx
        end where
        where ( vlnd_s > 14.5_rkx .and. vlnd_s < 15.5_rkx .and. &
                topov_s > 0.0_rkx )
          topov_s = 0.0_rkx
        end where
      end if
    end if

    if ( idynamic == 3 ) then
    end if

    if ( idynamic == 2 ) then
      ts0 = base_state_temperature(1,iysg,1,jxsg,xlat_s, &
                                   base_state_pressure)
      call nhsetup(ptop,base_state_pressure,logp_lrate,ts0)
      call nhbase(1,iysg,1,jxsg,kz+1,sigma,htgrid_s, &
                  ps0_s,pr0_s,t0_s,rho0_s,z0_s)
    end if

    if ( idynamic == 3 ) then
      ! Here we compute zeta on full model levels.
      do k = 1, kzp1
        do i = 1, iysg
          do j = 1, jxsg
            zeta_s(j,i,k) = md_zeta_h(zita(k),htgrid_s(j,i),mo_ztop,mo_h,mo_a0)
            zetau_s(j,i,k) = md_zeta_h(zita(k),topou_s(j,i),mo_ztop,mo_h,mo_a0)
            zetav_s(j,i,k) = md_zeta_h(zita(k),topov_s(j,i),mo_ztop,mo_h,mo_a0)
            fmz_s(j,i,k) = md_fmz_h(zita(k),htgrid_s(j,i),mo_ztop,mo_h,mo_a0)
          end do
        end do
      end do
    end if

    write (df%fname,'(a,i0.3,a)') &
       trim(dirter)//pthsep//trim(domname)//'_DOMAIN',nsg,'.nc'
    df%lsub = .true.
    df%ntype = ntypec_s
    df%sigma => sigma
    df%xlat => xlat_s
    df%xlon => xlon_s
    df%xlat_bnds => xlat_bnds_s
    df%xlon_bnds => xlon_bnds_s
    df%dlat => dlat_s
    df%dlon => dlon_s
    df%dlat_bnds => dlat_bnds_s
    df%dlon_bnds => dlon_bnds_s
    df%xmap => xmap_s
    df%dmap => dmap_s
    df%coriol => coriol_s
    df%mask => mask_s
    df%htgrid => htgrid_s
    df%slope => slope_s
    df%topostd => topostd_s
    df%lndout => lndout_s
    df%dpth => dpth_s
    df%texout => texout_s
    df%frac_tex => frac_tex_s
    if ( idynamic == 3 ) then
      df%ulat => ulat_s
      df%ulon => ulon_s
      df%ulat_bnds => ulat_bnds_s
      df%ulon_bnds => ulon_bnds_s
      df%vlat => vlat_s
      df%vlon => vlon_s
      df%vlat_bnds => vlat_bnds_s
      df%vlon_bnds => vlon_bnds_s
      df%umap => umap_s
      df%vmap => vmap_s
      df%topou => topou_s
      df%topov => topov_s
      df%zeta => zeta_s
      df%zetau => zetau_s
      df%zetav => zetav_s
      df%fmz => fmz_s
      df%ptopstd = ptop_stdatm(sum(zeta_s(:,:,1))/real(jxsg*iysg,rkx))
    else if ( idynamic == 2 ) then
      df%ts0 = ts0
      df%ps0 => ps0_s
      df%pr0 => pr0_s
      df%t0 => t0_s
      df%rho0 => rho0_s
      df%z0 => z0_s
    end if
    call write_domain(df)
    write(stdout,*) 'Subgrid data written to output file'
  end if

  if ( idynamic == 1 ) then
    ! Write the levels out to the screen
    write (stdout,*) 'Vertical Grid Description (T estimated)'
    write (stdout,*) ' '
    write (stdout,*) '--------------------------------------------------'
    write (stdout,*) 'k        sigma       p(mb)           z(m)     T(K)'
    write (stdout,*) '--------------------------------------------------'
    pstar = stdpmb - d_10*ptop
    zsig = d_zero
    tsig = stdatm_val(xlat(jx/2,iy/2),stdpmb,istdatm_tempk)
    psig = pstar*sigma(kz+1) + d_10*ptop
    write (stdout,'(i3,4x,f8.3,4x,f8.2,4x,f10.2,4x,f6.1)') &
             kz+1, sigma(kz+1), psig, zsig, tsig
    do k = kz, 1, -1
      psig = pstar*sigma(k) + d_10*ptop
      psig1 = pstar*d_half*(sigma(k)+sigma(k+1)) + d_10*ptop
      tsig = stdatm_val(xlat(jx/2,iy/2),psig1,istdatm_tempk)
      psig1 = pstar*sigma(k+1) + d_10*ptop
      zsig = zsig + rovg*tsig*log(psig1/psig)
      write (stdout,'(i3,4x,f8.3,4x,f8.2,4x,f10.2,4x,f6.1)') &
             k, sigma(k), psig, zsig, tsig
    end do
  else if ( idynamic == 2 ) then
    ts0 = base_state_temperature(1,iy,1,jx,xlat,base_state_pressure)
    call nhsetup(ptop,base_state_pressure,logp_lrate,ts0)
    call nhbase(1,iy,1,jx,kz+1,sigma,htgrid,ps0,pr0,t0,rho0,z0)
    write (stdout,*) 'Vertical Grid Description (mean over domain)'
    write (stdout,*) ' '
    write (stdout,*) '--------------------------------------------------'
    write (stdout,*) 'k        sigma       p(mb)           z(m)     T(K)'
    write (stdout,*) '--------------------------------------------------'
    do k = kzp1, 1, -1
      write (stdout,'(i3,4x,f8.3,4x,f8.2,4x,f10.2,4x,f6.1)') k, sigma(k), &
        d_r100*sum(pr0(:,:,k))/real(jx*iy,rkx), &
        sum(z0(:,:,k))/real(jx*iy,rkx), sum(t0(:,:,k))/real(jx*iy,rkx)
    end do
  else if ( idynamic == 3 ) then
    do k = 1, kzp1
      do i = 1, iy
        do j = 1, jx
          zeta(j,i,k) = md_zeta_h(zita(k),htgrid(j,i),mo_ztop,mo_h,mo_a0)
          zetau(j,i,k) = md_zeta_h(zita(k),topou(j,i),mo_ztop,mo_h,mo_a0)
          zetav(j,i,k) = md_zeta_h(zita(k),topov(j,i),mo_ztop,mo_h,mo_a0)
          fmz(j,i,k) = md_fmz_h(zita(k),htgrid(j,i),mo_ztop,mo_h,mo_a0)
        end do
      end do
    end do
    ! Write the levels out to the screen
    write (stdout,*) 'Vertical Grid Description (mean over domain)'
    write (stdout,*) ' '
    write (stdout,*) '--------------------------------------------------'
    write (stdout,*) 'k        sigma       p(mb)          h(m)      T(K)'
    write (stdout,*) '--------------------------------------------------'
    ptrop = 17.0e3_rkx - 6.0e3_rkx*cos(sum(xlat)/real(jx*iy,rkx)*degrad)**2
    do k = kzp1, 1, -1
      zsig = sum(zeta(:,:,k))/real(jx*iy,rkx)
      if ( zsig > ptrop ) then
        if ( zsig > ptrop + 1000.0_rkx ) then
          tsig = (tzero - 56.5_rkx) + 0.00045_rkx * (zsig-ptrop+1000.0_rkx)
        else
          tsig = tzero - 56.5_rkx
        end if
      else
        tsig = stdt - lrate * zsig
      end if
      psig = ptop_stdatm(zsig)
      write (stdout,'(i3,4x,f8.3,4x,f8.2,4x,f10.2,4x,f6.1)') k, sigma(k), &
        psig, zsig, tsig
    end do
    ! Approximation of top pressure (hPa), for the DOMAIN file
    df%ptopstd = psig
  end if

  write (df%fname,'(a,i0.3,a)') &
     trim(dirter)//pthsep//trim(domname)//'_DOMAIN',0,'.nc'
  df%lsub = .false.
  df%ntype = ntypec
  df%sigma => sigma
  df%xlat => xlat
  df%xlon => xlon
  df%xlat_bnds => xlat_bnds
  df%xlon_bnds => xlon_bnds
  df%dlat => dlat
  df%dlon => dlon
  df%dlat_bnds => dlat_bnds
  df%dlon_bnds => dlon_bnds
  df%xmap => xmap
  df%dmap => dmap
  df%coriol => coriol
  df%mask => mask
  df%htgrid => htgrid
  df%slope => slope
  df%topostd => topostd
  df%lndout => lndout
  df%dpth => dpth
  df%texout => texout
  df%frac_tex => frac_tex
  if ( idynamic == 3 ) then
    df%ulat => ulat
    df%ulon => ulon
    df%ulat_bnds => ulat_bnds
    df%ulon_bnds => ulon_bnds
    df%vlat => vlat
    df%vlon => vlon
    df%vlat_bnds => vlat_bnds
    df%vlon_bnds => vlon_bnds
    df%umap => umap
    df%vmap => vmap
    df%topou => topou
    df%topov => topov
    df%zeta => zeta
    df%zetau => zetau
    df%zetav => zetav
    df%fmz => fmz
  else if ( idynamic == 2 ) then
    df%ts0 = ts0
    df%ps0 => ps0
    df%pr0 => pr0
    df%t0 => t0
    df%rho0 => rho0
    df%z0 => z0
  end if
  call write_domain(df)
  write(stdout,*) 'Grid data written to output file'

  if ( debug_level > 2 ) then
    call viz_init(48,24)
    call viz_clear
    call viz_plot(mask)
    call viz_done
  end if

  call pjx%destruct( )
  call pjd%destruct( )
  call pju%destruct( )
  call pjv%destruct( )

  call memory_destroy

  write(stdout,*)'Successfully completed terrain fields generation'

#ifdef PNETCDF
  call mpi_finalize(ierr)
#endif

  contains
  !
  ! Standard atmosphere pressure (hPa) at the height z (m), with the
  ! tropospheric lapse rate. It reaches zero near 44 km, and stays zero
  ! above (as at the top of the uncapped Moloch coordinate).
  !
  real(rkx) function ptop_stdatm(z)
    implicit none
    real(rkx), intent(in) :: z
    real(rkx) :: base
    base = d_one - 0.0065_rkx/stdt*z
    if ( base > d_zero ) then
      ptop_stdatm = stdp*base** &
         ((egrav*0.0289644_rkx)/(8.31432_rkx*0.0065_rkx)) * d_r100
    else
      ptop_stdatm = d_zero
    end if
  end function ptop_stdatm

end program terrain
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
