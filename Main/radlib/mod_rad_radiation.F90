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

module mod_rad_radiation

  use mod_intkinds, only : ik4
  use mod_realkinds, only : rk8, rkx
  use mod_stdio, only : stderr
  use mod_mpmessage, only : fatal
  use mod_dynparam, only : kz, kzp1, kzp2, kzp3, kzp4, nspi
  use mod_constants, only : amcfc11, amcfc12, amch4, amco2, amd, amn2o, amo3, &
    cpd, dlowval, egrav, ep2, navgdr, sigm, stdp
#ifdef DEBUG
  use mod_service, only : dbgslen, time_begin, time_end
#endif
  use mod_runparams, only : idirect, ichem, iclimaaer
  use mod_runparams, only : scon, lsrfhack
  use mod_ipcc_scenario, only : ghgval, igh_cfc11, igh_cfc12, igh_ch4, &
    igh_co2, igh_n2o

  ! Used by this module only

  use mod_rad_common, only : dolw, dosw, wavmax, wavmin
  use mod_rad_aerosol, only : aeroppt, aertrlw, ftota3d, gtota3d, tauasc3d, &
    tauxar3d

  implicit none

  private

  public :: radctl, radtype, radtables, radae_init
  ! Cloud extinction coefficients (visible band 1 for the COSP
  ! satellite simulators, mod_rad_cosp)
  public :: abarl, bbarl, abari, bbari

  type radtype
    integer(ik4) :: n1, n2
    real(rk8) :: eccf
    logical :: labsem
    integer(ik4), dimension(:), pointer, contiguous :: ioro => null( )
    real(rk8), dimension(:), pointer, contiguous :: dlat => null( )
    real(rk8), dimension(:), pointer, contiguous :: xptrop => null( )
    ! co2, ch4, n2o, cfc11, cfc12 before the stratospheric scaling
    real(rk8), dimension(:,:), pointer, contiguous :: ghg => null( )
    real(rk8), dimension(:), pointer, contiguous :: ts => null( )
    real(rk8), dimension(:), pointer, contiguous :: ps => null( )
    real(rk8), dimension(:), pointer, contiguous :: fsns => null( )
    real(rk8), dimension(:), pointer, contiguous :: flwds => null( )
    real(rk8), dimension(:), pointer, contiguous :: sols => null( )
    real(rk8), dimension(:), pointer, contiguous :: soll => null( )
    real(rk8), dimension(:), pointer, contiguous :: solsd => null( )
    real(rk8), dimension(:), pointer, contiguous :: solld => null( )
    real(rk8), dimension(:), pointer, contiguous :: emiss => null( )
    real(rk8), dimension(:), pointer, contiguous :: fsnt => null( )
    real(rk8), dimension(:), pointer, contiguous :: fsntc => null( )
    real(rk8), dimension(:), pointer, contiguous :: fsnsc => null( )
    real(rk8), dimension(:), pointer, contiguous :: flnt => null( )
    real(rk8), dimension(:), pointer, contiguous :: lwout => null( )
    real(rk8), dimension(:), pointer, contiguous :: lwin => null( )
    real(rk8), dimension(:), pointer, contiguous :: flns => null( )
    real(rk8), dimension(:), pointer, contiguous :: flntc => null( )
    real(rk8), dimension(:), pointer, contiguous :: flnsc => null( )
    real(rk8), dimension(:), pointer, contiguous :: solin => null( )
    real(rk8), dimension(:), pointer, contiguous :: solout => null( )
    real(rk8), dimension(:), pointer, contiguous :: alb => null( )
    real(rk8), dimension(:), pointer, contiguous :: albc => null( )
    real(rk8), dimension(:), pointer, contiguous :: fsds => null( )
    real(rk8), dimension(:), pointer, contiguous :: fsnirt => null( )
    real(rk8), dimension(:), pointer, contiguous :: fsnrtc => null( )
    real(rk8), dimension(:), pointer, contiguous :: fsnirtsq => null( )
    real(rk8), dimension(:), pointer, contiguous :: totcf => null( )
    real(rk8), dimension(:), pointer, contiguous :: czen => null( )
    logical, dimension(:), pointer, contiguous :: czengt0 => null( )
    real(rk8), dimension(:), pointer, contiguous :: adirsw => null( )
    real(rk8), dimension(:), pointer, contiguous :: adifsw => null( )
    real(rk8), dimension(:), pointer, contiguous :: adirlw => null( )
    real(rk8), dimension(:), pointer, contiguous :: adiflw => null( )
    real(rk8), dimension(:), pointer, contiguous :: asw => null( )
    real(rk8), dimension(:), pointer, contiguous :: alw => null( )
    real(rk8), dimension(:), pointer, contiguous :: abv => null( )
    real(rk8), dimension(:), pointer, contiguous :: sol => null( )
    real(rk8), dimension(:), pointer, contiguous :: aeradfo => null( )
    real(rk8), dimension(:), pointer, contiguous :: aeradfos => null( )
    real(rk8), dimension(:), pointer, contiguous :: aerlwfo => null( )
    real(rk8), dimension(:), pointer, contiguous :: aerlwfos => null( )
    real(rk8), dimension(:), pointer, contiguous :: asaeradfo => null( )
    real(rk8), dimension(:), pointer, contiguous :: asaeradfos => null( )
    real(rk8), dimension(:), pointer, contiguous :: asaerlwfo => null( )
    real(rk8), dimension(:), pointer, contiguous :: asaerlwfos => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: pmid => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: pint => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: pmln => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: piln => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: t => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: q => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: ql => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: qi => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: dz => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: rh => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: rho => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: cld => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: effcld => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: clwp => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: qrs => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: qrl => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: rel => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: rei => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: fice => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: o3vmr => null( )
    real(rk8), dimension(:,:), pointer, contiguous :: emsgastot => null( )
    real(rk8), dimension(:,:,:), pointer, contiguous :: absgasnxt => null( )
    real(rk8), dimension(:,:,:), pointer, contiguous :: absgastot => null( )
    real(rk8), dimension(:,:,:), pointer, contiguous :: tauxcl => null( )
    real(rk8), dimension(:,:,:), pointer, contiguous :: tauxci => null( )
    real(rk8), dimension(:,:,:), pointer, contiguous :: outtaucl => null( )
    real(rk8), dimension(:,:,:), pointer, contiguous :: outtauci => null( )
  end type radtype

  integer(ik4), parameter :: nlwspi = 14

  logical, save :: linteract = .false.
  logical, save :: lzero = .false.

  ! GTS system constants
  real(rk8), parameter :: egravgts = egrav*100.0_rk8
  real(rk8), parameter :: regravgts = 1.0_rk8/egravgts
  real(rk8), parameter :: cpdgts = cpd*1.0e4_rk8
  real(rk8), parameter :: gocp = egravgts/cpdgts
  real(rk8), parameter :: sslp = stdp*10.0_rk8 ! dynes/cm^2
  real(rk8), parameter :: rsslp = 1.0_rk8/sslp
  real(rk8), parameter :: stebol = sigm*1000.0_rk8
  real(rk8), parameter :: rgsslp = 0.5_rk8/(egravgts*sslp)
  ! Effective molecular weight of dry air (kg/mol)
  real(rk8), parameter :: amdk = amd*0.001_rk8
  ! Avogadro Constant in lit/cm3
  real(rk8), parameter :: avogadrl = navgdr*1000.0_rk8

  ! Radiation constants
  real(rk8), parameter :: dpfco2 = 5.0e-3_rk8
  real(rk8), parameter :: dpfo3 = 2.5e-3_rk8

  real(rk8), parameter :: verynearone = 0.999999_rk8
  ! r80257   - Conversion factor for h2o pathlength
  real(rk8), parameter :: r80257 = 1.0_rk8/8.0257e-4_rk8
  real(rk8), parameter :: r293 = 1.0_rk8/293.0_rk8
  real(rk8), parameter :: r250 = 1.0_rk8/250.0_rk8
  ! r3205    - Line width factor for o3 (see R&Di)
  real(rk8), parameter :: r3205 = 1.0_rk8/0.3205_rk8
  real(rk8), parameter :: r300 = 1.0_rk8/300.0_rk8
  ! r2sslp   - 1/2 of rsslp
  real(rk8), parameter :: r2sslp = 1.0_rk8/(2.0_rk8*sslp)
  ! r296   - Inverse stand temp for h2o continuum
  real(rk8), parameter :: r296 = 1.0_rk8/296.0_rk8
  ! repsil - Inver ratio mol weight h2o to dry air
  real(rk8), parameter :: repsil = 1.0_rk8/ep2
  !
  ! Initialize further longwave constants referring to far wing
  ! correction; R&D refers to:
  !
  ! Ramanathan, V. and  P.Downey, 1986: A Nonisothermal
  ! Emissivity and Absorptivity Formulation for Water Vapor
  ! Journal of Geophysical Research, vol. 91., D8, pp 8649-8666
  !
  real(rk8), parameter :: fwcoef = 0.1_rk8      ! See eq(33) R&D
  real(rk8), parameter :: fwc1 = 0.30_rk8       ! See eq(33) R&D
  real(rk8), parameter :: fwc2 = 4.5_rk8        ! See eq(33) and eq(34) in R&D
  real(rk8), parameter :: fc1 = 2.6_rk8         ! See eq(34) R&D
  !
  ! Initialize ozone data.
  !
  real(rk8), parameter :: v0 = 22.4136_rk8 ! Volume of a gas at stp (m**3/kmol)
  real(rk8), parameter :: p0 = 0.1_rk8*sslp ! Standard pressure (pascals)
  !
  ! Constants for ozone path integrals (multiplication by 100 for unit
  ! conversion to cgs from mks):
  !
  real(rk8), parameter :: cplos = v0/(amd*egrav)*100.0_rk8
  real(rk8), parameter :: cplol = v0/(amd*egrav*p0)*0.5_rk8*100.0_rk8
  !
  ! delta    - Pressure (atmospheres) for stratos. h2o limit
  !            (CAM3 value, fitted to HITRAN 2000 and CKD 2.4)
  ! o2mmr    - O2 mass mixing ratio
  !
  real(rk8), parameter :: delta = 0.0014257179260883_rk8
  real(rk8), parameter :: o2mmr = 0.23143_rk8
  !
  ! Minimum total transmission below which no layer computation are done:
  !
  ! trmin   - Minimum total transmission allowed
  ! wray    - Rayleigh single scatter albedo
  ! gray    - Rayleigh asymetry parameter
  ! fray    - Rayleigh forward scattered fraction
  !
  real(rk8), parameter :: trmin = 1.0e-3_rk8
  real(rk8), parameter :: wray = 0.999999_rk8
  real(rk8), parameter :: gray = 0.0_rk8
  real(rk8), parameter :: fray = 0.1_rk8
  !
  ! H2O DMISSIVITY AND ABSORTIVITY CODFFICIDNTS
  !
  real(rk8), dimension(3,4), parameter :: coefa = reshape([ &
    1.01400e+0_rk8, 6.41695e-3_rk8, 2.85787e-5_rk8, &
    1.01320e+0_rk8, 6.86400e-3_rk8, 2.96961e-5_rk8, &
    1.02920e+0_rk8, 1.01680e-2_rk8, 5.30226e-5_rk8, &
    1.02743e+0_rk8, 9.85113e-3_rk8, 5.00233e-5_rk8 ], [3,4])

  real(rk8), dimension(4,4), parameter :: coefb = reshape([ &
    8.85675e+0_rk8, -3.51620e-2_rk8,  2.38653e-4_rk8, -1.71439e-6_rk8, &
    5.73841e+0_rk8, -1.91919e-2_rk8,  1.65993e-4_rk8, -1.54665e-6_rk8, &
    6.64034e+0_rk8,  1.56651e-2_rk8, -9.73357e-5_rk8,  0.00000e+0_rk8, &
    7.09281e+0_rk8,  1.40056e-2_rk8, -1.15774e-4_rk8,  0.00000e+0_rk8], &
   [4,4])

  real(rk8), dimension(3,4), parameter :: coefc = reshape([ &
    9.90127e-1_rk8, 1.22475e-3_rk8, 4.90135e-6_rk8, &
    9.89753e-1_rk8, 1.97081e-3_rk8, 3.42046e-6_rk8, &
    9.75230e-1_rk8, 1.03341e-3_rk8, 0.00000e+0_rk8, &
    9.77366e-1_rk8, 8.60014e-4_rk8, 0.00000e+0_rk8],[3,4])

  real(rk8), dimension(4,4), parameter :: coefd = reshape([ &
    7.03047e-1_rk8, -2.63501e-3_rk8, -1.57023e-6_rk8,  0.00000e+0_rk8, &
    5.29269e-1_rk8, -3.14754e-3_rk8,  4.39595e-6_rk8,  0.00000e+0_rk8, &
    7.88193e-2_rk8,  1.31290e-3_rk8,  4.25827e-6_rk8, -1.23982e-8_rk8, &
    1.62744e-1_rk8,  2.22847e-3_rk8,  2.60102e-6_rk8, -4.30133e-8_rk8], &
   [4,4])

  real(rk8), dimension(3,4), parameter :: coefe = reshape([ &
    3.93137e-2_rk8, -4.34341e-5_rk8, 3.74545e-7_rk8, &
    3.67785e-2_rk8, -3.10794e-5_rk8, 2.94436e-7_rk8, &
    7.42500e-2_rk8,  3.97397e-5_rk8, 0.00000e+0_rk8, &
    7.52859e-2_rk8,  4.18073e-5_rk8, 0.00000e+0_rk8], [3,4])

  real(rk8), dimension(6,2), parameter :: coeff = reshape([ &
    2.20370e-1_rk8, 1.39719e-3_rk8, -7.32011e-6_rk8,   &
   -1.40262e-8_rk8, 2.13638e-10_rk8, -2.35955e-13_rk8,  &
    3.07431e-1_rk8, 8.27225e-4_rk8, -1.30067e-5_rk8,   &
    3.49847e-8_rk8, 2.07835e-10_rk8, -1.98937e-12_rk8], [6,2])

  real(rk8), dimension(2,4), parameter :: coefg = reshape([ &
    9.04489e+0_rk8, -9.56499e-3_rk8,  1.80898e+1_rk8, &
   -1.91300e-2_rk8,  8.72239e+0_rk8, -9.53359e-3_rk8, &
    1.74448e+1_rk8, -1.90672e-2_rk8],[2,4])

  real(rk8), dimension(2,4), parameter :: coefh = reshape([ &
    5.46557e+1_rk8, -7.30387e-2_rk8,  1.09311e+2_rk8,  &
   -1.46077e-1_rk8,  5.11479e+1_rk8, -6.82615e-2_rk8,  &
    1.02296e+2_rk8, -1.36523e-1_rk8],[2,4])

  real(rk8), dimension(6,2), parameter :: coefi = reshape([ &
    3.31654e-1_rk8, -2.86103e-4_rk8, -7.87860e-6_rk8,   &
    5.88187e-8_rk8, -1.25340e-10_rk8, -1.37731e-12_rk8, &
    3.14365e-1_rk8, -1.33872e-3_rk8, -2.15585e-6_rk8,   &
    6.07798e-8_rk8, -3.45612e-10_rk8, -9.34139e-15_rk8],[6,2])

  real(rk8), dimension(3,2), parameter :: coefj = reshape([ &
    2.82096e-2_rk8, 2.47836e-4_rk8, 1.16904e-6_rk8, &
    9.27379e-2_rk8, 8.04454e-4_rk8, 6.88844e-6_rk8],[3,2])

  real(rk8), dimension(3,2), parameter :: coefk = reshape([ &
    2.48852e-1_rk8, 2.09667e-3_rk8, 2.60377e-6_rk8, &
    1.03594e+0_rk8, 6.58620e-3_rk8, 4.04456e-6_rk8],[3,2])
  !
  ! Narrow band data for H2O
  ! 200CM data for 800-1000 CM-1 and 1000-1200 CM-1.
  !
  real(rk8), dimension(2), parameter :: realk = [ &
       0.18967069430426e-4_rk8,  0.70172244841851e-4_rk8 ]
  real(rk8), dimension(2), parameter :: st = [ &
       0.31930234492350e-3_rk8,  0.97907319939060e-3_rk8 ]
  ! r2st - 1/(2*st) in eq(10) in table A2 (beta is st here)
  real(rk8), dimension(2), parameter :: r2st = [ &
       1.565913961952870e3_rk8,  0.510687045985134e3_rk8 ]
  real(rk8), dimension(2), parameter :: a1 = [ &
       0.28775403075736e-1_rk8,  0.23236701470511e-1_rk8 ]
  real(rk8), dimension(2), parameter :: a2 = [ &
      -0.57966222388131e-4_rk8, -0.95105504388411e-4_rk8 ]
  real(rk8), dimension(2), parameter :: b1 = [ &
       0.29927771523756e-1_rk8,  0.21737073577293e-1_rk8 ]
  real(rk8), dimension(2), parameter :: b2 = [ &
      -0.86322071248593e-4_rk8, -0.78543550629536e-4_rk8 ]
  !
  ! A. Slingo's data for cloud particle radiative properties
  ! (from 'A GCM Parameterization for the Shortwave Properties of Water
  ! Clouds' JAS vol. 46 may 1989 pp 1419-1427)
  !
  ! abarl    - A coefficient for extinction optical depth
  ! bbarl    - B coefficient for extinction optical depth
  ! cbarl    - C coefficient for single particle scat albedo
  ! dbarl    - D coefficient for single particle scat albedo
  ! ebarl    - E coefficient for asymmetry parameter
  ! fbarl    - F coefficient for asymmetry parameter
  !
  ! Caution... A. Slingo recommends no less than 4.0 micro-meters nor
  ! greater than 20 micro-meters
  !
  ! ice water coefficients (Ebert and Curry,1992, JGR, 97, 3831-3836)
  !
  ! abari    - a coefficient for extinction optical depth
  ! bbari    - b coefficient for extinction optical depth
  ! cbari    - c coefficient for single particle scat albedo
  ! dbari    - d coefficient for single particle scat albedo
  ! ebari    - e coefficient for asymmetry parameter
  ! fbari    - f coefficient for asymmetry parameter
  !
  real(rk8), dimension(4), parameter :: abarl = [ &
      2.817e-2_rk8,  2.682e-2_rk8, 2.264e-2_rk8, 1.281e-2_rk8 ]
  real(rk8), dimension(4), parameter :: bbarl = [ &
      1.305e+0_rk8,  1.346e+0_rk8, 1.454e+0_rk8, 1.641e+0_rk8 ]
  real(rk8), dimension(4), parameter :: cbarl = [ &
     -5.620e-8_rk8, -6.940e-6_rk8, 4.640e-4_rk8, 0.201e+0_rk8 ]
  real(rk8), dimension(4), parameter :: dbarl = [ &
      1.630e-8_rk8,  2.350e-5_rk8, 1.240e-3_rk8, 7.560e-3_rk8 ]
  real(rk8), dimension(4), parameter :: ebarl = [ &
      0.829e+0_rk8,  0.794e+0_rk8, 0.754e+0_rk8, 0.826e+0_rk8 ]
  real(rk8), dimension(4), parameter :: fbarl = [ &
      2.482e-3_rk8,  4.226e-3_rk8, 6.560e-3_rk8, 4.353e-3_rk8 ]
  real(rk8), dimension(4), parameter :: abari = [ &
      3.4480e-3_rk8, 3.4480e-3_rk8, 3.4480e-3_rk8, 3.44800e-3_rk8 ]
  real(rk8), dimension(4), parameter :: bbari = [ &
      2.4310e+0_rk8, 2.4310e+0_rk8, 2.4310e+0_rk8, 2.43100e+0_rk8 ]
  real(rk8), dimension(4), parameter :: cbari = [ &
      1.0000e-5_rk8, 1.1000e-4_rk8, 1.8610e-2_rk8, 0.46658e+0_rk8 ]
  real(rk8), dimension(4), parameter :: dbari = [ &
      0.0000e+0_rk8, 1.4050e-5_rk8, 8.3280e-4_rk8, 2.05000e-5_rk8 ]
  real(rk8), dimension(4), parameter :: ebari = [ &
      0.7661e+0_rk8, 0.7730e+0_rk8, 0.7940e+0_rk8, 0.95950e+0_rk8 ]
  real(rk8), dimension(4), parameter :: fbari = [ &
      5.8510e-4_rk8, 5.6650e-4_rk8, 7.2670e-4_rk8, 1.07600e-4_rk8 ]
  !
  ! Next series depends on spectral interval
  !
  ! frcsol   - Fraction of solar flux in each spectral interval
  ! wavmin   - Min wavelength (micro-meters) of interval
  ! wavmax   - Max wavelength (micro-meters) of interval
  ! raytau   - Rayleigh scattering optical depth
  ! abh2o    - Absorption coefficiant for h2o (cm2/g)
  ! abo3     - Absorption coefficiant for o3  (cm2/g)
  ! abco2    - Absorption coefficiant for co2 (cm2/g)
  ! abo2     - Absorption coefficiant for o2  (cm2/g)
  ! ph2o     - Weight of h2o in spectral interval
  ! pco2     - Weight of co2 in spectral interval
  ! po2      - Weight of o2  in spectral interval
  ! nirwgt   - Weight for intervals to simulate satellite filter
  !
  real(rk8), dimension(nspi), parameter :: frcsol = [           &
      0.001488_rk8, 0.001389_rk8, 0.001290_rk8, 0.001686_rk8, &
      0.002877_rk8, 0.003869_rk8, 0.026336_rk8, 0.360739_rk8, &
      0.065392_rk8, 0.526861_rk8, 0.526861_rk8, 0.526861_rk8, &
      0.526861_rk8, 0.526861_rk8, 0.526861_rk8, 0.526861_rk8, &
      0.006239_rk8, 0.001834_rk8, 0.001834_rk8 ]
  !
  ! weight for 0.64 - 0.7 microns  appropriate to clear skies over oceans
  !
  real(rk8), dimension(nspi), parameter :: nirwgt = [           &
      0.000000_rk8, 0.000000_rk8, 0.000000_rk8, 0.000000_rk8, &
      0.000000_rk8, 0.000000_rk8, 0.000000_rk8, 0.000000_rk8, &
      0.320518_rk8, 1.000000_rk8, 1.000000_rk8, 1.000000_rk8, &
      1.000000_rk8, 1.000000_rk8, 1.000000_rk8, 1.000000_rk8, &
      1.000000_rk8, 1.000000_rk8, 1.000000_rk8 ]

  ! Rayleigh optical depth of the near infrared water vapour intervals
  ! and water vapour absorption coefficients from the CAM3 update of the
  ! near infrared absorption (Collins et al., 2006, JGR 111, D18109),
  ! fitted to HITRAN 2000 and the CKD 2.4 continuum. The CCM3 values
  ! underestimate the clear sky absorption.
  !
  real(rk8), dimension(nspi), parameter :: raytau = [     &
      4.0200_rk8, 2.1800_rk8, 1.7000_rk8, 1.4500_rk8,   &
      1.2500_rk8, 1.0850_rk8, 0.7300_rk8, 0.155208_rk8, &
      0.0392_rk8, 0.02899756_rk8, 0.01356763_rk8,       &
      0.00537341_rk8, 0.00228515_rk8, 0.00105028_rk8,   &
      0.00046631_rk8, 0.00025734_rk8, 0.0001_rk8,       &
      0.0001_rk8, 0.0001_rk8 ]
  !
  ! Absorption coefficients
  !
  real(rk8), dimension(nspi), parameter :: abh2o = [        &
      0.0_rk8, 0.0_rk8, 0.0_rk8, 0.0_rk8, 0.0_rk8,          &
      0.0_rk8, 0.0_rk8, 0.0_rk8, 0.0_rk8, 0.00256608_rk8,   &
      0.06310504_rk8, 0.42287445_rk8, 2.45397941_rk8,       &
      11.20070807_rk8, 47.66091389_rk8, 240.19010243_rk8,   &
      0.0_rk8, 0.0_rk8, 0.0_rk8 ]

  real(rk8), dimension(nspi), parameter :: abo3 = [                  &
      5.370e+4_rk8, 13.080e+4_rk8, 9.292e+4_rk8, 4.530e+4_rk8,     &
      1.616e+4_rk8,  4.441e+3_rk8, 1.775e+2_rk8, 2.4058030e+1_rk8, &
      2.210e+1_rk8,  0.000e+0_rk8, 0.000e+0_rk8, 0.000e+0_rk8,     &
      0.000e+0_rk8,  0.000e+0_rk8, 0.000e+0_rk8, 0.000e+0_rk8,     &
      0.000e+0_rk8,  0.000e+0_rk8, 0.000e+0_rk8 ]

  real(rk8), dimension(nspi), parameter :: abco2 = [            &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, &
      0.000_rk8, 0.094_rk8, 0.196_rk8, 1.963_rk8 ]

  real(rk8), dimension(nspi), parameter :: abo2 = [                 &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8,  0.000_rk8,    &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 1.11e-5_rk8, 6.69e-5_rk8, &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8,  0.000_rk8,    &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8 ]
  !
  ! Spectral interval weights
  !
  real(rk8), dimension(nspi), parameter :: ph2o = [             &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, 0.505_rk8, &
      0.210_rk8, 0.120_rk8, 0.070_rk8, 0.048_rk8, 0.029_rk8, &
      0.018_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8 ]

  real(rk8), dimension(nspi), parameter :: pco2 = [             &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, &
      0.000_rk8, 1.000_rk8, 0.640_rk8, 0.360_rk8 ]

  real(rk8), dimension(nspi), parameter :: po2 = [             &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 1.000_rk8, 1.000_rk8, &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8, &
      0.000_rk8, 0.000_rk8, 0.000_rk8, 0.000_rk8 ]
  !
  ! Planck function factors - used in trcplk
  !
  real(rk8), dimension(nlwspi), parameter :: f1 = &
     [ 5.85713e8_rk8, 7.94950e8_rk8, 1.47009e9_rk8, 1.40031e9_rk8, &
       1.34853e8_rk8, 1.05158e9_rk8, 3.35370e8_rk8, 3.99601e8_rk8, &
       5.35994e8_rk8, 8.42955e8_rk8, 4.63682e8_rk8, 5.18944e8_rk8, &
       8.83202e8_rk8, 1.03279e9_rk8 ]
  real(rk8), dimension(nlwspi), parameter :: f2 = &
     [ 2.02493e11_rk8, 3.04286e11_rk8, 6.90698e11_rk8, &
       6.47333e11_rk8, 2.85744e10_rk8, 4.41862e11_rk8, &
       9.62780e10_rk8, 1.21618e11_rk8, 1.79905e11_rk8, &
       3.29029e11_rk8, 1.48294e11_rk8, 1.72315e11_rk8, &
       3.50140e11_rk8, 4.31364e11_rk8 ]
  real(rk8), dimension(nlwspi), parameter :: f3 = &
     [ 1383.0_rk8, 1531.0_rk8, 1879.0_rk8, 1849.0_rk8,  848.0_rk8, &
       1681.0_rk8, 1148.0_rk8, 1217.0_rk8, 1343.0_rk8, 1561.0_rk8, &
       1279.0_rk8, 1328.0_rk8, 1586.0_rk8, 1671.0_rk8 ]
  real(rk8), dimension(6), parameter :: g1 = &
      [ 0.0468556_rk8, 0.0397454_rk8, 0.0407664_rk8, &
        0.0304380_rk8, 0.0540398_rk8, 0.0321962_rk8 ]
  real(rk8), dimension(6), parameter :: g2 = &
      [ 14.48320_rk8, 4.302420_rk8,  5.23523_rk8, &
         3.25342_rk8, 0.698935_rk8, 16.55990_rk8 ]
  real(rk8), dimension(6), parameter :: g3 = &
      [ 26.18980_rk8, 18.44760_rk8, 15.36330_rk8, &
        12.19270_rk8,  9.14992_rk8,  8.07092_rk8 ]
  real(rk8), dimension(6), parameter :: g4 = &
      [ 0.0261782_rk8, 0.0369516_rk8, 0.0307266_rk8, &
        0.0243854_rk8, 0.0182932_rk8, 0.0161418_rk8 ]
  real(rk8), dimension(6), parameter :: ab = &
      [ 3.0857e-2_rk8, 2.3524e-2_rk8, 1.7310e-2_rk8, &
        2.6661e-2_rk8, 2.8074e-2_rk8, 2.2915e-2_rk8 ]
  real(rk8), dimension(6), parameter :: bb = &
      [ -1.3512e-4_rk8 ,-6.8320e-5_rk8 ,-3.2609e-5_rk8, &
        -1.0228e-5_rk8 ,-9.5743e-5_rk8 ,-1.0304e-4_rk8 ]
  real(rk8), dimension(6), parameter :: abp = &
      [ 2.9129e-2_rk8, 2.4101e-2_rk8, 1.9821e-2_rk8, &
        2.6904e-2_rk8, 2.9458e-2_rk8, 1.9892e-2_rk8 ]
  real(rk8), dimension(6), parameter :: bbp = &
      [ -1.3139e-4_rk8 ,-5.5688e-5_rk8 ,-4.6380e-5_rk8, &
        -8.0362e-5_rk8 ,-1.0115e-4_rk8 ,-8.8061e-5_rk8 ]
  !
  ! Coefficients for h2o emissivity and absorptivity.
  !
  ! c1(iband) = coefe(3,iband)/coefe(2,iband)
  real(rk8), dimension(4), parameter :: c1 = &
    [ coefe(3,1)/coefe(2,1), coefe(3,2)/coefe(2,2), &
      coefe(3,3)/coefe(2,3), coefe(3,4)/coefe(2,4) ]
  ! c2(iband) = coefb(3,iband)/coefb(2,iband)
  real(rk8), dimension(4), parameter :: c2 = &
    [ coefb(3,1)/coefb(2,1), coefb(3,2)/coefb(2,2), &
      coefb(3,3)/coefb(2,3), coefb(3,4)/coefb(2,4) ]
  ! c3(iband) = coefb(4,iband)/coefb(3,iband)
  real(rk8), dimension(4), parameter :: c3 = &
    [ coefb(4,1)/coefb(3,1), coefb(4,2)/coefb(3,2), &
      coefb(4,3)/coefb(3,3), coefb(4,4)/coefb(3,4) ]
  ! c4(iband) = coefd(3,iband)/coefd(2,iband)
  real(rk8), dimension(4), parameter :: c4 = &
    [ coefd(3,1)/coefd(2,1), coefd(3,2)/coefd(2,2), &
      coefd(3,3)/coefd(2,3), coefd(3,4)/coefd(2,4) ]
  ! c5(iband) = coefd(4,iband)/coefd(3,iband)
  real(rk8), dimension(4), parameter :: c5 = &
    [ coefd(4,1)/coefd(3,1), coefd(4,2)/coefd(3,2), &
      coefd(4,3)/coefd(3,3), coefd(4,4)/coefd(3,4) ]
  ! c6(iband) = coefa(3,iband)/coefa(2,iband)
  real(rk8), dimension(4), parameter :: c6 = &
    [ coefa(3,1)/coefa(2,1), coefa(3,2)/coefa(2,2), &
      coefa(3,3)/coefa(2,3), coefa(3,4)/coefa(2,4) ]
  ! c7(iband) = coefc(3,iband)/coefc(2,iband)
  real(rk8), dimension(4), parameter :: c7 = &
    [ coefc(3,1)/coefc(2,1), coefc(3,2)/coefc(2,2), &
      coefc(3,3)/coefc(2,3), coefc(3,4)/coefc(2,4) ]
  real(rk8), parameter :: c8 = coeff(3,1)/coeff(2,1)
  real(rk8), parameter :: c9 = coeff(3,2)/coeff(2,2)
  real(rk8), parameter :: c10 = coeff(4,1)/coeff(3,1)
  real(rk8), parameter :: c11 = coeff(4,2)/coeff(3,2)
  real(rk8), parameter :: c12 = coeff(5,1)/coeff(4,1)
  real(rk8), parameter :: c13 = coeff(5,2)/coeff(4,2)
  real(rk8), parameter :: c14 = coeff(6,1)/coeff(5,1)
  real(rk8), parameter :: c15 = coeff(6,2)/coeff(5,2)
  real(rk8), parameter :: c16 = coefj(3,1)/coefj(2,1)
  real(rk8), parameter :: c17 = coefk(3,1)/coefk(2,1)
  real(rk8), parameter :: c18 = coefi(3,1)/coefi(2,1)
  real(rk8), parameter :: c19 = coefi(3,2)/coefi(2,2)
  real(rk8), parameter :: c20 = coefi(4,1)/coefi(3,1)
  real(rk8), parameter :: c21 = coefi(4,2)/coefi(3,2)
  real(rk8), parameter :: c22 = coefi(5,1)/coefi(4,1)
  real(rk8), parameter :: c23 = coefi(5,2)/coefi(4,2)
  real(rk8), parameter :: c24 = coefi(6,1)/coefi(5,1)
  real(rk8), parameter :: c25 = coefi(6,2)/coefi(5,2)
  real(rk8), parameter :: c26 = coefj(3,2)/coefj(2,2)
  real(rk8), parameter :: c27 = coefk(3,2)/coefk(2,2)
  real(rk8), parameter :: c28 = 0.5_rk8
  real(rk8), parameter :: c29 = 0.002053_rk8
  real(rk8), parameter :: c30 = 0.1_rk8
  real(rk8), parameter :: c31 = 3.0e-5_rk8
  real(rk8), parameter :: cfa1 = 0.61_rk8

#ifdef SINGLE_PRECISION_REAL
  real(rk8), parameter :: mxarg = 16.0_rk8
#else
  real(rk8), parameter :: mxarg = 25.0_rk8
#endif

 !
 ! For OpenACC:
 ! "declare create" is a data region defined as having the same scope as the
 ! scoping unit in which it's used.  Primarily used for module and global
 ! variables. If using module data directly (i.e. not passed in as an argument)
 ! in a device subroutine, it's required.
 !

!!!$acc declare create(g1,g2,g3,g4,ab,bb,abp,bbp)

  !
  ! Water vapour absorptivity and emissivity from the look-up tables of
  ! CAM (Collins, Hackney and Edwards, 2001, JGR 106, 26937; refitted by
  ! Collins, Lee-Taylor and Edwards with line-by-line calculations based
  ! on HITRAN 2000 and the CKD 2.4 continuum). They replace the CCM3
  ! polynomial fits of the water vapour bands when lh2otab is true. Two
  ! bands: 0-800 and 1200-2200 cm-1 (non window) and 800-1200 cm-1
  ! (window). The tables are functions of
  !
  !   log10(P/P0), path temperature Tp, log10(U), Te - Tp and path RH,
  !
  ! with U the pressure weighted water vapour path (times the diffusivity
  ! factor 1.66), Te the emission temperature.
  !
  logical, public :: lh2otab = .false.

  integer(ik4), parameter :: n_u = 25  ! log10(U) in the tables
  integer(ik4), parameter :: n_p = 10  ! log10(P) in the tables
  integer(ik4), parameter :: n_tp = 10 ! Tp in the tables
  integer(ik4), parameter :: n_te = 21 ! Te - Tp in the tables
  integer(ik4), parameter :: n_rh = 7  ! RH in the tables

  ! Absorptivity and emissivity, non window
  real(rk8), dimension(n_p,n_tp,n_u,n_te,n_rh) :: ah2onw
  real(rk8), dimension(n_p,n_tp,n_u,n_te,n_rh) :: eh2onw
  ! Absorptivity, window, nearest layers
  real(rk8), dimension(n_p,n_tp,n_u,n_te,n_rh) :: ah2ow
  ! Continuum transmission, window, absorptivity and emissivity
  real(rk8), dimension(n_p,n_tp,n_u,n_te,n_rh) :: cn_ah2ow
  real(rk8), dimension(n_p,n_tp,n_u,n_te,n_rh) :: cn_eh2ow
  ! Line transmission, window, absorptivity and emissivity
  real(rk8), dimension(n_p,n_tp,n_u,n_te,n_rh) :: ln_ah2ow
  real(rk8), dimension(n_p,n_tp,n_u,n_te,n_rh) :: ln_eh2ow

  !$acc declare create(ah2onw,eh2onw,ah2ow,cn_ah2ow,cn_eh2ow)
  !$acc declare create(ln_ah2ow,ln_eh2ow)

  ! Table bounds (the maxima slightly below the last value to keep the
  ! interpolation inside the tables)
  real(rk8), parameter :: min_tp_h2o = 160.0_rk8
  real(rk8), parameter :: max_tp_h2o = 349.999999_rk8
  real(rk8), parameter :: dtp_h2o = 21.111111111111_rk8
  real(rk8), parameter :: min_lp_h2o = -3.0_rk8
  real(rk8), parameter :: min_p_h2o = 1.0e-3_rk8
  real(rk8), parameter :: max_lp_h2o = -0.0000001_rk8
  real(rk8), parameter :: dlp_h2o = 0.3333333333333_rk8
  real(rk8), parameter :: min_rh_h2o = 0.0_rk8
  real(rk8), parameter :: max_rh_h2o = 1.19999999_rk8
  real(rk8), parameter :: drh_h2o = 0.2_rk8
  real(rk8), parameter :: min_te_h2o = -120.0_rk8
  real(rk8), parameter :: max_te_h2o = 79.999999_rk8
  real(rk8), parameter :: dte_h2o = 10.0_rk8
  real(rk8), parameter :: min_lu_h2o = -8.0_rk8
  real(rk8), parameter :: min_u_h2o = 1.0e-8_rk8
  real(rk8), parameter :: max_lu_h2o = 3.9999999_rk8
  real(rk8), parameter :: dlu_h2o = 0.5_rk8
  ! Diffusivity factor
  real(rk8), parameter :: fdif = 1.66_rk8
  ! Minimum path specific humidity in the tables
  real(rk8), parameter :: minqpath = 1.0e-12_rk8

  ! Polynomials in Te of the absorptivity (fat) and emissivity (fet) as
  ! U goes to infinity (Planck function integrals) for the two bands
  real(rk8), dimension(6,2), parameter :: fat = reshape([ &
    -1.06665373e-01_rk8,  2.90617375e-02_rk8, -2.70642049e-04_rk8, &
     1.07595511e-06_rk8, -1.97419681e-09_rk8,  1.37763374e-12_rk8, &
     1.10666537e+00_rk8, -2.90617375e-02_rk8,  2.70642049e-04_rk8, &
    -1.07595511e-06_rk8,  1.97419681e-09_rk8, -1.37763374e-12_rk8], &
    [6,2])
  real(rk8), dimension(6,2), parameter :: fet = reshape([ &
     3.46148163e-01_rk8,  1.51240299e-02_rk8, -1.21846479e-04_rk8, &
     4.04970123e-07_rk8, -6.15368936e-10_rk8,  3.52415071e-13_rk8, &
     6.53851837e-01_rk8, -1.51240299e-02_rk8,  1.21846479e-04_rk8, &
    -4.04970123e-07_rk8,  6.15368936e-10_rk8, -3.52415071e-13_rk8], &
    [6,2])

  ! Hulst-Curtis-Godson temperature factors (Goody and Yung, 1989,
  ! eq. 6.25 and 6.30) for the water vapour path (phi) and the pressure
  ! along the path (psi) in the two bands, normalized at 160 K
  real(rk8), dimension(2), parameter :: phi_r0 = &
    [ 9.60917711e-01_rk8, -2.21031342e+01_rk8 ]
  real(rk8), dimension(2), parameter :: phi_r1 = &
    [ 4.86076751e-04_rk8,  4.24062610e-01_rk8 ]
  real(rk8), dimension(2), parameter :: phi_r2 = &
    [-1.84806265e-06_rk8, -2.95543415e-03_rk8 ]
  real(rk8), dimension(2), parameter :: phi_r3 = &
    [ 2.11239959e-09_rk8,  7.52470896e-06_rk8 ]
  real(rk8), dimension(2), parameter :: psi_r0 = &
    [ 5.65308452e-01_rk8, -7.30087891e+01_rk8 ]
  real(rk8), dimension(2), parameter :: psi_r1 = &
    [ 4.07519005e-03_rk8,  1.22199547e+00_rk8 ]
  real(rk8), dimension(2), parameter :: psi_r2 = &
    [-1.04347237e-05_rk8, -7.12256227e-03_rk8 ]
  real(rk8), dimension(2), parameter :: psi_r3 = &
    [ 1.23765354e-08_rk8,  1.47852825e-05_rk8 ]

  contains

#include <saturation.inc>

  !
  ! Read the CAM water vapour absorptivity and emissivity tables and
  ! switch the water vapour bands to them.
  !
  subroutine radae_init(fname)
    use netcdf
    implicit none
    character(len=*), intent(in) :: fname
    integer(ik4) :: ncid, istat
    integer(ik4) :: i
    integer(ik4), dimension(5) :: nd
    character(len=4), dimension(5), parameter :: dnames = &
      [ 'p   ', 'tp  ', 'u   ', 'te  ', 'rh  ' ]
    istat = nf90_open(fname,nf90_nowrite,ncid)
    call h2otab_check(istat,'Cannot open '//trim(fname))
    do i = 1, 5
      call h2otab_dimlen(ncid,trim(dnames(i)),nd(i))
    end do
    if ( nd(1) /= n_p .or. nd(2) /= n_tp .or. nd(3) /= n_u .or. &
         nd(4) /= n_te .or. nd(5) /= n_rh ) then
      write(stderr,*) 'Dimensions in ',trim(fname),' : ',nd
      call fatal(__FILE__,__LINE__,'Water vapour table dimension mismatch')
    end if
    call h2otab_read(ncid,'ah2onw',ah2onw)
    call h2otab_read(ncid,'eh2onw',eh2onw)
    call h2otab_read(ncid,'ah2ow',ah2ow)
    call h2otab_read(ncid,'cn_ah2ow',cn_ah2ow)
    call h2otab_read(ncid,'cn_eh2ow',cn_eh2ow)
    call h2otab_read(ncid,'ln_ah2ow',ln_ah2ow)
    call h2otab_read(ncid,'ln_eh2ow',ln_eh2ow)
    istat = nf90_close(ncid)
    !$acc update device(ah2onw,eh2onw,ah2ow,cn_ah2ow,cn_eh2ow)
    !$acc update device(ln_ah2ow,ln_eh2ow)
    lh2otab = .true.

    contains

    subroutine h2otab_check(ierr,message)
      implicit none
      integer(ik4), intent(in) :: ierr
      character(len=*), intent(in) :: message
      if ( ierr /= nf90_noerr ) then
        write(stderr,*) trim(message),': ',trim(nf90_strerror(ierr))
        call fatal(__FILE__,__LINE__,'Water vapour table read error')
      end if
    end subroutine h2otab_check

    subroutine h2otab_dimlen(ncid,dname,nlen)
      implicit none
      integer(ik4), intent(in) :: ncid
      character(len=*), intent(in) :: dname
      integer(ik4), intent(out) :: nlen
      integer(ik4) :: idim
      istat = nf90_inq_dimid(ncid,dname,idim)
      call h2otab_check(istat,'Dimension '//dname)
      istat = nf90_inquire_dimension(ncid,idim,len=nlen)
      call h2otab_check(istat,'Dimension '//dname)
    end subroutine h2otab_dimlen

    subroutine h2otab_read(ncid,vname,tab)
      implicit none
      integer(ik4), intent(in) :: ncid
      character(len=*), intent(in) :: vname
      real(rk8), dimension(n_p,n_tp,n_u,n_te,n_rh), intent(out) :: tab
      integer(ik4) :: ivar
      istat = nf90_inq_varid(ncid,vname,ivar)
      call h2otab_check(istat,'Variable '//vname)
      istat = nf90_get_var(ncid,ivar,tab)
      call h2otab_check(istat,'Variable '//vname)
    end subroutine h2otab_read

  end subroutine radae_init
  !
  ! Water vapour self continuum temperature factor: ratio of the self
  ! continuum at the temperature t to the one at 296 K, exponential in
  ! t between the CKD 2.4 values at 260 K and 296 K (ratio 2.0727)
  !
  pure real(rk8) function fh2oself(t)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: t
    fh2oself = 2.0727484_rk8**((296.0_rk8-t)/36.0_rk8)
  end function fh2oself
  !
  ! Hulst-Curtis-Godson temperature factor for the water vapour path
  !
  pure real(rk8) function hcgphi(t,ib)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: t
    integer(ik4), intent(in) :: ib
    hcgphi = ((phi_r3(ib)*t+phi_r2(ib))*t+phi_r1(ib))*t+phi_r0(ib)
  end function hcgphi
  !
  ! Hulst-Curtis-Godson temperature factor for the pressure along the
  ! water vapour path
  !
  pure real(rk8) function hcgpsi(t,ib)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: t
    integer(ik4), intent(in) :: ib
    hcgpsi = ((psi_r3(ib)*t+psi_r2(ib))*t+psi_r1(ib))*t+psi_r0(ib)
  end function hcgpsi
  !
  ! Absorptivity (lems false) or emissivity (lems true) of the band ib
  ! as U goes to infinity, function of the emission temperature only
  !
  pure real(rk8) function fasym(lems,ib,t)
    !$acc routine seq
    implicit none
    logical, intent(in) :: lems
    integer(ik4), intent(in) :: ib
    real(rk8), intent(in) :: t
    real(rk8) :: t2, t3, t4, t5
    t2 = t*t
    t3 = t2*t
    t4 = t3*t
    t5 = t4*t
    if ( lems ) then
      fasym = fet(1,ib) + fet(2,ib)*t + fet(3,ib)*t2 + &
              fet(4,ib)*t3 + fet(5,ib)*t4 + fet(6,ib)*t5
    else
      fasym = fat(1,ib) + fat(2,ib)*t + fat(3,ib)*t2 + &
              fat(4,ib)*t3 + fat(5,ib)*t4 + fat(6,ib)*t5
    end if
  end function fasym
  !
  ! Lower index and weight of the upper point of x in a table axis
  ! starting at xmin with spacing dx and nx points
  !
  pure subroutine tabidx(x,xmin,dx,nx,i,w)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: x, xmin, dx
    integer(ik4), intent(in) :: nx
    integer(ik4), intent(out) :: i
    real(rk8), intent(out) :: w
    real(rk8) :: dvar
    dvar = (x-xmin)/dx
    i = min(max(int(dvar)+1,1),nx-1)
    w = dvar - floor(dvar)
  end subroutine tabidx
  !
  ! Linear interpolation in the five dimensions of a table
  !
  pure real(rk8) function tabint(tab,ip,itp,iu,ite,irh, &
                                 wp,wtp,wu,wte,wrh) result(x)
    !$acc routine seq
    implicit none
    real(rk8), dimension(n_p,n_tp,n_u,n_te,n_rh), intent(in) :: tab
    integer(ik4), intent(in) :: ip, itp, iu, ite, irh
    real(rk8), intent(in) :: wp, wtp, wu, wte, wrh
    integer(ik4) :: l1, l2, l3, l4, l5
    real(rk8) :: w1, w2, w3, w4, w5
    x = 0.0_rk8
    do l5 = 0, 1
      w5 = (1-l5)*(1.0_rk8-wrh) + l5*wrh
      do l4 = 0, 1
        w4 = w5*((1-l4)*(1.0_rk8-wte) + l4*wte)
        do l3 = 0, 1
          w3 = w4*((1-l3)*(1.0_rk8-wu) + l3*wu)
          do l2 = 0, 1
            w2 = w3*((1-l2)*(1.0_rk8-wtp) + l2*wtp)
            do l1 = 0, 1
              w1 = w2*((1-l1)*(1.0_rk8-wp) + l1*wp)
              x = x + w1*tab(ip+l1,itp+l2,iu+l3,ite+l4,irh+l5)
            end do
          end do
        end do
      end do
    end do
  end function tabint
  !
  ! Path relative humidity over liquid water, as used for the tables:
  ! path specific humidity qpath at the path temperature tp (K) and
  ! the path pressure pp (Pa)
  !
  pure real(rk8) function h2orh(qpath,tp,pp) result(rh)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: qpath, tp, pp
    real(rk8) :: qs
    qs = real(pfqsatl(real(tp,rkx),real(pp,rkx)),rk8)
    rh = min(max(qpath/qs,min_rh_h2o),max_rh_h2o)
  end function h2orh
  !
  ! Water vapour absorptivity (lems false) or emissivity (lems true) of
  ! a non adjacent path from the tables: hnw non window, hw window.
  !
  ! ub1, ub2       - Hulst-Curtis-Godson effective U in the two bands
  ! pnewb1, pnewb2 - Hulst-Curtis-Godson effective P/P0 in the two bands
  ! uch2o          - U for the window self continuum
  ! tp             - Path temperature (within the table range)
  ! te             - Emission temperature
  ! rh             - Path relative humidity (within the table range)
  !
  pure subroutine h2otab(lems,ub1,ub2,pnewb1,pnewb2,uch2o,tp,te,rh,hnw,hw)
    !$acc routine seq
    implicit none
    logical, intent(in) :: lems
    real(rk8), intent(in) :: ub1, ub2, pnewb1, pnewb2, uch2o, tp, te, rh
    real(rk8), intent(out) :: hnw, hw
    integer(ik4) :: ip, itp, iu, ite, irh, iuc
    real(rk8) :: wp, wtp, wu, wte, wrh, wuc, uvar, xstar, lstar, cstar
    call tabidx(tp,min_tp_h2o,dtp_h2o,n_tp,itp,wtp)
    call tabidx(min(max(te-tp,min_te_h2o),max_te_h2o), &
                min_te_h2o,dte_h2o,n_te,ite,wte)
    call tabidx(rh,min_rh_h2o,drh_h2o,n_rh,irh,wrh)
    !
    ! Non window: 0-800 and 1200-2200 cm-1
    !
    uvar = ub1*fdif
    call tabidx(min(log10(max(uvar,min_u_h2o)),max_lu_h2o), &
                min_lu_h2o,dlu_h2o,n_u,iu,wu)
    call tabidx(min(log10(max(pnewb1,min_p_h2o)),max_lp_h2o), &
                min_lp_h2o,dlp_h2o,n_p,ip,wp)
    if ( lems ) then
      xstar = tabint(eh2onw,ip,itp,iu,ite,irh,wp,wtp,wu,wte,wrh)
    else
      xstar = tabint(ah2onw,ip,itp,iu,ite,irh,wp,wtp,wu,wte,wrh)
    end if
    hnw = min(max(fasym(lems,1,te)*xstar,0.0_rk8),1.0_rk8)
    ! Linear limit below the minimum U
    if ( uvar < min_u_h2o ) hnw = hnw*uvar/min_u_h2o
    !
    ! Window: 800-1200 cm-1, line and self continuum transmissions
    !
    uvar = ub2*fdif
    call tabidx(min(log10(max(uvar,min_u_h2o)),max_lu_h2o), &
                min_lu_h2o,dlu_h2o,n_u,iu,wu)
    call tabidx(min(log10(max(pnewb2,min_p_h2o)),max_lp_h2o), &
                min_lp_h2o,dlp_h2o,n_p,ip,wp)
    call tabidx(min(log10(max(uch2o*fdif,min_u_h2o)),max_lu_h2o), &
                min_lu_h2o,dlu_h2o,n_u,iuc,wuc)
    if ( lems ) then
      lstar = tabint(ln_eh2ow,ip,itp,iu,ite,irh,wp,wtp,wu,wte,wrh)
      cstar = tabint(cn_eh2ow,ip,itp,iuc,ite,irh,wp,wtp,wuc,wte,wrh)
    else
      lstar = tabint(ln_ah2ow,ip,itp,iu,ite,irh,wp,wtp,wu,wte,wrh)
      cstar = tabint(cn_ah2ow,ip,itp,iuc,ite,irh,wp,wtp,wuc,wte,wrh)
    end if
    hw = min(max(fasym(lems,2,te)*(1.0_rk8-lstar*cstar), &
                 0.0_rk8),1.0_rk8)
    if ( uvar < min_u_h2o ) hw = hw*uvar/min_u_h2o
  end subroutine h2otab
  !
  ! Water vapour absorptivity of a sub-layer of the nearest layer from
  ! the tables (no Hulst-Curtis-Godson scaling): hnw non window, hw
  ! window. u is the pressure weighted path, pnew the path P/P0.
  !
  pure subroutine h2otabnxt(u,pnew,tp,te,rh,hnw,hw)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: u, pnew, tp, te, rh
    real(rk8), intent(out) :: hnw, hw
    integer(ik4) :: ip, itp, iu, ite, irh
    real(rk8) :: wp, wtp, wu, wte, wrh, uvar, xstar
    uvar = u*fdif
    call tabidx(min(log10(max(uvar,min_u_h2o)),max_lu_h2o), &
                min_lu_h2o,dlu_h2o,n_u,iu,wu)
    call tabidx(min(log10(max(pnew,min_p_h2o)),max_lp_h2o), &
                min_lp_h2o,dlp_h2o,n_p,ip,wp)
    call tabidx(tp,min_tp_h2o,dtp_h2o,n_tp,itp,wtp)
    call tabidx(min(max(te-tp,min_te_h2o),max_te_h2o), &
                min_te_h2o,dte_h2o,n_te,ite,wte)
    call tabidx(rh,min_rh_h2o,drh_h2o,n_rh,irh,wrh)
    xstar = tabint(ah2onw,ip,itp,iu,ite,irh,wp,wtp,wu,wte,wrh)
    hnw = min(max(fasym(.false.,1,te)*xstar,0.0_rk8),1.0_rk8)
    if ( uvar < min_u_h2o ) hnw = hnw*uvar/min_u_h2o
    xstar = tabint(ah2ow,ip,itp,iu,ite,irh,wp,wtp,wu,wte,wrh)
    hw = min(max(fasym(.false.,2,te)*xstar,0.0_rk8),1.0_rk8)
    if ( uvar < min_u_h2o ) hw = hw*uvar/min_u_h2o
  end subroutine h2otabnxt
  !
  !----------------------------------------------------------------------
  ! Calculate absorptivity for non nearest layers for CH4, N2O, CFC11 and
  ! CFC12.
  !
  !             Coded by J.T. Kiehl November 21, 1994
  !-----------------------------------------------------------------------
  !
  !------------------------------Arguments--------------------------------
  ! tpnm    - interface pressures total path
  ! to3co2  - pressure weighted temperature
  ! ds2c    - continuum path length
  ! duptyp  - p-type path length
  ! du1     - cfc11 path length
  ! du2     - cfc12 path length
  ! duch4   - ch4 path length
  ! dbetac  - ch4 pressure factor
  ! du01    - n2o path length
  ! du11    - n2o path length
  ! dbeta01 - n2o pressure factor
  ! dbeta11 -        "
  ! duco21  - co2 path length
  ! duco22  -       "
  ! duco23  -       "
  ! duco11  - co2 path length
  ! duco12  -       "
  ! duco13  -       "
  ! dw      - h2o path length
  ! pnew    - pressure
  ! dplh2o  - p squared h2o path length
  ! abplnk1 - Planck factor
  ! tco2    - co2 transmission factor
  ! th2o    - h2o transmission factor
  ! to3     - o3 transmission factor
  !
  !------------------------------Output Value-------------------------
  !
  ! abstrc  - total trace gas absorptivity
  !
  !-------------------------------------------------------------------
  !
  pure real(rk8) function trcab(tpnm,ds2c,duptyp,du1,du2,duch4,dbetac,  &
      du01,du11,dbeta01,dbeta11,duco11,duco12,duco13,duco21,duco22,     &
      duco23,dw,pnew,to3co2,dplh2o,tco2,th2o,to3,abplnk1) result(abstrc)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: tpnm, ds2c, duptyp, du1, du2
    real(rk8), intent(in) :: duch4, dbetac, du01, du11
    real(rk8), intent(in) :: dbeta01, dbeta11
    real(rk8), intent(in) :: duco11, duco12, duco13
    real(rk8), intent(in) :: duco21, duco22, duco23
    real(rk8), intent(in) :: to3co2, dw, pnew, dplh2o
    real(rk8), intent(in) :: tco2, th2o, to3
    real(rk8), dimension(nlwspi), intent(in) :: abplnk1
    !
    !-----------------------------------------------------------------------
    !
    ! sqti    - square root of mean temp
    ! acfc1   - cfc11 absorptivity 798 cm-1
    ! acfc2   - cfc11 absorptivity 846 cm-1
    ! acfc3   - cfc11 absorptivity 933 cm-1
    ! acfc4   - cfc11 absorptivity 1085 cm-1
    ! acfc5   - cfc12 absorptivity 889 cm-1
    ! acfc6   - cfc12 absorptivity 923 cm-1
    ! acfc7   - cfc12 absorptivity 1102 cm-1
    ! acfc8   - cfc12 absorptivity 1161 cm-1
    ! an2o1   - absorptivity of 1285 cm-1 n2o band
    ! du02    - n2o path length
    ! dbeta02 - n2o pressure factor
    ! an2o2   - absorptivity of 589 cm-1 n2o band
    ! du03    - n2o path length
    ! dbeta03 - n2o pressure factor
    ! an2o3   - absorptivity of 1168 cm-1 n2o band
    ! ach4    - absorptivity of 1306 cm-1 ch4 band
    ! aco21   - absorptivity of 1064 cm-1 band
    ! aco22   - absorptivity of 961 cm-1 band
    ! dbetc1  - co2 pressure factor
    ! dbetc2  - co2 pressure factor
    ! tt      - temp. factor for h2o overlap factor
    ! psi1    -                 "
    ! phi1    -                 "
    ! p1      - h2o overlap factor
    ! w1      -        "
    ! tw      - h2o transmission factor
    ! g1      -         "
    ! g2      -         "
    ! g3      -         "
    ! g4      -         "
    ! ab      - h2o temp. factor
    ! bb      -         "
    ! abp     -         "
    ! bbp     -         "
    ! tcfc3   - transmission for cfc11 band
    ! tcfc4   - transmission for cfc11 band
    ! tcfc6   - transmission for cfc12 band
    ! tcfc7   - transmission for cfc12 band
    ! tcfc8   - transmission for cfc12 band
    ! tlw     - h2o transmission
    ! tch4    - ch4 transmission
    !
    !-----------------------------------------------------------------------
    !
    real(rk8) :: acfc1, acfc2, acfc3, acfc4, acfc5, acfc6, acfc7, &
      acfc8, ach4, aco21, aco22, an2o1, an2o2, an2o3, dbeta02,   &
      dbeta03, dbetc1, dbetc2, du02, du12, du03, p1, phi1, psi1 ,&
      tcfc3, tcfc4, tcfc6, tcfc7, tcfc8, tch4, tlw, w1, sqti, tt
    real(rk8), dimension(6) :: tw
    integer(ik4) :: l

    sqti = sqrt(to3co2)
    ! h2o transmission
    tt = abs(to3co2-250.0_rk8)
    do l = 1, 6
      psi1 = exp(abp(l)*tt+bbp(l)*tt*tt)
      phi1 = exp(ab(l)*tt+bb(l)*tt*tt)
      p1 = pnew*(psi1/phi1)/sslp
      w1 = dw*phi1
      tw(l) = exp(-g1(l)*p1*(sqrt(1.0_rk8+g2(l)*(w1/p1)) - &
                   1.0_rk8)-g3(l)*ds2c-g4(l)*duptyp)
    end do
    ! cfc transmissions
    tcfc3 = exp(-175.005_rk8*du1)
    tcfc4 = exp(-1202.18_rk8*du1)
    tcfc6 = exp(-5786.73_rk8*du2)
    tcfc7 = exp(-2873.51_rk8*du2)
    tcfc8 = exp(-2085.59_rk8*du2)
    ! Absorptivity for CFC11 bands
    acfc1 = 50.0_rk8*(1.0_rk8-exp(-54.09_rk8*du1))*tw(1)*abplnk1(7)
    acfc2 = 60.0_rk8*(1.0_rk8-exp(-5130.03_rk8*du1))*tw(2)*abplnk1(8)
    acfc3 = 60.0_rk8*(1.0_rk8-tcfc3)*tw(4)*tcfc6*abplnk1(9)
    acfc4 = 100.0_rk8*(1.0_rk8-tcfc4)*tw(5)*abplnk1(10)
    ! Absorptivity for CFC12 bands
    acfc5 = 45.0_rk8*(1.0_rk8-exp(-1272.35_rk8*du2))*tw(3)*abplnk1(11)
    acfc6 = 50.0_rk8*(1.0_rk8-tcfc6)*tw(4)*abplnk1(12)
    acfc7 = 80.0_rk8*(1.0_rk8-tcfc7)*tw(5)*tcfc4*abplnk1(13)
    acfc8 = 70.0_rk8*(1.0_rk8-tcfc8)*tw(6)*abplnk1(14)
    ! Emissivity for CH4 band 1306 cm-1
    tlw = exp(-1.0_rk8*sqrt(dplh2o))
    ach4 = 6.00444_rk8*sqti*log(1.0_rk8+func(duch4,dbetac))*tlw*abplnk1(3)
    tch4 = 1.0_rk8/(1.0_rk8+0.02_rk8*func(duch4,dbetac))
    ! Absorptivity for N2O bands
    ! 1285 cm-1 band
    an2o1 = 2.35558_rk8*sqti * log(1.0_rk8+func(du01,dbeta01) + &
            func(du11,dbeta11)) * tlw*tch4*abplnk1(4)
    du02 = 0.100090_rk8*du01
    du12 = 0.0992746_rk8*du11
    dbeta02 = 0.964282_rk8*dbeta01
    ! 589 cm-1 band
    an2o2 = 2.65581_rk8*sqti * log(1.0_rk8+func(du02,dbeta02) + &
            func(du12,dbeta02))*th2o*tco2*abplnk1(5)
    du03 = 0.0333767_rk8*du01
    dbeta03 = 0.982143_rk8*dbeta01
    ! 1168 cm-1 band
    an2o3 = 2.54034_rk8*sqti*log(1.0_rk8+func(du03,dbeta03)) * &
            tw(6)*tcfc8*abplnk1(6)
    ! Emissivity for 1064 cm-1 band of CO2
    dbetc1 = 2.97558_rk8*tpnm/(2.0_rk8*sslp*sqti)
    dbetc2 = 2.0_rk8*dbetc1
    aco21 = 3.7571_rk8*sqti * &
            log(1.0_rk8+func(duco11,dbetc1)+func(duco12,dbetc2) + &
            func(duco13,dbetc2))*to3*tw(5)*tcfc4*tcfc7*abplnk1(2)
    ! Emissivity for 961 cm-1 band
    aco22 = 3.8443_rk8*sqti * &
            log(1.0_rk8+func(duco21,dbetc1)+func(duco22,dbetc1) + &
            func(duco23,dbetc2))*tw(4)*tcfc3*tcfc6*abplnk1(1)
    ! total trace gas absorptivity
    abstrc = acfc1 + acfc2 + acfc3 + acfc4 + acfc5 + acfc6 +  &
             acfc7 + acfc8 + an2o1 + an2o2 + an2o3 + ach4 +   &
             aco21 + aco22
  end function trcab
  !
  !----------------------------------------------------------------------
  ! Calculate nearest layer absorptivity due to CH4, N2O, CFC11 and CFC12
  !
  !         Coded by J.T. Kiehl November 21, 1994
  !-----------------------------------------------------------------------
  !
  !------------------------------Arguments--------------------------------
  !
  ! tbar    - pressure weighted temperature
  ! dw      - h2o path length
  ! pnew    - pressure factor
  ! tco2    - co2 transmission
  ! th2o    - h2o transmission
  ! to3     - o3 transmission
  ! up2     - p squared path length
  ! pinpl   - pressure factor for subdivided layer
  ! winpl   - fractional path length
  ! ds2c    - h2o continuum factor
  ! duptype - p-type path length
  ! du1     - cfc11 path length
  ! du2     - cfc12 path length
  ! duch4   - ch4 path length
  ! du01    - n2o path length
  ! du11    - n2o path length
  ! duco11  - co2 path length
  ! duco12  -       "
  ! duco13  -       "
  ! duco21  - co2 path length
  ! duco22  -       "
  ! duco23  -       "
  ! bplnk   - weighted Planck function for absorptivity
  !
  !------------------------------Output Value-------------------------
  !
  ! abstrc - total trace gas absorptivity
  !
  !-------------------------------------------------------------------
  !
  pure real(rk8) function trcabn(tbar,dw,pnew,tco2,th2o,to3,up2,     &
      pinpl,winpl,ds2c,duptyp,du1,du2,duch4,du01,du11,duco11,duco12, &
      duco13,duco21,duco22,duco23,bplnk) result(abstrc)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: tbar, dw, pnew, tco2, th2o, to3, up2
    real(rk8), intent(in) :: winpl, pinpl, ds2c, duptyp, du1, du2
    real(rk8), intent(in) :: duch4, du01, du11, duco11, duco12
    real(rk8), intent(in) :: duco13, duco21, duco22, duco23
    real(rk8), dimension(nlwspi), intent(in) :: bplnk
    !
    ! sqti    - square root of mean temp
    ! rsqti   - reciprocal of sqti
    ! acfc1   - absorptivity of cfc11 798 cm-1 band
    ! acfc2   - absorptivity of cfc11 846 cm-1 band
    ! acfc3   - absorptivity of cfc11 933 cm-1 band
    ! acfc4   - absorptivity of cfc11 1085 cm-1 band
    ! acfc5   - absorptivity of cfc11 889 cm-1 band
    ! acfc6   - absorptivity of cfc11 923 cm-1 band
    ! acfc7   - absorptivity of cfc11 1102 cm-1 band
    ! acfc8   - absorptivity of cfc11 1161 cm-1 band
    ! dbeta01 - n2o pressure factors
    ! dbeta11 -        "
    ! an2o1   - absorptivity of the 1285 cm-1 n2o band
    ! du02    - n2o path length
    ! dbeta02 - n2o pressure factor
    ! an2o2   - absorptivity of the 589 cm-1 n2o band
    ! du03    - n2o path length
    ! dbeta03 - n2o pressure factor
    ! an2o3   - absorptivity of the 1168 cm-1 n2o band
    ! dbetac  - ch4 pressure factor
    ! ach4    - absorptivity of the 1306 cm-1 ch4 band
    ! dbetc1 -  co2 pressure factor
    ! dbetc2 -  co2 pressure factor
    ! aco21  -  absorptivity of the 1064 cm-1 co2 band
    ! aco22  -  absorptivity of the 961 cm-1 co2 band
    ! tt     -  temp. factor for h2o overlap
    ! psi1   -           "
    ! phi1   -           "
    ! p1     -  factor for h2o overlap
    ! w1     -           "
    ! ds2c   -  continuum path length
    ! duptyp -  p-type path length
    ! tw     -  h2o transmission overlap
    ! g1     -  h2o overlap factor
    ! g2     -          "
    ! g3     -          "
    ! g4     -          "
    ! ab     -  h2o temp. factor
    ! bb     -          "
    ! abp    -          "
    ! bbp    -          "
    ! tcfc3  -  transmission of cfc11 band
    ! tcfc4  -  transmission of cfc11 band
    ! tcfc6  -  transmission of cfc12 band
    ! tcfc7  -          "
    ! tcfc8  -          "
    ! tlw    -  h2o transmission
    ! tch4   -  ch4 transmission
    !
    real(rk8) :: acfc1, acfc2, acfc3, acfc4, acfc5, acfc6, acfc7 ,&
      acfc8, ach4, aco21, aco22, an2o1, an2o2, an2o3, dbeta01,  &
      dbeta02, dbeta03, dbeta11, dbetac, dbetc1, dbetc2, du02,   &
      du03, p1, phi1, psi1, tcfc3, tcfc4, tcfc6, tcfc7, tcfc8, &
      tch4, tlw, w1, rsqti, sqti, tt, du12
    real(rk8), dimension(6) :: tw
    integer(ik4) :: l

    sqti = sqrt(tbar)
    rsqti = 1.0_rk8/sqti
    ! h2o transmission
    tt = abs(tbar-250.0_rk8)
    do l = 1, 6
      psi1 = exp(abp(l)*tt+bbp(l)*tt*tt)
      phi1 = exp(ab(l)*tt+bb(l)*tt*tt)
      p1 = pnew*(psi1/phi1)/sslp
      w1 = dw*winpl*phi1
      tw(l) = exp(-g1(l)*p1*(sqrt(1.0_rk8+g2(l)*(w1/p1))-1.0_rk8)-g3(l) * &
                   ds2c-g4(l)*duptyp)
    end do
    ! cfc transmissions
    tcfc3 = exp(-175.005_rk8*du1)
    tcfc4 = exp(-1202.18_rk8*du1)
    tcfc6 = exp(-5786.73_rk8*du2)
    tcfc7 = exp(-2873.51_rk8*du2)
    tcfc8 = exp(-2085.59_rk8*du2)
    ! Absorptivity for CFC11 bands
    acfc1 = 50.0_rk8*(1.0_rk8-exp(-54.09_rk8*du1))*tw(1)*bplnk(7)
    acfc2 = 60.0_rk8*(1.0_rk8-exp(-5130.03_rk8*du1))*tw(2)*bplnk(8)
    acfc3 = 60.0_rk8*(1.0_rk8-tcfc3)*tw(4)*tcfc6*bplnk(9)
    acfc4 = 100.0_rk8*(1.0_rk8-tcfc4)*tw(5)*bplnk(10)
    ! Absorptivity for CFC12 bands
    acfc5 = 45.0_rk8*(1.0_rk8-exp(-1272.35_rk8*du2))*tw(3)*bplnk(11)
    acfc6 = 50.0_rk8*(1.0_rk8-tcfc6)*tw(4)*bplnk(12)
    acfc7 = 80.0_rk8*(1.0_rk8-tcfc7)*tw(5)*tcfc4*bplnk(13)
    acfc8 = 70.0_rk8*(1.0_rk8-tcfc8)*tw(6)*bplnk(14)
    ! Emissivity for CH4 band 1306 cm-1
    tlw = exp(-1.0_rk8*sqrt(up2))
    dbetac = 2.94449_rk8*pinpl*rsqti/sslp
    ach4 = 6.00444_rk8*sqti*log(1.0_rk8+func(duch4,dbetac))*tlw*bplnk(3)
    tch4 = 1.0_rk8/(1.0_rk8+0.02_rk8*func(duch4,dbetac))
    ! Absorptivity for N2O bands
    dbeta01 = 19.399_rk8*pinpl*rsqti/sslp
    dbeta11 = dbeta01
    ! 1285 cm-1 band
    an2o1 = 2.35558_rk8*sqti * &
            log(1.0_rk8+func(du01,dbeta01)+func(du11,dbeta11)) * &
            tlw*tch4*bplnk(4)
    du02 = 0.100090_rk8*du01
    du12 = 0.0992746_rk8*du11
    dbeta02 = 0.964282_rk8*dbeta01
    ! 589 cm-1 band
    an2o2 = 2.65581_rk8*sqti * &
            log(1.0_rk8+func(du02,dbeta02)+func(du12,dbeta02)) * &
            tco2*th2o*bplnk(5)
    du03 = 0.0333767_rk8*du01
    dbeta03 = 0.982143_rk8*dbeta01
    ! 1168 cm-1 band
    an2o3 = 2.54034_rk8*sqti*log(1.0_rk8+func(du03,dbeta03))*tw(6) * &
            tcfc8*bplnk(6)
    ! Emissivity for 1064 cm-1 band of CO2
    dbetc1 = 2.97558_rk8*pinpl*rsqti/sslp
    dbetc2 = 2.0_rk8*dbetc1
    aco21 = 3.7571_rk8*sqti * &
            log(1.0_rk8+func(duco11,dbetc1)+func(duco12,dbetc2) + &
            func(duco13,dbetc2))*to3*tw(5)*tcfc4*tcfc7*bplnk(2)
    ! Emissivity for 961 cm-1 band of co2
    aco22 = 3.8443_rk8*sqti * &
            log(1.0_rk8+func(duco21,dbetc1)+func(duco22,dbetc1) + &
            func(duco23,dbetc2))*tw(4)*tcfc3*tcfc6*bplnk(1)
    ! total trace gas absorptivity
    abstrc = acfc1 + acfc2 + acfc3 + acfc4 + acfc5 + acfc6 + &
             acfc7 + acfc8 + an2o1 + an2o2 + an2o3 + ach4 +  &
             aco21 + aco22
  end function trcabn
  !
  !----------------------------------------------------------------------
  !  Calculate emissivity for CH4, N2O, CFC11 and CFC12 bands.
  !            Coded by J.T. Kiehl November 21, 1994
  !-----------------------------------------------------------------------
  !
  !------------------------------Arguments--------------------------------
  !
  ! co2t   - pressure weighted temperature
  ! pnm    - interface pressure
  ! ucfc11 - CFC11 path length
  ! ucfc12 - CFC12 path length
  ! un2o0  - N2O path length
  ! un2o1  - N2O path length (hot band)
  ! bn2o0  - pressure factor for n2o
  ! bn2o1  - pressure factor for n2o
  ! uch4   - CH4 path length
  ! bch4   - pressure factor for ch4
  ! uco211 - CO2 9.4 micron band path length
  ! uco212 - CO2 9.4 micron band path length
  ! uco213 - CO2 9.4 micron band path length
  ! uco221 - CO2 10.4 micron band path length
  ! uco222 - CO2 10.4 micron band path length
  ! uco223 - CO2 10.4 micron band path length
  ! uptype - continuum path length
  ! w      - h2o path length
  ! s2c    - h2o continuum path length
  ! up2    - pressure squared h2o path length
  ! emplnk - emissivity Planck factor
  ! th2o   - water vapor overlap factor
  ! tco2   - co2 overlap factor
  ! to3    - o3 overlap factor
  !
  !------------------------------Output Value-------------------------
  !
  ! emstrc - total trace gas emissivity
  !
  !-------------------------------------------------------------------
  !
  pure real(rk8) function trcems(co2t,pnm,ucfc11,ucfc12,un2o0,un2o1,  &
     bn2o0,bn2o1,uch4,bch4,uco211,uco212,uco213,uco221,uco222,uco223, &
     uptype,w,s2c,up2,emplnk,th2o,tco2,to3) result(emstrc)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: bn2o0, bn2o1
    real(rk8), intent(in) :: un2o0, un2o1
    real(rk8), intent(in) :: bch4, uch4, co2t
    real(rk8), intent(in) :: pnm, s2c
    real(rk8), intent(in) :: ucfc11, ucfc12
    real(rk8), intent(in) :: uco211, uco212
    real(rk8), intent(in) :: uco213, uco221
    real(rk8), intent(in) :: uco222, uco223
    real(rk8), intent(in) :: tco2, th2o, to3, up2
    real(rk8), intent(in) :: uptype, w
    real(rk8), dimension(14), intent(in) :: emplnk
    !
    ! sqti   - square root of mean temp
    ! ecfc1  - emissivity of cfc11 798 cm-1 band
    ! ecfc2  -     "      "    "   846 cm-1 band
    ! ecfc3  -     "      "    "   933 cm-1 band
    ! ecfc4  -     "      "    "   1085 cm-1 band
    ! ecfc5  -     "      "  cfc12 889 cm-1 band
    ! ecfc6  -     "      "    "   923 cm-1 band
    ! ecfc7  -     "      "    "   1102 cm-1 band
    ! ecfc8  -     "      "    "   1161 cm-1 band
    ! u01    - n2o path length
    ! u11    - n2o path length
    ! beta01 - n2o pressure factor
    ! beta11 - n2o pressure factor
    ! en2o1  - emissivity of the 1285 cm-1 N2O band
    ! u02    - n2o path length
    ! u12    - n2o path length
    ! beta02 - n2o pressure factor
    ! en2o2  - emissivity of the 589 cm-1 N2O band
    ! u03    - n2o path length
    ! beta03 - n2o pressure factor
    ! en2o3  - emissivity of the 1168 cm-1 N2O band
    ! betac  - ch4 pressure factor
    ! ech4   - emissivity of 1306 cm-1 CH4 band
    ! betac1 - co2 pressure factor
    ! betac2 - co2 pressure factor
    ! eco21  - emissivity of 1064 cm-1 CO2 band
    ! eco22  - emissivity of 961 cm-1 CO2 band
    ! tt     - temp. factor for h2o overlap factor
    ! psi1   - narrow band h2o temp. factor
    ! phi1   -            "
    ! p1     - h2o line overlap factor
    ! w1     -          "
    ! tw     - h2o transmission overlap
    ! g1     - h2o overlap factor
    ! g2     -          "
    ! g3     -          "
    ! g4     -          "
    ! ab     -          "
    ! bb     -          "
    ! abp    -          "
    ! bbp    -          "
    ! tcfc3  - transmission for cfc11 band
    ! tcfc4  -         "
    ! tcfc6  - transmission for cfc12 band
    ! tcfc7  -          "
    ! tcfc8  -          "
    ! tlw    - h2o overlap factor
    ! tch4   - ch4 overlap factor
    !
    real(rk8) :: beta01, beta02, beta03, beta11, betac, sqti, tt, &
                 betac1, betac2, ecfc1, ecfc2, ecfc3, ecfc4,       &
                 ecfc5, ecfc6, ecfc7, ecfc8, ech4, eco21, eco22,  &
                 en2o1, en2o2, en2o3, p1, phi1, psi1, tcfc3,      &
                 tcfc4, tcfc6, tcfc7, tcfc8, tch4, tlw, u01,      &
                 u02, u03, u11, u12, w1
    real(rk8), dimension(6) :: tw
    integer(ik4) :: l

    sqti = sqrt(co2t)
    ! Transmission for h2o
    tt = abs(co2t-250.0_rk8)
    ! transmission due to cfc bands
    do l = 1, 6
      psi1 = exp(abp(l)*tt+bbp(l)*tt*tt)
      phi1 = exp(ab(l)*tt+bb(l)*tt*tt)
      p1 = pnm*(psi1/phi1)/sslp
      w1 = w*phi1
      tw(l) = exp(-g1(l)*p1*(sqrt(1.0_rk8+g2(l)*(w1/p1)) - &
              1.0_rk8)-g3(l)*s2c-g4(l)*uptype)
    end do
    tcfc3 = exp(-175.005_rk8*ucfc11)
    tcfc4 = exp(-1202.18_rk8*ucfc11)
    tcfc6 = exp(-5786.73_rk8*ucfc12)
    tcfc7 = exp(-2873.51_rk8*ucfc12)
    tcfc8 = exp(-2085.59_rk8*ucfc12)
    ! Emissivity for CFC11 bands
    ecfc1 = 50.0_rk8*(1.0_rk8-exp(-54.09_rk8*ucfc11))*tw(1)*emplnk(7)
    ecfc2 = 60.0_rk8*(1.0_rk8-exp(-5130.03_rk8*ucfc11))*tw(2)*emplnk(8)
    ecfc3 = 60.0_rk8*(1.0_rk8-tcfc3)*tw(4)*tcfc6*emplnk(9)
    ecfc4 = 100.0_rk8*(1.0_rk8-tcfc4)*tw(5)*emplnk(10)
    ! Emissivity for CFC12 bands
    ecfc5 = 45.0_rk8*(1.0_rk8-exp(-1272.35_rk8*ucfc12))*tw(3)*emplnk(11)
    ecfc6 = 50.0_rk8*(1.0_rk8-tcfc6)*tw(4)*emplnk(12)
    ecfc7 = 80.0_rk8*(1.0_rk8-tcfc7)*tw(5)*tcfc4*emplnk(13)
    ecfc8 = 70.0_rk8*(1.0_rk8-tcfc8)*tw(6)*emplnk(14)
    ! Emissivity for CH4 band 1306 cm-1
    tlw = exp(-1.0_rk8*sqrt(up2))
    betac = bch4/uch4
    ech4 = 6.00444_rk8*sqti*log(1.0_rk8+func(uch4,betac))*tlw*emplnk(3)
    tch4 = 1.0_rk8/(1.0_rk8+0.02_rk8*func(uch4,betac))
    ! Emissivity for N2O bands
    u01 = un2o0
    u11 = un2o1
    beta01 = bn2o0/un2o0
    beta11 = bn2o1/un2o1
    ! 1285 cm-1 band
    en2o1 = 2.35558_rk8*sqti * &
           log(1.0_rk8+func(u01,beta01)+func(u11,beta11))*tlw*tch4*emplnk(4)
    u02 = 0.100090_rk8*u01
    u12 = 0.0992746_rk8*u11
    beta02 = 0.964282_rk8*beta01
    ! 589 cm-1 band
    en2o2 = 2.65581_rk8*sqti * &
            log(1.0_rk8+func(u02,beta02)+func(u12,beta02))*tco2 * &
            th2o*emplnk(5)
    u03 = 0.0333767_rk8*u01
    beta03 = 0.982143_rk8*beta01
    ! 1168 cm-1 band
    en2o3 = 2.54034_rk8*sqti*log(1.0_rk8+func(u03,beta03))*tw(6)*tcfc8*emplnk(6)
    ! Emissivity for 1064 cm-1 band of CO2
    betac1 = 2.97558_rk8*pnm/(sslp*sqti)
    betac2 = 2.0_rk8*betac1
    eco21 = 3.7571_rk8*sqti * &
            log(1.0_rk8+func(uco211,betac1) + func(uco212,betac2) + &
                func(uco213,betac2))*to3*tw(5)*tcfc4*tcfc7*emplnk(2)
    ! Emissivity for 961 cm-1 band
    eco22 = 3.8443_rk8*sqti * &
            log(1.0_rk8+func(uco221,betac1) + func(uco222,betac1) +  &
                func(uco223,betac2))*tw(4)*tcfc3*tcfc6*emplnk(1)
    ! total trace gas emissivity
    emstrc = ecfc1 + ecfc2 + ecfc3 + ecfc4 + ecfc5 + ecfc6 +  &
             ecfc7 + ecfc8 + en2o1 + en2o2 + en2o3 + ech4 +   &
             eco21 + eco22
  end function trcems

  pure real(rk8) function func(u,b)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: u, b
    func = u/sqrt(4.0_rk8+u*(1.0_rk8+1.0_rk8/b))
  end function func

  ! xalpha - Term in direct reflect and transmissivity
  pure real(rk8) function xalpha(wi,uui,gi,ei)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: wi, uui, gi, ei
    real(rk8) :: w, uu, g, e
    w = wi
    uu = uui
    g = gi
    e = ei
    xalpha = real(0.75_rk8*(w*uu)*((1.0_rk8+(g*(1.0_rk8-w))) / &
                  (1.0_rk8-((e*e)*(uu*uu)))),rk8)
  end function xalpha

  ! xgamma - Term in direct reflect and transmissivity
  pure real(rk8) function xgamma(wi,uui,gi,ei)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: wi, uui, gi, ei
    real(rk8) :: w, uu, g, e
    w = wi
    uu = uui
    g = gi
    e = ei
    xgamma = real((w*0.5_rk8)*((3.0_rk8*g*(1.0_rk8-w)*(uu*uu)+1.0_rk8) / &
                               (1.0_rk8-((e*e)*(uu*uu)))),rk8)
  end function xgamma

  ! el - Term in xalpha,xgamma,f_n,f_u
  pure real(rk8) function el(wi,gi)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: wi, gi
    real(rk8) :: w, g
    w = wi
    g = gi
    el = real(sqrt(3.0_rk8*(1.0_rk8-w)*(1.0_rk8-w*g)),rk8)
  end function el

  ! taus - Scaled extinction optical depth
  pure real(rk8) function taus(wi,fi,ti)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: wi, fi, ti
    real(rk8) :: w, f, t
    w = wi
    f = fi
    t = ti
    taus = real((1.0_rk8-w*f)*t,rk8)
  end function taus

  ! omgs - Scaled single particle scattering albedo
  pure real(rk8) function omgs(wi,fi)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: wi, fi
    real(rk8) :: w, f
    w = wi
    f = fi
    ! Added here the limit for a quick fix for gfortran...
    omgs = real(min(((1.0_rk8-f)*w)/(1.0_rk8-w*f),0.999999_rk8),rk8)
  end function omgs

  ! asys - Scaled asymmetry parameter
  pure real(rk8) function asys(gi,fi)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: gi, fi
    real(rk8) :: g, f
    g = gi
    f = fi
    asys = real((g-f)/(1.0_rk8-f),rk8)
  end function asys

  ! f_u - Term in diffuse reflect and transmissivity
  pure real(rk8) function f_u(wi,gi,ei)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: wi, gi, ei
    real(rk8) :: w, g, e
    w = wi
    g = gi
    e = ei
    f_u = real(1.50_rk8*(1.0_rk8-w*g)/e,rk8)
  end function f_u

  ! f_n - Term in diffuse reflect and transmissivity
  pure real(rk8) function f_n(uui,eti)
    !$acc routine seq
    implicit none
    real(rk8), intent(in) :: uui, eti
    real(rk8) :: uu, et
    uu = uui
    et = eti
    f_n = real(((uu+1.0_rk8)*(uu+1.0_rk8)/et) - &
               ((uu-1.0_rk8)*(uu-1.0_rk8)*et),rk8)
  end function f_n

  ! dbvt - Planck fnctn tmp derivative for o3
  pure real(rk8) function dbvt(ti)
    !$acc routine seq
    ! Derivative of planck function at 9.6 micro-meter wavelength
    implicit none
    real(rk8), intent(in) :: ti
    real(rk8) :: t
    t = ti
    dbvt = real((-2.8911366682e-4_rk8 + &
           (2.3771251896e-6_rk8+1.1305188929e-10_rk8*t)*t) /  &
           (1.0_rk8+(-6.1364820707e-3_rk8+1.5550319767e-5_rk8*t)*t),rk8)
  end function dbvt

  pure real(rk8) function fo3(uxi,vxi)
    !$acc routine seq
    ! an absorption function factor
    implicit none
    real(rk8), intent(in) :: uxi, vxi
    real(rk8) :: ux, vx
    ux = uxi
    vx = vxi
    fo3 = real(ux/sqrt(4.0_rk8+ux*(1.0_rk8+vx)),rk8)
  end function fo3
  !
  !-----------------------------------------------------------------------
  !
  ! Initialize various constants for radiation scheme; note that
  ! the radiation scheme uses cgs units.
  !
  !-----------------------------------------------------------------------
  !
  ! RegCM : constants not here moved in mod_constants, GHG gases from CMIP
  !
  ! Input
  !   lat      - Latitude
  !   iyear    - year YYYY
  !   imonth   - Month 1-12
  !
  ! Output
  !
  !   ALL PROFILES FOR NOW HAVE SAME VALUE EVERY LEVEL (Step for CMIP7)
  !
  !   co2      - Carbon dioxide mass mixing ratio profile
  !   ch4      - Methane mass mixing ratio profile
  !   n2o      - nitrous oxide mass mixing ratio profile
  !   cfc11    - CFC11 mass mixing ratio profile
  !   cfc12    - CFC11 mass mixing ratio profile
  !
  !-----------------------------------------------------------------------
  !
  subroutine radini(n1,n2,iyear,imonth,lat,co2,ch4,n2o,cfc11,cfc12)
    implicit none
    integer(ik4), intent(in) :: n1, n2, iyear, imonth
    real(rk8), dimension(n1:n2), intent(in) :: lat
    real(rk8), dimension(kz,n1:n2), intent(out) :: co2, ch4, n2o
    real(rk8), dimension(kz,n1:n2), intent(out) :: cfc11, cfc12
    real(rk8) :: val(5,n1:n2)
    integer(ik4) :: n, k
    !
    ! Set general radiation consts; convert to cgs units where
    ! appropriate.
    !
    ! Cannot be done in parallel because it requires I/O from file
    ! The I/O from file is now removed from ghgval!
    !
    do n = n1, n2
      val(1,n) = ghgval(igh_co2,iyear,imonth,lat(n))*(amco2/amd)
      val(2,n) = ghgval(igh_ch4,iyear,imonth,lat(n))*(amch4/amd)
      val(3,n) = ghgval(igh_n2o,iyear,imonth,lat(n))*(amn2o/amd)
      val(4,n) = ghgval(igh_cfc11,iyear,imonth,lat(n))*(amcfc11/amd)
      val(5,n) = ghgval(igh_cfc12,iyear,imonth,lat(n))*(amcfc12/amd)
    end do
    do concurrent (k=1:kz, n=n1:n2)
      co2(k,n) = val(1,n)
      ch4(k,n) = val(2,n)
      n2o(k,n) = val(3,n)
      cfc11(k,n) = val(4,n)
      cfc12(k,n) = val(5,n)
    end do
    !
    ! Set execution flag for aerosol and their interaction with radiation
    !
    lzero = .true.
    linteract = ( (ichem == 1 .and. idirect > 0) .or. iclimaaer >= 0 )
    if ( ichem == 1 ) then
      if ( idirect == 2 ) lzero = .false.
    end if
    if ( iclimaaer >= 0 ) then
      lzero = .false.
    end if
  end subroutine radini
  !
  !----------------------------------------------------------------------
  !   Calculate Planck factors for absorptivity and emissivity of
  !   CH4, N2O, CFC11 and CFC12
  !
  !-----------------------------------------------------------------------
  !
  ! Input arguments
  !
  ! tint    - interface temperatures
  ! tlayr   - k-1 level temperatures
  ! tplnke  - Top Layer temperature
  !
  ! output arguments
  !
  ! emplnk  - emissivity Planck factor
  ! abplnk1 - non-nearest layer Plack factor
  ! abplnk2 - nearest layer factor
  !
  subroutine trcplk(n1,n2,tint,tlayr,tplnke,emplnk,abplnk1,abplnk2)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    real(rk8), dimension(n1:n2), intent(in) :: tplnke
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: tint, tlayr
    real(rk8), dimension(nlwspi,n1:n2), intent(out) :: emplnk
    real(rk8), dimension(nlwspi,kzp1,n1:n2), intent(out) :: abplnk1, abplnk2
    !
    ! wvl   - wavelength index
    ! f1    - Planck function factor
    ! f2    -       "
    ! f3    -       "
    !
    integer(ik4) :: n, k, wvl
    !
    ! Calculate emissivity Planck factor
    !
    do concurrent ( n = n1:n2 )
      do wvl = 1, nlwspi
        emplnk(wvl,n) = f1(wvl)/(tplnke(n)**4*(exp(f3(wvl)/tplnke(n))-1.0_rk8))
      end do
      !
      ! Calculate absorptivity Planck factor for tint and tlayr temperatures
      !
      do  k = 1, kzp1
        do wvl = 1, nlwspi
          ! non-nearlest layer function
          abplnk1(wvl,k,n) = (f2(wvl)*exp(f3(wvl)/tint(k,n))) / &
                           (tint(k,n)**5*(exp(f3(wvl)/tint(k,n))-1.0_rk8)**2)
          ! nearest layer function
          abplnk2(wvl,k,n) = (f2(wvl)*exp(f3(wvl)/tlayr(k,n))) / &
                           (tlayr(k,n)**5*(exp(f3(wvl)/tlayr(k,n))-1.0_rk8)**2)
        end do
      end do
    end do
  end subroutine trcplk
  !
  !-----------------------------------------------------------------------
  !
  ! Computes the path length integrals to the model interfaces given the
  ! ozone volume mixing ratio
  !
  ! Input
  !   o3vmr - ozone volume mixing ratio
  !   pnm   - Model interface pressures (dynes/cm2)
  !
  ! Output
  !   plol  - Ozone prs weighted path length (cm)
  !   plos  - Ozone path length (cm)
  !
  !-----------------------------------------------------------------------
  !
  subroutine radoz2(n1,n2,o3vmr,pnm,plos,plol)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    real(rk8), dimension(kz,n1:n2), intent(in) :: o3vmr
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: pnm
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: plos, plol
    integer(ik4) :: n
    integer(ik4) :: k
    !
    ! Evaluate the ozone path length integrals to interfaces;
    ! factors of 0.1 and 0.01 to convert pressures from cgs to mks:
    !
    do concurrent ( n = n1:n2 )
      plos(1,n) = 0.1_rk8*cplos*o3vmr(1,n)*pnm(1,n)
      plol(1,n) = 0.01_rk8*cplol*o3vmr(1,n)*pnm(1,n)*pnm(1,n)
      do k = 2, kzp1
        plos(k,n) = plos(k-1,n) + &
             0.1_rk8*cplos*o3vmr(k-1,n)*(pnm(k,n)-pnm(k-1,n))
        plol(k,n) = plol(k-1,n) + 0.01_rk8*cplol*o3vmr(k-1,n) * &
                    (pnm(k,n)*pnm(k,n)-pnm(k-1,n)*pnm(k-1,n))
      end do
    end do
  end subroutine radoz2
  !
  !-----------------------------------------------------------------------
  !
  ! Compute temperatures and path lengths for longwave radiation
  !
  ! Input arguments
  !   ts     - Surface radiative temperature
  !   tnm    - Model level temperatures
  !   pnm    - Pressure at model interfaces (dynes/cm2)
  !   h2ommr - Model level mass mixing ratio
  !   pmln   - Ln(pmidm1)
  !   piln   - Ln(pintm1)
  !   plh2o  - Pressure weighted h2o path
  !
  ! Output arguments
  !   tint   - Layer interface temperature
  !   tint4  - Tint to the 4th power
  !   tlayr  - K-1 level temperature
  !   tlayr4 - Tlayr to the 4th power
  !   tplnka - Level temperature from interface temperatures
  !   s2t    - H2o tmp and prs wghtd path lengt
  !   s2c    - H2o continuum path length
  !   w      - H2o path length
  !   tplnke - Equal to tplnka
  !
  !-----------------------------------------------------------------------
  !
  subroutine radtpl(n1,n2,ts,tnm,pnm,h2ommr,pmln,piln,plh2o, &
                    tint,tint4,tlayr,tlayr4,tplnka,s2t,s2c,wh2op,tplnke, &
                    tcg,plh2ob,wb)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    real(rk8), dimension(n1:n2), intent(in) :: ts
    real(rk8), dimension(kz,n1:n2), intent(in) :: tnm, h2ommr, pmln
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: piln, pnm, plh2o
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: tint, tint4, tplnka
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: tlayr, tlayr4
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: s2t, s2c, wh2op
    real(rk8), dimension(n1:n2), intent(out) :: tplnke
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: tcg
    real(rk8), dimension(2,kzp1,n1:n2), intent(out) :: plh2ob, wb
    !
    ! dy     - Thickness of layer for tmp interp
    ! dpnm   - Pressure thickness of layer
    ! dpnmsq - Prs squared difference across layer
    ! rtnm   - Inverse level temperature
    !
    integer(ik4) :: n
    integer(ik4) :: k, ib
    real(rk8) :: dpnm, dpnmsq, dy, rtnm, dw, dplh2o
    !
    ! Set the top and bottom intermediate level temperatures,
    ! top level planck temperature and top layer temp**4.
    !
    ! Tint is lower interface temperature
    ! (not available for bottom layer, so use ground temperature)
    !
    do concurrent ( n = n1:n2 )
      tint(kzp1,n) = ts(n)
      tint4(kzp1,n) = tint(kzp1,n)**4
      tplnka(1,n) = tnm(1,n)
      tint(1,n) = tplnka(1,n)
      tlayr4(1,n) = tplnka(1,n)**4
      tint4(1,n) = tlayr4(1,n)
      !
      ! Intermediate level temperatures are computed using temperature
      ! at the full level below less dy*delta t,between the full level
      !
      do k = 2, kz
        dy = (piln(k,n)-pmln(k,n))/(pmln(k-1,n)-pmln(k,n))
        tint(k,n) = tnm(k,n) - dy*(tnm(k,n)-tnm(k-1,n))
        tint4(k,n) = tint(k,n)**4
      end do
      !
      ! Now set the layer temp=full level temperatures and establish a
      ! planck temperature for absorption (tplnka) which is the average
      ! the intermediate level temperatures.  Note that tplnka is not
      ! equal to the full level temperatures.
      !
      do k = 2, kzp1
        tlayr(k,n) = tnm(k-1,n)
        tlayr4(k,n) = tlayr(k,n)**4
        tplnka(k,n) = (tint(k,n)+tint(k-1,n))*0.5_rk8
      end do
      !
      ! Calculate tplank for emissivity calculation.
      ! Assume isothermal tplnke i.e. all levels=ttop.
      !
      tplnke(n) = tplnka(1,n)
      tlayr(1,n) = tint(1,n)
      !
      ! Now compute h2o path fields:
      !
      s2t(1,n) = plh2o(1,n)*tnm(1,n)
      ! ccm3.2
      ! wh2op(1,n)   = (plh2o(1,n)*2.) / pnm(1,n)
      ! s2c(1,n) = plh2o(1,n) * h2ommr(1,n) * repsil
      ! ccm3.6.6
      wh2op(1,n) = sslp*(plh2o(1,n)*2.0_rk8)/pnm(1,n)
      if ( lh2otab ) then
        !
        ! CAM: Curtis-Godson (water vapour mass weighted) path temperature,
        ! Hulst-Curtis-Godson scaled paths and CKD 2.4 self continuum
        !
        tcg(1,n) = wh2op(1,n)*tnm(1,n)
        do ib = 1, 2
          wb(ib,1,n) = wh2op(1,n)*hcgphi(tnm(1,n),ib)
          plh2ob(ib,1,n) = plh2o(1,n)*hcgpsi(tnm(1,n),ib)
        end do
        s2c(1,n) = plh2o(1,n)*fh2oself(tnm(1,n))*h2ommr(1,n)*repsil
        do k = 1, kz
          dpnm = pnm(k+1,n) - pnm(k,n)
          dpnmsq = pnm(k+1,n)**2 - pnm(k,n)**2
          dw = regravgts*h2ommr(k,n)*dpnm
          dplh2o = plh2o(k+1,n) - plh2o(k,n)
          s2t(k+1,n) = s2t(k,n) + rgsslp*dpnmsq*h2ommr(k,n)*tnm(k,n)
          wh2op(k+1,n) = wh2op(k,n) + dw
          tcg(k+1,n) = tcg(k,n) + dw*tnm(k,n)
          do ib = 1, 2
            wb(ib,k+1,n) = wb(ib,k,n) + dw*hcgphi(tnm(k,n),ib)
            plh2ob(ib,k+1,n) = plh2ob(ib,k,n) + dplh2o*hcgpsi(tnm(k,n),ib)
          end do
          s2c(k+1,n) = s2c(k,n) + rgsslp*dpnmsq*h2ommr(k,n) * &
                       fh2oself(tnm(k,n))*h2ommr(k,n)*repsil
        end do
      else
        rtnm = 1.0_rk8/tnm(1,n)
        s2c(1,n) = plh2o(1,n)*exp(1800.0_rk8*(rtnm-r296)) * &
                   h2ommr(1,n)*repsil
        do k = 1, kz
          dpnm = pnm(k+1,n) - pnm(k,n)
          dpnmsq = pnm(k+1,n)**2 - pnm(k,n)**2
          rtnm = 1.0_rk8/tnm(k,n)
          s2t(k+1,n) = s2t(k,n) + rgsslp*dpnmsq*h2ommr(k,n)*tnm(k,n)
          wh2op(k+1,n) = wh2op(k,n) + regravgts*h2ommr(k,n)*dpnm
          s2c(k+1,n) = s2c(k,n) + rgsslp*dpnmsq*h2ommr(k,n) * &
                       exp(1800.0_rk8*(rtnm-r296))*h2ommr(k,n)*repsil
        end do
      end if
    end do
  end subroutine radtpl
  !
  !-----------------------------------------------------------------------
  !
  ! Computes layer reflectivities and transmissivities, from the top down
  ! to the surface using the delta-Eddington solutions for each layer;
  ! adds layers from top down to surface as well.
  !
  ! If total transmission to the interface above a particular layer is
  ! less than trmin, then no further delta-Eddington solutions are
  ! evaluated for layers below
  !
  ! For more details, see Briegleb, Bruce P., 1992: Delta-Eddington
  ! Approximation for Solar Radiation in the NCAR Community Climate Model,
  ! Journal of Geophysical Research, Vol 97, D7, pp7603-7612).
  !
  ! Input Arguments
  !   trayoslp - Tray/sslp
  !   czen     - Cosine zenith angle
  !   czengt0  - Logical czen greater zero
  !   pflx     - Interface pressure
  !   abh2o    - Absorption coefficiant for h2o
  !   abo3     - Absorption coefficiant for o3
  !   abco2    - Absorption coefficiant for co2
  !   abo2     - Absorption coefficiant for o2
  !   uh2o     - Layer absorber amount of h2o
  !   uo3      - Layer absorber amount of  o3
  !   uco2     - Layer absorber amount of co2
  !   uo2      - Layer absorber amount of  o2
  !   tauxcl   - Cloud extinction optical depth (liquid)
  !   tauxci   - Cloud extinction optical depth (ice)
  !   tauaer   - Aerosol extinction optical depth
  !   wcl      - Cloud single scattering albedo (liquid)
  !   gcl      - Cloud asymmetry parameter (liquid)
  !   fcl      - Cloud forward scattered fraction (liquid)
  !   wci      - Cloud single scattering albedo (ice)
  !   gci      - Cloud asymmetry parameter (ice)
  !   fci      - Cloud forward scattered fraction (ice)
  !   tauasc   - Aerosol single scattering albedo * extinction
  !   gtota    - Aerosol asymmetry parameter * SSA * extinction
  !   ftota    - Aerosol forward scattered fraction * SSA * extinction
  !
  ! Output Arguments
  !   tottrn   - Total transmission for layers above
  !   exptdn   - Solar beam exp down transm from top
  !   rdndif   - Added dif ref for layers above
  !   rdif     - Layer refflectivity to diffuse rad
  !   tdif     - Layer transmission to diffuse rad
  !   rdir     - Layer reflectivity to direct rad
  !   tdir     - Layer transmission to direct rad
  !   explay   - Solar beam exp transm for layer
  !
  !-----------------------------------------------------------------------
  !
  subroutine radded(n1,n2,trayoslp,czen,czengt0,pflx,abh2o,   &
                    abo3,abco2,abo2,uh2o,uo3,uco2,uo2,tauxcl, &
                    wcl,gcl,fcl,tauxci,wci,gci,fci,tauaer,    &
                    tauasc,gtota,ftota,tottrn,exptdn,rdndif,  &
                    rdif,tdif,rdir,tdir,explay)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    real(rk8), dimension(n1:n2), intent(in) :: czen
    real(rk8), dimension(0:kzp1,n1:n2), intent(in) :: pflx
    real(rk8), intent(in) :: abh2o, abo3, abco2, abo2
    real(rk8), dimension(0:kz,n1:n2), intent(in) :: uh2o, uo3
    real(rk8), dimension(0:kz,n1:n2), intent(in) :: uco2, uo2
    real(rk8), dimension(0:kz,n1:n2), intent(in) :: tauxcl, tauxci, tauaer
    real(rk8), dimension(0:kz,n1:n2), intent(in) :: wcl, gcl, fcl
    real(rk8), dimension(0:kz,n1:n2), intent(in) :: wci, gci, fci
    real(rk8), dimension(0:kz,n1:n2), intent(in) :: tauasc, gtota, ftota
    real(rk8), dimension(0:kzp1,n1:n2), intent(out) :: tottrn
    real(rk8), dimension(0:kzp1,n1:n2), intent(out) :: exptdn, rdndif
    real(rk8), dimension(0:kz,n1:n2), intent(out) :: rdif, tdif
    real(rk8), dimension(0:kz,n1:n2), intent(out) :: rdir, tdir
    real(rk8), dimension(0:kz,n1:n2), intent(out) :: explay
    logical, dimension(n1:n2), intent(in) :: czengt0
    real(rk8), intent(in) :: trayoslp
    !
    ! taugab   - Layer total gas absorption optical depth
    ! tauray   - Layer rayleigh optical depth
    ! taucsc   - Layer cloud scattering optical depth
    ! tautot   - Total layer optical depth
    ! wtot     - Total layer single scatter albedo
    ! gtot     - Total layer asymmetry parameter
    ! ftot     - Total layer forward scatter fraction
    ! wtau     - rayleigh layer scattering optical depth
    ! wt       - layer total single scattering albedo
    ! ts       - layer scaled extinction optical depth
    ! ws       - layer scaled single scattering albedo
    ! gs       - layer scaled asymmetry parameter
    ! rdenom   - mulitiple scattering term
    ! rdirexp  - layer direct ref times exp transmission
    ! tdnmexp  - total transmission minus exp transmission
    !
    ! Intermediate terms for delta-eddington solution
    !
    ! alp      - Temporary for xalpha
    ! gam      - Temporary for xgamma
    ! lm       - Temporary for el
    ! ne       - Temporary for f_n
    ! ue       - Temporary for f_u
    ! arg      - Exponential argument
    ! extins   - Extinction
    ! amg      - Alp - gam
    ! apg      - Alp + gam
    !
    integer(ik4) :: n
    integer(ik4) :: k
    real(rk8) :: tautot, taucsc, wtau, wt, wtot, gtot, ftot
    real(rk8) :: ws, gs, ts, lm, alp, gam, ne, ue
    real(rk8) :: apg, amg, extins, rdenom, rdirexp, tdnmexp
    real(rk8) :: taugab, tauray
    !
    ! Compute total direct beam transmission, total transmission, and
    ! reflectivity for diffuse radiation (from below) for all layers
    ! above each interface by starting from the top and adding layers down:
    ! For the extra layer above model top:
    !
    do concurrent ( n = n1:n2 )
      !-----------------------------------------------------------------
      !
      ! Initialize all total transmission values to 0, so that nighttime
      ! values from previous computations are not used:
      !
      do k = 1, kzp1
        tottrn(k,n) = 0.0_rk8
      end do
      if ( czengt0(n) ) then
        tauray = trayoslp * (pflx(1,n)-pflx(0,n))
        taugab = abh2o*uh2o(0,n) + abo3*uo3(0,n) + &
                 abco2*uco2(0,n) + abo2*uo2(0,n)
        if ( lzero ) then
          tautot = tauray + taugab + tauxcl(0,n) + tauxci(0,n)
          taucsc = tauxcl(0,n)*wcl(0,n) + &
                   tauxci(0,n)*wci(0,n)
          wtau = wray*tauray
          wt = wtau + taucsc
          wtot = wt/tautot
          gtot = (wtau*gray + gcl(0,n)*tauxcl(0,n)*wcl(0,n)+ &
                              gci(0,n)*tauxci(0,n)*wci(0,n)) / wt
          ftot = (wtau*fray + fcl(0,n)*tauxcl(0,n)*wcl(0,n) + &
                              fci(0,n)*tauxci(0,n)*wci(0,n)) / wt
        else
          tautot = tauray + taugab + &
                   tauxcl(0,n) + tauxci(0,n) + tauaer(0,n)
          taucsc = tauxcl(0,n)*wcl(0,n) + &
                   tauxci(0,n)*wci(0,n) + &
                   tauasc(0,n)
          wtau = wray*tauray
          wt = wtau + taucsc
          wtot = wt/tautot
          gtot = (wtau*gray + gcl(0,n)*tauxcl(0,n)*wcl(0,n) + &
                              gci(0,n)*tauxci(0,n)*wci(0,n) + &
                              gtota(0,n)) / wt
          ftot = (wtau*fray + fcl(0,n)*tauxcl(0,n)*wcl(0,n) + &
                              fci(0,n)*tauxci(0,n)*wci(0,n) + &
                              ftota(0,n)) / wt
        end if
        ts = taus(wtot,ftot,tautot)
        ws = omgs(wtot,ftot)
        gs = asys(gtot,ftot)
        lm = el(ws,gs)
        alp = xalpha(ws,czen(n),gs,lm)
        gam = xgamma(ws,czen(n),gs,lm)
        ue = f_u(ws,gs,lm)
        !
        ! Limit argument of exponential, in case lm*ts very large:
        !
        extins = exp(-min(lm*ts,mxarg))
        ne = f_n(ue,extins)
        rdif(0,n) = (ue+1.0_rk8)*(ue-1.0_rk8)*(1.0_rk8/extins-extins)/ne
        tdif(0,n) = 4.0_rk8*ue/ne
        ! Limit argument of exponential, in case czen is very small:
        explay(0,n) = exp(-min(ts/czen(n),mxarg))
        apg = alp + gam
        amg = alp - gam
        rdir(0,n) = amg*(tdif(0,n)*explay(0,n)-1.0_rk8) + apg*rdif(0,n)
        tdir(0,n) = apg*tdif(0,n) + (amg*rdif(0,n)-(apg-1.0_rk8))*explay(0,n)
        !
        ! Under rare conditions, reflectivies and transmissivities can
        ! be negative; zero out any negative values
        !
        rdir(0,n) = max(rdir(0,n),0.0_rk8)
        tdir(0,n) = max(tdir(0,n),0.0_rk8)
        rdif(0,n) = max(rdif(0,n),0.0_rk8)
        tdif(0,n) = max(tdif(0,n),0.0_rk8)
        !
        ! Initialize top interface of extra layer:
        !
        exptdn(0,n) = 1.0_rk8
        rdndif(0,n) = 0.0_rk8
        tottrn(0,n) = 1.0_rk8
        rdndif(1,n) = rdif(0,n)
        tottrn(1,n) = tdir(0,n)
        !
        ! Now, continue down one layer at a time; if the total transmission
        ! to the interface just above a given layer is less than trmin,
        ! then no delta-eddington computation for that layer is done:
        !
        do k = 1, kz
          !
          ! Initialize current layer properties to zero; only if total
          ! transmission to the top interface of the current layer exceeds
          ! the minimum, will these values be computed below:
          !
          rdir(k,n) = 0.0_rk8
          rdif(k,n) = 0.0_rk8
          tdir(k,n) = 0.0_rk8
          tdif(k,n) = 0.0_rk8
          explay(k,n) = 0.0_rk8
          !
          ! Calculates the solar beam transmission, total transmission,
          ! and reflectivity for diffuse radiation from below at the
          ! top of the current layer:
          !
          exptdn(k,n) = exptdn(k-1,n)*explay(k-1,n)
          if ( exptdn(k,n) < 1.0e-30_rk8 ) exptdn(k,n) = 0.0_rk8
          rdenom = 1.0_rk8/(1.0_rk8 - rdif(k-1,n)*rdndif(k-1,n))
          rdirexp = rdir(k-1,n)*exptdn(k-1,n)
          tdnmexp = tottrn(k-1,n) - exptdn(k-1,n)
          tottrn(k,n) = exptdn(k-1,n)*tdir(k-1,n) + tdif(k-1,n) *     &
                      (tdnmexp+rdndif(k-1,n)*rdirexp)*rdenom
          rdndif(k,n) = rdif(k-1,n) + (rdndif(k-1,n)*tdif(k-1,n)) *   &
                      (tdif(k-1,n)*rdenom)
          !
          ! Compute next layer delta-eddington solution only if total
          ! transmission of radiation to the interface just above the layer
          ! exceeds trmin.
          !
          if ( tottrn(k,n) > trmin ) then
            tauray = trayoslp*(pflx(k+1,n)-pflx(k,n))
            taugab = abh2o*uh2o(k,n) + abo3*uo3(k,n) +  &
                     abco2*uco2(k,n) + abo2*uo2(k,n)

            if ( lzero ) then
              tautot = tauray + taugab + tauxcl(k,n) + tauxci(k,n)
              taucsc = tauxcl(k,n)*wcl(k,n) + tauxci(k,n)*wci(k,n)
              wtau = wray*tauray
              wt = wtau + taucsc
              wtot = wt/tautot
              gtot = (wtau*gray + gcl(k,n)*wcl(k,n)*tauxcl(k,n) + &
                                  gci(k,n)*wci(k,n)*tauxci(k,n))/wt
              ftot = (wtau*fray + fcl(k,n)*wcl(k,n)*tauxcl(k,n) + &
                                  fci(k,n)*wci(k,n)*tauxci(k,n))/wt
            else
              tautot = tauray+taugab + tauxcl(k,n)+tauxci(k,n)+tauaer(k,n)
              taucsc = tauxcl(k,n)*wcl(k,n) + &
                       tauxci(k,n)*wci(k,n) + &
                       tauasc(k,n)
              wtau = wray*tauray
              wt = wtau + taucsc
              wtot = wt/tautot
              gtot = (wtau*gray + gcl(k,n)*wcl(k,n)*tauxcl(k,n) + &
                                  gci(k,n)*wci(k,n)*tauxci(k,n) + &
                                  gtota(k,n))/wt
              ftot = (wtau*fray + fcl(k,n)*wcl(k,n)*tauxcl(k,n) + &
                                  fci(k,n)*wci(k,n)*tauxci(k,n) + &
                                  ftota(k,n))/wt
            end if
            ts = taus(wtot,ftot,tautot)
            ws = omgs(wtot,ftot)
            gs = asys(gtot,ftot)
            lm = el(ws,gs)
            alp = xalpha(ws,czen(n),gs,lm)
            gam = xgamma(ws,czen(n),gs,lm)
            ue = f_u(ws,gs,lm)
            !
            ! Limit argument of exponential, in case lm very large:
            !
            extins = exp(-min(lm*ts,mxarg))
            ne = f_n(ue,extins)
            rdif(k,n) = (ue+1.0_rk8)*(ue-1.0_rk8)*(1.0_rk8/extins-extins)/ne
            tdif(k,n) = 4.0_rk8*ue/ne
            ! Limit argument of exponential, in case czen is very small:
            explay(k,n) = exp(-min(ts/czen(n),mxarg))
            apg = alp + gam
            amg = alp - gam
            rdir(k,n) = amg*(tdif(k,n)*explay(k,n)-1.0_rk8)+apg*rdif(k,n)
            tdir(k,n) = apg*tdif(k,n)+(amg*rdif(k,n)-(apg-1.0_rk8))*explay(k,n)
            !
            ! Under rare conditions, reflectivies and transmissivities
            ! can be negative; zero out any negative values
            !
            rdir(k,n) = max(rdir(k,n),0.0_rk8)
            tdir(k,n) = max(tdir(k,n),0.0_rk8)
            rdif(k,n) = max(rdif(k,n),0.0_rk8)
            tdif(k,n) = max(tdif(k,n),0.0_rk8)
          end if
        end do
        !
        ! Compute total direct beam transmission, total transmission, and
        ! reflectivity for diffuse radiation (from below) for all layers
        ! above the surface:
        !
        exptdn(kzp1,n) = exptdn(kz,n)*explay(kz,n)
        rdenom = 1.0_rk8/(1.0_rk8-rdif(kz,n)*rdndif(kz,n))
        rdirexp = rdir(kz,n)*exptdn(kz,n)
        tdnmexp = tottrn(kz,n) - exptdn(kz,n)
        tottrn(kzp1,n) = exptdn(kz,n)*tdir(kz,n) + tdif(kz,n) *   &
                    (tdnmexp+rdndif(kz,n)*rdirexp)*rdenom
        rdndif(kzp1,n) = rdif(kz,n) + (rdndif(kz,n)*tdif(kz,n)) * &
                    (tdif(kz,n)*rdenom)
      end if
    end do
  end subroutine radded
  !
  !-----------------------------------------------------------------------
  !
  ! Delta-Eddington solution for special clear sky computation
  !
  ! Computes total reflectivities and transmissivities for two atmospheric
  ! layers: an overlying purely ozone absorbing layer, and the rest of the
  ! column below.
  !
  ! For more details, see Briegleb, Bruce P., 1992: Delta-Eddington
  ! Approximation for Solar Radiation in the NCAR Community Climate Model,
  ! Journal of Geophysical Research, Vol 97, D7, pp7603-7612).
  !
  ! Input arguments
  !
  !   trayoslp  - Tray/sslp
  !   czen      - Cosine zenith angle
  !   czengt0   - logical cosine zenith angle greater than zero
  !   lcls      - Add or remove aerosol effect
  !   pflx      - Interface pressure
  !   abh2o     - Absorption coefficiant for h2o
  !   abo3      - Absorption coefficiant for o3
  !   abco2     - Absorption coefficiant for co2
  !   abo2      - Absorption coefficiant for o2
  !   uth2o     - Total column absorber amount of h2o
  !   uto3      - Total column absorber amount of  o3
  !   utco2     - Total column absorber amount of co2
  !   uto2      - Total column absorber amount of  o2
  !   tauaer    - Total column aerosol extinction
  !   tauasc    - Aerosol single scattering albedo * extinction
  !   gtota     - Aerosol asymmetry parameter * SSA * EXT
  !   ftota     - Aerosol *forward scattering fraction * SSA * EXT
  !
  ! Output
  !
  !   tottrn    - Total transmission for layers above
  !   exptdn    - Solar beam exp down transmn from top
  !   rdndif    - Added dif ref for layers above
  !   rdif      - Layer refflectivity to diffuse rad
  !   tdif      - Layer transmission to diffuse rad
  !   rdir      - Layer reflectivity to direct rad
  !   tdir      - Layer transmission to direct rad
  !   explay    - Solar beam exp transmn for layer
  !
  subroutine radclr(n1,n2,trayoslp,czen,czengt0,lcls,pflx,  &
                    abh2o,abco2,abo2,abo3,uth2o,uto3,utco2, &
                    uto2,tauaer,tauasc,gtota,ftota,tottrn,  &
                    exptdn,rdndif,rdif,tdif,rdir,tdir,explay)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    logical, intent(in) :: lcls
    real(rk8), intent(in) :: trayoslp
    real(rk8), dimension(n1:n2), intent(in) :: czen
    real(rk8), dimension(0:kzp1,n1:n2), intent(in) :: pflx
    real(rk8), intent(in) :: abh2o, abco2, abo2, abo3
    real(rk8), dimension(n1:n2), intent(in) :: uth2o
    real(rk8), dimension(n1:n2), intent(in) :: uto3
    real(rk8), dimension(n1:n2), intent(in) :: utco2
    real(rk8), dimension(n1:n2), intent(in) :: uto2
    real(rk8), dimension(n1:n2), intent(in) :: tauaer
    real(rk8), dimension(n1:n2), intent(in) :: tauasc ! waer * tauaer
    real(rk8), dimension(n1:n2), intent(in) :: gtota  ! gaer * waer * tauaer
    real(rk8), dimension(n1:n2), intent(in) :: ftota  ! faer * waer * tauaer
    logical, dimension(n1:n2), intent(in) :: czengt0
    real(rk8), dimension(0:kzp1,n1:n2), intent(out) :: tottrn
    real(rk8), dimension(0:kzp1,n1:n2), intent(out) :: exptdn
    real(rk8), dimension(0:kzp1,n1:n2), intent(out) :: rdndif
    real(rk8), dimension(0:kz,n1:n2), intent(out) :: explay
    real(rk8), dimension(0:kz,n1:n2), intent(out) :: rdir, rdif
    real(rk8), dimension(0:kz,n1:n2), intent(out) :: tdir, tdif
    !
    ! taugab   - Total column gas absorption optical depth
    ! tauray   - Column rayleigh optical depth
    ! tautot   - Total column optical depth
    ! wtot     - Total column single scatter albedo
    ! gtot     - Total column asymmetry parameter
    ! ftot     - Total column forward scatter fraction
    ! ts       - Column scaled extinction optical depth
    ! ws       - Column scaled single scattering albedo
    ! gs       - Column scaled asymmetry parameter
    ! rdenom   - Mulitiple scattering term
    ! rdirexp  - Layer direct ref times exp transmission
    ! tdnmexp  - Total transmission minus exp transmission
    !
    integer(ik4) :: n
    real(rk8) :: arg, rdenom, rdirexp, tdnmexp
    real(rk8) :: tautot, wtot, gtot, ftot, extins
    real(rk8) :: ts, ws, gs, lm, alp, gam, ue, ne
    real(rk8) :: apg, amg, taugab, tauray
    integer(ik4) :: k
    !
    ! Compute total direct beam transmission, total transmission, and
    ! reflectivity for diffuse radiation (from below) for all layers
    ! above each interface by starting from the top and adding layers down:
    !
    ! The top layer is assumed to be a purely absorbing ozone layer, and
    ! that the mean diffusivity for diffuse mod_transmission is 1.66:
    !
    do concurrent ( n = n1:n2 )
      !-------------------------------------------------------------------
      !
      ! Initialize all total transmimission values to 0, so that nighttime
      ! values from previous computations are not used:
      !
      do k = 1, kzp1
        tottrn(k,n) = 0.0_rk8
      end do
      if ( czengt0(n) ) then
        taugab = abo3*uto3(n)
        ! Limit argument of exponential, in case czen is very small:
        arg = min(taugab/czen(n),mxarg)
        explay(0,n) = exp(-arg)
        tdir(0,n) = explay(0,n)
        !
        ! Same limit for diffuse mod_transmission:
        !
        arg = min(1.66_rk8*taugab,mxarg)
        tdif(0,n) = exp(-arg)
        rdir(0,n) = 0.0_rk8
        rdif(0,n) = 0.0_rk8
        !
        ! Initialize top interface of extra layer:
        !
        exptdn(0,n) = 1.0_rk8
        rdndif(0,n) = 0.0_rk8
        tottrn(0,n) = 1.0_rk8
        rdndif(1,n) = rdif(0,n)
        tottrn(1,n) = tdir(0,n)
        !
        ! Now, complete the rest of the column; if the total transmission
        ! through the top ozone layer is less than trmin, then no
        ! delta-Eddington computation for the underlying column is done:
        !
        ! Initialize current layer properties to zero;only if total
        ! transmission to the top interface of the current layer exceeds
        ! the minimum, will these values be computed below:
        !
        rdir(1,n) = 0.0_rk8
        rdif(1,n) = 0.0_rk8
        tdir(1,n) = 0.0_rk8
        tdif(1,n) = 0.0_rk8
        explay(1,n) = 0.0_rk8
        !
        ! Calculates the solar beam transmission, total transmission,
        ! and reflectivity for diffuse radiation from below at the
        ! top of the current layer:
        !
        exptdn(1,n) = exptdn(0,n)*explay(0,n)
        rdenom = 1.0_rk8/(1.0_rk8-rdif(0,n)*rdndif(0,n))
        rdirexp = rdir(0,n)*exptdn(0,n)
        tdnmexp = tottrn(0,n) - exptdn(0,n)
        tottrn(1,n) = exptdn(0,n)*tdir(0,n) + &
                      tdif(0,n)*(tdnmexp+rdndif(0,n)*rdirexp)*rdenom
        rdndif(1,n) = rdif(0,n) + &
                      (rdndif(0,n)*tdif(0,n))*(tdif(0,n)*rdenom)
        !
        ! Compute next layer delta-Eddington solution only if total
        ! transmission of radiation to the interface just above the layer
        ! exceeds trmin.
        !
        if ( tottrn(1,n) > trmin ) then
          !
          ! Remember, no ozone absorption in this layer:
          !
          tauray = trayoslp*pflx(kzp1,n)
          taugab = abh2o*uth2o(n) + abco2*utco2(n) + abo2*uto2(n)
          if ( lcls ) then
            tautot = tauray + taugab
            wtot = (wray*tauray)/tautot
            gtot = (gray*wray*tauray)/(wtot*tautot)
            ftot = (fray*wray*tauray/(wtot*tautot))
          else
            tautot = tauray + taugab + tauaer(n)
            wtot = (wray*tauray + tauasc(n))/tautot
            gtot = (gray*wray*tauray + gtota(n))/(wtot*tautot)
            ftot = (fray*wray*tauray + ftota(n))/(wtot*tautot)
          end if
          ts = taus(wtot,ftot,tautot)
          ws = omgs(wtot,ftot)
          gs = asys(gtot,ftot)
          lm = el(ws,gs)
          alp = xalpha(ws,czen(n),gs,lm)
          gam = xgamma(ws,czen(n),gs,lm)
          ue = f_u(ws,gs,lm)
          !
          ! Limit argument of exponential, in case lm very large:
          !
          arg = min(lm*ts,mxarg)
          extins = exp(-arg)
          ne = f_n(ue,extins)
          rdif(1,n) = (ue+1.0_rk8)*(ue-1.0_rk8)*(1.0_rk8/extins-extins)/ne
          tdif(1,n) = 4.0_rk8*ue/ne
          ! Limit argument of exponential, in case czen is very small:
          arg = min(ts/czen(n),mxarg)
          explay(1,n) = exp(-arg)
          apg = alp + gam
          amg = alp - gam
          rdir(1,n) = amg*(tdif(1,n)*explay(1,n)-1.0_rk8)+apg*rdif(1,n)
          tdir(1,n) = apg*tdif(1,n) + &
                    (amg*rdif(1,n)-(apg-1.0_rk8))*explay(1,n)
          !
          ! Under rare conditions, reflectivies and transmissivities
          ! can be negative; zero out any negative values
          !
          rdir(1,n) = max(rdir(1,n),0.0_rk8)
          tdir(1,n) = max(tdir(1,n),0.0_rk8)
          rdif(1,n) = max(rdif(1,n),0.0_rk8)
          tdif(1,n) = max(tdif(1,n),0.0_rk8)
        end if
        !
        ! Compute total direct beam transmission, total transmission, and
        ! reflectivity for diffuse radiation (from below) for both layers
        ! above the surface:
        !
        exptdn(2,n) = exptdn(1,n)*explay(1,n)
        rdenom = 1.0_rk8/(1.0_rk8-rdif(1,n)*rdndif(1,n))
        rdirexp = rdir(1,n)*exptdn(1,n)
        tdnmexp = tottrn(1,n) - exptdn(1,n)
        tottrn(2,n) = exptdn(1,n)*tdir(1,n) + &
                      tdif(1,n)*(tdnmexp+rdndif(1,n)*rdirexp)*rdenom
        rdndif(2,n) = rdif(1,n) + &
                      (rdndif(1,n)*tdif(1,n))*(tdif(1,n)*rdenom)
      end if
    end do
  end subroutine radclr
  !
  !-----------------------------------------------------------------------
  !
  ! Compute absorptivities for h2o, co2, o3, ch4, n2o, cfc11 and cfc12
  !
  ! h2o  ....  Uses nonisothermal emissivity for water vapor from
  !            Ramanathan, V. and  P.Downey, 1986: A Nonisothermal
  !            Emissivity and Absorptivity Formulation for Water Vapor
  !            Journal of Geophysical Research, vol. 91., D8, pp 8649-8666
  !
  ! co2  ....  Uses absorptance parameterization of the 15 micro-meter
  !            (500 - 800 cm-1) band system of Carbon Dioxide, from
  !            Kiehl, J.T. and B.P.Briegleb, 1991: A New Parameterization
  !            of the Absorptance Due to the 15 micro-meter Band System
  !            of Carbon Dioxide Jouranl of Geophysical Research,
  !            vol. 96., D5, pp 9013-9019.
  !            Parameterizations for the 9.4 and 10.4 mircon bands of CO2
  !            are also included.
  !
  ! o3   ....  Uses absorptance parameterization of the 9.6 micro-meter
  !            band system of ozone, from Ramanathan, V. and R.Dickinson,
  !            1979: The Role of stratospheric ozone in the zonal and
  !            seasonal radiative energy balance of the earth-troposphere
  !            system. Journal of the Atmospheric Sciences, Vol. 36,
  !            pp 1084-1104
  !
  ! ch4  ....  Uses a broad band model for the 7.7 micron band of methane.
  !
  ! n2o  ....  Uses a broad band model for the 7.8, 8.6 and 17.0 micron
  !            bands of nitrous oxide
  !
  ! cfc11 ...  Uses a quasi-linear model for the 9.2, 10.7, 11.8 and 12.5
  !            micron bands of CFC11
  !
  ! cfc12 ...  Uses a quasi-linear model for the 8.6, 9.1, 10.8 and 11.2
  !            micron bands of CFC12
  !
  !
  ! Computes individual absorptivities for non-adjacent layers, accounting
  ! for band overlap, and sums to obtain the total; then, computes the
  ! nearest layer contribution.
  !
  ! Input
  !   pbr     - Prssr at mid-levels (dynes/cm2)
  !   pnm     - Prssr at interfaces (dynes/cm2)
  !   co2em   - Co2 emissivity function
  !   co2eml  - Co2 emissivity function
  !   tplnka  - Planck fnctn level temperature
  !   s2c     - H2o continuum path length
  !   s2t     - H2o tmp and prs wghted path
  !   w       - H2o prs wghted path
  !   h2otr   - H2o trnsmssn fnct for o3 overlap
  !   plco2   - Co2 prs wghted path length
  !   co2pth  - Co2 path (volume mixing ratio times pressure)
  !   plh2o   - H2o prs wfhted path length
  !   co2t    - Tmp and prs wghted path length
  !   tint    - Interface temperatures
  !   tlayr   - K-1 level temperatures
  !   plol    - Ozone prs wghted path length
  !   plos    - Ozone path length
  !   pmln    - Ln(pmidm1)
  !   piln    - Ln(pintm1)
  !   ucfc11  - CFC11 path length
  !   ucfc12  - CFC12 path length
  !   un2o0   - N2O path length
  !   un2o1   - N2O path length (hot band)
  !   uch4    - CH4 path length
  !   uco211  - CO2 9.4 micron band path length
  !   uco212  - CO2 9.4 micron band path length
  !   uco213  - CO2 9.4 micron band path length
  !   uco221  - CO2 10.4 micron band path length
  !   uco222  - CO2 10.4 micron band path length
  !   uco223  - CO2 10.4 micron band path length
  !   uptype  - continuum path length
  !   bn2o0   - pressure factor for n2o
  !   bn2o1   - pressure factor for n2o
  !   bch4    - pressure factor for ch4
  !   abplnk1 - non-nearest layer Planck factor
  !   abplnk2 - nearest layer factor
  !
  ! Output
  !   absgastot - Total absorptivity
  !   absgasnxt - Total nearest layer absorptivity
  !
  ! Nearest layer absorptivities
  ! Non-adjacent layer absorptivites
  ! Total emissivity
  !
  subroutine radabs(n1,n2,pnm,pbr,piln,pmln,tint,tlayr,co2em,co2eml,     &
                    co2pth,tplnka,s2c,s2t,wh2op,h2otr,co2t,plco2,plh2o,  &
                    plol,plos,abplnk1,abplnk2,ucfc11,ucfc12,un2o0,un2o1, &
                    bn2o0,bn2o1,uch4,bch4,uco211,uco212,uco213,uco221,   &
                    uco222,uco223,uptype,absgasnxt,absgastot,tcg,plh2ob, &
                    wb)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: tint, tlayr
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: pnm, piln
    real(rk8), dimension(kz,n1:n2), intent(in) :: pbr, pmln
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: co2em, co2eml
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: tcg
    real(rk8), dimension(2,kzp1,n1:n2), intent(in) :: plh2ob, wb
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: co2pth
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: tplnka
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: s2c, s2t, wh2op
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: h2otr, co2t
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: plco2, plh2o
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: plol, plos
    real(rk8), dimension(nlwspi,kzp1,n1:n2), intent(in) :: abplnk1
    real(rk8), dimension(nlwspi,kzp1,n1:n2), intent(in) :: abplnk2
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: ucfc11, ucfc12
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: un2o0, un2o1
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: bn2o0, bn2o1
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: uch4, bch4
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: uco211, uco212
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: uco213, uco221
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: uco222, uco223
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: uptype
    real(rk8), dimension(kzp1,kzp1,n1:n2), intent(out) :: absgastot
    real(rk8), dimension(kz,4,n1:n2), intent(out) :: absgasnxt
    !
    ! kn       - Nearest level index
    ! iband    - Band  index
    ! pnew     - Effective pressure for H2O vapor linewidth
    ! trline   - Transmission due to H2O lines in window
    ! ux       - Pressure weighted H2O path length
    ! tbar     - Mean layer temperature
    ! emm      - Mean co2 emissivity
    ! o3emm    - Mean o3 emissivity
    ! o3bndi   - Ozone band parameter
    ! temh2o   - Mean layer temperature equivalent to tbar
    ! k21      - Exponential coefficient used to calculate rotation band
    !            transmissvty in the 650-800 cm-1 region (tr1)
    ! k22      - Exponential coefficient used to calculate rotation band
    !            transmissvty in the 500-650 cm-1 region (tr2)
    ! uc1      - H2o continuum pathlength in 500-800 cm-1
    ! to3h2o   - H2o trnsmsn for overlap with o3
    ! pi       - Co2 path between the levels (vmr times pressure)
    ! sqti     - Used to store sqrt of mean temperature
    ! et       - Co2 hot band factor
    ! et2      - Co2 hot band factor squared
    ! et4      - Co2 hot band factor to fourth power
    ! omet     - Co2 stimulated emission term
    ! f1co2    - Co2 central band factor
    ! f2co2    - Co2 weak band factor
    ! f3co2    - Co2 weak band factor
    ! t1co2    - Overlap factr weak bands on strong band
    ! sqwp     - Sqrt of co2 pathlength
    ! f1sqwp   - Main co2 band factor
    ! oneme    - Co2 stimulated emission term
    ! alphat   - Part of the co2 stimulated emission term
    ! wco2     - Constants used to define co2 pathlength
    ! posqt    - Effective pressure for co2 line width
    ! u7       - Co2 hot band path length
    ! u8       - Co2 hot band path length
    ! u9       - Co2 hot band path length
    ! u13      - Co2 hot band path length
    ! rbeta7   - Inverse of co2 hot band line width par
    ! rbeta8   - Inverse of co2 hot band line width par
    ! rbeta9   - Inverse of co2 hot band line width par
    ! rbeta13  - Inverse of co2 hot band line width par
    ! tpatha   - For absorptivity computation
    ! a        - Eq(2) in table A3a of R&D
    ! abso     - Absorptivity for various gases/bands
    ! dtp      - Path temp minus 300 K used in h2o rotation band absorptivity
    ! dtx      - Planck temperature minus 250 K
    ! dty      - Path temperature minus 250 K
    ! dtz      - Planck temperature minus 300 K
    ! term1    - Equation(5) in table A3a of R&D(1986)
    ! term2    - Delta a(Te) in table A3a of R&D(1986)
    ! term3    - DB/dT function for rotation and
    ! term4    - Equation(6) in table A3a of R&D(1986)
    ! term5    - Delta a(Tp) in table A3a of R&D(1986)
    ! term6    - DB/dT function for window region
    ! term7    - Kl_inf(i) in eq(8) of table A3a of R&D
    ! term8    - Delta kl_inf(i) in eq(8)
    ! term9    - DB/dT function for 500-800 cm-1 region
    ! tr1      - Eqn(6) in table A2 of R&D for 650-800
    ! tr10     - Eqn(6) times eq(4) in table A2 of R&D for 500-650 cm-1 region
    ! tr2      - Eqn(6) in table A2 of R&D for 500-650
    ! tr5      - Eqn(4) in table A2 of R&D for 650-800
    ! tr6      - Eqn(4) in table A2 of R&D for 500-650
    ! tr9      - Equ(6) times eq(4) in table A2 of R&D for 650-800 cm-1 region
    ! uc       - Y + 0.002U in eq(8) of table A2 of R&D
    ! sqrtu    - Sqrt of pressure weighted h20 pathlength
    ! fwk      - Equation(33) in R&D far wing correction
    ! fwku     - GU term in eqs(1) and (6) in table A2
    ! dtyp15   - DeltaTp in eqs(11) & (12) in table A3a
    ! dtyp15sq - (DeltaTp)^2 in eqs(11) & (12) table A3a
    ! to3co2   - P weighted temp in ozone band model
    ! dpnm     - Pressure difference between two levels
    ! pnmsq    - Pressure squared
    ! dw       - Amount of h2o between two levels
    ! uinpl    - Nearest layer subdivision factor
    ! winpl    - Nearest layer subdivision factor
    ! zinpl    - Nearest layer subdivision factor
    ! pinpl    - Nearest layer subdivision factor
    ! dplh2o   - Difference in press weighted h2o amount
    ! ds2c     - Y in eq(7) in table A2 of R&D
    ! a11      - A1 in table A3b for rotation band absorptivity
    ! a31      - A3 in table A3b for rotation band absorptivity
    ! a21      - First part in numerator of A2 in table A3b
    ! a22      - Second part in numerator of A2 in table A3b
    ! a23      - Denominator of A2 in table A3b (rotation band)
    ! t1t4     - Eq(3) in table A3a of R&D
    ! t2t5     - Eq(4) in table A3a of R&D
    ! rsum     - Eq(1) in table A2 of R&D
    ! a41      - Numerator in A2 in Vib-rot abstivity(table A3b)
    ! a51      - Denominator in A2 in Vib-rot (table A3b)
    ! a61      - A3 factor for Vib-rot band in table A3b
    ! phi      - Eq(11) in table A3a of R&D
    ! psi      - Eq(12) in table A3a of R&D
    ! cf812    - Eq(11) in table A2 of R&D
    ! ubar     - H2o scaled path see comment for eq(10) table A2
    ! pbar     - H2o scaled pres see comment for eq(10) table A2
    ! g4       - Arguement in exp() in eq(10) table A2
    ! dplos    - Ozone pathlength eq(A2) in R&Di
    ! dplol    - Presure weighted ozone pathlength
    ! beta     - Local interface temperature
    !            (includes Voigt line correction factor)
    ! rphat    - Effective pressure for ozone beta
    ! tcrfac   - Ozone temperature factor table 1 R&Di
    ! tmp1     - Ozone band factor see eq(A1) in R&Di
    ! u1       - Effective ozone pathlength eq(A2) in R&Di
    ! realnu   - 1/beta factor in ozone band model eq(A1)
    ! tmp2     - Ozone band factor see eq(A1) in R&Di
    ! u2       - Effective ozone pathlength eq(A2) in R&Di
    ! rsqti    - Reciprocal of sqrt of path temperature
    ! tpath    - Path temperature used in co2 band model
    ! tmp3     - Weak band factor see K&B
    ! rdpnmsq  - Reciprocal of difference in press^2
    ! rdpnm    - Reciprocal of difference in press
    ! p1       - Mean pressure factor
    ! p2       - Mean pressure factor
    ! dtym10   - T - 260 used in eq(9) and (10) table A3a
    ! dplco2   - Co2 pathlength
    ! corfac   - Correction factors in table A3b
    ! g2       - Part of arguement in eq(10) in table A2
    ! te       - A_0 T factor in ozone model table 1 of R&Di
    ! denom    - Denominator in eq(8) of table A3a of R&D
    ! trab2    - Transmission terms for H2o  500 -  800 cm-1
    ! trab4    - Transmission terms for H2o  800 - 1000 cm-1
    ! trab6    - Transmission terms for H2o 1000 - 1200 cm-1
    ! absbnd   - Proportional to co2 band absorptance
    ! dbvtit   - Intrfc drvtv plnck fnctn for o3
    ! dbvtly   - Level drvtv plnck fnctn for o3
    !
    integer(ik4) :: n, k1, k2, kn, wvl
    real(rk8) :: a, a11, a21, a22, a23, a31, a41, a51, a61,   &
      absbnd, alphat, beta, cf812, corfac, denom, dplco2,       &
      dplol, dplos, ds2c, dtym10, et, et2, et4, f1co2, g2,    &
      g4, k21, k22, o3bndi, omet, oneme, p1, p2, pbar, phi,  &
      pi, posqt, psi, rbeta13, rbeta8, rbeta9, rdpnm, rdpnmsq, &
      realnu, rphat, rsqti, rsum, sqwp, t1t4, t2t5, tcrfac,    &
      te, tlocal, tmp1, tmp2, tmp3, tpath, tr1, tr2, tr5,     &
      tr6, tr9, tr10, u1, u13, u2, u8, u9, ubar, wco2,       &
      dplh2o, dtp, dtz, sqti, dpnm, dtyp15, dtyp15sq, f1sqwp,  &
      f2co2, f3co2, fwk, fwku, rbeta7, sqrtu, t1co2, to3h2o,   &
      tpatha, trab2, trab4, trab6, u7, uc1, uc, ux, tco2,     &
      to3, dw, abstrc, th2o, pnew, dtx, dty, to3co2
    real(rk8) :: duptyp, du1, du2, duch4, dbetac, du01, du11,   &
      dbeta01, dbeta11, duco11, duco12, duco13, duco21, duco22, &
      duco23, tpnm
    real(rk8), dimension(nlwspi) :: bplnk
    real(rk8) :: abso1, abso2, abso3, abso4, abso5, abso6
    real(rk8) :: emm, o3emm, term1, term2, term3, term4, term5
    real(rk8) :: term6, term9, term7_1, term7_2, term8_1, term8_2
    real(rk8) :: trline1, trline2, zinpl, temh2o, tbar, pinpl, uinpl, winpl
    real(rk8) :: dbvtit, dbvtit_hi, dbvtly, pnmsq, pnmsq_hi, tbar1, tbar2
    real(rk8) :: zinpl_scale, zinpl_upper, zinpl_lower
    real(rk8) :: tpcl, rhpath, qpath, ub1, ub2, pnewb1, pnewb2, uch2o
    !
    ! Initialize
    !
    ! bndfct  = 2.0*22.18d0/(sqrt(196.d0)*300.)
    !
    ! Non-adjacent layer absorptivity:
    !
    ! abso1     0 -  800 cm-1   h2o rotation band
    ! abso2  1200 - 2200 cm-1   h2o vibration-rotation band
    ! abso3   800 - 1200 cm-1   h2o window
    ! abso4   500 -  800 cm-1   h2o rotation band overlap with co2
    ! abso5   o3  9.6 micrometer band (nu3 and nu1 bands)
    ! abso6   co2 15  micrometer band system
    !
    ! Non-nearest layer level loops
    !
#ifdef STDPAR_FIXED
    do concurrent ( k1 = 1:kzp1, k2 = 1:kzp1, n = n1:n2 )
#else
    !$acc parallel loop collapse(3) gang vector
    do n = n1, n2
    do k2 = 1, kzp1
    do k1 = 1, kzp1
#endif
      if ( k1 /= k2 ) then
        dbvtit = dbvt(tint(k2,n))
        dtx = tplnka(k2,n) - 250.0_rk8
        dplh2o = plh2o(k1,n) - plh2o(k2,n)
        ux = abs(dplh2o)
        sqrtu = sqrt(ux)
        ds2c = abs(s2c(k1,n)-s2c(k2,n))
        dw = abs(wh2op(k1,n)-wh2op(k2,n))
        uc1 = (ds2c+1.7e-3_rk8*ux) * &
             (1.0_rk8+2.0_rk8*ds2c)/(1.0_rk8+15.0_rk8*ds2c)
        uc = ds2c + 2.0e-3_rk8*ux
        pnew = ux/dw
        fwk = fwcoef + fwc1/(1.0_rk8+fwc2*ux)
        fwku = fwk*ux
        if ( lh2otab ) then
          !
          ! CAM water vapour tables (abso1 non window, abso3 window; the
          ! 500-800 cm-1 overlap, abso4, is in the non window band)
          !
          tpatha = abs(tcg(k1,n)-tcg(k2,n))/dw
          dty = tpatha - 250.0_rk8
          tpcl = min(max(tpatha,min_tp_h2o),max_tp_h2o)
          qpath = max(dw*egravgts/abs(pnm(k1,n)-pnm(k2,n)),minqpath)
          rhpath = h2orh(qpath,tpcl,pnew*stdp)
          ub1 = abs(plh2ob(1,k1,n)-plh2ob(1,k2,n))/hcgpsi(tpcl,1)
          ub2 = abs(plh2ob(2,k1,n)-plh2ob(2,k2,n))/hcgpsi(tpcl,2)
          pnewb1 = ub1/abs(wb(1,k1,n)-wb(1,k2,n))*hcgphi(tpcl,1)
          pnewb2 = ub2/abs(wb(2,k1,n)-wb(2,k2,n))*hcgphi(tpcl,2)
          uch2o = (ds2c*ep2)/(qpath*fh2oself(tpcl))
          call h2otab(.false.,ub1,ub2,pnewb1,pnewb2,uch2o,tpcl, &
                      tplnka(k2,n),rhpath,abso1,abso3)
          abso2 = 0.0_rk8
        else
          term6 = coeff(1,2) + coeff(2,2)*dtx *    &
                     (1.0_rk8+c9*dtx*(1.0_rk8+c11*dtx *   &
                     (1.0_rk8+c13*dtx*(1.0_rk8+c15*dtx))))
          term9 = coefi(1,2) + coefi(2,2)*dtx *       &
                      (1.0_rk8+c19*dtx*(1.0_rk8+c21*dtx *    &
                      (1.0_rk8+c23*dtx*(1.0_rk8+c25*dtx))))
          tpatha = (s2t(k1,n)-s2t(k2,n))/dplh2o
          dty = tpatha - 250.0_rk8
          dtyp15 = dty + 15.0_rk8
          dtyp15sq = dtyp15**2
          dtz = dtx - 50.0_rk8
          dtp = dty - 50.0_rk8
          !
          ! abso1     0 -  800 cm-1   h2o rotation band
          !
          a11 = 0.44_rk8 + 3.380e-4_rk8*dtz - 1.520e-6_rk8*dtz*dtz
          a31 = 1.05_rk8 - 6.000e-3_rk8*dtp + 3.000e-6_rk8*dtp*dtp
          a21 = 1.00_rk8 + 1.717e-3_rk8*dtz - 1.133e-5_rk8*dtz*dtz
          a22 = 1.00_rk8 + 4.443e-3_rk8*dtp + 2.750e-5_rk8*dtp*dtp
          a23 = 1.00_rk8 + 3.600_rk8*sqrtu
          corfac = a31*(a11+((2.0_rk8*a21*a22)/a23))
          term1 = coefe(1,2) + &
                     coefe(2,2)*dtx*(1.0_rk8+c1(2)*dtx)
          term2 = coefb(1,2) + &
                     coefb(2,2)*dtx*(1.0_rk8+c2(2)*dtx * &
                     (1.0_rk8+c3(2)*dtx))
          term3 = coefd(1,2) + &
                     coefd(2,2)*dtx*(1.0_rk8+c4(2)*dtx * &
                     (1.0_rk8+c5(2)*dtx))
          term4 = coefa(1,2) + &
                     coefa(2,2)*dty*(1.0_rk8+c6(2)*dty)
          term5 = coefc(1,2) + &
                     coefc(2,2)*dty*(1.0_rk8+c7(2)*dty)
          t1t4 = term1*term4
          t2t5 = term2*term5
          a = t1t4 + t2t5/(1.0_rk8+t2t5*sqrtu*corfac)
          rsum = exp(-a*(sqrtu+fwku))
          abso1 = (1.0_rk8-rsum)*term3
          ! trab1(n)  = rsum
          !
          ! abso2  1200 - 2200 cm-1   h2o vibration-rotation band
          !
          a41 = 1.75_rk8 - 3.960e-3_rk8*dtz
          a51 = 1.00_rk8 + 1.3_rk8*sqrtu
          a61 = 1.00_rk8 + 1.250e-3_rk8*dtp + 6.250e-5_rk8*dtp*dtp
          corfac = 0.29_rk8*(1.0_rk8+a41/a51)*a61
          term1 = coefe(1,4) + &
                     coefe(2,4)*dtx*(1.0_rk8+c1(4)*dtx)
          term2 = coefb(1,4) + &
                     coefb(2,4)*dtx*(1.0_rk8+c2(4)*dtx * &
                     (1.0_rk8+c3(4)*dtx))
          term3 = coefd(1,4) + &
                     coefd(2,4)*dtx*(1.0_rk8+c4(4)*dtx * &
                     (1.0_rk8+c5(4)*dtx))
          term4 = coefa(1,4) + &
                     coefa(2,4)*dty*(1.0_rk8+c6(4)*dty)
          term5 = coefc(1,4) + &
                     coefc(2,4)*dty*(1.0_rk8+c7(4)*dty)
          t1t4 = term1*term4
          t2t5 = term2*term5
          a = t1t4 + t2t5/(1.0_rk8+t2t5*sqrtu*corfac)
          rsum = exp(-a*(sqrtu+fwku))
          abso2 = (1.0_rk8-rsum)*term3
          ! trab7(n)  = rsum
          !
          ! Line transmission in 800-1000 and 1000-1200 cm-1 intervals
          !
          phi = exp(a1(1)*dtyp15+a2(1)*dtyp15sq)
          psi = exp(b1(1)*dtyp15+b2(1)*dtyp15sq)
          ubar = dw*phi*1.66_rk8*r80257
          pbar = pnew*(psi/phi)
          cf812 = cfa1 + (1.0_rk8-cfa1)/(1.0_rk8+ubar*pbar*10.0_rk8)
          g2 = 1.0_rk8 + ubar*4.0_rk8*st(1)*cf812/pbar
          g4 = realk(1)*pbar*r2st(1)*(sqrt(g2)-1.0_rk8)
          trline1 = exp(-g4)
          phi = exp(a1(2)*dtyp15+a2(2)*dtyp15sq)
          psi = exp(b1(2)*dtyp15+b2(2)*dtyp15sq)
          ubar = dw*phi*1.66_rk8*r80257
          pbar = pnew*(psi/phi)
          cf812 = cfa1 + (1.0_rk8-cfa1)/(1.0_rk8+ubar*pbar*10.0_rk8)
          g2 = 1.0_rk8 + ubar*4.0_rk8*st(2)*cf812/pbar
          g4 = realk(2)*pbar*r2st(2)*(sqrt(g2)-1.0_rk8)
          trline2 = exp(-g4)
        end if
        term7_1 = coefj(1,1)+coefj(2,1)*dty*(1.0_rk8+c16*dty)
        term8_1 = coefk(1,1)+coefk(2,1)*dty*(1.0_rk8+c17*dty)
        term7_2 = coefj(1,2)+coefj(2,2)*dty*(1.0_rk8+c26*dty)
        term8_2 = coefk(1,2)+coefk(2,2)*dty*(1.0_rk8+c27*dty)
        !
        ! abso3   800 - 1200 cm-1   h2o window
        ! abso4   500 -  800 cm-1   h2o rotation band overlap with co2
        k21 = term7_1 + term8_1/(1.0_rk8+(c30+c31*(dty-10.0_rk8)* &
              (dty-10.0_rk8))*sqrtu)
        k22 = term7_2 + term8_2/(1.0_rk8+(c28+c29*(dty-10.0_rk8))*sqrtu)
        tr1 = exp(-(k21*(sqrtu+fc1*fwku)))
        tr2 = exp(-(k22*(sqrtu+fc1*fwku)))
        tr5 = exp(-((coefh(1,3)+coefh(2,3)*dtx)*uc1))
        tr6 = exp(-((coefh(1,4)+coefh(2,4)*dtx)*uc1))
        tr9 = tr1*tr5
        tr10 = tr2*tr6
        th2o = tr10
        trab2 = 0.65_rk8*tr9 + 0.35_rk8*tr10
        if ( lh2otab ) then
          abso4 = 0.0_rk8
        else
          trab4 = exp(-(coefg(1,3)+coefg(2,3)*dtx)*uc)
          trab6 = exp(-(coefg(1,4)+coefg(2,4)*dtx)*uc)
          abso3 = term6*(1.0_rk8-trab4*0.5_rk8*trline2- &
                    trab6*0.5_rk8*trline1)
          abso4 = term9*0.5_rk8*(tr1-tr9+tr2-tr10)
        end if
        if ( k2 < k1 ) then
          to3h2o = h2otr(k1,n)/h2otr(k2,n)
        else
          to3h2o = h2otr(k2,n)/h2otr(k1,n)
        end if
        !
        ! abso5   o3  9.6 micrometer band (nu3 and nu1 bands)
        !
        dpnm = pnm(k1,n) - pnm(k2,n)
        to3co2 = (pnm(k1,n)*co2t(k1,n)-pnm(k2,n)*co2t(k2,n))/dpnm
        te = (to3co2*r293)**0.7_rk8
        dplos = plos(k1,n) - plos(k2,n)
        dplol = plol(k1,n) - plol(k2,n)
        u1 = 18.29_rk8*abs(dplos)/te
        u2 = 0.5649_rk8*abs(dplos)/te
        rphat = dplol/dplos
        tlocal = tint(k2,n)
        tcrfac = sqrt(tlocal*r250)*te
        beta = r3205*(rphat+dpfo3*tcrfac)
        realnu = te/beta
        tmp1 = u1/sqrt(4.0_rk8+u1*(1.0_rk8+realnu))
        tmp2 = u2/sqrt(4.0_rk8+u2*(1.0_rk8+realnu))
        o3bndi = 74.0_rk8*te*log(1.0_rk8+tmp1+tmp2)
        abso5 = o3bndi*to3h2o*dbvtit
        to3 = 1.0_rk8/(1.0_rk8+0.1_rk8*tmp1+0.1_rk8*tmp2)
        ! trab5(n)  = 1.0_rk8-(o3bndi/(1060-980.))
        !
        ! abso6      co2 15  micrometer band system
        !
        sqwp = sqrt(abs(plco2(k1,n)-plco2(k2,n)))
        et = exp(-480.0_rk8/to3co2)
        sqti = sqrt(to3co2)
        rsqti = 1.0_rk8/sqti
        et2 = et*et
        et4 = et2*et2
        omet = 1.0_rk8 - 1.5_rk8*et2
        f1co2 = 899.70_rk8*omet*rsqti* &
          (1.0_rk8+1.94774_rk8*et+4.73486_rk8*et2)
        f1sqwp = f1co2*sqwp
        t1co2 = 1.0_rk8/(1.0_rk8+(245.18_rk8*omet*sqwp*rsqti))
        oneme = 1.0_rk8 - et2
        alphat = oneme**3*rsqti
        pi = abs(co2pth(k1,n)-co2pth(k2,n))
        wco2 = 2.5221_rk8*pi*regravgts
        u7 = 4.9411e4_rk8*alphat*et2*wco2
        u8 = 3.9744e4_rk8*alphat*et4*wco2
        u9 = 1.0447e5_rk8*alphat*et4*et2*wco2
        u13 = 2.8388e3_rk8*alphat*et4*wco2
        tpath = to3co2
        tlocal = tint(k2,n)
        tcrfac = sqrt(tlocal*r250*tpath*r300)
        posqt = ((pnm(k2,n)+pnm(k1,n))*r2sslp+dpfco2*tcrfac)*rsqti
        rbeta7 = 1.0_rk8/(5.3228_rk8*posqt)
        rbeta8 = 1.0_rk8/(10.6576_rk8*posqt)
        rbeta9 = rbeta7
        rbeta13 = rbeta9
        f2co2 = (u7/sqrt(4.0_rk8+u7*(1.0_rk8+rbeta7))) + &
                (u8/sqrt(4.0_rk8+u8*(1.0_rk8+rbeta8))) + &
                (u9/sqrt(4.0_rk8+u9*(1.0_rk8+rbeta9)))
        f3co2 = u13/sqrt(4.0_rk8+u13*(1.0_rk8+rbeta13))
        if ( k2 >= k1 ) then
          sqti = sqrt(tlayr(k2,n))
        end if

        tmp1 = log(1.0_rk8+f1sqwp)
        tmp2 = log(1.0_rk8+f2co2)
        tmp3 = log(1.0_rk8+f3co2)
        absbnd = (tmp1+2.0_rk8*t1co2*tmp2+2.0_rk8*tmp3)*sqti
        abso6 = trab2*co2em(k2,n)*absbnd
        tco2 = 1.0_rk8/(1.0_rk8+10.0_rk8*(u7/sqrt(4.0_rk8 + &
                                          u7*(1.0_rk8+rbeta7))))
        ! trab3(n)  = 1. - bndfct*absbnd
        !
        ! Calculate absorptivity due to trace gases
        !
        tpnm    = abs(pnm(k1,n)+pnm(k2,n))
        duptyp  = abs(uptype(k1,n)-uptype(k2,n))
        du1     = abs(ucfc11(k1,n)-ucfc11(k2,n))
        du2     = abs(ucfc12(k1,n)-ucfc12(k2,n))
        duch4   = abs(uch4(k1,n)-uch4(k2,n))
        dbetac  = abs(bch4(k1,n)-bch4(k2,n))/duch4
        du01    = abs(un2o0(k1,n)-un2o0(k2,n))
        du11    = abs(un2o1(k1,n)-un2o1(k2,n))
        dbeta01 = abs(bn2o0(k1,n)-bn2o0(k2,n))/du01
        dbeta11 = abs(bn2o1(k1,n)-bn2o1(k2,n))/du11
        duco11  = abs(uco211(k1,n)-uco211(k2,n))
        duco12  = abs(uco212(k1,n)-uco212(k2,n))
        duco13  = abs(uco213(k1,n)-uco213(k2,n))
        duco21  = abs(uco221(k1,n)-uco221(k2,n))
        duco22  = abs(uco222(k1,n)-uco222(k2,n))
        duco23  = abs(uco223(k1,n)-uco223(k2,n))
        abstrc = trcab(tpnm,ds2c,duptyp,du1,du2,duch4,dbetac,  &
                       du01,du11,dbeta01,dbeta11,duco11,duco12, &
                       duco13,duco21,duco22,duco23,dw,pnew,     &
                       to3co2,ux,tco2,th2o,to3,abplnk1(:,k2,n))
        !
        ! Sum total absorptivity
        !
        absgastot(k1,k2,n) = abso1 + abso2 + abso3 + &
                             abso4 + abso5 + abso6 + abstrc
      end if
#ifndef STDPAR_FIXED
    end do
    end do
#endif
    end do  ! End of non-nearest layer level loops
    !
    ! Non-adjacent layer absorptivity:
    !
    ! abso1     0 -  800 cm-1   h2o rotation band
    ! abso2  1200 - 2200 cm-1   h2o vibration-rotation band
    ! abso3   800 - 1200 cm-1   h2o window
    ! abso4   500 -  800 cm-1   h2o rotation band overlap with co2
    ! abso5   o3  9.6 micrometer band (nu3 and nu1 bands)
    ! abso6   co2 15  micrometer band system
    !
    ! Nearest layer level loop
    !
#ifdef STDPAR_FIXED
    do concurrent ( k2 = 1:kz, kn = 1:4, n = n1:n2 ) local(bplnk)
#else
    !$acc parallel loop collapse(3) gang vector private(bplnk)
    do n = n1, n2
    do kn = 1, 4
    do k2 = 1, kz
#endif
      dbvtit_hi = dbvt(tint(k2+1,n))
      pnmsq_hi = pnm(k2+1,n)**2
      dbvtit = dbvt(tint(k2,n))
      dbvtly = dbvt(tlayr(k2+1,n))
      pnmsq = pnm(k2,n)**2
      tbar1 = (tint(k2+1,n)+tlayr(k2+1,n))*0.5_rk8
      tbar2 = (tlayr(k2+1,n)+tint(k2,n))*0.5_rk8
      dpnm = pnm(k2+1,n) - pnm(k2,n)
      rdpnmsq = 1.0_rk8/(pnmsq_hi-pnmsq)
      rdpnm = 1.0_rk8/dpnm
      p1 = (pbr(k2,n)+pnm(k2+1,n))*0.5_rk8
      p2 = (pbr(k2,n)+pnm(k2,n))*0.5_rk8
      zinpl_scale = 1.0_rk8/(piln(k2+1,n)-piln(k2,n))
      zinpl_upper = piln(k2+1,n) - pmln(k2,n)
      zinpl_lower = piln(k2,n)   - pmln(k2,n)
      if ( kn == 1 .or. kn == 3 ) then
        temh2o = tbar1
        emm = (co2em(k2+1,n)+co2eml(k2,n))*0.5_rk8
        o3emm = (dbvtit_hi+dbvtly)*0.5_rk8
        do wvl = 1, nlwspi
          bplnk(wvl) = (abplnk1(wvl,k2+1,n)+abplnk2(wvl,k2,n))*0.5_rk8
        end do
      else
        temh2o = tbar2
        emm = (co2em(k2,n)+co2eml(k2,n))*0.5_rk8
        o3emm = (dbvtit+dbvtly)*0.5_rk8
        do wvl = 1, nlwspi
          bplnk(wvl) = (abplnk1(wvl,k2,n)+abplnk2(wvl,k2,n))*0.5_rk8
        end do
      end if
      select case (kn)
        case (1)
          tbar = tbar1
          uinpl = (pnmsq_hi-p1**2)*rdpnmsq
          winpl = ((pnm(k2+1,n)-pbr(k2,n))*0.5_rk8)*rdpnm
          zinpl = (zinpl_upper*0.5_rk8)*zinpl_scale
          pinpl = (p1+pnm(k2+1,n))*0.5_rk8
        case (2)
          tbar = tbar2
          uinpl = -(pnmsq-p2**2)*rdpnmsq
          winpl = ((-pnm(k2,n)+pbr(k2,n))*0.5_rk8)*rdpnm
          zinpl = (-zinpl_lower*0.5_rk8)*zinpl_scale
          pinpl = (p2+pnm(k2,n))*0.5_rk8
        case (3)
          tbar = (tbar2+tbar1)*0.5_rk8
          uinpl = -(pnmsq-p1**2)*rdpnmsq
          winpl = ((pnm(k2+1,n)+pbr(k2,n))*0.5_rk8-pnm(k2,n))*rdpnm
          zinpl = (zinpl_upper*0.5_rk8-zinpl_lower)*zinpl_scale
          pinpl = (p1+pnm(k2,n))*0.5_rk8
        case (4)
          tbar = (tbar2+tbar1)*0.5_rk8
          uinpl = (pnmsq_hi-p2**2)*rdpnmsq
          winpl = ((-pnm(k2,n)-pbr(k2,n))*0.5_rk8+pnm(k2+1,n))*rdpnm
          zinpl = (zinpl_upper-zinpl_lower*0.5_rk8)*zinpl_scale
          pinpl = (p2+pnm(k2+1,n))*0.5_rk8
      end select
      ux = abs(uinpl*(plh2o(k2,n)-plh2o(k2+1,n)))
      sqrtu = sqrt(ux)
      dw = abs(wh2op(k2,n)-wh2op(k2+1,n))
      pnew = ux/(winpl*dw)
      ds2c = abs(s2c(k2,n)-s2c(k2+1,n))
      uc1 = uinpl*ds2c
      uc1 = (uc1+1.7e-3_rk8*ux)*(1.0_rk8+2.0_rk8*uc1)/&
            (1.0_rk8+15.0_rk8*uc1)
      uc = uinpl*ds2c + 2.0e-3_rk8*ux
      dtx = temh2o - 250.0_rk8
      dty = tbar - 250.0_rk8
      fwk = fwcoef + fwc1/(1.0_rk8+fwc2*ux)
      fwku = fwk*ux
      if ( lh2otab ) then
        !
        ! CAM water vapour tables, no Hulst-Curtis-Godson scaling
        !
        tpcl = min(max(tbar,min_tp_h2o),max_tp_h2o)
        qpath = max(dw*egravgts/abs(dpnm),minqpath)
        rhpath = h2orh(qpath,tpcl,pnew*stdp)
        call h2otabnxt(ux,pnew,tpcl,temh2o,rhpath,abso1,abso3)
        abso2 = 0.0_rk8
      else
        dtyp15 = dty + 15.0_rk8
        dtyp15sq = dtyp15**2
        dtz = dtx - 50.0_rk8
        dtp = dty - 50.0_rk8
        !
        ! abso1     0 -  800 cm-1   h2o rotation band
        !
        a11 = 0.44_rk8 + 3.380e-4_rk8*dtz - 1.520e-6_rk8*dtz*dtz
        a31 = 1.05_rk8 - 6.000e-3_rk8*dtp + 3.000e-6_rk8*dtp*dtp
        a21 = 1.00_rk8 + 1.717e-3_rk8*dtz - 1.133e-5_rk8*dtz*dtz
        a22 = 1.00_rk8 + 4.443e-3_rk8*dtp + 2.750e-5_rk8*dtp*dtp
        a23 = 1.00_rk8 + 3.600_rk8*sqrtu
        corfac = a31*(a11+((2.0_rk8*a21*a22)/a23))
        term1 = coefe(1,2) + coefe(2,2)*dtx * &
                       (1.0_rk8+c1(2)*dtx)
        term2 = coefb(1,2) + coefb(2,2)*dtx * &
                       (1.0_rk8+c2(2)*dtx              * &
                       (1.0_rk8+c3(2)*dtx))
        term3 = coefd(1,2) + coefd(2,2)*dtx * &
                       (1.0_rk8+c4(2)*dtx              * &
                       (1.0_rk8+c5(2)*dtx))
        term4 = coefa(1,2) + coefa(2,2)*dty * &
                       (1.0_rk8+c6(2)*dty)
        term5 = coefc(1,2) + coefc(2,2)*dty * &
                       (1.0_rk8+c7(2)*dty)
        t1t4 = term1*term4
        t2t5 = term2*term5
        a = t1t4 + t2t5/(1.0_rk8+t2t5*sqrtu*corfac)
        rsum = exp(-a*(sqrtu+fwku))
        abso1 = (1.0_rk8-rsum)*term3
        ! trab1(n) = rsum
        !
        ! abso2  1200 - 2200 cm-1   h2o vibration-rotation band
        !
        a41 = 1.75_rk8 - 3.960e-3_rk8*dtz
        a51 = 1.00_rk8 + 1.3_rk8*sqrtu
        a61 = 1.00_rk8 + 1.250e-3_rk8*dtp + 6.250e-5_rk8*dtp*dtp
        corfac = 0.29_rk8*(1.0_rk8+a41/a51)*a61
        term1 = coefe(1,4) + coefe(2,4)*dtx * &
                       (1.0_rk8+c1(4)*dtx)
        term2 = coefb(1,4) + coefb(2,4)*dtx * &
                       (1.0_rk8+c2(4)*dtx              * &
                       (1.0_rk8+c3(4)*dtx))
        term3 = coefd(1,4) + coefd(2,4)*dtx * &
                       (1.0_rk8+c4(4)*dtx              * &
                       (1.0_rk8+c5(4)*dtx))
        term4 = coefa(1,4) + coefa(2,4)*dty * &
                       (1.0_rk8+c6(4)*dty)
        term5 = coefc(1,4) + coefc(2,4)*dty * &
                       (1.0_rk8+c7(4)*dty)
        t1t4 = term1*term4
        t2t5 = term2*term5
        a = t1t4 + t2t5/(1.0_rk8+t2t5*sqrtu*corfac)
        rsum = exp(-a*(sqrtu+fwku))
        abso2 = (1.0_rk8-rsum)*term3
        ! trab7(n) = rsum
        !
        ! Line transmission in 800-1000 and 1000-1200 cm-1 intervals
        !
        phi = exp(a1(1)*dtyp15+a2(1)*dtyp15sq)
        psi = exp(b1(1)*dtyp15+b2(1)*dtyp15sq)
        ubar = dw*phi*winpl*1.66_rk8*r80257
        pbar = pnew*(psi/phi)
        cf812 = cfa1 + (1.0_rk8-cfa1)/(1.0_rk8+ubar*pbar*10.0_rk8)
        g2 = 1.0_rk8 + ubar*4.0_rk8*st(1)*cf812/pbar
        g4 = realk(1)*pbar*r2st(1)*(sqrt(g2)-1.0_rk8)
        trline1 = exp(-g4)
        phi = exp(a1(2)*dtyp15+a2(2)*dtyp15sq)
        psi = exp(b1(2)*dtyp15+b2(2)*dtyp15sq)
        ubar = dw*phi*winpl*1.66_rk8*r80257
        pbar = pnew*(psi/phi)
        cf812 = cfa1 + (1.0_rk8-cfa1)/(1.0_rk8+ubar*pbar*10.0_rk8)
        g2 = 1.0_rk8 + ubar*4.0_rk8*st(2)*cf812/pbar
        g4 = realk(2)*pbar*r2st(2)*(sqrt(g2)-1.0_rk8)
        trline2 = exp(-g4)
      end if
      term7_1 = coefj(1,1)+coefj(2,1)*dty*(1.0_rk8+c16*dty)
      term8_1 = coefk(1,1)+coefk(2,1)*dty*(1.0_rk8+c17*dty)
      term7_2 = coefj(1,2)+coefj(2,2)*dty*(1.0_rk8+c26*dty)
      term8_2 = coefk(1,2)+coefk(2,2)*dty*(1.0_rk8+c27*dty)
      !
      ! abso3   800 - 1200 cm-1   h2o window
      ! abso4   500 -  800 cm-1   h2o rotation band overlap with co2
      !
      dtym10 = dty - 10.0_rk8
      denom = 1.0_rk8 + (c30+c31*dtym10*dtym10)*sqrtu
      k21 = term7_1 + term8_1/denom
      denom = 1.0_rk8 + (c28+c29*dtym10)*sqrtu
      k22 = term7_2 + term8_2/denom
      tr1 = exp(-(k21*(sqrtu+fc1*fwku)))
      tr2 = exp(-(k22*(sqrtu+fc1*fwku)))
      tr5 = exp(-((coefh(1,3)+coefh(2,3)*dtx)*uc1))
      tr6 = exp(-((coefh(1,4)+coefh(2,4)*dtx)*uc1))
      tr9 = tr1*tr5
      tr10 = tr2*tr6
      trab2 = 0.65_rk8*tr9 + 0.35_rk8*tr10
      th2o = tr10
      if ( lh2otab ) then
        abso4 = 0.0_rk8
      else
        term9 = coefi(1,2) + coefi(2,2)*dtx *     &
                   (1.0_rk8+c19*dtx*(1.0_rk8+c21*dtx *   &
                   (1.0_rk8+c23*dtx*(1.0_rk8+c25*dtx))))
        trab4 = exp(-(coefg(1,3)+coefg(2,3)*dtx)*uc)
        trab6 = exp(-(coefg(1,4)+coefg(2,4)*dtx)*uc)
        term6 = coeff(1,2) + coeff(2,2)*dtx *  &
                     (1.0_rk8+c9*dtx*(1.0_rk8+c11*dtx * &
                     (1.0_rk8+c13*dtx*(1.0_rk8+c15*dtx))))
        abso3 = term6*(1.0_rk8-trab4*0.5_rk8*trline2 - &
                                  trab6*0.5_rk8*trline1)
        abso4 = term9*0.5_rk8*(tr1-tr9+tr2-tr10)
      end if
      !
      ! abso5  o3  9.6 micrometer (nu3 and nu1 bands)
      !
      te = (tbar*r293)**0.7_rk8
      dplos = abs(plos(k2+1,n)-plos(k2,n))
      u1 = zinpl*18.29_rk8*dplos/te
      u2 = zinpl*0.5649_rk8*dplos/te
      tlocal = tbar
      tcrfac = sqrt(tlocal*r250)*te
      beta = r3205*(pinpl*rsslp+dpfo3*tcrfac)
      realnu = te/beta
      tmp1 = u1/sqrt(4.0_rk8+u1*(1.0_rk8+realnu))
      tmp2 = u2/sqrt(4.0_rk8+u2*(1.0_rk8+realnu))
      o3bndi = 74.0_rk8*te*log(1.0_rk8+tmp1+tmp2)
      abso5 = o3bndi*o3emm*(h2otr(k2+1,n)/h2otr(k2,n))
      to3 = 1.0_rk8/(1.0_rk8+0.1_rk8*tmp1+0.1_rk8*tmp2)
      ! trab5(n) = 1.0_rk8-(o3bndi/(1060-980.))
      !
      ! abso6   co2 15  micrometer band system
      !
      dplco2 = plco2(k2+1,n) - plco2(k2,n)
      sqwp = sqrt(uinpl*dplco2)
      et = exp(-480.0_rk8/tbar)
      sqti = sqrt(tbar)
      rsqti = 1.0_rk8/sqti
      et2 = et*et
      et4 = et2*et2
      omet = (1.0_rk8-1.5_rk8*et2)
      f1co2 = 899.70_rk8*omet*rsqti*(1.0_rk8+1.94774_rk8*et+4.73486_rk8*et2)
      f1sqwp = f1co2*sqwp
      t1co2 = 1.0_rk8/(1.0_rk8+(245.18_rk8*omet*sqwp*rsqti))
      oneme = 1.0_rk8 - et2
      alphat = oneme**3*rsqti
      pi = abs(co2pth(k2+1,n)-co2pth(k2,n))*winpl
      wco2 = 2.5221_rk8*pi*regravgts
      u7 = 4.9411e4_rk8*alphat*et2*wco2
      u8 = 3.9744e4_rk8*alphat*et4*wco2
      u9 = 1.0447e5_rk8*alphat*et4*et2*wco2
      u13 = 2.8388e3_rk8*alphat*et4*wco2
      tpath = tbar
      tlocal = tbar
      tcrfac = sqrt((tlocal*r250)*(tpath*r300))
      posqt = (pinpl*rsslp+dpfco2*tcrfac)*rsqti
      rbeta7 = 1.0_rk8/(5.3228_rk8*posqt)
      rbeta8 = 1.0_rk8/(10.6576_rk8*posqt)
      rbeta9 = rbeta7
      rbeta13 = rbeta9
      f2co2 = u7/sqrt(4.0_rk8+u7*(1.0_rk8+rbeta7)) + &
              u8/sqrt(4.0_rk8+u8*(1.0_rk8+rbeta8)) + &
              u9/sqrt(4.0_rk8+u9*(1.0_rk8+rbeta9))
      f3co2 = u13/sqrt(4.0_rk8+u13*(1.0_rk8+rbeta13))
      tmp1 = log(1.0_rk8+f1sqwp)
      tmp2 = log(1.0_rk8+f2co2)
      tmp3 = log(1.0_rk8+f3co2)
      absbnd = (tmp1+2.0_rk8*t1co2*tmp2+2.0_rk8*tmp3)*sqti
      abso6 = trab2*emm*absbnd
      tco2 = 1.0_rk8/(1.0_rk8+10.0_rk8*u7/sqrt(4.0_rk8+u7*(1.0_rk8+rbeta7)))
      ! trab3(n) = 1. - bndfct*absbnd
      !
      ! Calculate trace gas absorptivity for nearest layer
      !
      ds2c   = abs(s2c(k2+1,n)-s2c(k2,n))*uinpl
      duptyp = abs(uptype(k2+1,n)-uptype(k2,n))*uinpl
      du1    = abs(ucfc11(k2+1,n)-ucfc11(k2,n))*winpl
      du2    = abs(ucfc12(k2+1,n)-ucfc12(k2,n))*winpl
      duch4  = abs(uch4(k2+1,n)-uch4(k2,n))*winpl
      du01   = abs(un2o0(k2+1,n)-un2o0(k2,n))*winpl
      du11   = abs(un2o1(k2+1,n)-un2o1(k2,n))*winpl
      duco11 = abs(uco211(k2+1,n)-uco211(k2,n))*winpl
      duco12 = abs(uco212(k2+1,n)-uco212(k2,n))*winpl
      duco13 = abs(uco213(k2+1,n)-uco213(k2,n))*winpl
      duco21 = abs(uco221(k2+1,n)-uco221(k2,n))*winpl
      duco22 = abs(uco222(k2+1,n)-uco222(k2,n))*winpl
      duco23 = abs(uco223(k2+1,n)-uco223(k2,n))*winpl
      abstrc = trcabn(tbar,dw,pnew,tco2,th2o,to3,ux,pinpl,   &
                      winpl,ds2c,duptyp,du1,du2,duch4,du01,du11, &
                      duco11,duco12,duco13,duco21,duco22,duco23,bplnk)
      !
      ! Total next layer absorptivity:
      !
      absgasnxt(k2,kn,n) = abso1 + abso2 + abso3 + &
                           abso4 + abso5 + abso6 + abstrc
#ifndef STDPAR_FIXED
    end do
    end do
#endif
    end do  !  end of nearest layer level loop
  end subroutine radabs
  !
  !-----------------------------------------------------------------------
  !
  ! Compute emissivity for H2O, CO2, O3, CH4, N2O, CFC11 and CFC12
  !
  ! H2O  ....  Uses nonisothermal emissivity for water vapor from
  !            Ramanathan, V. and  P.Downey, 1986: A Nonisothermal
  !            Emissivity and Absorptivity Formulation for Water Vapor
  !            Jouranl of Geophysical Research, vol. 91., D8, pp 8649-8666
  !
  !
  ! CO2  ....  Uses absorptance parameterization of the 15 micro-meter
  !            (500 - 800 cm-1) band system of Carbon Dioxide, from
  !            Kiehl, J.T. and B.P.Briegleb, 1991: A New Parameterization
  !            of the Absorptance Due to the 15 micro-meter Band System
  !            of Carbon Dioxide Jouranl of Geophysical Research,
  !            vol. 96., D5, pp 9013-9019
  !
  ! O3   ....  Uses absorptance parameterization of the 9.6 micro-meter
  !            band system of ozone, from Ramanathan, V. and R. Dickinson,
  !            1979: The Role of stratospheric ozone in the zonal and
  !            seasonal radiative energy balance of the earth-troposphere
  !            system. Journal of the Atmospheric Sciences, Vol. 36,
  !            pp 1084-1104
  !
  ! CH4  ....  Uses a broad band model for the 7.7 micron band of methane.
  !
  ! N20  ....  Uses a broad band model for the 7.8, 8.6 and 17.0 micron
  !            bands of nitrous oxide
  !
  ! CFC11 ...  Uses a quasi-linear model for the 9.2, 10.7, 11.8 and 12.5
  !            micron bands of CFC11
  !
  ! CFC12 ...  Uses a quasi-linear model for the 8.6, 9.1, 10.8 and 11.2
  !            micron bands of CFC12
  !
  ! Computes individual emissivities, accounting for band overlap, and
  ! sums to obtain the total.
  !
  ! Input arguments
  !
  !   s2c     - H2o continuum path length
  !   s2t     - Tmp and prs wghted h2o path length
  !   w       - H2o path length
  !   tplnke  - Layer planck temperature
  !   plh2o   - H2o prs wghted path length
  !   pnm     - Model interface pressure (dynes/cm*2)
  !   plco2   - Prs wghted path of co2
  !   co2pth  - Path of co2 (volume mixing ratio times pressure)
  !   tint    - Model interface temperatures
  !   tint4   - Tint to the 4th power
  !   tlayr   - K-1 model layer temperature
  !   tlayr4  - Tlayr to the 4th power
  !   plol    - Pressure wghtd ozone path
  !   plos    - Ozone path
  !   ucfc11  - CFC11 path length
  !   ucfc12  - CFC12 path length
  !   un2o0   - N2O path length
  !   un2o1   - N2O path length (hot band)
  !   uch4    - CH4 path length
  !   uco211  - CO2 9.4 micron band path length
  !   uco212  - CO2 9.4 micron band path length
  !   uco213  - CO2 9.4 micron band path length
  !   uco221  - CO2 10.4 micron band path length
  !   uco222  - CO2 10.4 micron band path length
  !   uco223  - CO2 10.4 micron band path length
  !   bn2o0   - pressure factor for n2o
  !   bn2o1   - pressure factor for n2o
  !   bch4    - pressure factor for ch4
  !   uptype  - p-type continuum path length
  !
  ! Output arguments
  !
  !   co2em   - Layer co2 normalzd plnck funct drvtv
  !   co2eml  - Intrfc co2 normalzd plnck func drvtv
  !   co2t    - Tmp and prs weighted path length
  !   h2otr   - H2o transmission over o3 band
  !   emplnk  - emissivity Planck factor
  !   emstrc  - total trace gas emissivity
  !
  subroutine radems(n1,n2,pnm,tint,tint4,tlayr,tlayr4,tplnke,co2pth,plos,  &
                    plol,plh2o,plco2,ucfc11,ucfc12,un2o0,un2o1,bn2o0,bn2o1,&
                    uch4,bch4,uco211,uco212,uco213,uco221,uco222,uco223,   &
                    uptype,wh2op,s2c,s2t,emplnk,co2t,co2em,co2eml,h2otr,   &
                    emsgastot,tcg,plh2ob,wb)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: pnm
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: tint, tint4
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: tlayr, tlayr4
    real(rk8), dimension(n1:n2), intent(in) :: tplnke
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: co2pth
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: plol, plos
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: plco2, plh2o
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: ucfc11, ucfc12
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: un2o0, un2o1
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: bn2o0, bn2o1
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: uch4, bch4
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: uco211, uco212
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: uco213, uco221
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: uco222, uco223
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: uptype
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: wh2op, s2c, s2t
    real(rk8), dimension(nlwspi,n1:n2), intent(in) :: emplnk
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: co2t, co2em, co2eml
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: h2otr
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: emsgastot
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: tcg
    real(rk8), dimension(2,kzp1,n1:n2), intent(in) :: plh2ob, wb
    !
    ! iband   - H2o band index
    !
    ! Local variables for H2O:
    !
    ! h2oems  - H2o emissivity
    ! tpathe  - Used to compute h2o emissivity
    ! a       - Eq(2) in table A3a of R&D
    ! corfac  - Correction factors in table A3b rotation band absorptivity
    ! dtp     - Path temperature minus 300 K used in
    ! dtx     - Planck temperature minus 250 K
    ! dty     - Path temperature minus 250 K
    ! dtz     - Planck temperature minus 300 K
    ! emis    - Total emissivity (h2o+co2+o3)
    ! rsum    - Eq(1) in table A2 of R&D
    ! term1   - Equation(5) in table A3a of R&D(1986)
    ! term2   - Delta a(Te) in table A3a of R&D(1986)
    ! term3   - B(T) function for rotation and vibration-rotation band emiss.
    ! term4   - Equation(6) in table A3a of R&D(1986)
    ! term5   - Delta a(Tp) in table A3a of R&D(1986)
    ! term6   - B(T) function for window region
    ! term7   - Kl_inf(i) in eq(8) of table A3a of R&D
    ! term8   - Delta kl_inf(i) in eq(8)
    ! term9   - B(T) function for 500-800 cm-1 region
    ! tr1     - Equation(6) in table A2 for 650-800
    ! tr2     - Equation(6) in table A2 for 500-650
    ! tr3     - Equation(4) in table A2 for 650-800
    ! tr4     - Equation(4),table A2 of R&D for 500-650
    ! tr7     - Equ. (6) times eq(4) in table A2 of R&D for 650-800 cm-1 region
    ! tr8     - Equ. (6) times eq(4) in table A2 of R&D for 500-650 cm-1 region
    ! uc      - Y + 0.002U in eq(8) of table A2 of R&D
    ! pnew    - Effective pressure for h2o linewidth
    ! trline  - Transmission due to H2O lines in window
    ! k21     - Exponential coefficient used to calc rot band transmissivity
    !           in the 650-800 cm-1 region (tr1)
    ! k22     - Exponential coefficient used to calc rot band transmissivity
    !           in the 500-650 cm-1 region (tr2)
    ! u       - Pressure weighted H2O path length
    ! uc1     - H2o continuum pathlength 500-800 cm-1
    ! a11     - A1 in table A3b for rotation band emiss
    ! a31     - A3 in table A3b for rotation band emiss
    ! a21     - First part in numerator of A2 table A3b
    ! a22     - Second part in numertor of A2 table A3b
    ! a23     - Denominator of A2 table A3b (rot band)
    ! t1t4    - Eq(3) in table A3a of R&D
    ! t2t5    - Eq(4) in table A3a of R&D
    ! fwk     - Equation(33) in R&D far wing correction
    ! a41     - Numerator in A2 in Vib-rot (table A3b)
    ! a51     - Denominator in A2 in Vib-rot(table A3b)
    ! a61     - A3 factor for Vib-rot band in table A3b
    ! phi     - Eq(11) in table A3a of R&D
    ! psi     - Eq(12) in table A3a of R&D
    ! ubar    - H2o scaled path comment eq(10) table A2
    ! g1      - Part of eq(10) table A2
    ! pbar    - H2o scaled pres comment eq(10) table A2
    ! g3      - Part of eq(10) table A2
    ! g2      - Part of arguement in eq(10) in table A2
    ! g4      - Arguement in exp() in eq(10) table A2
    ! cf812   - Eq(11) in table A2 of R&D
    ! troco2  - H2o overlap factor for co2 absorption
    !
    ! Local variables for CO2:
    !
    ! co2ems  - Co2 emissivity
    ! co2plk  - Used to compute co2 emissivity
    ! xsum    - Used to calculate path temperature
    ! t1i     - Co2 hot band temperature factor
    ! sqti    - Sqrt of temperature
    ! pi      - Pressure used in co2 mean line width
    ! et      - Co2 hot band factor
    ! et2     - Co2 hot band factor
    ! et4     - Co2 hot band factor
    ! omet    - Co2 stimulated emission term
    ! ex      - Part of co2 planck function
    ! f1co2   - Co2 weak band factor
    ! f2co2   - Co2 weak band factor
    ! f3co2   - Co2 weak band factor
    ! t1co2   - Overlap factor weak bands strong band
    ! sqwp    - Sqrt of co2 pathlength
    ! f1sqwp  - Main co2 band factor
    ! oneme   - Co2 stimulated emission term
    ! alphat  - Part of the co2 stimulated emiss term
    ! wco2    - Consts used to define co2 pathlength
    ! posqt   - Effective pressure for co2 line width
    ! rbeta7  - Inverse of co2 hot band line width par
    ! rbeta8  - Inverse of co2 hot band line width par
    ! rbeta9  - Inverse of co2 hot band line width par
    ! rbeta13 - Inverse of co2 hot band line width par
    ! tpath   - Path temp used in co2 band model
    ! tmp1    - Co2 band factor
    ! tmp2    - Co2 band factor
    ! tmp3    - Co2 band factor
    ! tlayr5  - Temperature factor in co2 Planck func
    ! rsqti   - Reciprocal of sqrt of temperature
    ! exm1sq  - Part of co2 Planck function
    ! u7      - Absorber amount for various co2 band systems
    ! u8      - Absorber amount for various co2 band systems
    ! u9      - Absorber amount for various co2 band systems
    ! u13     - Absorber amount for various co2 band systems
    !
    ! Local variables for O3:
    !
    ! o3ems   - Ozone emissivity
    ! dbvtt   - Tmp drvtv of planck fctn for tplnke
    ! te      - Temperature factor
    ! u1      - Path length factor
    ! u2      - Path length factor
    ! phat    - Effecitive path length pressure
    ! tlocal  - Local planck function temperature
    ! tcrfac  - Scaled temperature factor
    ! beta    - Absorption funct factor voigt effect
    ! realnu  - Absorption function factor
    ! o3bndi  - Band absorption factor
    !
    ! Transmission terms for various spectral intervals:
    !
    ! trem4   - H2o   800 - 1000 cm-1
    ! trem6   - H2o  1000 - 1200 cm-1
    ! absbnd  - Proportional to co2 band absorptance
    ! tco2    - co2 overlap factor
    ! th2o    - h2o overlap factor
    ! to3     - o3 overlap factor
    !
    integer(ik4) :: n
    real(rk8) :: a, a11, a21, a22, a23, a31, a41, a51, a61,  &
                 absbnd, alphat, beta, cf812, et, et2, et4, ex, &
                 exm1sq, f1co2, f1sqwp, f2co2, f3co2, fwk, g1,   &
                 g2, g3, g4, o3bndi, omet, oneme, pbar, phat,   &
                 phi, pi, posqt, psi, k21, k22, trem4, trem6,   &
                 rbeta13, rbeta7, rbeta8, rbeta9, realnu, rsqti,  &
                 sqti, sqwp, t1co2, t1i, t1t4, t2t5, tpathe,     &
                 tcrfac, te, tlayr5, tlocal, tmp1, tmp2, tmp3,   &
                 tpath, u1, u13, u2, u7, u8, u9, ubar, wco2,   &
                 tr1, tr2, tr3, tr4, tr7, tr8, corfac, dbvtt,   &
                 dtp, dtz, pnew, rsum, uc, uc1, ux, troco2,     &
                 tco2, to3, th2o, emstrc, h2oems, co2ems, o3ems, &
                 xsum, dtx, dty, co2plk
    real(rk8) :: tpcl, rhpath, qpath, ub1, ub2, pnewb1, pnewb2, uch2o
    real(rk8) :: emnw, emw
    real(rk8), dimension(4) :: term1, term2, term3, term4, term5
    real(rk8), dimension(4) :: emis
    real(rk8) :: term6, term9
    real(rk8), dimension(2) :: term7, term8, trline
    integer(ik4) :: k, kk, iband, l
#ifdef STDPAR_FIXED
    do concurrent ( n = n1:n2 ) local(term1,term2,term3,term4,term5, &
      term7,term8,emis,trline)
#else
    !$acc parallel loop collapse(1) gang vector &
    !$acc    private(term1,term2,term3,term4,term5,term7,term8,emis,trline)
    do n = n1, n2
#endif

      ex = exp(960.0_rk8/tplnke(n))
      co2plk = 5.0e8_rk8/((tplnke(n)**4)*(ex-1.0_rk8))
      co2t(1,n) = tplnke(n)
      xsum = co2t(1,n)*pnm(1,n)
      kk = 1
      do k = kzp1, 2, -1
        kk = kk + 1
        xsum = xsum + tlayr(kk,n)*(pnm(kk,n)-pnm(kk-1,n))
        ex = exp(960.0_rk8/tlayr(kk,n))
        tlayr5 = tlayr(kk,n)*tlayr4(kk,n)
        co2eml(kk-1,n) = 1.2e11_rk8*ex/(tlayr5*(ex-1.0_rk8)**2)
        co2t(kk,n) = xsum/pnm(kk,n)
      end do
      !
      ! bndfct = 2.d0*22.18/(sqrt(196.d0)*300.)
      ! Interface loop
      !
      do k = 1, kzp1
        !
        ! H2O emissivity
        !
        ! emis(1)     0 -  800 cm-1   rotation band
        ! emis(2)  1200 - 2200 cm-1   vibration-rotation band
        ! emis(3)   800 - 1200 cm-1   window
        ! emis(4)   500 -  800 cm-1   rotation band overlap with co2
        !
        ! For the p type continuum
        !
        ux = plh2o(k,n)
        uc = s2c(k,n) + 2.0e-3_rk8*ux
        pnew = ux/wh2op(k,n)
        !
        ! Apply scaling factor for 500-800 continuum
        !
        uc1 = (s2c(k,n)+1.7e-3_rk8*plh2o(k,n)) * &
              (1.0_rk8+2.0_rk8*s2c(k,n))/(1.0_rk8+15.0_rk8*s2c(k,n))
        if ( lh2otab ) then
          !
          ! CAM water vapour tables (non window and window bands; the
          ! 500-800 cm-1 overlap is in the non window band)
          !
          tpathe = tcg(k,n)/wh2op(k,n)
          dtx = tplnke(n) - 250.0_rk8
          dty = tpathe - 250.0_rk8
          tpcl = min(max(tpathe,min_tp_h2o),max_tp_h2o)
          qpath = max(wh2op(k,n)*egravgts/pnm(k,n),minqpath)
          rhpath = h2orh(qpath,tpcl,pnew*stdp)
          ub1 = plh2ob(1,k,n)/hcgpsi(tpcl,1)
          ub2 = plh2ob(2,k,n)/hcgpsi(tpcl,2)
          pnewb1 = ub1/wb(1,k,n)*hcgphi(tpcl,1)
          pnewb2 = ub2/wb(2,k,n)*hcgphi(tpcl,2)
          uch2o = (s2c(k,n)*ep2)/(qpath*fh2oself(tpcl))
          call h2otab(.true.,ub1,ub2,pnewb1,pnewb2,uch2o,tpcl, &
                      tplnke(n),rhpath,emnw,emw)
          term7(1) = coefj(1,1)+coefj(2,1)*dty*(1.0_rk8+c16*dty)
          term8(1) = coefk(1,1)+coefk(2,1)*dty*(1.0_rk8+c17*dty)
          term7(2) = coefj(1,2)+coefj(2,2)*dty*(1.0_rk8+c26*dty)
          term8(2) = coefk(1,2)+coefk(2,2)*dty*(1.0_rk8+c27*dty)
        else
          tpathe = s2t(k,n)/plh2o(k,n)
          dtx = tplnke(n) - 250.0_rk8
          dty = tpathe - 250.0_rk8
          dtz = dtx - 50.0_rk8
          dtp = dty - 50.0_rk8
          !
          ! emis(1)     0 -  800 cm-1   rotation band
          !
          do iband = 1, 3, 2
            term1(iband) = coefe(1,iband) + coefe(2,iband)*dtx *   &
                           (1.0_rk8+c1(iband)*dtx)
            term2(iband) = coefb(1,iband) + coefb(2,iband)*dtx *   &
                           (1.0_rk8+c2(iband)*dtx*(1.0_rk8+c3(iband)*dtx))
            term3(iband) = coefd(1,iband) + coefd(2,iband)*dtx *   &
                           (1.0_rk8+c4(iband)*dtx*(1.0_rk8+c5(iband)*dtx))
            term4(iband) = coefa(1,iband) + coefa(2,iband)*dty *   &
                           (1.0_rk8+c6(iband)*dty)
            term5(iband) = coefc(1,iband) + coefc(2,iband)*dty *   &
                           (1.0_rk8+c7(iband)*dty)
          end do
          a11 = 0.37_rk8 - 3.33e-5_rk8*dtz + 3.33e-6_rk8*dtz*dtz
          a31 = 1.07_rk8 - 1.00e-3_rk8*dtp + 1.475e-5_rk8*dtp*dtp
          a21 = 1.3870_rk8 + 3.80e-3_rk8*dtz - 7.8e-6_rk8*dtz*dtz
          a22 = 1.0_rk8 - 1.21e-3_rk8*dtp - 5.33e-6_rk8*dtp*dtp
          a23 = 0.9_rk8 + 2.62_rk8*sqrt(ux)
          corfac = a31*(a11+((a21*a22)/a23))
          t1t4 = term1(1)*term4(1)
          t2t5 = term2(1)*term5(1)
          a = t1t4 + t2t5/(1.0_rk8+t2t5*sqrt(ux)*corfac)
          fwk = fwcoef + fwc1/(1.0_rk8+fwc2*ux)
          rsum = exp(-a*(sqrt(ux)+fwk*ux))
          emis(1) = (1.0_rk8-rsum)*term3(1)
          ! trem1  = rsum
          !
          ! emis(2)  1200 - 2200 cm-1   vibration-rotation band
          !
          a41 = 1.75_rk8 - 3.96e-3_rk8*dtz
          a51 = 1.00_rk8 + 1.3_rk8*sqrt(ux)
          a61 = 1.00_rk8 + 1.25e-3_rk8*dtp + 6.25e-5_rk8*dtp*dtp
          corfac = 0.3_rk8*(1.0_rk8+(a41)/(a51))*a61
          t1t4 = term1(3)*term4(3)
          t2t5 = term2(3)*term5(3)
          a = t1t4 + t2t5/(1.0_rk8+t2t5*sqrt(ux)*corfac)
          fwk = fwcoef + fwc1/(1.0_rk8+fwc2*ux)
          rsum = exp(-a*(sqrt(ux)+fwk*ux))
          emis(2) = (1.0_rk8-rsum)*term3(3)
          ! trem7 = rsum
          !
          ! Line transmission in 800-1000 and 1000-1200 cm-1 intervals
          !
          ! emis(3)   800 - 1200 cm-1   window
          !
          do l = 1, 2
            phi = a1(l)*(dty+15.0_rk8)+a2(l)*(dty+15.0_rk8)**2
            psi = b1(l)*(dty+15.0_rk8)+b2(l)*(dty+15.0_rk8)**2
            phi = exp(phi)
            psi = exp(psi)
            ubar = wh2op(k,n)*phi
            ubar = (ubar*1.66_rk8)*r80257
            pbar = pnew*(psi/phi)
            cf812 = cfa1 + ((1.0_rk8-cfa1)/(1.0_rk8+ubar*pbar*10.0_rk8))
            g1 = (realk(l)*pbar)/(2.0_rk8*st(l))
            g2 = 1.0_rk8 + (ubar*4.0_rk8*st(l)*cf812)/pbar
            g3 = sqrt(g2) - 1.0_rk8
            g4 = g1*g3
            trline(l) = exp(-g4)
          end do
          term6 = coeff(1,1) + coeff(2,1)*dtx *     &
                  (1.0_rk8+c8*dtx*(1.0_rk8+c10*dtx *    &
                  (1.0_rk8+c12*dtx*(1.0_rk8+c14*dtx))))
          term7(1) = coefj(1,1)+coefj(2,1)*dty*(1.0_rk8+c16*dty)
          term8(1) = coefk(1,1)+coefk(2,1)*dty*(1.0_rk8+c17*dty)
          term7(2) = coefj(1,2)+coefj(2,2)*dty*(1.0_rk8+c26*dty)
          term8(2) = coefk(1,2)+coefk(2,2)*dty*(1.0_rk8+c27*dty)
          trem4 = exp(-(coefg(1,1)+coefg(2,1)*dtx)*uc)*trline(2)
          trem6 = exp(-(coefg(1,2)+coefg(2,2)*dtx)*uc)*trline(1)
          emis(3) = term6*(1.0_rk8-trem4*0.5_rk8-trem6*0.5_rk8)
          !
          ! emis(4)   500 -  800 cm-1   rotation band overlap with co2
          !
          term9 = coefi(1,1) + coefi(2,1)*dtx *  &
                  (1.0_rk8+c18*dtx*(1.0_rk8+c20*dtx * &
                  (1.0_rk8+c22*dtx*(1.0_rk8+c24*dtx))))
        end if
        k21 = term7(1) + term8(1)/(1.0_rk8+(c30+c31*(dty-10.0_rk8) * &
                 (dty-10.0_rk8))*sqrt(ux))
        k22 = term7(2) + term8(2)/(1.0_rk8+(c28+c29*(dty-10.0_rk8))*sqrt(ux))
        fwk = fwcoef + fwc1/(1.0_rk8+fwc2*ux)
        tr1 = exp(-(k21*(sqrt(ux)+fc1*fwk*ux)))
        tr2 = exp(-(k22*(sqrt(ux)+fc1*fwk*ux)))
        tr3 = exp(-((coefh(1,1)+coefh(2,1)*dtx)*uc1))
        tr4 = exp(-((coefh(1,2)+coefh(2,2)*dtx)*uc1))
        tr7 = tr1*tr3
        tr8 = tr2*tr4
        troco2 = 0.65_rk8*tr7 + 0.35_rk8*tr8
        th2o = tr8
        if ( lh2otab ) then
          h2oems = emnw + emw
        else
          emis(4) = term9*0.5_rk8*(tr1-tr7+tr2-tr8)
          h2oems = emis(1) + emis(2) + emis(3) + emis(4)
        end if
        ! trem2(n) = troco2
        !
        ! CO2 emissivity for 15 micron band system
        !
        t1i = exp(-480.0_rk8/co2t(k,n))
        sqti = sqrt(co2t(k,n))
        rsqti = 1.0_rk8/sqti
        et = t1i
        et2 = et*et
        et4 = et2*et2
        omet = 1.0_rk8 - 1.5_rk8*et2
        f1co2 = 899.70_rk8*omet*(1.0_rk8+1.94774_rk8*et+4.73486_rk8*et2)*rsqti
        sqwp = sqrt(plco2(k,n))
        f1sqwp = f1co2*sqwp
        t1co2 = 1.0_rk8/(1.0_rk8+245.18_rk8*omet*sqwp*rsqti)
        oneme = 1.0_rk8 - et2
        alphat = oneme**3*rsqti
        wco2 = 2.5221_rk8*co2pth(k,n)*regravgts
        u7 = 4.9411e4_rk8*alphat*et2*wco2
        u8 = 3.9744e4_rk8*alphat*et4*wco2
        u9 = 1.0447e5_rk8*alphat*et4*et2*wco2
        u13 = 2.8388e3_rk8*alphat*et4*wco2

        tpath = co2t(k,n)
        tlocal = tplnke(n)
        tcrfac = sqrt((tlocal*r250)*(tpath*r300))
        pi = pnm(k,n)*rsslp + 2.0_rk8*dpfco2*tcrfac
        posqt = pi/(2.0_rk8*sqti)
        rbeta7 = 1.0_rk8/(5.3288_rk8*posqt)
        rbeta8 = 1.0_rk8/(10.6576_rk8*posqt)
        rbeta9 = rbeta7
        rbeta13 = rbeta9
        f2co2 = (u7/sqrt(4.0_rk8+u7*(1.0_rk8+rbeta7))) + &
                (u8/sqrt(4.0_rk8+u8*(1.0_rk8+rbeta8))) + &
                (u9/sqrt(4.0_rk8+u9*(1.0_rk8+rbeta9)))
        f3co2 = u13/sqrt(4.0_rk8+u13*(1.0_rk8+rbeta13))
        tmp1 = log(1.0_rk8+f1sqwp)
        tmp2 = log(1.0_rk8+f2co2)
        tmp3 = log(1.0_rk8+f3co2)
        absbnd = (tmp1+2.0_rk8*t1co2*tmp2+2.0_rk8*tmp3)*sqti
        tco2 = 1.0_rk8/(1.0_rk8+10.0_rk8*(u7/sqrt(4.0_rk8+u7*(1.0_rk8+rbeta7))))
        co2ems = troco2*absbnd*co2plk
        ex = exp(960.0_rk8/tint(k,n))
        exm1sq = (ex-1.0_rk8)**2
        co2em(k,n) = 1.2e11_rk8*ex/(tint(k,n)*tint4(k,n)*exm1sq)
        ! trem3(n) = 1. - bndfct*absbnd
        !
        ! O3 emissivity
        !
        h2otr(k,n) = exp(-12.0_rk8*s2c(k,n))
        te = (co2t(k,n)/293.0_rk8)**0.7_rk8
        u1 = 18.29_rk8*plos(k,n)/te
        u2 = 0.5649_rk8*plos(k,n)/te
        phat = plos(k,n)/plol(k,n)
        tlocal = tplnke(n)
        tcrfac = sqrt(tlocal*r250)*te
        beta = (1.0_rk8/0.3205_rk8)*((1.0_rk8/phat)+(dpfo3*tcrfac))
        realnu = (1.0_rk8/beta)*te
        o3bndi = 74.0_rk8*te*(tplnke(n)/375.0_rk8)* &
                 log(1.0_rk8+fo3(u1,realnu)+fo3(u2,realnu))
        dbvtt = dbvt(tplnke(n))
        o3ems = dbvtt*h2otr(k,n)*o3bndi
        to3 = 1.0_rk8/(1.0_rk8+0.1_rk8*fo3(u1,realnu)+0.1_rk8*fo3(u2,realnu))
        ! trem5(n)    = 1.0_rk8-(o3bndi/(1060-980.))
        !
        ! Calculate trace gas emissivities
        !
        emstrc = trcems(co2t(k,n),pnm(k,n),ucfc11(k,n),ucfc12(k,n),  &
                        un2o0(k,n),un2o1(k,n),bn2o0(k,n),bn2o1(k,n), &
                        uch4(k,n),bch4(k,n),uco211(k,n),uco212(k,n), &
                        uco213(k,n),uco221(k,n),uco222(k,n),         &
                        uco223(k,n),uptype(k,n),wh2op(k,n),s2c(k,n), &
                        ux,emplnk(:,n),th2o,tco2,to3)
        !
        ! Total emissivity:
        !
        emsgastot(k,n) = h2oems + co2ems + o3ems + emstrc
      end do  ! End of interface loop
    end do
  end subroutine radems
  !
  !-----------------------------------------------------------------------
  !
  ! Set latitude and time dependent arrays for input to solar
  ! and longwave radiation.
  !
  ! Convert model pressures to cgs, compute path length arrays needed for the
  ! longwave radiation, and compute ozone mixing ratio, needed for the solar
  ! radiation.
  !
  !-----------------------------------------------------------------------
  !
  ! RegCM - The Sun/Earth geometry is moved elsewhere
  !
  subroutine radinp(n1,n2,pmid,pint,h2ommr,co2,cld,o3vmr, &
                    pbr,pnm,plco2,co2pth,plh2o,tclrsf,o3mmr)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: pint, cld
    real(rk8), dimension(kz,n1:n2), intent(in) :: pmid, h2ommr, o3vmr, co2
    real(rk8), dimension(kz,n1:n2), intent(out) :: pbr, o3mmr
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: plco2, co2pth, plh2o
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: pnm, tclrsf
    !
    ! vmmr - Ozone volume mixing ratio
    ! rmco2 - CO2 mass to volume mixing ratio
    !
    real(rk8), parameter :: vmmr = amo3/amd
    real(rk8), parameter :: rmco2 = amd/amco2
    integer(ik4) :: n, k
    !
    !------------------------------Arguments--------------------------------
    !
    ! Input arguments
    !
    ! pmid    - Pressure at model mid-levels (pascals)
    ! pint    - Pressure at model interfaces (pascals)
    ! h2ommr  - H2o mass mixing ratio
    ! co2     - Co2 mass mixing ratio
    ! cld     - Fractional cloud cover
    ! o3vmr   - ozone volume mixing ratio
    !
    ! Output arguments
    !
    ! pbr     - Pressure at interfaces (dynes/cm*2)
    ! pnm     - Pressure at mid-levels (dynes/cm*2)
    ! plco2   - Vert. pth lngth of co2 (prs-weighted)
    ! co2pth  - Vert. pth of co2 (volume mixing ratio times pressure)
    ! plh2o   - Vert. pth lngth h2o vap.(prs-weighted)
    ! o3mmr   - Ozone mass mixing ratio
    ! tclrsf  - Product of clr-sky fractions from top of atmosphere to level.
    !
    ! Convert pressure from pascals to dynes/cm2
    !
    do concurrent ( n = n1:n2 )
      do k = 1, kz
        pbr(k,n) = pmid(k,n)*10.0_rk8
        pnm(k,n) = pint(k,n)*10.0_rk8
      end do
      pnm(kzp1,n) = pint(kzp1,n)*10.0_rk8
      !
      ! Compute path quantities used in the longwave radiation:
      !
      plh2o(1,n) = rgsslp*h2ommr(1,n)*pnm(1,n)*pnm(1,n)
      plco2(1,n) = rgsslp*co2(1,n)*pnm(1,n)*pnm(1,n)
      co2pth(1,n) = rmco2*co2(1,n)*pnm(1,n)
      tclrsf(1,n) = 1.0_rk8
      do k = 1, kz
        plh2o(k+1,n) = plh2o(k,n) + rgsslp*(pnm(k+1,n)**2 - &
                       pnm(k,n)**2) * h2ommr(k,n)
        plco2(k+1,n) = plco2(k,n) + rgsslp*(pnm(k+1,n)**2 - &
                       pnm(k,n)**2) * co2(k,n)
        co2pth(k+1,n) = co2pth(k,n) + rmco2*(pnm(k+1,n) - &
                        pnm(k,n)) * co2(k,n)
        tclrsf(k+1,n) = tclrsf(k,n)*(1.0_rk8-cld(k+1,n))
      end do
      !
      ! Convert ozone volume mixing ratio to mass mixing ratio:
      !
      do k = 1, kz
        o3mmr(k,n) = vmmr*o3vmr(k,n)
      end do
    end do
  end subroutine radinp
  !
  !----------------------------------------------------------------------
  ! Calculate path lengths and pressure factors for CH4, N2O, CFC11
  ! and CFC12.
  !           Coded by J.T. Kiehl, November 21, 1994.
  !
  !-----------------------------------------------------------------------
  !
  !------------------------------Arguments--------------------------------
  !
  ! Input arguments
  !
  ! tnm    - Model level temperatures
  ! pnm    - Pressure at model interfaces (dynes/cm2)
  ! qmn    - h2o specific humidity
  ! cfc11  - CFC11 mass mixing ratio
  ! cfc12  - CFC12 mass mixing ratio
  ! n2o    - N2O mass mixing ratio
  ! ch4    - CH4 mass mixing ratio
  ! co2    - CO2 mass mixing ratio
  !
  ! Output arguments
  !
  ! ucfc11 - CFC11 path length
  ! ucfc12 - CFC12 path length
  ! un2o0  - N2O path length
  ! un2o1  - N2O path length (hot band)
  ! uch4   - CH4 path length
  ! uco211 - CO2 9.4 micron band path length
  ! uco212 - CO2 9.4 micron band path length
  ! uco213 - CO2 9.4 micron band path length
  ! uco221 - CO2 10.4 micron band path length
  ! uco222 - CO2 10.4 micron band path length
  ! uco223 - CO2 10.4 micron band path length
  ! bn2o0  - pressure factor for n2o
  ! bn2o1  - pressure factor for n2o
  ! bch4   - pressure factor for ch4
  ! uptype - p-type continuum path length
  !
  !-----------------------------------------------------------------------
  !
  subroutine trcpth(n1,n2,tnm,pnm,h2ommr,cfc11,cfc12,n2o,ch4,co2, &
                    ucfc11,ucfc12,un2o0,un2o1,uch4,uco211,uco212,    &
                    uco213,uco221,uco222,uco223,bn2o0,bn2o1,bch4,    &
                    uptype)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    real(rk8), dimension(kz,n1:n2), intent(in) :: tnm, h2ommr
    real(rk8), dimension(kz,n1:n2), intent(in) :: n2o, ch4, co2
    real(rk8), dimension(kz,n1:n2), intent(in) :: cfc11, cfc12
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: pnm
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: bch4, uch4
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: bn2o0, un2o0
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: bn2o1, un2o1
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: ucfc11, ucfc12
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: uco211, uco212
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: uco213, uco221
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: uco222, uco223
    real(rk8), dimension(kzp1,n1:n2), intent(out) :: uptype
    !
    !   co2fac - co2 factor
    !   alpha1 - stimulated emission term
    !   alpha2 - stimulated emission term
    !   rt     - reciprocal of local temperature
    !   rsqrt  - reciprocal of sqrt of temp
    !   pbar   - mean pressure
    !   dpnm   - difference in pressure
    !
    real(rk8), parameter :: diff = 1.66_rk8 ! diffusivity factor
    real(rk8) :: alpha1, alpha2, dpnm, pbar, rsqrt, rt, co2fac
    integer(ik4) :: n, k

    do concurrent ( n = n1:n2 )
      !-----------------------------------------------------------------------
      !   Calculate path lengths for the trace gases
      !-----------------------------------------------------------------------
      ucfc11(1,n) = 1.8_rk8*cfc11(1,n)*pnm(1,n)*regravgts
      ucfc12(1,n) = 1.8_rk8*cfc12(1,n)*pnm(1,n)*regravgts
      un2o0(1,n) = diff*1.02346e5_rk8*n2o(1,n)*pnm(1,n)*regravgts/sqrt(tnm(1,n))
      un2o1(1,n) = diff*2.01909_rk8*un2o0(1,n)*exp(-847.36_rk8/tnm(1,n))
      uch4(1,n) = diff*8.60957e4_rk8*ch4(1,n)*pnm(1,n)*regravgts/sqrt(tnm(1,n))
      co2fac = diff*co2(1,n)*pnm(1,n)*regravgts
      alpha1 = (1.0_rk8-exp(-1540.0_rk8/tnm(1,n)))**3/sqrt(tnm(1,n))
      alpha2 = (1.0_rk8-exp(-1360.0_rk8/tnm(1,n)))**3/sqrt(tnm(1,n))
      uco211(1,n) = 3.42217e3_rk8*co2fac*alpha1*exp(-1849.7_rk8/tnm(1,n))
      uco212(1,n) = 6.02454e3_rk8*co2fac*alpha1*exp(-2782.1_rk8/tnm(1,n))
      uco213(1,n) = 5.53143e3_rk8*co2fac*alpha1*exp(-3723.2_rk8/tnm(1,n))
      uco221(1,n) = 3.88984e3_rk8*co2fac*alpha2*exp(-1997.6_rk8/tnm(1,n))
      uco222(1,n) = 3.67108e3_rk8*co2fac*alpha2*exp(-3843.8_rk8/tnm(1,n))
      uco223(1,n) = 6.50642e3_rk8*co2fac*alpha2*exp(-2989.7_rk8/tnm(1,n))
      bn2o0(1,n) = diff*19.399_rk8*pnm(1,n)**2*n2o(1,n) * &
                 1.02346e5_rk8*regravgts/(sslp*tnm(1,n))
      bn2o1(1,n) = bn2o0(1,n)*exp(-847.36_rk8/tnm(1,n))*2.06646e5_rk8
      bch4(1,n) = diff*2.94449_rk8*ch4(1,n)*pnm(1,n)**2*regravgts * &
                8.60957e4_rk8/(sslp*tnm(1,n))
      uptype(1,n) = diff*h2ommr(1,n)*pnm(1,n)**2*exp(1800.0_rk8* &
                  (1.0_rk8/tnm(1,n)-r296))*regravgts/sslp
      do k = 1, kz
        rt = 1.0_rk8/tnm(k,n)
        rsqrt = sqrt(rt)
        pbar = ((pnm(k+1,n)+pnm(k,n))*0.5_rk8)/sslp
        dpnm = (pnm(k+1,n)-pnm(k,n))*regravgts
        alpha1 = diff*rsqrt*(1.0_rk8-exp(-1540.0_rk8/tnm(k,n)))**3
        alpha2 = diff*rsqrt*(1.0_rk8-exp(-1360.0_rk8/tnm(k,n)))**3
        ucfc11(k+1,n) = ucfc11(k,n) + 1.8_rk8*cfc11(k,n)*dpnm
        ucfc12(k+1,n) = ucfc12(k,n) + 1.8_rk8*cfc12(k,n)*dpnm
        un2o0(k+1,n) = un2o0(k,n) + diff*1.02346e5_rk8*n2o(k,n)*rsqrt*dpnm
        un2o1(k+1,n) = un2o1(k,n) + diff*2.06646e5_rk8*n2o(k,n) * &
                     rsqrt*exp(-847.36_rk8/tnm(k,n))*dpnm
        uch4(k+1,n) = uch4(k,n) + diff*8.60957e4_rk8*ch4(k,n)*rsqrt*dpnm
        uco211(k+1,n) = uco211(k,n) + 1.15_rk8*3.42217e3_rk8*alpha1 * &
                      co2(k,n)*exp(-1849.7_rk8/tnm(k,n))*dpnm
        uco212(k+1,n) = uco212(k,n) + 1.15_rk8*6.02454e3_rk8*alpha1 * &
                      co2(k,n)*exp(-2782.1_rk8/tnm(k,n))*dpnm
        uco213(k+1,n) = uco213(k,n) + 1.15_rk8*5.53143e3_rk8*alpha1 * &
                      co2(k,n)*exp(-3723.2_rk8/tnm(k,n))*dpnm
        uco221(k+1,n) = uco221(k,n) + 1.15_rk8*3.88984e3_rk8*alpha2 * &
                      co2(k,n)*exp(-1997.6_rk8/tnm(k,n))*dpnm
        uco222(k+1,n) = uco222(k,n) + 1.15_rk8*3.67108e3_rk8*alpha2 * &
                      co2(k,n)*exp(-3843.8_rk8/tnm(k,n))*dpnm
        uco223(k+1,n) = uco223(k,n) + 1.15_rk8*6.50642e3_rk8*alpha2 * &
                      co2(k,n)*exp(-2989.7_rk8/tnm(k,n))*dpnm
        bn2o0(k+1,n) = bn2o0(k,n) + diff*19.399_rk8*pbar*rt * &
                     1.02346e5_rk8*n2o(k,n)*dpnm
        bn2o1(k+1,n) = bn2o1(k,n) + diff*19.399_rk8*pbar*rt * &
                     2.06646e5_rk8*exp(-847.36_rk8/tnm(k,n))*n2o(k,n)*dpnm
        bch4(k+1,n) = bch4(k,n) + diff*2.94449_rk8*rt*pbar * &
                  8.60957e4_rk8*ch4(k,n)*dpnm
        uptype(k+1,n) = uptype(k,n) + diff*h2ommr(k,n)* &
                  exp(1800.0_rk8*(1.0_rk8/tnm(k,n)-r296))*pbar*dpnm
      end do
    end do
  end subroutine trcpth
  !
  !-----------------------------------------------------------------------
  !
  ! Solar radiation code
  !
  ! Basic method is Delta-Eddington as described in:
  !
  !    Briegleb, Bruce P., 1992: Delta-Eddington
  !    Approximation for Solar Radiation in the NCAR Community Climate Model,
  !    Journal of Geophysical Research, Vol 97, D7, pp7603-7612).
  !
  ! Two changes to the basic method described above are: (1) the distinction
  ! between liquid and ice particle clouds, and (2) the addition of an
  ! aerosol with sulfate radiative properties.
  !
  ! Divides solar spectrum into 18 intervals from 0.2-5.0 micro-meters.
  ! solar flux fractions specified for each interval. allows for
  ! seasonally and diurnally varying solar input.  Includes molecular,
  ! cloud, aerosol, and surface scattering, along with h2o,o3,co2,o2,cloud,
  ! and surface absorption. Computes delta-eddington reflections and
  ! transmissions assuming homogeneously mixed layers. Adds the layers
  ! assuming scattering between layers to be isotropic, and distinguishes
  ! direct solar beam from scattered radiation.
  !
  ! Note that an extra layer above the model top layer is added.
  !
  ! cgs units are used.
  !
  ! Special diagnostic calculation of the clear sky surface and total column
  ! absorbed flux is also done for cloud forcing diagnostics.
  !
  ! Input arguments
  !
  ! pnm     - Interface pressure (dynes/cm2)
  ! h2ommr  - Specific humidity (h2o mass mix ratio)
  ! co2     - Co2 mass mixing ratio
  ! o3mmr   - Ozone mass mixing ratio
  ! cld     - Fractional cloud cover
  ! clwp    - Layer liquid water path
  ! rel     - Liquid effective drop size (microns)
  ! rei     - Ice effective drop size (microns)
  ! fice    - Fractional ice content within cloud
  ! eccf    - Eccentricity factor (1.0_rk8/earth-sun dist ** 2)
  !
  ! Output arguments
  !
  ! solin    - Incident solar flux
  ! solout   - Outgoing solar flux
  ! qrs      - Solar heating rate
  ! fsns     - Surface absorbed solar flux
  ! fsnt     - Total column absorbed solar flux
  ! fsds     - Flux Shortwave Downwelling Surface
  ! fsnsc    - Clear sky surface absorbed solar flux
  ! fsntc    - Clear sky total column absorbed solar flx
  ! sols     - Direct solar rad incident on surface (< 0.7)
  ! soll     - Direct solar rad incident on surface (>= 0.7)
  ! solsd    - Diffuse solar rad incident on surface (< 0.7)
  ! solld    - Diffuse solar rad incident on surface (>= 0.7)
  ! fsnirt   - Near-IR flux absorbed at toa
  ! fsnrtc   - Clear sky near-IR flux absorbed at toa
  ! fsnirtsq - Near-IR flux absorbed at toa >= 0.7 microns
  !
  subroutine radcsw(n1,n2,eccf,pnm,h2ommr,co2,o3mmr,cld,clwp, &
                    rel,rei,fice,czen,czengt0,adirsw,adifsw,adirlw,     &
                    adiflw,asw,alw,solin,solout,qrs,fsns,fsnt,fsds,     &
                    fsnsc,fsntc,sols,soll,solsd,solld,fsnirt,fsnrtc,    &
                    fsnirtsq,abv,sol,aeradfo,aeradfos,tauxcl,tauxci,    &
                    outtaucl,outtauci)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    real(rk8), intent(in) :: eccf
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: pnm
    real(rk8), dimension(kz,n1:n2), intent(in) :: o3mmr, h2ommr
    real(rk8), dimension(kz,n1:n2), intent(in) :: co2
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: cld
    real(rk8), dimension(kz,n1:n2), intent(in) :: clwp, fice, rel, rei
    real(rk8), dimension(n1:n2), intent(in) :: czen
    logical, dimension(n1:n2), intent(in) :: czengt0
    real(rk8), dimension(n1:n2), intent(in) :: adirsw
    real(rk8), dimension(n1:n2), intent(in) :: adifsw
    real(rk8), dimension(n1:n2), intent(in) :: adirlw
    real(rk8), dimension(n1:n2), intent(in) :: adiflw
    real(rk8), dimension(n1:n2), intent(in) :: asw
    real(rk8), dimension(n1:n2), intent(in) :: alw
    real(rk8), dimension(n1:n2), intent(out) :: aeradfo
    real(rk8), dimension(n1:n2), intent(out) :: aeradfos
    real(rk8), dimension(n1:n2), intent(out) :: fsds
    real(rk8), dimension(n1:n2), intent(out) :: fsnirt
    real(rk8), dimension(n1:n2), intent(out) :: fsnirtsq
    real(rk8), dimension(n1:n2), intent(out) :: fsnrtc
    real(rk8), dimension(n1:n2), intent(out) :: fsns
    real(rk8), dimension(n1:n2), intent(out) :: fsnsc
    real(rk8), dimension(n1:n2), intent(out) :: fsnt
    real(rk8), dimension(n1:n2), intent(out) :: fsntc
    real(rk8), dimension(n1:n2), intent(out) :: solin
    real(rk8), dimension(n1:n2), intent(out) :: solout
    real(rk8), dimension(n1:n2), intent(out) :: soll
    real(rk8), dimension(n1:n2), intent(out) :: solld
    real(rk8), dimension(n1:n2), intent(out) :: sols
    real(rk8), dimension(n1:n2), intent(out) :: solsd
    real(rk8), dimension(n1:n2), intent(out) :: abv
    real(rk8), dimension(n1:n2), intent(out) :: sol
    real(rk8), dimension(kzp1,4,n1:n2), intent(out) ::  outtaucl, outtauci
    real(rk8), dimension(0:kz,n1:n2,nspi), intent(out) :: tauxcl, tauxci
    real(rk8), dimension(kz,n1:n2), intent(out) :: qrs
    !
    ! indxsl   - Index for cloud particle properties
    !
    ! A. Slingo's data for cloud particle radiative properties (from 'A
    ! GCM Parameterization for the Shortwave Properties of Water
    ! Clouds' JAS vol. 46 may 1989 pp 1419-1427)
    !
    ! abarl    - A coefficient for extinction optical depth
    ! bbarl    - B coefficient for extinction optical depth
    ! cbarl    - C coefficient for single particle scat albedo
    ! dbarl    - D coefficient for single particle scat albedo
    ! ebarl    - E coefficient for asymmetry parameter
    ! fbarl    - F coefficient for asymmetry parameter
    ! abarli   - A coefficient for current spectral interval
    ! bbarli   - B coefficient for current spectral interval
    ! cbarli   - C coefficient for current spectral interval
    ! dbarli   - D coefficient for current spectral interval
    ! ebarli   - E coefficient for current spectral interval
    ! fbarli   - F coefficient for current spectral interval
    !
    ! Caution... A. Slingo recommends no less than 4.0 micro-meters nor
    ! greater than 20 micro-meters
    !
    ! ice water coefficients (Ebert and Curry,1992, JGR, 97, 3831-3836)
    !
    ! abari    - a coefficient for extinction optical depth
    ! bbari    - b coefficient for extinction optical depth
    ! cbari    - c coefficient for single particle scat albedo
    ! dbari    - d coefficient for single particle scat albedo
    ! ebari    - e coefficient for asymmetry parameter
    ! fbari    - f coefficient for asymmetry parameter
    ! abarii   - A coefficient for current spectral interval
    ! bbarii   - B coefficient for current spectral interval
    ! cbarii   - C coefficient for current spectral interval
    ! dbarii   - D coefficient for current spectral interval
    ! ebarii   - E coefficient for current spectral interval
    ! fbarii   - F coefficient for current spectral interval
    ! wgtint   - Weight for specific spectral interval
    !
    ! Diagnostic and accumulation : note that sfltot, fswup, and
    ! fswdn are not used in the computation,but are retained for future
    ! use.
    !
    ! sfltot   - Spectrally summed total solar flux
    !
    ! Various arrays and other constants:
    !
    ! sqrco2   - Square root of the co2 mass mixg ratio
    ! tmp1     - Temporary constant array
    ! tmp2     - Temporary constant array
    ! pdel     - Pressure difference across layer
    ! path     - Mass path of layer
    ! xptop    - Lower interface pressure of extra layer
    ! ptho2    - Used to compute mass path of o2
    ! ptho3    - Used to compute mass path of o3
    ! pthco2   - Used to compute mass path of co2
    ! pthh2o   - Used to compute mass path of h2o
    ! h2ostr   - Inverse square root h2o mass mixing ratio
    ! wavmid   - Spectral interval middle wavelength
    ! trayoslp - Rayleigh optical depth/standard pressure
    ! tmp1l    - Temporary constant array
    ! tmp2l    - Temporary constant array
    ! tmp3l    - Temporary constant array
    ! tmp1i    - Temporary constant array
    ! tmp2i    - Temporary constant array
    ! tmp3i    - Temporary constant array
    ! rdenom   - Multiple scattering term
    ! psf      - Frac of solar flux in spect interval
    ! zenfac   - Square root of cos solar zenith angle
    ! aeradfo  - spectrally integrated aerosol radiative forcing ( TOA)
    !-----------------------------------------------------------------------
    !
    ! diralb   - direct albedo in current interval
    ! difalb   - diffuse albedo in current interval
    real(rk8), dimension(n1:n2) :: diralb, difalb
    ! Aerosol optical properties
    real(rk8), dimension(n1:n2) :: tauaer, tauasc, gtota, ftota
    ! solflx   - Solar flux in current interval
    real(rk8), dimension(n1:n2) :: solflx
    ! uth2o    - Total column  absorber amount of h2o
    ! uto3     - Total column  absorber amount of  o3
    ! utco2    - Total column  absorber amount of co2
    ! uto2     - Total column  absorber amount of  o2
    real(rk8), dimension(n1:n2) :: uth2o, uto3, utco2, uto2
    ! ref net TOA flux
    real(rk8), dimension(n1:n2) :: toafsnsc, toafsntc
    !!!!!!!!!!!!!!!!!!!!!!!
    ! These arrays are defined for kz model layers; 0 refers to the
    ! extra layer on top:
    ! rdir     - Layer reflectivity to direct rad
    ! rdif     - Layer reflectivity to diffuse rad
    ! tdir     - Layer transmission to direct rad
    ! tdif     - Layer transmission to diffuse rad
    real(rk8), dimension(0:kz,n1:n2) :: rdir, rdif, tdir, tdif
    ! explay   - Solar beam exp transmission for layer
    real(rk8), dimension(0:kz,n1:n2) :: explay
    ! flxdiv   - Flux divergence for layer
    real(rk8), dimension(0:kz,n1:n2) :: flxdiv
    ! totfld   - Spectrally summed flux divergence
    real(rk8), dimension(0:kz,n1:n2) :: totfld
    ! wcl      - liquid cloud single scattering albedo
    ! gcl      - liquid cloud asymmetry parameter
    ! fcl      - liquid cloud forward scattered fraction
    ! wci      - ice cloud single scattering albedo
    ! gci      - ice cloud asymmetry parameter
    ! fci      - ice cloud forward scattered fraction
    real(rk8), dimension(0:kz,n1:n2) :: wcl, gcl, fcl
    real(rk8), dimension(0:kz,n1:n2) :: wci, gci, fci
    ! uh2o     - Layer absorber amount of h2o
    ! uo3      - Layer absorber amount of  o3
    ! uco2     - Layer absorber amount of co2
    ! uo2      - Layer absorber amount of  o2
    real(rk8), dimension(0:kz,n1:n2) :: uh2o , uo3, uco2, uo2
    ! rupdir   - Ref to dir rad for layers below
    ! rupdif   - Ref to dif rad for layers below
    ! rdndif   - Ref to dif rad for layers above
    ! exptdn   - Solar beam exp down transm from top
    ! tottrn   - Total transmission for layers above
    ! fluxup   - Up   flux at model interface
    ! fluxdn   - Down flux at model interface
    ! pflx     - Interface press, including extra layer
    ! fswup    - Spectrally summed up flux
    ! fswdn    - Spectrally summed down flux
    real(rk8), dimension(0:kzp1,n1:n2) :: rupdir, rupdif, rdndif
    real(rk8), dimension(0:kzp1,n1:n2) :: exptdn, tottrn
    real(rk8), dimension(0:kzp1,n1:n2) :: fluxup, fluxdn
    real(rk8), dimension(0:kzp1,n1:n2) :: fswup, fswdn
    real(rk8), dimension(0:kzp1,n1:n2) :: pflx
    !!!!!!!!!!!!!!!!!!!!!!!
    real(rk8) :: abarii, abarli, bbarii, bbarli, cbarii, cbarli, &
                 dbarii, dbarli, ebarii, ebarli, fbarii, fbarli, &
                 psf, trayoslp, wavmid, wgtint
    real(rk8), dimension(4) :: ww
    integer(ik4) :: n, k, indxsl, ns, is
    real(rk8), parameter :: tmp1 = 0.5_rk8/(egravgts*sslp)
    real(rk8), parameter :: tmp2 = delta*regravgts
    real(rk8) :: sqrco2, xptop, pdel, path
    real(rk8) :: ptho2, ptho3, pthco2, pthh2o, h2ostr
    real(rk8) :: tmp1l, tmp2l, tmp3l, tmp1i, tmp2i, tmp3i
    real(rk8) :: rdenom, zenfac
#ifdef DEBUG
    character(len=dbgslen) :: subroutine_name = 'radcsw'
    integer(ik4) :: indx = 0
    call time_begin(subroutine_name,indx)
#endif
    !
    ! Initialize output fields:
    !
    !$acc kernels
    fsds(:) = 0.0_rk8
    fsnirt(:) = 0.0_rk8
    fsnrtc(:) = 0.0_rk8
    fsnirtsq(:) = 0.0_rk8
    fsnt(:) = 0.0_rk8
    fsns(:) = 0.0_rk8
    solin(:) = 0.0_rk8
    solout(:) = 0.0_rk8
    fsnsc(:) = 0.0_rk8
    fsntc(:) = 0.0_rk8
    sols(:) = 0.0_rk8
    soll(:) = 0.0_rk8
    solsd(:) = 0.0_rk8
    solld(:) = 0.0_rk8
    abv(:) = 0.0_rk8
    sol(:) = 0.0_rk8
    aeradfo(:) = 0.0_rk8
    aeradfos(:) = 0.0_rk8
    toafsntc(:) = 0.0_rk8
    toafsnsc(:) = 0.0_rk8
    outtaucl(:,:,:) = 0.0_rk8
    outtauci(:,:,:) = 0.0_rk8
    tauxcl(:,:,:) = 0.0_rk8
    tauxci(:,:,:) = 0.0_rk8
    qrs(:,:) = 0.0_rk8
    !$acc end kernels
    ww(:) = 0.0_rk8
    !
    ! Define solar incident radiation and interface pressures:
    !
#ifdef STDPAR_FIXED
    do concurrent ( n = n1:n2 )
#else
    !$acc parallel loop collapse(1) gang vector
    do n = n1, n2
#endif
      !
      ! Initialize spectrally integrated totals:
      !
      fswup(kzp1,n) = 0.0_rk8
      fswdn(kzp1,n) = 0.0_rk8
      if ( czengt0(n) ) then
        solin(n) = scon*eccf*czen(n)
        pflx(0,n) = 0.0_rk8
        do k = 1, kzp1
          pflx(k,n) = pnm(k,n)
        end do
        !
        ! Compute optical paths:
        ! CO2, old scheme path scaling with the square root of the
        ! mass mixing ratio (top layer value above the model top)
        !
        sqrco2 = sqrt(co2(1,n))
        xptop = pflx(1,n)
        ptho2 = o2mmr*xptop*regravgts
        ptho3 = o3mmr(1,n)*xptop*regravgts
        pthco2 = sqrco2*(xptop*regravgts)
        h2ostr = sqrt(1.0_rk8/h2ommr(1,n))
        zenfac = sqrt(czen(n))
        pthh2o = (xptop**2)*tmp1 + &
          (xptop*regravgts) * (h2ostr*zenfac*delta)
        uh2o(0,n) = h2ommr(1,n)*pthh2o
        uco2(0,n) = zenfac*pthco2
        uo2(0,n) = zenfac*ptho2
        uo3(0,n) = ptho3
        do k = 1, kz
          pdel = pflx(k+1,n) - pflx(k,n)
          path = pdel*regravgts
          ptho2 = o2mmr*path
          ptho3 = o3mmr(k,n)*path
          sqrco2 = sqrt(co2(k,n))
          pthco2 = sqrco2*path
          h2ostr = sqrt(1.0_rk8/h2ommr(k,n))
          pthh2o = (pflx(k+1,n)**2-pflx(k,n)**2) * &
                    tmp1 + pdel*h2ostr*zenfac*tmp2
          uh2o(k,n) = h2ommr(k,n)*pthh2o
          uco2(k,n) = zenfac*pthco2
          uo2(k,n) = zenfac*ptho2
          uo3(k,n) = ptho3
        end do
        !
        ! Compute column absorber amounts for the clear sky computation:
        !
        uth2o(n) = 0.0_rk8
        uto3(n) = 0.0_rk8
        utco2(n) = 0.0_rk8
        uto2(n) = 0.0_rk8
        do k = 1, kz
          uth2o(n) = uth2o(n) + uh2o(k,n)
          uto3(n) = uto3(n) + uo3(k,n)
          utco2(n) = utco2(n) + uco2(k,n)
          uto2(n) = uto2(n) + uo2(k,n)
        end do
        do k = 0, kz
          totfld(k,n) = 0.0_rk8
          fswup(k,n) = 0.0_rk8
          fswdn(k,n) = 0.0_rk8
        end do
        !
        ! Set cloud properties for top (0) layer; so long as tauxcl is zero,
        ! there is no cloud above top of model; the other cloud properties
        ! are arbitrary:
        !
        wcl(0,n) = verynearone
        gcl(0,n) = 0.850_rk8
        fcl(0,n) = 0.725_rk8
        wci(0,n) = verynearone
        gci(0,n) = 0.850_rk8
        fci(0,n) = 0.725_rk8
      end if
    end do
    !
    ! Begin spectral loop
    !
    do ns = 1, nspi
      !
      ! Begin spectral loop
      !
      wgtint = nirwgt(ns)
      !
      ! Set index for cloud particle properties based on the wavelength,
      ! according to A. Slingo (1989) equations 1-3:
      ! Use index 1 (0.25 to 0.69 micrometers) for visible
      ! Use index 2 (0.69 - 1.19 micrometers) for near-infrared
      ! Use index 3 (1.19 to 2.38 micrometers) for near-infrared
      ! Use index 4 (2.38 to 4.00 micrometers) for near-infrared
      !
      ! Note that the minimum wavelength is encoded (with 0.001, 0.002,
      ! 0.003) in order to specify the index appropriate for the
      ! near-infrared cloud absorption properties
      !
      indxsl = 0
      if ( wavmax(ns) <= 0.70_rk8 ) then
        indxsl = 1
      else if ( abs(wavmin(ns)-0.700_rk8) < dlowval ) then
        indxsl = 2
      else if ( abs(wavmin(ns)-0.701_rk8) < dlowval ) then
        indxsl = 3
      else if ( abs(wavmin(ns)-0.702_rk8) < dlowval .or. &
                    wavmin(ns) > 2.38_rk8 ) then
        indxsl = 4
      end if
      !
      ! Set cloud extinction optical depth, single scatter albedo,
      ! asymmetry parameter, and forward scattered fraction:
      !
      abarli = abarl(indxsl)
      bbarli = bbarl(indxsl)
      cbarli = cbarl(indxsl)
      dbarli = dbarl(indxsl)
      ebarli = ebarl(indxsl)
      fbarli = fbarl(indxsl)

      abarii = abari(indxsl)
      bbarii = bbari(indxsl)
      cbarii = cbari(indxsl)
      dbarii = dbari(indxsl)
      ebarii = ebari(indxsl)
      fbarii = fbari(indxsl)

      ww(indxsl) = ww(indxsl) + 1.0_rk8
      !
      ! Set reflectivities for surface based on mid-point wavelength
      !
      wavmid = (wavmin(ns)+wavmax(ns))*0.5_rk8
      do concurrent ( n = n1:n2 )
        if ( czengt0(n) ) then
          do k = 1, kz
            !
            ! liquid
            !
            tmp1l = abarli + bbarli/rel(k,n)
            tmp2l = 1.0_rk8 - cbarli - dbarli*rel(k,n)
            tmp3l = fbarli*rel(k,n)
            !
            ! ice
            !
            tmp1i = abarii + bbarii/rei(k,n)
            tmp2i = 1.0_rk8 - cbarii - dbarii*rei(k,n)
            tmp3i = fbarii*rei(k,n)
            !
            !  Cloud fraction incorporated into cloud extinction optical depth
            !  found April 12 2000, Filippo found the different scheme here:
            !
            ! Scheme     1
            ! The one in ccm3.6.6
            !tauxcl(k,n,ns) = clwp(k,n) * tmp1l * &
            !          (1.0_rk8-fice(k,n)) * cld(k,n) * sqrt(cld(k,n))
            !tauxci(k,n,ns) = clwp(k,n) * tmp1i * &
            !           fice(k,n) * cld(k,n) * sqrt(cld(k,n))
            !
            ! Scheme     2
            ! unknown origin (?????)
            !tauxcl(k,n,ns) = ((clwp(k,n)*cld(k,n))* &
            !              (1.0_rk8-fice(k,n))*tmp1l) / &
            !              (1.0_rk8+(1.0_rk8-0.85_rk8)*((1.0_rk8-cld(k,n))*      &
            !              (clwp(k,n)*tmp1l*(1.0_rk8-fice(k,n)))))
            !tauxci(k,n,ns) = (clwp(k,n)*cld(k,n)*fice(k,n)*tmp1i) /  &
            !              (1.0_rk8+(1.0_rk8-0.78_rk8)*((1.0_rk8-cld(k,n)) * &
            !              (clwp(k,n)*tmp1i*fice(k,n))))
            !
            tauxcl(k,n,ns) = ((clwp(k,n)*cld(k,n)) * &
              (1.0_rk8-fice(k,n))*tmp1l) / &
              (1.0_rk8+(1.0_rk8-0.85_rk8)*((1.0_rk8-cld(k,n))*      &
              (clwp(k,n)*tmp1l*(1.0_rk8-fice(k,n)))))
            tauxci(k,n,ns) = (clwp(k,n)*cld(k,n)*fice(k,n)*tmp1i) /  &
                          (1.0_rk8+(1.0_rk8-0.78_rk8)*((1.0_rk8-cld(k,n)) * &
                          (clwp(k,n)*tmp1i*fice(k,n))))
            outtaucl(k,indxsl,n) = outtaucl(k,indxsl,n) + tauxcl(k,n,ns)
            outtauci(k,indxsl,n) = outtauci(k,indxsl,n) + tauxci(k,n,ns)
            !
            !scheme     3
            ! tauxcl(k,n,ns) = clwp(k,n)*tmp1l* &
            !           (1.0_rk8-fice(k,n))*cld(k,n)**0.85
            ! tauxci(k,n,ns) = clwp(k,n)*tmp1i*fice(k,n)*cld(k,n)**0.85
            !
            ! Do not let single scatter albedo be 1; delta-eddington
            ! solution for non-conservative case:
            !
            wcl(k,n) = min(tmp2l,verynearone)
            gcl(k,n) = ebarli + tmp3l
            fcl(k,n) = gcl(k,n)*gcl(k,n)

            wci(k,n) = min(tmp2i,verynearone)
            gci(k,n) = ebarii + tmp3i
            fci(k,n) = gci(k,n)*gci(k,n)
          end do
          if ( wavmid < 0.7_rk8 ) then
            !
            ! Wavelength less  than 0.7 micro-meter
            !
            diralb(n) = adirsw(n)
            difalb(n) = adifsw(n)
          else
            !
            ! Wavelength greater than 0.7 micro-meter
            !
            diralb(n) = adirlw(n)
            difalb(n) = adiflw(n)
          end if
        end if
      end do

      trayoslp = raytau(ns)/sslp
      !
      ! Layer input properties now completely specified; compute the
      ! delta-Eddington solution reflectivities and transmissivities
      ! for each layer, starting from the top and working downwards:
      !
      ! options for aerosol: no climatic feedback if idirect == 1
      ! should be consistent with aeroppt routine
      !
      call radded(n1,n2,trayoslp,czen,czengt0,pflx,       &
                  abh2o(ns),abo3(ns),abco2(ns),abo2(ns),  &
                  uh2o,uo3,uco2,uo2,tauxcl(:,:,ns),       &
                  wcl,gcl,fcl,tauxci(:,:,ns),wci,gci,fci, &
                  tauxar3d(:,:,ns),tauasc3d(:,:,ns),      &
                  gtota3d(:,:,ns),ftota3d(:,:,ns),        &
                  tottrn,exptdn,rdndif,rdif,tdif,rdir,tdir,explay)
      do concurrent ( n = n1:n2 )
        if ( czengt0(n) ) then
          rupdir(kzp1,n) = diralb(n)
          rupdif(kzp1,n) = difalb(n)
          !
          ! Compute reflectivity to direct and diffuse radiation for layers
          ! below by adding succesive layers starting from the surface and
          ! working upwards:
          !
          do k = kz, 0, -1
            rdenom = 1.0_rk8/(1.0_rk8-(rdif(k,n)*rupdif(k+1,n)))
            rupdir(k,n) = rdir(k,n) + tdif(k,n) *      &
                          (rupdir(k+1,n)*explay(k,n) + &
                           rupdif(k+1,n)*(tdir(k,n)-explay(k,n)))*rdenom
            rupdif(k,n) = rdif(k,n) + rupdif(k+1,n)*(tdif(k,n)**2)*rdenom
          end do
          !
          ! Compute up and down fluxes for each interface, using the added
          ! atmospheric layer properties at each interface:
          !
          do k = 0, kzp1
            rdenom = 1.0_rk8/(1.0_rk8-(rdndif(k,n)*rupdif(k,n)))
            fluxup(k,n) = (exptdn(k,n)*rupdir(k,n)+   &
                          (tottrn(k,n)-exptdn(k,n))*rupdif(k,n))*rdenom
            fluxdn(k,n) = exptdn(k,n) +                              &
                          (tottrn(k,n) - exptdn(k,n) + exptdn(k,n) * &
                          (rupdir(k,n)*rdndif(k,n)))*rdenom
          end do
          !
          ! Compute flux divergence in each layer using the interface up
          ! and down fluxes:
          !
          do k = 0, kz
            flxdiv(k,n) = (fluxdn(k,n) - fluxdn(k+1,n)) + &
                          (fluxup(k+1,n) - fluxup(k,n))
          end do
        end if
      end do
      !
      ! Monochromatic computation completed; accumulate in totals;
      ! adjust fraction within spectral interval to allow for the
      ! possibility of sub-divisions within a particular interval:
      !
      psf = 1.0_rk8
      if ( abs(ph2o(ns)) > dlowval ) psf = psf*ph2o(ns)
      if ( abs(pco2(ns)) > dlowval ) psf = psf*pco2(ns)
      if ( abs(po2(ns)) > dlowval ) psf = psf*po2(ns)
      do concurrent ( n = n1:n2 )
        if ( czengt0(n) ) then
          solflx(n) = solin(n)*frcsol(ns)*psf
          fsnt(n) = fsnt(n) + solflx(n)*(fluxdn(1,n)    - fluxup(1,n))
          fsns(n) = fsns(n) + solflx(n)*(fluxdn(kzp1,n) - fluxup(kzp1,n))
          solout(n) = solout(n) + solflx(n)*fluxup(0,n)
          fswup(0,n) = fswup(0,n) + solflx(n)*fluxup(0,n)
          fswdn(0,n) = fswdn(0,n) + solflx(n)*fluxdn(0,n)
          !
          ! Down spectral fluxes need to be in mks; thus the 0.001
          ! conversion factors
          !
          if ( wavmid < 0.7_rk8 ) then
            sols(n) = sols(n) + (exptdn(kzp1,n)*solflx(n))*0.001_rk8
            solsd(n) = solsd(n) + &
                       ((fluxdn(kzp1,n)-exptdn(kzp1,n))*solflx(n))*0.001_rk8
            abv(n) = abv(n) + ((solflx(n) *               &
                       (fluxdn(kzp1,n)-fluxup(kzp1,n)))*  &
                       (1.0_rk8-asw(n))/(1.0_rk8-diralb(n)))*0.001_rk8
          else
            soll(n) = soll(n) + (exptdn(kzp1,n)*solflx(n))*0.001_rk8
            solld(n) = solld(n) + &
                   ((fluxdn(kzp1,n)-exptdn(kzp1,n))*solflx(n))*0.001_rk8
            fsnirtsq(n) = fsnirtsq(n) + solflx(n)*(fluxdn(0,n)-fluxup(0,n))
            abv(n) = abv(n) + &
                       ((solflx(n)*(fluxdn(kzp1,n)-fluxup(kzp1,n)))* &
                       (1.0_rk8-alw(n))/(1.0_rk8-diralb(n)))*0.001_rk8
          end if
          fsnirt(n) = fsnirt(n)+wgtint*solflx(n)*(fluxdn(0,n)-fluxup(0,n))
          do k = 0, kz
            totfld(k,n) = totfld(k,n) + solflx(n)*flxdiv(k,n)
            fswup(k+1,n) = fswup(k+1,n) + solflx(n)*fluxup(k+1,n)
            fswdn(k+1,n) = fswdn(k+1,n) + solflx(n)*fluxdn(k+1,n)
          end do
          ! solar is incident visible solar radiation
          if ( ns == 8 ) then
            sol(n) = (solflx(n)*fluxdn(kzp1,n))*0.001_rk8
          end if
        end if
      end do

      !sfltot = 0.0_rk8
      !do n = n1, n2
      !  if ( czengt0(n) ) then
      !    sfltot = sfltot + solflx(n)
      !  end if
      !end do

      do concurrent ( n = n1:n2 )
        tauaer(n) = tauxar3d(1,n,ns)
        tauasc(n) = tauasc3d(1,n,ns)
        ftota(n) =  ftota3d(1,n,ns)
        gtota(n) =  gtota3d(1,n,ns)
        do k = 2, kz
          tauaer(n) = tauaer(n) + tauxar3d(k,n,ns)
          tauasc(n) = tauasc(n) + tauasc3d(k,n,ns)
          ftota(n) =  ftota(n)  + ftota3d(k,n,ns)
          gtota(n) =  gtota(n)  + gtota3d(k,n,ns)
        end do
      end do
      !FAB
      ! CLEAR SKY CALCULATION PLUS AEROSOL
      ! FORCING RAD CLR is called 2 times, one with O aerosol OP, and
      ! one with actual aerosol. DIFFERENCE  in net TOA SW for the two
      ! case is saved as one more variable in the rad file. The
      ! outputed TOASW ( fsntc, clrst) is accounting for aerosol.
      !FAB
      if ( linteract ) then
        !
        ! Following code is the diagnostic clear sky computation:
        !
        ! Compute delta-Eddington solution reflectivities and
        ! transmissivities for the entire column; note, for
        ! convenience, we use mod_the same reflectivity and transmissivity
        ! arrays as for the full calculation above, where 0 for layer
        ! quantities refers to the entire atmospheric column, and where
        ! 0 for interface quantities refers to top of atmos- phere,
        ! while 1 refers to the surface:
        !
        call radclr(n1,n2,trayoslp,czen,czengt0,.true.,pflx,  &
                    abh2o(ns),abco2(ns),abo2(ns),abo3(ns),    &
                    uth2o,uto3,utco2,uto2,tauaer,tauasc,gtota,&
                    ftota,tottrn,exptdn,rdndif,rdif,tdif,rdir,tdir,explay)
        !
        ! Compute reflectivity to direct and diffuse radiation for
        ! entire column; 0,1 on layer quantities refers to two
        ! effective layers overlying surface; 0 on interface quantities
        ! refers to top of column; 2 on interface quantities refers to
        ! the surface:
        !
        do concurrent ( n = n1:n2 )
          if ( czengt0(n) ) then
            rupdir(2,n) = diralb(n)
            rupdif(2,n) = difalb(n)
            do k = 1, 0, -1
              rdenom = 1.0_rk8/(1.0_rk8-rdif(k,n)*rupdif(k+1,n))
              rupdir(k,n) = rdir(k,n) + tdif(k,n) *                    &
                            (rupdir(k+1,n)*explay(k,n)+rupdif(k+1,n) * &
                            (tdir(k,n)-explay(k,n)))*rdenom
              rupdif(k,n) = rdif(k,n) + rupdif(k+1,n)*(tdif(k,n)**2)*rdenom
            end do
            !
            ! Compute up and down fluxes for each interface, using the added
            ! atmospheric layer properties at each interface:
            !
            do k = 0, 2
              rdenom = 1.0_rk8/(1.0_rk8-rdndif(k,n)*rupdif(k,n))
              fluxup(k,n) = (exptdn(k,n)*rupdir(k,n)+(tottrn(k,n) - &
                            exptdn(k,n))*rupdif(k,n))*rdenom
              fluxdn(k,n) = exptdn(k,n) +                           &
                            (tottrn(k,n)-exptdn(k,n)+exptdn(k,n) *  &
                             rupdir(k,n)*rdndif(k,n))*rdenom
            end do
            ! SAVE the ref net TOA flux
            ! ( and put back the cumul variables to 0.)
            toafsntc(n) = toafsntc(n) + solflx(n)*(fluxdn(0,n)-fluxup(0,n))
            toafsnsc(n) = toafsnsc(n) + solflx(n)*(fluxdn(2,n)-fluxup(2,n))
          end if
        end do

        !toafsnrtc = 0.0_rk8
        !do n = n1, n2
        !  if ( czengt0(n) ) then
        !    toafsnrtc = toafsnrtc + wgtint*solflx(n)*(fluxdn(0,n)-fluxup(0,n))
        !  end if
        !end do
        !
        ! End of clear sky calculation with O aerosol OP
        !
      end if
      !
      ! Following code is the diagnostic clear sky computation:
      !
      ! Compute delta-Eddington solution reflectivities and
      ! transmissivities for the entire column; note, for convenience,
      ! we use mod_the same reflectivity and transmissivity arrays as for
      ! the full calculation above, where 0 for layer quantities refers
      ! to the entire atmospheric column, and where 0 for interface
      ! quantities refers to top of atmos- phere, while 1 refers to the
      ! surface:
      !
      call radclr(n1,n2,trayoslp,czen,czengt0,.false.,pflx, &
                  abh2o(ns),abco2(ns),abo2(ns),abo3(ns),    &
                  uth2o,uto3,utco2,uto2,tauaer,tauasc,gtota,&
                  ftota,tottrn,exptdn,rdndif,rdif,tdif,rdir,tdir,explay)
      !
      ! Compute reflectivity to direct and diffuse radiation for entire
      ! column; 0,1 on layer quantities refers to two effective layers
      ! overlying surface; 0 on interface quantities refers to top of
      ! column; 2 on interface quantities refers to the surface:
      !
      do concurrent ( n = n1:n2 )
        if ( czengt0(n) ) then
          rupdir(2,n) = diralb(n)
          rupdif(2,n) = difalb(n)
          do k = 1, 0, -1
            rdenom = 1.0_rk8/(1.0_rk8-rdif(k,n)*rupdif(k+1,n))
            rupdir(k,n) = rdir(k,n) + tdif(k,n) *     &
                          (rupdir(k+1,n)*explay(k,n)+ &
                           rupdif(k+1,n)*(tdir(k,n)-explay(k,n)))*rdenom
            rupdif(k,n) = rdif(k,n) + rupdif(k+1,n)*tdif(k,n)**2*rdenom
          end do
          !
          ! Compute up and down fluxes for each interface, using the added
          ! atmospheric layer properties at each interface:
          !
          do k = 0, 2
            rdenom = 1.0_rk8/(1.0_rk8-rdndif(k,n)*rupdif(k,n))
            fluxup(k,n) = (exptdn(k,n)*rupdir(k,n)+(tottrn(k,n) - &
                           exptdn(k,n))*rupdif(k,n))*rdenom
            fluxdn(k,n) = exptdn(k,n) +                           &
                          (tottrn(k,n)-exptdn(k,n)+exptdn(k,n) *  &
                           rupdir(k,n)*rdndif(k,n))*rdenom
          end do
          fsntc(n) = fsntc(n) + solflx(n)*(fluxdn(0,n)-fluxup(0,n))
          fsnsc(n) = fsnsc(n) + solflx(n)*(fluxdn(2,n)-fluxup(2,n))
          fsnrtc(n) = fsnrtc(n)+wgtint*solflx(n)*(fluxdn(0,n)-fluxup(0,n))
        end if
      end do
      !
      ! End of clear sky calculation
      !
    end do ! End of spectral interval loop

    do concurrent ( k = 1:kzp1, is = 1:4, n = n1:n2 )
      outtaucl(k,is,n) = outtaucl(k,is,n) / ww(is)
      outtauci(k,is,n) = outtauci(k,is,n) / ww(is)
    end do

    ! FAB calculation of TOA aerosol radiative forcing
    ! convert from cgs to MKS
    if ( linteract ) then
      do concurrent ( n = n1:n2 )
        if ( czengt0(n) ) then
          aeradfo(n) = -(toafsntc(n)-fsntc(n)) * 0.001_rk8
          aeradfos(n) = -(toafsnsc(n)-fsnsc(n)) * 0.001_rk8
        end if
      end do
    end if
    !
    ! Compute solar heating rate (k/s)
    !
    do concurrent( n = n1:n2, k = 1:kz )
      if ( czengt0(n) ) then
        qrs(k,n) = -(gocp*totfld(k,n))/(pnm(k,n)-pnm(k+1,n))
      end if
    end do
    !
    ! Set the downwelling flux at the surface
    !
    do concurrent ( n = n1:n2 )
      fsds(n) = fswdn(kzp1,n)
    end do
#ifdef DEBUG
    call time_end(subroutine_name,indx)
#endif
  end subroutine radcsw
  !
  !-----------------------------------------------------------------------
  !
  ! Compute longwave radiation heating rates and boundary fluxes
  !
  ! Uses broad band absorptivity/emissivity method to compute clear sky;
  ! assumes randomly overlapped clouds with variable cloud emissivity to
  ! include effects of clouds.
  !
  ! Computes clear sky absorptivity/emissivity at lower frequency (in
  ! general) than the model radiation frequency; uses previously computed
  ! and stored values for efficiency
  !
  ! Note: This subroutine contains vertical indexing which proceeds
  !       from bottom to top rather than the top to bottom indexing
  !       used in the rest of the model.
  !
  ! Input arguments
  !
  ! ts      - Ground (skin) temperature
  ! emiss   - Emissivity of surface
  !
  ! Input arguments which are only passed to other routines
  !
  ! tnm     - Level temperature
  ! h2ommr  - Level moisture field
  ! o3vmr   - ozone volume mixing ratio
  ! pbr     - Level pressure (dynes/cm*2)
  ! pnm     - Model interface pressure (dynes/cm*2)
  ! pmln    - Ln(pmid)
  ! piln    - Ln(pint)
  ! plco2   - Path length co2
  ! co2pth  - Path of co2 (volume mixing ratio times pressure)
  ! plh2o   - Path length h2o
  ! co2     - carbon dioxide mass mixing ratio
  ! n2o     - nitrous oxide mass mixing ratio
  ! ch4     - methane mass mixing ratio
  ! cfc11   - cfc11 mass mixing ratio
  ! cfc12   - cfc12 mass mixing ratio
  ! tclrsf  - Clear sky fraction
  !
  ! Input/Output arguments
  !
  ! cld      - Cloud cover
  !
  ! Output arguments
  !
  ! qrl     - Longwave heating rate
  ! flns    - Surface cooling flux
  ! flnt    - Net outgoing flux
  ! lwout   - outgoing LW flux
  ! lwin    - incoming LW flux
  ! flnsc   - Clear sky surface cooing
  ! flntc   - Net clear sky outgoing flux
  ! flwds   - Down longwave flux at surface
  !
  !  cs is clearsky
  !  Aerosol longwave added
  !
  !
  ! Absorptivity and emissivity tables of the long wave computation, from
  ! the column state. Also called at restart to rebuild the tables of the
  ! last update from its saved inputs (radtables).
  !
  subroutine radabsems(n1,n2,ts,tnm,pnm,h2ommr,pmln,piln,plh2o,pbr,  &
                       o3vmr,cfc11,cfc12,n2o,ch4,co2,co2pth,plco2,   &
                       absgasnxt,absgastot,emsgastot)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    real(rk8), dimension(n1:n2), intent(in) :: ts
    real(rk8), dimension(kz,n1:n2), intent(in) :: tnm, h2ommr, pmln, pbr
    real(rk8), dimension(kz,n1:n2), intent(in) :: o3vmr
    real(rk8), dimension(kz,n1:n2), intent(in) :: cfc11, cfc12, n2o, ch4, co2
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: pnm, piln, plh2o
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: co2pth, plco2
    real(rk8), dimension(kz,4,n1:n2), intent(inout) :: absgasnxt
    real(rk8), dimension(kzp1,kzp1,n1:n2), intent(inout) :: absgastot
    real(rk8), dimension(kzp1,n1:n2), intent(inout) :: emsgastot
    real(rk8), dimension(kzp1,n1:n2) :: bch4, bn2o0, bn2o1
    real(rk8), dimension(nlwspi,n1:n2) :: emplnk
    real(rk8), dimension(kzp1,n1:n2) :: co2em, co2eml, co2t, h2otr
    real(rk8), dimension(kzp1,n1:n2) :: ucfc11, ucfc12, un2o0, un2o1, uch4
    real(rk8), dimension(kzp1,n1:n2) :: uco211, uco212, uco213
    real(rk8), dimension(kzp1,n1:n2) :: uco221, uco222, uco223
    real(rk8), dimension(kzp1,n1:n2) :: uptype, plol, plos
    real(rk8), dimension(kzp1,n1:n2) :: tplnka, s2c, s2t, wh2op, tcg
    real(rk8), dimension(2,kzp1,n1:n2) :: plh2ob, wb
    real(rk8), dimension(kzp1,n1:n2) :: tint, tint4, tlayr, tlayr4
    real(rk8), dimension(n1:n2) :: tplnke
    real(rk8), dimension(nlwspi,kzp1,n1:n2) :: abplnk1, abplnk2
    !
    ! Temperatures and h2o path lengths
    !
    call radtpl(n1,n2,ts,tnm,pnm,h2ommr,pmln,piln,plh2o, &
                tint,tint4,tlayr,tlayr4,tplnka,s2t,s2c,wh2op,tplnke, &
                tcg,plh2ob,wb)
    !
    ! Compute ozone path lengths at frequency of a/e calculation.
    !
    call radoz2(n1,n2,o3vmr,pnm,plos,plol)
    !
    ! Compute trace gas path lengths
    !
    call trcpth(n1,n2,tnm,pnm,h2ommr,cfc11,cfc12,n2o,ch4,co2, &
                ucfc11,ucfc12,un2o0,un2o1,uch4,uco211,uco212,    &
                uco213,uco221,uco222,uco223,bn2o0,bn2o1,bch4,    &
                uptype)
    !
    ! Calculate trace gas Planck functions
    !
    call trcplk(n1,n2,tint,tlayr,tplnke,emplnk,abplnk1,abplnk2)
    !
    ! Compute total emissivity:
    !
    call radems(n1,n2,pnm,tint,tint4,tlayr,tlayr4,tplnke,co2pth,plos,&
                plol,plh2o,plco2,ucfc11,ucfc12,un2o0,un2o1,bn2o0,    &
                bn2o1,uch4,bch4,uco211,uco212,uco213,uco221,uco222,  &
                uco223,uptype,wh2op,s2c,s2t,emplnk,co2t,co2em,co2eml,&
                h2otr,emsgastot,tcg,plh2ob,wb)
    !
    ! Compute total absorptivity:
    !
    call radabs(n1,n2,pnm,pbr,piln,pmln,tint,tlayr,co2em,co2eml,     &
                co2pth,tplnka,s2c,s2t,wh2op,h2otr,co2t,plco2,plh2o,  &
                plol,plos,abplnk1,abplnk2,ucfc11,ucfc12,un2o0,un2o1, &
                bn2o0,bn2o1,uch4,bch4,uco211,uco212,uco213,uco221,   &
                uco222,uco223,uptype,absgasnxt,absgastot,tcg,plh2ob,wb)
  end subroutine radabsems

  subroutine radclw(n1,n2,labsem,ts,emiss,tnm,h2ommr,co2,  &
                    o3vmr,pbr,pnm,pmln,piln,n2o,ch4,cfc11,cfc12,cld, &
                    plco2,co2pth,plh2o,tclrsf,flns,flnt,lwout,lwin,flnsc,   &
                    flntc,flwds,fslwdcs,aerlwfo,aerlwfos,absgasnxt,  &
                    absgastot,emsgastot,qrl)
    implicit none
    integer(ik4), intent(in) :: n1, n2
    logical, intent(in) :: labsem
    real(rk8), dimension(n1:n2), intent(in) :: ts, emiss
    real(rk8), dimension(kz,n1:n2), intent(in) :: h2ommr, tnm
    real(rk8), dimension(kz,n1:n2), intent(in) :: pbr, pmln, o3vmr
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: piln, pnm
    real(rk8), dimension(kz,n1:n2), intent(in) :: cfc11, cfc12
    real(rk8), dimension(kz,n1:n2), intent(in) :: ch4, n2o, co2
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: cld, plco2, plh2o
    real(rk8), dimension(kzp1,n1:n2), intent(in) :: co2pth
    real(rk8), dimension(kzp1,n1:n2), intent(inout) :: tclrsf
    real(rk8), dimension(n1:n2), intent(out) :: flns, flnsc, flnt
    real(rk8), dimension(n1:n2), intent(out) :: flntc, flwds, fslwdcs
    real(rk8), dimension(n1:n2), intent(out) :: lwout, lwin
    real(rk8), dimension(n1:n2), intent(out) :: aerlwfo, aerlwfos
    real(rk8), dimension(kz,4,n1:n2), intent(inout) :: absgasnxt
    real(rk8), dimension(kzp1,n1:n2), intent(inout) :: emsgastot
    real(rk8), dimension(kzp1,kzp1,n1:n2), intent(inout) :: absgastot
    real(rk8), dimension(kz,n1:n2), intent(out) :: qrl
    !
    ! Local variables
    !
    real(rk8), dimension(kzp1,n1:n2) :: emstot
    real(rk8), dimension(kzp1,kzp1,n1:n2) :: abstot
    real(rk8), dimension(kz,4,n1:n2) :: absnxt
    real(rk8), dimension(kz,4,n1:n2) :: xuinpl
    ! tplnka   - Planck fnctn level temperature
    real(rk8), dimension(kzp1,n1:n2) :: tplnka
    ! tint    - Interface temperature
    ! tint4   - Interface temperature**4
    ! tlayr   - Level temperature
    ! tlayr4  - Level temperature**4
    real(rk8), dimension(kzp1,n1:n2) :: tint, tint4, tlayr, tlayr4
    ! wh2op   - H2o path
    real(rk8), dimension(kzp1,n1:n2) :: wh2op
    ! s2c     - H2o cont amount
    ! s2t     - H2o cont temperature
    real(rk8), dimension(kzp1,n1:n2) :: s2c, s2t, tcg
    real(rk8), dimension(2,kzp1,n1:n2) :: plh2ob, wb
    ! ful     - Total upwards longwave flux
    ! fsul    - Clear sky upwards longwave flux
    ! fdl     - Total downwards longwave flux
    ! fsdl    - Clear sky downwards longwv flux
    real(rk8), dimension(kzp1,n1:n2) :: ful, ful0
    real(rk8), dimension(kzp1,n1:n2) :: fdl, fdl0
    real(rk8), dimension(kzp1,n1:n2) :: fsul, fsul0
    real(rk8), dimension(kzp1,n1:n2) :: fsdl, fsdl0
    ! fis     - Flx integral sum
    real(rk8), dimension(kzp1,kzp1,n1:n2) :: fis, fis0
    ! rtclrsf - 1.0_rk8/tclrsf(k,n)
    real(rk8), dimension(kzp1,n1:n2) :: rtclrsf
    ! tplnke  - Planck fnctn temperature
    real(rk8), dimension(n1:n2) :: tplnke
    ! fclb4   - Sig t**4 for cld bottom interfc
    ! fclt4   - Sig t**4 for cloud top interfc
    real(rk8), dimension(kz,n1:n2) :: fclb4, fclt4
    ! abplnk1 - non-nearest layer Plack factor
    ! abplnk2 - nearest layer factor
    ! klov    - Cloud lowest level index
    ! khiv    - Cloud highest level index
    ! khivm   - khiv(n) - 1
    integer(ik4), dimension(n1:n2) :: klov, khiv, khivm
    ! Control logicals
    logical, dimension(n1:n2) :: skip, done
    logical :: lstart
    integer(ik4) :: n, khighest, irad, nradaer
    integer(ik4) :: k, km, k1, k2, k3
    real(rk8) :: bk1, bk2, absbt, tmp, tmp1, delt, delt1
    real(rk8) :: p1, p2, rdpnmsq
    integer(ik4) :: km1, km2, km3, km4
#ifdef DEBUG
    character(len=dbgslen) :: subroutine_name = 'radclw'
    integer(ik4) :: indx = 0
    call time_begin(subroutine_name,indx)
#endif

    do concurrent ( n = n1:n2 )
      rtclrsf(1,n) = 1.0_rk8/tclrsf(1,n)
      do k = 1, kz
        fclb4(k,n) = 0.0_rk8
        fclt4(k,n) = 0.0_rk8
        tclrsf(k+1,n) = tclrsf(k,n)*(1.0_rk8-cld(k+1,n))
        rtclrsf(k+1,n) = 1.0_rk8/tclrsf(k+1,n)
      end do
    end do
    !
    ! Nearest layer subdivision factors (as uinpl in radabs) for the
    ! aerosol long wave transmission, from the current pressures.
    !
    if ( linteract ) then
      do concurrent ( n = n1:n2 )
        do k = 1, kz
          p1 = (pbr(k,n)+pnm(k+1,n))*0.5_rk8
          p2 = (pbr(k,n)+pnm(k,n))*0.5_rk8
          rdpnmsq = 1.0_rk8/(pnm(k+1,n)**2-pnm(k,n)**2)
          xuinpl(k,1,n) = (pnm(k+1,n)**2-p1**2)*rdpnmsq
          xuinpl(k,2,n) = -(pnm(k,n)**2-p2**2)*rdpnmsq
          xuinpl(k,3,n) = -(pnm(k,n)**2-p1**2)*rdpnmsq
          xuinpl(k,4,n) = (pnm(k+1,n)**2-p2**2)*rdpnmsq
        end do
      end do
    end if
    !
    ! Calculate some temperatures needed to derive absorptivity and
    ! emissivity, as well as some h2o path lengths
    !
    call radtpl(n1,n2,ts,tnm,pnm,h2ommr,pmln,piln,plh2o, &
                tint,tint4,tlayr,tlayr4,tplnka,s2t,s2c,wh2op,tplnke, &
                tcg,plh2ob,wb)
    !
    ! do emissivity and absorptivity calculations
    ! only if abs/ems computation
    !
    if ( labsem ) then
      call radabsems(n1,n2,ts,tnm,pnm,h2ommr,pmln,piln,plh2o,pbr,  &
                     o3vmr,cfc11,cfc12,n2o,ch4,co2,co2pth,plco2,   &
                     absgasnxt,absgastot,emsgastot)
    end if
    !
    ! Find the lowest and highest level cloud for each grid point
    ! Note: Vertical indexing here proceeds from bottom to top
    !
    do concurrent ( n = n1:n2 )
      klov(n) = 0
      done(n) = .false.
      do k = 1, kz
        if ( .not. done(n) .and. cld(kzp2-k,n) > 0.0_rk8 ) then
          done(n) = .true.
          klov(n) = k
        end if
      end do
      if ( klov(n) > 1 ) then
        skip(n) = .false.
      else
        skip(n) = .true.
      end if
      khiv(n) = klov(n)
      done(n) = .false.
      do k = kz, 1, -1
        if ( skip(n) ) cycle
        if ( .not. done(n) .and. cld(kzp2-k,n) > 0.0_rk8 ) then
          done(n) = .true.
          khiv(n) = k
        end if
      end do
      khivm(n) = khiv(n) - 1
      if ( skip(n) ) cycle
      !
      ! Note: Vertical indexing here proceeds from bottom to top
      !
      do k = klov(n), khiv(n)
        fclt4(kzp1-k,n) = stebol*tint4(kzp2-k,n)
        fclb4(kzp1-k,n) = stebol*tint4(kzp3-k,n)
      end do
    end do
    !
    ! option to calculate LW aerosol radiative forcing
    !
    ! FAB LW radiative forcing ( rad=1 : avec dust)
    !
    nradaer = 1
    if ( linteract ) then
      nradaer = 2
    end if

    do irad = 1, nradaer
      !
      ! Compute sums used in integrals (all longitude points)
      !
      ! Definition of bk1 & bk2 depends on finite differencing.  for
      ! trapezoidal rule bk1=bk2. trapezoidal rule applied for nonadjacent
      ! layers only.
      !
      ! delt=t**4 in layer above current sigma level km.
      ! delt1=t**4 in layer below current sigma level km.
      !
      do concurrent ( n = n1:n2 )
        do km = 1, 4
          do k = 1, kz
            absnxt(k,km,n) = absgasnxt(k,km,n)
          end do
        end do
        do k = 1, kzp1
          emstot(k,n)   = emsgastot(k,n)
        end do
        do km = 1, kzp1
          do k = 1, kzp1
            abstot(k,km,n) = absgastot(k,km,n)
          end do
        end do
        if  ( linteract .and. irad == 2 ) then
          do km = 1, 4
            do k = 1, kz
              absnxt(k,km,n) = 1.0_rk8-(1.0_rk8-absgasnxt(k,km,n)) * &
                              (aertrlw(k,k+1,n)**xuinpl(k,km,n))
            end do
          end do
          do k = 1, kzp1
            emstot(k,n) = 1.0_rk8-(1.0_rk8-emsgastot(k,n)) * aertrlw(k,1,n)
          end do
          do km = 1, kzp1
            do k = 1, kzp1
              abstot(k,km,n) = 1.0_rk8-(1.0_rk8-absgastot(k,km,n)) * &
                               aertrlw(k,km,n)
            end do
          end do
        end if
        delt = tint4(kz,n) - tlayr4(kzp1,n)
        delt1 = tlayr4(kzp1,n) - tint4(kzp1,n)
        fis(kzp1,kzp1,n) = stebol*(delt1*absnxt(kz,1,n) + &
                         delt*absnxt(kz,4,n))
        fis(kz,kzp1,n) = stebol*(delt*absnxt(kz,2,n) + &
                         delt1*absnxt(kz,3,n))
        do k = 1, kz - 1
          bk2 = (abstot(k,kz,n)+abstot(k,kzp1,n))*0.5_rk8
          bk1 = bk2
          fis(k,kzp1,n) = stebol*(bk2*delt+bk1*delt1)
        end do
        do km = kz, 2, -1
          delt = tint4(km-1,n) - tlayr4(km,n)
          delt1 = tlayr4(km,n) - tint4(km,n)
          !
          ! All k, km>1
          !
          do k = kzp1, 1, -1
            if ( k == km ) then
              bk2 = absnxt(km-1,4,n)
              bk1 = absnxt(km-1,1,n)
            else if ( k == km-1 ) then
              bk2 = absnxt(km-1,2,n)
              bk1 = absnxt(km-1,3,n)
            else
              bk2 = 0.5_rk8 * (abstot(k,km-1,n) + abstot(k,km,n))
              bk1 = bk2
            end if
            fis(k,km,n) = fis(k,km+1,n) + stebol*(bk2*delt + bk1*delt1)
          end do
        end do
        !
        ! Computation of clear sky fluxes always set first level of fsul
        !
        ! Clear sky downward flux at the surface does not depend on
        ! the surface upward flux: compute it first and add the
        ! reflected part (1-emiss)*fsdl to the surface upward flux.
        !
        absbt = emstot(kzp1,n) * stebol * tplnke(n)**4
        fsdl(kzp1,n) = absbt - fis(kzp1,2,n)
        fsul(kzp1,n) = emiss(n) * stebol * ts(n)**4 + &
                       (1.0_rk8 - emiss(n)) * fsdl(kzp1,n)
        !
        ! Downward clear sky fluxes store intermediate quantities in down
        ! flux Initialize fluxes to clear sky values.
        !
        tmp = fsul(kzp1,n) - stebol*tint4(kzp1,n)
        fsul(1,n) = fsul(kzp1,n) - abstot(1,kzp1,n) * tmp + fis(1,2,n)
        fsdl(1,n) = emstot(1,n) * stebol * tplnke(n)**4
        ful(1,n) = fsul(1,n)
        fdl(1,n) = fsdl(1,n)
        do k = 2, kz
          fsul(k,n) = fsul(kzp1,n) - abstot(k,kzp1,n)*tmp + fis(k,k+1,n)
          ful(k,n) = fsul(k,n)
          fsdl(k,n) = stebol*(tplnke(n)**4) * emstot(k,n) - &
                              (fis(k,2,n)-fis(k,k+1,n))
          fdl(k,n) = fsdl(k,n)
        end do
        !
        ! fsdl(kzp1,n) assumes isothermal layer
        !
        !
        ! Store the downward emission from level 1 = total gas emission *
        ! sigma t**4.  fsdl does not yet include all terms
        !
        ful(kzp1,n) = fsul(kzp1,n)
        fdl(kzp1,n) = fsdl(kzp1,n)
      end do
      !
      ! FAB radiative forcing sur fsul
      !
      if ( linteract .and. irad == 1 ) then
        do concurrent ( k1 = 1:kzp1, n = n1:n2 )
          fsul0(k1,n) = fsul(k1,n) ! save fsul0 = no dust
          fsdl0(k1,n) = fsdl(k1,n) !
          ful0(k1,n) = ful(k1,n)
          fdl0(k1,n) = fdl(k1,n)
        end do
        do concurrent ( k2 = 1:kzp1, k1 = 1:kzp1, n = n1:n2 )
          fis0(k2,k1,n) = fis(k2,k1,n)
        end do
      end if

    end do ! end rad loop
    !
    ! FAB after this DO loop fsul account for dust LW effect
    ! which is OK in case of idirect=2
    ! also convert rad for to MKSA
    if ( linteract ) then
      do concurrent ( n = n1:n2 )
        aerlwfo(n) = (fsul0(1,n) - fsul(1,n) ) * 0.001_rk8
        aerlwfos(n) = ( (fsul0(kzp1,n) - fsdl0(kzp1,n)) - &
                        (fsul(kzp1,n)  - fsdl(kzp1,n) ) ) * 0.001_rk8
      end do
      ! return to no aerosol LW effect situation if idirect == 1
      if ( lzero ) then
        do concurrent ( k1 = 1:kzp1, n = n1:n2 )
          fsul(k1,n) = fsul0(k1,n)
          fsdl(k1,n) = fsdl0(k1,n)
          ful(k1,n) = ful0(k1,n)
          fdl(k1,n) = fdl0(k1,n)
        end do
        do concurrent ( k2 = 1:kzp1, k1 = 1:kzp1, n = n1:n2 )
          fis(k2,k1,n) = fis0(k2,k1,n)
        end do
      end if
    end if ! end aersol rad diagnostic
    !
    ! FAB MODIF  : save downward clear sky long wave flux in surface
    !
    do concurrent ( n = n1:n2 )
      fslwdcs(n) = fsdl(kzp1,n)
    end do
    !
    ! Modifications for clouds
    !
    ! Further qualify longitude subset for computations.  Select only
    ! those locations where there are clouds
    ! (total cloud fraction <= 1.e-3 treated as clear)
    !
    do concurrent ( n = n1:n2 )
      if ( tclrsf(kzp1,n) < 0.999_rk8 ) then
        skip(n) = .false.
      else
        skip(n) = .true.
      end if
    end do
    !
    ! Compute downflux at level 1 for cloudy sky
    !
    do concurrent ( n = n1:n2 )
      if ( skip(n) ) cycle
      !
      ! First clear sky flux plus flux from cloud at level 1
      !
      fdl(kzp1,n) = fsdl(kzp1,n)*tclrsf(kz,n) * &
                    rtclrsf(kzp1-khiv(n),n)+fclb4(kz-1,n)*cld(kz,n)
    end do
    !
    ! Flux emitted by other layers
    ! Note: Vertical indexing here proceeds from bottom to top
    !
    khighest = 0
    !$acc parallel loop reduction(max:khighest)
    do n = n1, n2
      khighest = max(khighest,khiv(n))
    end do

    do concurrent ( n = n1:n2 )
      if ( skip(n) ) cycle
      do km = 3, khighest
        km1 = kzp1 - km
        km2 = kzp2 - km
        km4 = kzp4 - km
        if ( km <= khiv(n) ) then
          tmp1 = cld(km2,n)*tclrsf(kz,n)*rtclrsf(km2,n)
          fdl(kzp1,n) = fdl(kzp1,n) + (fclb4(km1,n)-fis(kzp1,km4,n))*tmp1
        end if
      end do
      !
      ! Note: Vertical indexing here proceeds from bottom to top
      !
      do k = 1, khighest - 1
        k1 = kzp1 - k
        k2 = kzp2 - k
        k3 = kzp3 - k
        if ( k >= klov(n) .and. k <= khivm(n) ) then
          ful(k2,n) = fsul(k2,n)*(tclrsf(kzp1,n)*rtclrsf(k1,n))
        end if
        do km = 1, k
          km1 = kzp1 - km
          km2 = kzp2 - km
          km3 = kzp3 - km
          if ( k <= khivm(n) .and. km >= klov(n) .and. km <= khivm(n)) then
            ful(k2,n) = ful(k2,n) + &
              (fclt4(km1,n)+fis(k2,k3,n)-fis(k2,km3,n)) * &
               cld(km2,n)*(tclrsf(km1,n)*rtclrsf(k1,n))
          end if
        end do ! km = 1, k
      end do   ! k = 1, khighest-1
      lstart = .false.
      do k = 1, kzp1
        k2 = kzp2 - k
        k3 = kzp3 - k
        if ( k >= khiv(n) ) then
          lstart = .true.
          ful(k2,n) = fsul(k2,n)*tclrsf(kzp1,n)*rtclrsf(kzp1-khiv(n),n)
        end if
        do km = 1, khighest
          km1 = kzp1 - km
          km2 = kzp2 - km
          km3 = kzp3 - km
          if ( lstart .and. km >= klov(n) .and. km <= khiv(n) ) then
            ful(k2,n) = ful(k2,n) + (cld(km2,n)*tclrsf(km1,n)* &
              rtclrsf(kzp1-khiv(n),n))* &
              (fclt4(km1,n)+fis(k2,k3,n)-fis(k2,km3,n))
          end if
        end do  ! km = 1, khighest
      end do    ! k = 1, kzp1
      !
      ! Computation of the downward fluxes
      !
      do k = 2, khighest - 1
        k1 = kzp1 - k
        k2 = kzp2 - k
        k3 = kzp3 - k
        if ( k <= khivm(n) ) fdl(k2,n) = 0.0_rk8
        do km = k + 1, khighest
          km1 = kzp1 - km
          km2 = kzp2 - km
          km4 = kzp4 - km
          if ( k <= khiv(n) .and. &
               km >= max(k+1,klov(n)) .and. km <= khiv(n) ) then
            fdl(k2,n) = fdl(k2,n)+(cld(km2,n)*tclrsf(k1,n)*rtclrsf(km2,n)) * &
                    (fclb4(km1,n)-fis(k2,km4,n)+fis(k2,k3,n))
          end if
        end do ! km = k+1, khighest
        if ( k <= khivm(n) ) then
           fdl(k2,n) = fdl(k2,n) + &
                fsdl(k2,n)*(tclrsf(k1,n)*rtclrsf(kzp1-khiv(n),n))
        end if
      end do  ! k = 1, khighest-1
    end do
    !
    ! End cloud modification loops
    !
    !
    ! Downward longwave flux
    !
    do concurrent ( n = n1:n2 )
      flwds(n) = fdl(kzp1,n)
      !
      ! Reflected part of the cloud enhanced downward flux
      !
      ful(kzp1,n) = ful(kzp1,n) + &
                    (1.0_rk8 - emiss(n)) * (fdl(kzp1,n) - fsdl(kzp1,n))
      !
      ! Net flux
      !
      flns(n) = ful(kzp1,n) - fdl(kzp1,n)
      !
      ! Clear sky flux at top of atmosphere
      !
      flntc(n) = fsul(1,n)
      flnsc(n) = fsul(kzp1,n) - fsdl(kzp1,n)
      !
      ! Outgoing ir
      !
      flnt(n) = ful(1,n) - fdl(1,n)
      lwout(n) = ful(1,n)
      lwin(n) = fdl(1,n)
      !
      ! Computation of longwave heating (k per sec)
      !
      do k = 1, kz
        qrl(k,n) = (ful(k,n)-fdl(k,n)-ful(k+1,n)+fdl(k+1,n))*gocp / &
                  ((pnm(k,n)-pnm(k+1,n)))
      end do
    end do
#ifdef DEBUG
    call time_end(subroutine_name,indx)
#endif
  end subroutine radclw
  !
  !-----------------------------------------------------------------------
  !
  ! Driver for radiation computation.
  !
  ! Radiation uses cgs units, so conversions must be done from
  ! model fields to radiation fields.
  !
  ! Calling sequence:
  !
  !     radini      GHG gases concentration at year, month, pressure
  !
  !     radinp      Converts units of model fields and computes ozone
  !                 mixing ratio for solar scheme
  !
  !     radcsw      Performs solar computation (if cosine zenith > 0)
  !       radded    Computes delta-Eddington solution
  !       radclr    Computes diagnostic clear sky fluxes
  !
  !     radclw      Performs longwave computation
  !       radtpl    Computes path quantities
  !       radoz2    Computes the path length for O3
  !       trcpth    Compute trace gas path lengths
  !       trcplk    Calculate trace gas Planck functions
  !       radems    Computes emissivity
  !       radabs    Computes absorptivity
  !
  !-----------------------------------------------------------------------
  !
  !
  ! Stratospheric scale height factor for the trace gases
  !
  subroutine gasscale(rt,co2,ch4,n2o,cfc11,cfc12)
    implicit none
    type(radtype), intent(in) :: rt
    real(rk8), dimension(kz,rt%n1:rt%n2), intent(inout) :: co2, ch4, n2o
    real(rk8), dimension(kz,rt%n1:rt%n2), intent(inout) :: cfc11, cfc12
    integer(ik4) :: n, k
#ifndef RCEMIP
    real(rk8) :: alat
#endif
    real(rk8) :: pratio, xco2, xcfc11, xcfc12, xch4, xn2o
#ifdef RCEMIP
    xco2 = 0.0_rk8
    xn2o = 0.3478_rk8
    xch4 = 0.2353_rk8
    xcfc11 = 0.7273_rk8
    xcfc12 = 0.4000_rk8
#endif
    do concurrent ( n = rt%n1:rt%n2 )
#ifndef RCEMIP
      alat = abs(rt%dlat(n))
      if ( alat <= 45.0_rk8 ) then
        xco2 = 0.0_rk8
        xn2o = 0.3478_rk8 + 0.00116_rk8*alat
        xch4 = 0.2353_rk8
        xcfc11 = 0.7273_rk8 + 0.00606_rk8*alat
        xcfc12 = 0.4000_rk8 + 0.00222_rk8*alat
      else
        xco2 = 0.0_rk8
        xn2o = 0.4000_rk8 + 0.013333_rk8*(alat-45.0_rk8)
        xch4 = 0.2353_rk8 + 0.0225489_rk8*(alat-45.0_rk8)
        xcfc11 = 1.00_rk8 + 0.013333_rk8*(alat-45.0_rk8)
        xcfc12 = 0.50_rk8 + 0.024444_rk8*(alat-45.0_rk8)
      end if
#endif
      do k = 1, kz
        !  set stratospheric scale height factor for gases
        if ( rt%pmid(k,n) < rt%xptrop(n) ) then
          pratio = rt%pmid(k,n)/rt%xptrop(n)
          co2(k,n) = co2(k,n)*(pratio**xco2)
          ch4(k,n) = ch4(k,n)*(pratio**xch4)
          n2o(k,n) = n2o(k,n)*(pratio**xn2o)
          cfc11(k,n) = cfc11(k,n)*(pratio**xcfc11)
          cfc12(k,n) = cfc12(k,n)*(pratio**xcfc12)
        end if
      end do
    end do
  end subroutine gasscale
  !
  ! Rebuild at restart the absorptivity/emissivity tables of the last
  ! update from its column inputs (in rt), as radctl computed them.
  !
  subroutine radtables(rt)
    implicit none
    type(radtype), intent(inout) :: rt
    integer(ik4) :: n, k, batch_first, batch_last
    integer(ik4), parameter :: radclw_batch_columns = 16384
    real(rk8), dimension(kz,rt%n1:rt%n2) :: cfc11, cfc12, ch4, n2o, co2
    real(rk8), dimension(kz,rt%n1:rt%n2) :: o3mmr, pbr
    real(rk8), dimension(kzp1,rt%n1:rt%n2) :: pnm, plco2, co2pth, plh2o
    real(rk8), dimension(kzp1,rt%n1:rt%n2) :: tclrsf, cld
    do concurrent ( k = 1:kz, n = rt%n1:rt%n2 )
      co2(k,n) = rt%ghg(1,n)
      ch4(k,n) = rt%ghg(2,n)
      n2o(k,n) = rt%ghg(3,n)
      cfc11(k,n) = rt%ghg(4,n)
      cfc12(k,n) = rt%ghg(5,n)
    end do
    cld(:,:) = 0.0_rk8
    call radinp(rt%n1,rt%n2,rt%pmid,rt%pint,rt%q,co2,cld, &
                rt%o3vmr,pbr,pnm,plco2,co2pth,plh2o,tclrsf,o3mmr)
    call gasscale(rt,co2,ch4,n2o,cfc11,cfc12)
    do batch_first = rt%n1, rt%n2, radclw_batch_columns
      batch_last = min(batch_first+radclw_batch_columns-1, rt%n2)
      call radabsems(batch_first,batch_last,                 &
                     rt%ts(batch_first:batch_last),          &
                     rt%t(:,batch_first:batch_last),         &
                     pnm(:,batch_first:batch_last),          &
                     rt%q(:,batch_first:batch_last),         &
                     rt%pmln(:,batch_first:batch_last),      &
                     rt%piln(:,batch_first:batch_last),      &
                     plh2o(:,batch_first:batch_last),        &
                     pbr(:,batch_first:batch_last),          &
                     rt%o3vmr(:,batch_first:batch_last),     &
                     cfc11(:,batch_first:batch_last),        &
                     cfc12(:,batch_first:batch_last),        &
                     n2o(:,batch_first:batch_last),          &
                     ch4(:,batch_first:batch_last),          &
                     co2(:,batch_first:batch_last),          &
                     co2pth(:,batch_first:batch_last),       &
                     plco2(:,batch_first:batch_last),        &
                     rt%absgasnxt(:,:,batch_first:batch_last), &
                     rt%absgastot(:,:,batch_first:batch_last), &
                     rt%emsgastot(:,batch_first:batch_last))
    end do
  end subroutine radtables

  subroutine radctl(rt,iyear,imonth)
    implicit none
    !
    ! Input arguments
    !
    ! ts      - Surface (skin) temperature
    ! pmid    - Model level pressures
    ! pint    - Model interface pressures
    ! pmln    - Natural log of pmid
    ! rel     - liquid cloud particle effective radius
    ! rei     - ice effective drop size (microns)
    ! fice    - fractional ice content within cloud
    ! piln    - Natural log of pint
    ! t       - Model level temperatures
    ! q       - Model level specific humidity
    ! cld     - Fractional cloud cover
    ! effcld  - Effective fractional cloud cover
    ! clwp    - Cloud liquid water path
    !
    ! Output solar arguments
    !
    ! fsns    - Surface absorbed solar flux
    ! sols    - Downward solar rad onto surface (sw direct)
    ! soll    - Downward solar rad onto surface (lw direct)
    ! solsd   - Downward solar rad onto surface (sw diffuse)
    ! solld   - Downward solar rad onto surface (lw diffuse)
    ! qrs     - Solar heating rate
    !
    ! qrl     - Longwave cooling rate
    ! flwds   - Surface down longwave flux
    ! solin    - Solar incident flux
    ! solout   - Solar outgoing flux
    ! fsnt     - Net column abs solar flux at model top
    ! fsntc    - Clear sky total column abs solar flux
    ! fsnsc    - Clear sky surface abs solar flux
    ! fsnirt   - Near-IR flux absorbed at toa
    ! fsnrtc   - Clear sky near-IR flux absorbed at toa
    ! fsnirtsq - Near-IR flux absorbed at toa >= 0.7 microns
    ! fsds     - Flux Shortwave Downwelling Surface
    ! flnt     - Net outgoing lw flux at model top
    ! lwout    - outgoing lw flux at model top
    ! lwin     - incoming lw flux at model top
    ! flns     - Srf longwave cooling (up-down) flux
    ! flntc    - Clear sky lw flux at model top
    ! flnsc    - Clear sky lw flux at srf (up-down)
    ! o3vmr    - Ozone volume mixing ratio
    ! eccf     - Earth/sun distance factor
    !
    integer(ik4), intent(in) :: iyear, imonth
    type(radtype), intent(inout) :: rt
    integer(ik4) :: n
    integer(ik4) :: k, batch_first, batch_last
    integer(ik4), parameter :: radclw_batch_columns = 16384
    ! Mass mixing ratios
    ! cfc11 - cfc11 mass mixing ratio profile
    ! cfc12 - cfc12 mass mixing ratio profile
    ! ch4   - methane mass mixing ratio profile
    ! n2o   - nitrous oxide mass mixing ratio profile
    ! co2   - carbon dioxide mass mixing ratio profile
    real(rk8), dimension(kz,rt%n1:rt%n2) :: cfc11, cfc12, ch4, n2o, co2
    ! Background aerosol mass mixing ratio
    ! o3mmr    - Ozone mass mixing ratio
    real(rk8), dimension(kz,rt%n1:rt%n2) :: o3mmr
    ! pbr      - Model mid-level pressures (dynes/cm2)
    ! pnm      - Model interface pressures (dynes/cm2)
    real(rk8), dimension(kz,rt%n1:rt%n2) :: pbr
    real(rk8), dimension(kzp1,rt%n1:rt%n2) :: pnm
    ! plco2    - Prs weighted CO2 path
    ! co2pth   - CO2 path (volume mixing ratio times pressure)
    ! plh2o    - Prs weighted H2O path
    ! tclrsf   - Total clear sky fraction, level to space
    real(rk8), dimension(kzp1,rt%n1:rt%n2) :: plco2, co2pth, plh2o, tclrsf
    ! fslwdcs  - Downward clear sky long wave flux at surface
    real(rk8), dimension(rt%n1:rt%n2) :: fslwdcs

    real(rk8) :: betafac

#ifdef DEBUG
    character(len=dbgslen) :: subroutine_name = 'radctl'
    integer(ik4) :: indx = 0
    call time_begin(subroutine_name,indx)
#endif
    !
    ! Set latitude dependent radiation input: radini sets many
    ! radiation parameters
    !
    call radini(rt%n1,rt%n2,iyear,imonth,rt%dlat, &
                co2,ch4,n2o,cfc11,cfc12)
    if ( rt%labsem ) then
      do concurrent ( n = rt%n1:rt%n2 )
        rt%ghg(1,n) = co2(1,n)
        rt%ghg(2,n) = ch4(1,n)
        rt%ghg(3,n) = n2o(1,n)
        rt%ghg(4,n) = cfc11(1,n)
        rt%ghg(5,n) = cfc12(1,n)
      end do
    end if
    !
    ! Compute on interface levels and put in vertical profiles
    !
    call radinp(rt%n1,rt%n2,rt%pmid,rt%pint,rt%q,co2,rt%cld, &
                rt%o3vmr,pbr,pnm,plco2,co2pth,plh2o,tclrsf,o3mmr)
    !
    ! Compute Total Cloud fraction - Maximum-Random Overlap (MRO) scheme.
    !
    do concurrent ( n = rt%n1:rt%n2 )
      rt%totcf(n) = 1.001_rk8-rt%cld(1,n)
      do k = 2, kz
        rt%totcf(n) = rt%totcf(n) * (1.001_rk8-max(rt%cld(k,n), &
                          rt%cld(k-1,n)))/(1.001_rk8-rt%cld(k-1,n))
      end do
      rt%totcf(n) = max(0.0_rk8,min(1.0_rk8,1.001_rk8-rt%totcf(n)))
    end do
    !
    ! Solar radiation computation
    !
    if ( dosw ) then
      call aeroppt(rt%rh,rt%pint,rt%n1,rt%n2)

      call radcsw(rt%n1,rt%n2,rt%eccf,pnm,rt%q,co2,o3mmr,             &
                  rt%cld,rt%clwp,rt%rel,rt%rei,rt%fice,rt%czen,       &
                  rt%czengt0,rt%adirsw,rt%adifsw,rt%adirlw,rt%adiflw, &
                  rt%asw,rt%alw,rt%solin,rt%solout,rt%qrs,rt%fsns,    &
                  rt%fsnt,rt%fsds,rt%fsnsc,rt%fsntc,rt%sols,rt%soll,  &
                  rt%solsd,rt%solld,rt%fsnirt,rt%fsnrtc,rt%fsnirtsq,  &
                  rt%abv,rt%sol,rt%aeradfo,rt%aeradfos,rt%tauxcl,     &
                  rt%tauxci,rt%outtaucl,rt%outtauci)

      do concurrent ( n = rt%n1:rt%n2 )
        !
        ! Convert units of shortwave fields needed by rest of model
        ! from CGS to MKS
        !
        rt%solin(n) = rt%solin(n)*1.0e-3_rk8
        rt%solout(n) = rt%solout(n)*1.0e-3_rk8
        rt%fsnt(n) = rt%fsnt(n)*1.0e-3_rk8
        rt%fsns(n) = rt%fsns(n)*1.0e-3_rk8
        rt%fsntc(n) = rt%fsntc(n)*1.0e-3_rk8
        rt%fsnsc(n) = rt%fsnsc(n)*1.0e-3_rk8
        !
        ! clear sky column partitioning for surface flux
        ! note : should be generalised to the whole column to be
        !        really in energy balance !
        !
        ! Now average btw rand ov and maximum cloud cover as fil suggest
        ! abv is proportional to fsns in radcsw : Calculate the factor
        if ( rt%fsns(n) > 0.0_rk8 ) then
          betafac = rt%abv(n) / rt%fsns(n)
        else
          betafac = 0.0_rk8
        end if
        ! Fil suggestion of putting a max on column cloud fraction
        ! TAO: implement a user-specified CF maximum (default of 1.0)
        if ( lsrfhack ) then
          rt%fsns(n) = rt%fsns(n) * rt%totcf(n) + &
                       rt%fsnsc(n) * (1.0_rk8-rt%totcf(n))
        end if
        ! Apply the clear-sky / cloudy-sky also to abv using the beta factor
        rt%abv(n) = betafac * rt%fsns(n)
        rt%fsds(n) = rt%fsds(n)*1.0e-3_rk8
        rt%fsnirt(n) = rt%fsnirt(n)*1.0e-3_rk8
        rt%fsnrtc(n) = rt%fsnrtc(n)*1.0e-3_rk8
        rt%fsnirtsq(n) = rt%fsnirtsq(n)*1.0e-3_rk8
        !
        ! Calculate/outfld albedo and clear sky albedo
        !
        if ( rt%solin(n) > 0.0_rk8 ) then
          rt%alb(n) = (rt%solin(n)-rt%fsnt(n))/rt%solin(n)
          rt%albc(n) = (rt%solin(n)-rt%fsntc(n))/rt%solin(n)
        else
          rt%alb(n) = 0.0_rk8
          rt%albc(n) = 0.0_rk8
        end if
      end do
    end if
    !
    ! Longwave radiation computation
    !
    if ( dolw ) then
      !
      ! Specify trace gas mixing ratios
      !
      call gasscale(rt,co2,ch4,n2o,cfc11,cfc12)
      ! Limit the three (kzp1,kzp1,ncol) scratch arrays in radclw.
      ! Retain global column indices for accesses to module arrays.
      do batch_first = rt%n1, rt%n2, radclw_batch_columns
        batch_last = min(batch_first+radclw_batch_columns-1, rt%n2)
        call radclw(batch_first,batch_last,rt%labsem, &
                    rt%ts(batch_first:batch_last), &
                    rt%emiss(batch_first:batch_last), &
                    rt%t(:,batch_first:batch_last), &
                    rt%q(:,batch_first:batch_last), &
                    co2(:,batch_first:batch_last), &
                    rt%o3vmr(:,batch_first:batch_last), &
                    pbr(:,batch_first:batch_last), &
                    pnm(:,batch_first:batch_last), &
                    rt%pmln(:,batch_first:batch_last), &
                    rt%piln(:,batch_first:batch_last), &
                    n2o(:,batch_first:batch_last), &
                    ch4(:,batch_first:batch_last), &
                    cfc11(:,batch_first:batch_last), &
                    cfc12(:,batch_first:batch_last), &
                    rt%effcld(:,batch_first:batch_last), &
                    plco2(:,batch_first:batch_last), &
                    co2pth(:,batch_first:batch_last), &
                    plh2o(:,batch_first:batch_last), &
                    tclrsf(:,batch_first:batch_last), &
                    rt%flns(batch_first:batch_last), &
                    rt%flnt(batch_first:batch_last), &
                    rt%lwout(batch_first:batch_last), &
                    rt%lwin(batch_first:batch_last), &
                    rt%flnsc(batch_first:batch_last), &
                    rt%flntc(batch_first:batch_last), &
                    rt%flwds(batch_first:batch_last), &
                    fslwdcs(batch_first:batch_last), &
                    rt%aerlwfo(batch_first:batch_last), &
                    rt%aerlwfos(batch_first:batch_last), &
                    rt%absgasnxt(:,:,batch_first:batch_last), &
                    rt%absgastot(:,:,batch_first:batch_last), &
                    rt%emsgastot(:,batch_first:batch_last), &
                    rt%qrl(:,batch_first:batch_last))
      end do
      !
      ! Convert units of longwave fields needed by rest of model from CGS to MKS
      !
      do concurrent ( n = rt%n1:rt%n2 )
        rt%flnt(n) = rt%flnt(n)*1.0e-3_rk8
        rt%lwout(n) = rt%lwout(n)*1.0e-3_rk8
        rt%lwin(n) = rt%lwin(n)*1.0e-3_rk8
        rt%flns(n) = rt%flns(n)*1.0e-3_rk8
        rt%flntc(n) = rt%flntc(n)*1.0e-3_rk8
        rt%flnsc(n) = rt%flnsc(n)*1.0e-3_rk8
        rt%flwds(n) = rt%flwds(n)*1.0e-3_rk8
        fslwdcs(n) = fslwdcs(n)*1.0e-3_rk8
        !
        ! essai clear sky column
        !
        ! rt%flwds(n) = rt%flwds(n) * maxval(rt%cld((:,n))) + &
        !            rt%flwds(n) * (1-maxval(rt%cld((:,n))))
        ! rt%flwds(n) = rt%flwds(n) * maxval(rt%cld(:,n)) + &
        !            fslwdcs(n)*(1.0_rk8-maxval(rt%cld(:,n)))
        ! rt%flns(n) = rt%flns(n) * maxval(rt%cld(:,n)) + &
        !           rt%flnsc(n)*(1.0_rk8-maxval(rt%cld(:,n)))
        !
        if ( lsrfhack ) then
          rt%flwds(n) = rt%flwds(n) * rt%totcf(n) + &
                        fslwdcs(n) * (1.0_rk8 - rt%totcf(n))
          rt%flns(n)  = rt%flns(n) * rt%totcf(n)  + &
                        rt%flnsc(n) * (1.0_rk8 - rt%totcf(n))
        end if
      end do
    end if
#ifdef DEBUG
    call time_end(subroutine_name,indx)
#endif
  end subroutine radctl

end module mod_rad_radiation
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
