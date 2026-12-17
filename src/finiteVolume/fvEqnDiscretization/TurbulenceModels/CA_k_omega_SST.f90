module CA_k_omega_SST
!
! Curvature-adaptive hybrid RANS-LES models on top of the SST family: the "poor man's curvature" sensor of 'curvature_sensor'
! overrides the default switching of DDES and SAS.
!
!  CA_DDES_k_omega_sst :  DDES with
!        C_DES,kappa = C_DES / ( 1 + beta_k f_kappa )          (the LES length scale C_DES Delta SHRINKS where the curvature is high)
!        f_d,kappa   = max( f_d, f_kappa )                     (the DDES shielding is overridden: the sensor can open the
!                                                                boundary layer, which the grid-based switch alone never does)
!     k destruction  D_k = rho sqrt(k)^3 / l_DDES  as in DDES_k_omega_SST. (The proposal enlarged Delta by 1+beta f: that moves
!     the switch to RANS, min(l_RANS, C Delta) grows with Delta. The sign is reversed here.)
!
!  CA_SAS_k_omega_sst  :  SST-SAS where the laplacian of velocity for L_vK = kappa |U'|/|U''| comes from the stencil of the
!     sensor (no second differentiation of gradients) and the source is amplified where f_kappa is high:
!        Q_SAS,kappa = Q_SAS ( 1 + gamma_k f_kappa )
!     The proposal's L_kappa = U_ref/|lap U| is not a length (it is L^2), and with the correct dimension S/|lap U| it is L_vK/kappa
!     itself, so a blend of both would only rescale kappa_vK. The sensor therefore acts through its laplacian and amplification.
!
! The models need transient runs (as DDES, SAS).
!
  use types
  use parameters
  use geometry
  use mpi_module, only: par_sum, par_max
  use variables
  use gradients
  use k_omega_SST, only: sst_blending, sst_production, sst_solve, sst_f1, sst_max_edge_length, modify_mu_eff, sstc, &
                         sst_bettast, sst_cmu25, modify_viscosity_inlet_k_omega_sst
  use curvature_sensor

  implicit none

  ! DDES constants
  real(dp), parameter :: cdes1 = 0.78_dp
  real(dp), parameter :: cdes2 = 0.61_dp
  real(dp), parameter :: cd1 = 20.0_dp
  integer, parameter :: cd2 = 3
  ! SAS constants
  real(dp), parameter :: zeta2 = 3.51_dp
  real(dp), parameter :: sigma_phi = 2.0_dp/3.0_dp
  real(dp), parameter :: Csas = 2.0_dp
  real(dp), parameter :: Cs = 0.11_dp

  real(dp) :: beta_k = 1.0_dp     ! DES strength
  real(dp) :: gamma_k = 1.0_dp    ! SAS strength
  logical :: ca_check = .false.   ! Print the check of the stencil against the exact laplacian

  real(dp), dimension(:), allocatable :: hmax, qsas, delta
  integer :: ncalls = 0

  private

  public :: modify_viscosity_CA_DDES_k_omega_sst, modify_viscosity_CA_SAS_k_omega_sst
  public :: modify_viscosity_inlet_CA_k_omega_sst
  public :: beta_k, gamma_k, ca_check

contains


subroutine ca_update
  implicit none
  character(len=8) :: env
  integer :: st
  if ( ncalls == 0 ) then
    call get_environment_variable( 'CA_CHECK', env, status=st )   ! CA_CHECK=1: print the stencil check
    if ( st == 0 ) ca_check = .true.
  endif
  call curvature_sensor_update
  ncalls = ncalls + 1
  if ( ca_check .and. mod(ncalls,200) == 1 ) call curvature_sensor_check
end subroutine


subroutine ca_report
  implicit none
  if ( mod(ncalls,50) == 1 ) &
    write(*,'(a,f9.2,a,f9.2)') '  Eddy viscosity ratio mu_t/mu: mean ', &
                               par_sum(sum(vis(1:numCells)/viscos-1.0_dp))/par_sum(numCells), &
                               '  max ', par_max(maxval(vis(1:numCells)))/viscos-1.0_dp
end subroutine


subroutine modify_viscosity_CA_DDES_k_omega_sst
  implicit none

  if ( .not. allocated(hmax) ) then
    allocate( hmax(numCells) )
    call sst_max_edge_length( hmax )
  endif

  call sst_blending
  call ca_update
  call sst_production
  call sst_solve( kdest_ca_ddes )
  call modify_mu_eff
  call ca_report

end subroutine


function kdest_ca_ddes( inp ) result( c )
  implicit none
  integer, intent(in) :: inp
  real(dp) :: c
  real(dp) :: cdes, lenles, lenrans, rd, fd, lddes, vist

  cdes = ( cdes1*sst_f1(inp) + cdes2*(1.0_dp-sst_f1(inp)) )/( 1.0_dp + beta_k*fkappa(inp) )
  lenles = cdes*hmax(inp)
  lenrans = sqrt(te(inp))/(sst_bettast*ed(inp))

  vist = (vis(inp)-viscos)/den(inp)
  rd = ( vist + viscos/den(inp) ) &
     / ( CAPPA**2 * walldistance(inp)**2 * sqrt( 0.5_dp*(magStrain(inp)**2+Vorticity(inp)**2) ) + small )
  fd = 1.0_dp - tanh( (cd1*rd)**cd2 )
  fd = max( fd, fkappa(inp) )

  lddes = lenrans - fd*max(0.0_dp, lenrans-lenles)

  c = den(inp)*sqrt(te(inp))/(lddes+small)

end function


subroutine modify_viscosity_CA_SAS_k_omega_sst
  implicit none

  if ( .not. allocated(qsas) ) then
    allocate( qsas(numCells), delta(numCells) )
    delta = vol(1:numCells)**(1.0_dp/3.0_dp)
  endif

  call sst_blending       ! also gives grad(k), grad(omega)
  call ca_update
  call sst_production
  call ca_sas_source
  call sst_solve( qomega = qsas )
  call modify_mu_eff
  call ca_report

end subroutine


subroutine ca_sas_source
  implicit none
  integer :: inp
  real(dp) :: upr, upp, lscale, lvk, lvkmin, q1, q2, k, w

  lvkmin = Cs*sqrt( cappa*zeta2/(sstc%betai1/sst_bettast - sstc%alpha1) )

  do inp=1,numCells
    k = max(te(inp),small)
    w = max(ed(inp),small)
    upr = magStrain(inp)
    upp = sqrt( sum(lap_pm(:,inp)**2) )
    lscale = sqrt(k)/(sst_cmu25*w)
    lvk = max( cappa*upr/(upp+small), lvkmin*delta(inp) )
    q1 = den(inp)*zeta2*cappa*upr**2*(lscale/lvk)**2
    q2 = Csas*2.0_dp*den(inp)*k/sigma_phi * max( sum(dEDdxi(:,inp)**2)/w**2, sum(dTEdxi(:,inp)**2)/k**2 )
    qsas(inp) = max( q1 - q2, 0.0_dp )*( 1.0_dp + gamma_k*fkappa(inp) )
  enddo

end subroutine


subroutine modify_viscosity_inlet_CA_k_omega_sst
  implicit none
  call modify_viscosity_inlet_k_omega_sst
end subroutine


end module
