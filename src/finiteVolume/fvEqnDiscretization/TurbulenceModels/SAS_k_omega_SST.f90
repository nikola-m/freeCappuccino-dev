module SAS_k_omega_SST
!
! Scale-Adaptive Simulation (SAS) with the SST k-omega model, SST-SAS, on top of the SST family (k_omega_SST) and the
! transport engine.
!
! The model adds a source to the omega equation that depends on the von Karman length scale
!
!   L_vK = kappa |U'| / |U''|,   U' = sqrt(2 S_ij S_ij),   U'' = sqrt( (d^2 U_i/dx_j dx_j)^2 )
!
! which, unlike the boundary layer-type length scale L = sqrt(k)/(c_mu^(1/4) omega), shrinks when the flow is unsteady and
! resolves smaller structures. Where L > L_vK (the flow is locally unstable) omega is increased, the eddy viscosity is reduced
! and the flow can develop resolved turbulent fluctuations (LES-like behaviour in the unsteady regions) without an explicit grid
! length scale in the model; in steady, attached flow Q_SAS is small and the model is SST. The grid enters only as a lower limit
! of L_vK.
!
!   Q_SAS = max( rho zeta2 kappa S^2 (L/L_vK)^2 - C (2 rho k / sigma_phi) max( |grad omega|^2/omega^2, |grad k|^2/k^2 ), 0 )
!   (The quadratic length-scale ratio is the latest version of the model, Egorov et al. 2010, and the default of the SAS model
!   in commercial codes; the first power of the original Menter & Egorov 2010 formulation was used in an earlier revision.)
!   L_vK  = max( kappa |U'|/|U''|, C_s sqrt( kappa zeta2 / (beta/beta* - alpha) ) Delta ),  Delta = V^(1/3)
!
! Reference:
! * F.R. Menter, Y. Egorov, The Scale-Adaptive Simulation Method for Unsteady Turbulent Flow Predictions. Part 1: Theory and
!   Model Description, Flow, Turbulence and Combustion 85 (2010) 113-138.
! * Y. Egorov, F.R. Menter, Development and Application of SST-SAS Turbulence Model in the DESIDER Project, 2008.
!
! USE it for unsteady (transient) simulations with a low-dissipation convection scheme for the momentum equation.
! The model needs the second derivative of velocity, evaluated here as the gradient of the velocity gradient (9 gradient
! evaluations per iteration).
!
  use types
  use parameters
  use geometry
  use mpi_module, only: par_sum, par_max
  use variables
  use gradients
  use k_omega_SST, only: sst_blending, sst_production, sst_solve, modify_mu_eff, sstc, sst_bettast, sst_cmu25

  implicit none

  ! SAS model constants
  real(dp), parameter :: zeta2 = 3.51_dp
  real(dp), parameter :: sigma_phi = 2.0_dp/3.0_dp
  real(dp), parameter :: Csas = 2.0_dp
  real(dp), parameter :: Cs = 0.11_dp

  real(dp), dimension(:), allocatable :: qsas, phic, delta
  real(dp), dimension(:,:), allocatable :: gtmp, lapU
  integer :: ncalls = 0

  private

  public :: modify_viscosity_SAS_k_omega_sst
  public :: modify_viscosity_inlet_SAS_k_omega_sst
  public :: sas_source

contains


subroutine modify_viscosity_SAS_k_omega_sst
  implicit none

  if ( .not. allocated(qsas) ) then
    allocate( qsas(numCells), delta(numCells), phic(numTotal), gtmp(3,numTotal), lapU(3,numCells) )
    delta = vol(1:numCells)**(1.0_dp/3.0_dp)
    write(*,'(a)') ' '
    write(*,'(a)') '  **Allocated SAS work arrays.'
    write(*,'(a)') ' '
  endif

  call sst_blending       ! also gives grad(k), grad(omega)
  call sst_production
  call sas_source
  call sst_solve( qomega = qsas )
  call modify_mu_eff

end subroutine


subroutine sas_source
!
! Evaluate the SAS source of omega, 'qsas', per unit volume.
!
  implicit none
  integer :: inp, j
  real(dp) :: upr, upp, lscale, lvk, lvkmin, q1, q2, k, w

  ! Laplacian of velocity as divergence of the velocity gradient: d/dx_j ( dU_i/dx_j )
  lapU = 0.0_dp
  do j=1,3
    phic = dUdxi(j,:)
    call grad(phic,gtmp)
    lapU(1,:) = lapU(1,:) + gtmp(j,1:numCells)
  enddo
  do j=1,3
    phic = dVdxi(j,:)
    call grad(phic,gtmp)
    lapU(2,:) = lapU(2,:) + gtmp(j,1:numCells)
  enddo
  do j=1,3
    phic = dWdxi(j,:)
    call grad(phic,gtmp)
    lapU(3,:) = lapU(3,:) + gtmp(j,1:numCells)
  enddo

  lvkmin = Cs*sqrt( cappa*zeta2/(sstc%betai1/sst_bettast - sstc%alpha1) )

  do inp=1,numCells

    k = max(te(inp),small)
    w = max(ed(inp),small)

    upr = magStrain(inp)
    upp = sqrt( sum(lapU(:,inp)**2) )

    lscale = sqrt(k)/(sst_cmu25*w)
    lvk = max( cappa*upr/(upp+small), lvkmin*delta(inp) )

    q1 = den(inp)*zeta2*cappa*upr**2*(lscale/lvk)**2
    q2 = Csas*2.0_dp*den(inp)*k/sigma_phi * max( sum(dEDdxi(:,inp)**2)/w**2, sum(dTEdxi(:,inp)**2)/k**2 )

    qsas(inp) = max( q1 - q2, 0.0_dp )

  enddo

  ncalls = ncalls + 1
  if ( mod(ncalls,50) == 1 ) &
    write(*,'(a,es10.3,a,f6.2,a)') '  SAS: max Q_SAS = ',par_max(maxval(qsas)),'  active cells = ', &
      100.0_dp*par_sum(count(qsas>0.0_dp))/par_sum(numCells),' %'

end subroutine


subroutine modify_viscosity_inlet_SAS_k_omega_sst
  use k_omega_SST, only: modify_viscosity_inlet_k_omega_sst
  implicit none

  call modify_viscosity_inlet_k_omega_sst

end subroutine


end module
