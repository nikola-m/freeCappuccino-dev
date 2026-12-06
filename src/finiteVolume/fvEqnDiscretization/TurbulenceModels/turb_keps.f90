module turb_keps
!
! Purpose:
!   Common driver of the k-epsilon models (standard, RNG, realizable, and their two-layer 'enhanced wall treatment' versions)
!   on top of the transport engine 'turb_transport' and the wall treatment 'turb_wall'.
!
! Discussion:
!   Two scalar equations, TurbModel%Scalar(1:2) = k, epsilon:
!
!     d(rho k)/dt   + div(rho U k)   - div( (mu + mu_t/sigma_k) grad k )   = G - rho eps + G_b
!     d(rho eps)/dt + div(rho U eps) - div( (mu + mu_t/sigma_e) grad eps ) = S_eps (model)
!
!   Everything that is common is done here: production G = mu_t S^2 (with the wall-function production in wall-adjacent cells),
!   destruction of k, buoyancy, diffusivities, wall conditions of epsilon (log law / viscous sublayer; or two-layer prescription
!   in the viscosity-affected region), solution of both equations. What distinguishes the models - and what a model module
!   provides - are:
!      * the constants C_mu, sigma_k, sigma_eps, C3,
!      * the source term of the epsilon equation  (procedure argument 'eps_sources'),
!      * the eddy viscosity formula (in the model's own 'modify_mu_eff', which ends with 'wall_update').
!
! Licensing:
!   This code is distributed under the GNU GPL license.
!
  use types
  use parameters
  use geometry
  use variables
  use gradients
  use TurbModelData, only: TurbModel
  use turb_transport
  use turb_wall

  implicit none

  private

  public :: keps_solve, eps_source_interface

  abstract interface
    subroutine eps_source_interface( suv, spv )
      import :: dp
      real(dp), dimension(:), intent(out) :: suv  ! Volume integrated explicit source of the epsilon equation
      real(dp), dimension(:), intent(out) :: spv  ! Volume integrated implicit source coefficient (>=0): sink = spv*eps
    end subroutine
  end interface

  real(dp), dimension(:), allocatable :: suv, spv, dif, fixval
  logical, dimension(:), allocatable :: fixed

contains


subroutine keps_solve( sigma_k, sigma_eps, cmu25, c3, eps_sources, twolayer )
!
! Assemble and solve the k and epsilon equations.
!   sigma_k, sigma_eps - turbulent Prandtl numbers,
!   cmu25              - Cmu^1/4 for the wall functions,
!   c3                 - buoyancy coefficient of the epsilon equation,
!   eps_sources        - source terms of the epsilon equation, generation/destruction (the buoyancy term is added here),
!   twolayer           - two-layer enhanced wall treatment instead of the standard wall function.
!
  implicit none
  real(dp), intent(in) :: sigma_k, sigma_eps, cmu25, c3
  procedure(eps_source_interface) :: eps_sources
  logical, intent(in) :: twolayer

  integer :: inp, crit
  real(dp) :: genp, genn

  if ( .not. allocated(suv) ) then
    allocate( suv(numCells), spv(numCells), dif(numTotal), fixval(numCells), fixed(numCells) )
  endif

  crit = WCRIT_YSTAR
  if ( twolayer ) crit = WCRIT_REY

  ! The freshest turbulent heat fluxes utt,vtt,wtt are needed for buoyancy - evaluate once, not inside the cell loop.
  if ( lbuoy ) call calcheatflux

  !
  ! Production of k, G = mu_t S^2, and its wall-function value in the wall-adjacent cells. (S = sqrt(2 Sij Sij) = magStrain.)
  !
  do inp=1,numCells
    gen(inp) = abs(vis(inp)-viscos)*magStrain(inp)*magStrain(inp)
  enddo

  call wall_apply_production( gen, crit, cmu25 )

  !
  ! Turbulence kinetic energy
  !
  do inp=1,numCells

    genp = max(gen(inp),zero)
    genn = min(gen(inp),zero)

    suv(inp) = genp*vol(inp)
    ! Destruction rho*eps, made implicit with eps/k; negative production is moved to the lhs
    spv(inp) = ed(inp)*den(inp)*vol(inp)/(te(inp)+small) - genn*vol(inp)/(te(inp)+small)

    if ( lbuoy ) call buoyancy_add( inp, den(inp)*vol(inp), te(inp), suv(inp), spv(inp) )

  enddo

  dif = viscos + (vis-viscos)/sigma_k

  call transport_scalar( te, dTEdxi, teo, teoo, 1, 'k', suv, spv, dif )
  resor(5) = TurbModel%Scalar(1)%resor

  !
  ! Dissipation rate
  !
  call eps_sources( suv, spv )

  if ( lbuoy ) then
    do inp=1,numCells
      call buoyancy_add( inp, c3*den(inp)*ed(inp)*vol(inp)/(te(inp)+small), ed(inp), suv(inp), spv(inp) )
    enddo
  endif

  fixed = .false.
  fixval = 0.0_dp

  call wall_epsilon( fixed, fixval, crit, cmu25 )

  if ( twolayer ) call twolayer_epsilon( fixed, fixval )

  dif = viscos + (vis-viscos)/sigma_eps

  call transport_scalar( ed, dEDdxi, edo, edoo, 2, 'epsilon', suv, spv, dif, fixed=fixed, fixval=fixval )
  resor(6) = TurbModel%Scalar(2)%resor

end subroutine

end module
