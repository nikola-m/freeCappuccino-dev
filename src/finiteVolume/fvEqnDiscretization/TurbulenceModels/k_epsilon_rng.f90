module k_epsilon_rng
!
! Implementation of k-epsilon Renormalisation group (RNG) two equation turbulence model (Yakhot et al. 1992), with standard
! wall functions. See k_epsilon_std for the structure: this module provides the constants and the source term of the epsilon
! equation,
!
!    S_eps = C1 G eps/k - C2 rho eps^2/k - R,   R = rho Cmu eta^3 (1 - eta/eta0)/(1 + beta eta^3) eps^2/k,  eta = S k/eps,
!
! with the strain rate S = sqrt(2 Sij Sij) used both in G = mu_t S^2 and in eta (ANSYS Fluent Theory Guide).
!
  use types
  use parameters
  use geometry
  use variables
  use TurbModelData, only: TurbModel
  use turb_keps, only: keps_solve
  use turb_wall, only: wall_update, WALL_LOGLAW

  implicit none

  ! Turbulence model constants
  real(dp), parameter :: CMU = 0.0845_dp
  real(dp), parameter :: C1 = 1.42_dp
  real(dp), parameter :: C2 = 1.68_dp
  real(dp), parameter :: C3 = 1.44_dp
  real(dp), parameter :: sigma_k = 0.7194_dp
  real(dp), parameter :: sigma_epsilon = 0.7194_dp

  ! Derived constants
  real(dp), parameter :: CMU25 = sqrt(sqrt(cmu))

  private

  public :: modify_viscosity_k_epsilon_rng
  public :: modify_viscosity_inlet_k_epsilon_rng

contains


subroutine modify_viscosity_k_epsilon_rng
!
! Main module routine to solve turbulence model equations and update effective viscosity.
!
  implicit none

  call keps_solve( sigma_k, sigma_epsilon, cmu25, c3, eps_sources, .false. )
  call modify_mu_eff

end subroutine


subroutine eps_sources( suv, spv )
  implicit none
  real(dp), dimension(:), intent(out) :: suv, spv
  integer :: inp
  real(dp) :: genp, genn, etarng, reta

  do inp=1,numCells

    genp = max(gen(inp),zero)
    genn = min(gen(inp),zero)

    suv(inp) = c1*genp*ed(inp)*vol(inp)/(te(inp)+small)
    spv(inp) = c2*den(inp)*ed(inp)*vol(inp)/(te(inp)+small) - c1*genn*vol(inp)/(te(inp)+small)

    ! Additional term of the RNG model: a sink for eta < eta0 = 4.38, a source for larger eta
    etarng = magStrain(inp)*te(inp)/(ed(inp)+small)
    reta = cmu*etarng**3*(1.0_dp-etarng/4.38_dp)/(1.0_dp+0.012_dp*etarng**3)
    if ( etarng <= 4.38_dp ) then
      spv(inp) = spv(inp) + reta*den(inp)*ed(inp)*vol(inp)/(te(inp)+small)
    else
      suv(inp) = suv(inp) - reta*den(inp)*ed(inp)*vol(inp)/(te(inp)+small)
    endif

  enddo

end subroutine


subroutine modify_mu_eff
!
! Update turbulent and effective viscosity: cell values, boundary values, wall-face viscosity (standard wall function).
!
  implicit none
  integer :: inp
  real(dp) :: urf

  urf = TurbModel%urfVis

  do inp=1,numCells
    vis(inp) = urf*( viscos + den(inp)*cmu*te(inp)**2/(ed(inp)+small) ) + (1.0_dp-urf)*vis(inp)
  enddo

  call updateBoundary( vis )

  call wall_update( WALL_LOGLAW, cmu25 )

end subroutine


subroutine modify_viscosity_inlet_k_epsilon_rng
!
! Update effective viscosity at inlet boundaries.
!
  implicit none
  integer :: i, ib, ijb

  do ib=1,numBoundaries

    if ( bctype(ib) == 'inlet' ) then

      do i=1,nfaces(ib)
        ijb = iBndValueStart(ib) + i
        vis(ijb) = viscos + den(ijb)*te(ijb)**2*cmu/(ed(ijb)+small)
      end do

    endif

  enddo

end subroutine


end module k_epsilon_rng
