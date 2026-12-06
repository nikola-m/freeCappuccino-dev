module k_epsilon_std
!
! Implementation of Standard k-epsilon two equation turbulence model (Launder & Spalding, 1974), with standard wall functions.
!
! The transport equations are assembled and solved by 'turb_keps' (on the engine of 'turb_transport'), the wall treatment is
! in 'turb_wall'. This module provides what is specific to the model: constants, the source terms of the epsilon equation
!
!    S_eps = C1 G eps/k - C2 rho eps^2/k,
!
! and the eddy viscosity mu_t = rho Cmu k^2/eps. The solve routine and the eddy viscosity are public because the two-layer
! version (k_epsilon_std_2lewt) differs from this model only in the wall treatment.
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
  real(dp), parameter :: CMU = 0.09_dp
  real(dp), parameter :: C1 = 1.44_dp
  real(dp), parameter :: C2 = 1.92_dp
  real(dp), parameter :: C3 = 1.44_dp
  real(dp), parameter :: sigma_k = 1.0_dp
  real(dp), parameter :: sigma_epsilon = 1.3_dp

  ! Derived constants
  real(dp), parameter :: CMU25 = sqrt(sqrt(cmu))

  private

  public :: modify_viscosity_k_epsilon_std, modify_viscosity_inlet_k_epsilon_std
  public :: solve_keps_std, mut_keps_std, cmu25_keps_std

  real(dp), parameter :: cmu25_keps_std = cmu25

contains


subroutine modify_viscosity_k_epsilon_std
!
! Main module routine to solve turbulence model equations and update effective viscosity.
!
  implicit none

  call solve_keps_std( .false. )
  call modify_mu_eff

end subroutine


subroutine solve_keps_std( twolayer )
  implicit none
  logical, intent(in) :: twolayer

  call keps_solve( sigma_k, sigma_epsilon, cmu25, c3, eps_sources, twolayer )

end subroutine


subroutine eps_sources( suv, spv )
!
! Standard k-epsilon, volume integrated: production C1 G eps/k, destruction C2 rho eps^2/k (implicit, eps*[C2 rho eps/k]);
! negative G is moved to the lhs.
!
  implicit none
  real(dp), dimension(:), intent(out) :: suv, spv
  integer :: inp
  real(dp) :: genp, genn

  do inp=1,numCells
    genp = max(gen(inp),zero)
    genn = min(gen(inp),zero)
    suv(inp) = c1*genp*ed(inp)*vol(inp)/(te(inp)+small)
    spv(inp) = c2*den(inp)*ed(inp)*vol(inp)/(te(inp)+small) - c1*genn*vol(inp)/(te(inp)+small)
  enddo

end subroutine


pure function mut_keps_std( inp ) result( mut )
  implicit none
  integer, intent(in) :: inp
  real(dp) :: mut
  mut = den(inp)*cmu*te(inp)**2/(ed(inp)+small)
end function


subroutine modify_mu_eff
!
! Update turbulent and effective viscosity: cell values, boundary values, wall-face viscosity (standard wall function).
!
  implicit none
  integer :: inp
  real(dp) :: urf

  urf = TurbModel%urfVis

  do inp=1,numCells
    vis(inp) = urf*( viscos + mut_keps_std(inp) ) + (1.0_dp-urf)*vis(inp)
  enddo

  ! Every boundary face type except 'wall', which is treated by wall_update
  call updateBoundary( vis )

  call wall_update( WALL_LOGLAW, cmu25 )

end subroutine


subroutine modify_viscosity_inlet_k_epsilon_std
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


end module k_epsilon_std
