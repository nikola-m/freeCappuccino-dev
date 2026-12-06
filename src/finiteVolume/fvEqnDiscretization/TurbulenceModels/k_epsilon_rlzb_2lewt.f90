module k_epsilon_rlzb_2lewt
!
! Realizable k-epsilon model with the two-layer enhanced wall treatment (similar to ANSYS Fluent's 'enhanced wall treatment').
!
! It is the realizable k-epsilon model (k_epsilon_rlzb) with the wall treatment of 'turb_wall': two-layer model for Re_y < Re_y*,
! Jongen blending of the eddy viscosities, Reichardt law for the wall shear stress. See k_epsilon_std_2lewt for details.
!
  use types
  use parameters
  use geometry
  use variables
  use TurbModelData, only: TurbModel
  use turb_wall, only: wall_update, WALL_REICHARDT, twolayer_viscosity, twolayer_report
  use k_epsilon_rlzb, only: solve_keps_rlzb, mut_keps_rlzb, cmu25_keps_rlzb, modify_viscosity_inlet_k_epsilon_rlzb

  implicit none

  private

  public :: modify_viscosity_k_epsilon_rlzb_2lewt, modify_viscosity_inlet_k_epsilon_rlzb_2lewt

contains


subroutine modify_viscosity_k_epsilon_rlzb_2lewt
!
! Main module routine to solve turbulence model equations and update effective viscosity.
!
  implicit none

  call solve_keps_rlzb( .true. )
  call modify_mu_eff

end subroutine


subroutine modify_mu_eff
  implicit none
  integer :: inp
  real(dp) :: urf

  urf = TurbModel%urfVis

  do inp=1,numCells
    vis(inp) = urf*( viscos + twolayer_viscosity( inp, mut_keps_rlzb(inp) ) ) + (1.0_dp-urf)*vis(inp)
  enddo

  call twolayer_report

  call updateBoundary( vis )

  call wall_update( WALL_REICHARDT, cmu25_keps_rlzb )

end subroutine


subroutine modify_viscosity_inlet_k_epsilon_rlzb_2lewt
!
! Update effective viscosity at inlet boundaries.
!
  implicit none

  call modify_viscosity_inlet_k_epsilon_rlzb

end subroutine


end module k_epsilon_rlzb_2lewt
