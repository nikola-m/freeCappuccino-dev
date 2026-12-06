module k_epsilon_std_2lewt
!
! Standard k-epsilon model with the two-layer enhanced wall treatment (similar to ANSYS Fluent's 'enhanced wall treatment').
!
! It is the standard k-epsilon model (k_epsilon_std: constants, sources of the epsilon equation, eddy viscosity of the outer layer)
! with the wall treatment of 'turb_wall' in place of the standard wall function:
!
!   * viscosity-affected region, Re_y = rho y sqrt(k)/mu < Re_y*:  epsilon = k^3/2/l_eps (Chen-Patel), mu_t from the Wolfstein
!     one-equation model; the two eddy viscosities are blended smoothly (Jongen) around Re_y*;
!   * wall-adjacent cells outside it: log-law epsilon and production;
!   * wall shear stress and wall viscosity from the Reichardt law of the wall for the whole range of y+.
!
! The mesh may be of any y+: the first cell in the viscous sublayer (y+ ~ 1) or in the log layer (y+ > 30).
!
! Reference:
!   ANSYS Fluent Theory Guide, 'Enhanced Wall Treatment'; Jongen, T., 'Simulation and modeling of turbulent incompressible flows',
!   PhD thesis, EPF Lausanne, 1992; Wolfstein, M., Int. J. Heat Mass Transfer 12, 1969; Chen & Patel, AIAA J. 26, 1988.
!
  use types
  use parameters
  use geometry
  use variables
  use TurbModelData, only: TurbModel
  use turb_wall, only: wall_update, WALL_REICHARDT, twolayer_viscosity, twolayer_report
  use k_epsilon_std, only: solve_keps_std, mut_keps_std, cmu25_keps_std

  implicit none

  private

  public :: modify_viscosity_k_epsilon_std_2lewt, modify_viscosity_inlet_k_epsilon_std_2lewt

contains


subroutine modify_viscosity_k_epsilon_std_2lewt
!
! Main module routine to solve turbulence model equations and update effective viscosity.
!
  implicit none

  call solve_keps_std( .true. )
  call modify_mu_eff

end subroutine


subroutine modify_mu_eff
  implicit none
  integer :: inp
  real(dp) :: urf

  urf = TurbModel%urfVis

  do inp=1,numCells
    vis(inp) = urf*( viscos + twolayer_viscosity( inp, mut_keps_std(inp) ) ) + (1.0_dp-urf)*vis(inp)
  enddo

  call twolayer_report

  call updateBoundary( vis )

  call wall_update( WALL_REICHARDT, cmu25_keps_std )

end subroutine


subroutine modify_viscosity_inlet_k_epsilon_std_2lewt
!
! Update effective viscosity at inlet boundaries.
!
  use k_epsilon_std, only: modify_viscosity_inlet_k_epsilon_std
  implicit none

  call modify_viscosity_inlet_k_epsilon_std

end subroutine


end module k_epsilon_std_2lewt
