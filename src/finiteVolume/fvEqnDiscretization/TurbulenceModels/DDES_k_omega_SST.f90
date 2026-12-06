module DDES_k_omega_SST
!
! Implementation of Delayed Detached Eddy Simulation (DDES)
! k-omega Shear Stress Transport (SST) hybrid turbulence model.
!
! It is the SST model (k_omega_SST) with one change, the destruction term of the k equation: instead of rho beta* k omega
! (= rho k^3/2 / l_RANS, l_RANS = sqrt(k)/(beta* omega)) it is rho k^3/2 / l_DDES with the hybrid length scale
!
!    l_DDES = l_RANS - f_d max( 0, l_RANS - l_LES ),   l_LES = C_DES Delta,   Delta = h_max (maximum edge length),
!    f_d = 1 - tanh( (C_d1 r_d)^C_d2 ),   r_d = (nu_t + nu)/( kappa^2 d^2 sqrt(0.5(S^2+Omega^2)) ),
!    C_DES = F1 C_DES,kw + (1-F1) C_DES,keps.
!
! REFERENCES:

!     For k-omega SST:
!     * ANSYS FLUENT Theory Guide
!     * Menter, F. R., "Two-Equation Eddy-Viscosity Turbulence Models for Engineering Applications",
!       AIAA Journal, Vol. 32, No. 8, August 1994, pp. 1598-1605.
!     * Menter, F. R., Kuntz, M., and Langtry, R., "Ten Years of Industrial Experience with the SST Turbulence Model",
!       Turbulence, Heat and Mass Transfer 4, ed: K. Hanjalic, Y. Nagano, and M. Tummers, Begell House, Inc., 2003, pp. 625 - 632.
!
!     For DDES:
!     * M. Gritskevich, A. Garbaruk, J.Shtze, F. Menter,
!       "Development of DDES and IDDES Formulations for the k-\omega Shear Stress Transport Model",
!       Flow, Turbulence Combustion (2012), 88:431-449.
!
  use types
  use parameters
  use geometry
  use variables
  use k_omega_SST, only: sst_blending, sst_production, sst_solve, sst_f1, sst_max_edge_length, modify_mu_eff, sst_bettast

  implicit none

  real(dp), parameter :: cdes1 = 0.78_dp
  real(dp), parameter :: cdes2 = 0.61_dp
  real(dp), parameter :: cd1 = 20.0_dp
  integer, parameter :: cd2 = 3

  real(dp), dimension(:), allocatable :: hmax ! Maximum edge length of each cell, size[numCells]

  private

  public :: modify_viscosity_DDES_k_omega_sst
  public :: modify_viscosity_inlet_DDES_k_omega_sst

contains


subroutine modify_viscosity_DDES_k_omega_sst
!
! Main module routine to solve turbulence model equations and update effective viscosity.
!
  implicit none

  if ( .not. allocated(hmax) ) then
    allocate( hmax(numCells) )
    call sst_max_edge_length( hmax )
    write(*,'(a)') ' '
    write(*,'(a)') '  **Allocated hmax for DDES.'
    write(*,'(a)') ' '
  endif

  call sst_blending
  call sst_production
  call sst_solve( kdest_ddes )
  call modify_mu_eff

end subroutine


function kdest_ddes( inp ) result( c )
!
! Destruction of k, D_k = c k = rho k^3/2/l_DDES, implicit coefficient c = rho sqrt(k)/l_DDES.
!
  implicit none
  integer, intent(in) :: inp
  real(dp) :: c

  real(dp) :: cdes, lenles, lenrans, rd, fd, lddes, vist

  cdes = cdes1*sst_f1(inp) + cdes2*(1.0_dp-sst_f1(inp))
  lenles = cdes*hmax(inp)
  lenrans = sqrt(te(inp))/(sst_bettast*ed(inp))

  vist = (vis(inp)-viscos)/den(inp)
  rd = ( vist + viscos/den(inp) ) &
     / ( CAPPA**2 * walldistance(inp)**2 * sqrt( 0.5_dp*(magStrain(inp)**2+Vorticity(inp)**2) ) + small )
  fd = 1.0_dp - tanh( (cd1*rd)**cd2 )

  lddes = lenrans - fd*max(0.0_dp, lenrans-lenles)

  c = den(inp)*sqrt(te(inp))/(lddes+small)

end function


subroutine modify_viscosity_inlet_DDES_k_omega_sst
!
! Update turbulent and effective viscosity at inlet.
!
  use k_omega_SST, only: modify_viscosity_inlet_k_omega_sst
  implicit none

  call modify_viscosity_inlet_k_omega_sst

end subroutine


end module
