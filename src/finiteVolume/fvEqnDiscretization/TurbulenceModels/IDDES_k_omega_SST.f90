module IDDES_k_omega_SST
!
! Implementation of Improved wall-modeling capability Delayed Detached Eddy Simulation (IDDES)
! k-omega Shear Stress Transport (SST) hybrid turbulence model.
!
! It is the SST model (k_omega_SST) with one change, the destruction term of the k equation, rho k^3/2/l_IDDES, with the
! hybrid length scale of Gritskevich et al. (2012):
!
!    l_IDDES = f_d (1+f_e) l_RANS + (1-f_d) l_LES,   f_d = max( 1-f_dt, f_B ),      (full version)
!    l_IDDES = f_d l_RANS + (1-f_d) l_LES                                           (iddes_simplified = .true.)
!    l_LES = C_DES Delta,   Delta = min( C_w max(d, h_max), h_max ).
!
! REFERENCES:

!     For k-omega SST:
!     * ANSYS FLUENT Theory Guide
!     * Menter, F. R., "Two-Equation Eddy-Viscosity Turbulence Models for Engineering Applications",
!       AIAA Journal, Vol. 32, No. 8, August 1994, pp. 1598-1605.
!     * Menter, F. R., Kuntz, M., and Langtry, R., "Ten Years of Industrial Experience with the SST Turbulence Model",
!       Turbulence, Heat and Mass Transfer 4, ed: K. Hanjalic, Y. Nagano, and M. Tummers, Begell House, Inc., 2003, pp. 625 - 632.
!
!     For DDES, IDDES:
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
  real(dp), parameter :: cdt1 = 20.0_dp
  integer, parameter :: cdt2 = 3
  real(dp), parameter :: cw = 0.15_dp
  real(dp), parameter :: cl = 5.0_dp
  real(dp), parameter :: ct = 1.87_dp

  real(dp), dimension(:), allocatable :: hmax ! Maximum edge length of each cell, size[numCells]

  logical :: iddes_simplified = .false. ! logical parameter to set in input

  private

  public :: modify_viscosity_IDDES_k_omega_sst, &
            modify_viscosity_inlet_IDDES_k_omega_sst, &
            iddes_simplified

contains


subroutine modify_viscosity_IDDES_k_omega_sst
!
! Main module routine to solve turbulence model equations and update effective viscosity.
!
  implicit none

  if ( .not. allocated(hmax) ) then
    allocate( hmax(numCells) )
    call sst_max_edge_length( hmax )
    write(*,'(a)') ' '
    write(*,'(a)') '  **Allocated hmax for IDDES.'
    write(*,'(a)') ' '
  endif

  call sst_blending
  call sst_production
  call sst_solve( kdest_iddes )
  call modify_mu_eff

end subroutine


function kdest_iddes( inp ) result( c )
!
! Destruction of k, D_k = c k = rho k^3/2/l_IDDES, implicit coefficient c = rho sqrt(k)/l_IDDES.
!
  implicit none
  integer, intent(in) :: inp
  real(dp) :: c

  real(dp) :: deltaIDDES, cdes, lenles, lenrans, rdt, fd, fdt, fb, liddes, alphcf, vist
  real(dp) :: fe, fe1, fe2, ft, fl, rdl

  cdes = cdes1*sst_f1(inp) + cdes2*(1.0_dp-sst_f1(inp))

  deltaIDDES = min( cw*max( walldistance(inp), hmax(inp) ), hmax(inp) )
  lenles = cdes*deltaIDDES
  lenrans = sqrt(te(inp))/(sst_bettast*ed(inp))

  vist = (vis(inp)-viscos)/den(inp)
  rdt = vist / ( CAPPA**2 * walldistance(inp)**2 * sqrt( 0.5_dp*(magStrain(inp)**2+Vorticity(inp)**2) ) + small )
  fdt = 1.0_dp - tanh( (cdt1*rdt)**cdt2 )
  alphcf = 0.25_dp - walldistance(inp)/hmax(inp)
  fb = min( 2*exp(-9*alphcf**2), 1.0_dp )
  fd = max( (1.0_dp-fdt), fb )

  if ( iddes_simplified ) then

    liddes = fd*lenrans + (1.0_dp-fd)*lenles

  else

    rdl = viscos/den(inp) &
        / ( CAPPA**2 * walldistance(inp)**2 * sqrt( 0.5_dp*(magStrain(inp)**2+Vorticity(inp)**2) ) + small )
    ft = tanh( (ct**2*rdt)**3 )
    fl = tanh( (cl**2*rdl)**10 )
    fe2 = 1.0_dp - max(ft,fl)
    if ( alphcf >= 0.0_dp ) then
      fe1 = 2*exp(-11.09_dp*alphcf**2)
    else
      fe1 = 2*exp(-9.0_dp*alphcf**2)
    endif
    fe = fe2*max((fe1-1.0_dp),0.0_dp)
    liddes = fd*(1.0_dp+fe)*lenrans + (1.0_dp-fd)*lenles

  endif

  c = den(inp)*sqrt(te(inp))/(liddes+small)

end function


subroutine modify_viscosity_inlet_IDDES_k_omega_sst
!
! Update turbulent and effective viscosity at inlet.
!
  use k_omega_SST, only: modify_viscosity_inlet_k_omega_sst
  implicit none

  call modify_viscosity_inlet_k_omega_sst

end subroutine


end module
