module dbmf_transport
!
! Purpose:
!   Multicomponent transport properties of the two-gas mixture: Sutherland's law for each gas and the Wilke
!   mixing rule for the dynamic viscosity and the thermal conductivity.
!
! Description:
!   Sutherland's law is a single-species correlation,  mu_i(T) = mu_ref,i (T/T_ref,i)^1.5 (T_ref,i + S_i)/(T + S_i).
!   For the mixture the species viscosities are combined with Wilke's rule (1950),
!     mu_mix = sum_i X_i mu_i / sum_j X_j Phi_ij,
!     Phi_ij = (1/sqrt 8) (1 + M_i/M_j)^(-1/2) [ 1 + (mu_i/mu_j)^(1/2) (M_j/M_i)^(1/4) ]^2,
!   with the mole fractions X_i computed from the mass fractions Y_i = den_i/den. The same structure is used for the
!   thermal conductivity, k_i = mu_i cp_i/Pr_i (Mason-Saxena would be slightly more accurate for k).
!
!   References:
!     [1] C.R. Wilke, A viscosity equation for gas mixtures, J. Chem. Phys. 18(4) (1950) 517-519.
!     [2] J.O. Hirschfelder, C.F. Curtiss, R.B. Bird, Molecular Theory of Gases and Liquids, Wiley, 1954.
!
!   viscosity_law = 'constant' returns mu_const and k = mu_const cp_mix/Prandtl_const.
!   No species diffusion is modelled (Euler-like transport of the mass fraction): the interface is diffused only
!   by numerical dissipation.
!
use types
use dbmf_parameters
use dbmf_physics, only: mixture_cp

implicit none

private

public :: sutherland_viscosity, mass_to_mole_fraction, wilke_phi, mixture_viscosity, mixture_conductivity

contains


pure function sutherland_viscosity(T, mu_ref, T_ref, S) result(mu)
  implicit none
  real(dp), intent(in) :: T, mu_ref, T_ref, S
  real(dp) :: mu
  real(dp) :: T_safe

  T_safe = max( T, 1.0e-6_dp )
  mu = mu_ref * (T_safe/T_ref)**1.5_dp * (T_ref+S)/(T_safe+S)
end function


pure function mass_to_mole_fraction(Y1) result(X1)
! Mole fraction of fluid 1 from its mass fraction.
  implicit none
  real(dp), intent(in) :: Y1
  real(dp) :: X1
  real(dp) :: n1, n2, ntot

  n1 = max( Y1, 0.0_dp )/molmass1
  n2 = max( 1.0_dp - Y1, 0.0_dp )/molmass2
  ntot = n1 + n2
  if ( ntot > 1.0e-30_dp ) then
    X1 = n1/ntot
  else
    X1 = 0.0_dp
  endif
end function


pure function wilke_phi(mu_i, mu_j, M_i, M_j) result(phi)
  implicit none
  real(dp), intent(in) :: mu_i, mu_j, M_i, M_j
  real(dp) :: phi
  real(dp) :: ratio_mu, ratio_M, bracket

  ratio_mu = max(mu_i,1.0e-30_dp)/max(mu_j,1.0e-30_dp)
  ratio_M  = M_j/max(M_i,1.0e-30_dp)
  bracket  = 1.0_dp + sqrt(ratio_mu)*ratio_M**0.25_dp
  phi = bracket**2 / ( sqrt(8.0_dp)*sqrt(1.0_dp + M_i/max(M_j,1.0e-30_dp)) )
end function


pure subroutine wilke_weights(Y1, mu1, mu2, w1, w2)
!
! w_i = X_i / sum_j X_j Phi_ij, so that  phi_mix = w1 phi_1 + w2 phi_2  for phi = mu or k.
!
  implicit none
  real(dp), intent(in)  :: Y1, mu1, mu2
  real(dp), intent(out) :: w1, w2
  real(dp) :: X1, X2, d1, d2

  X1 = mass_to_mole_fraction(Y1)
  X2 = 1.0_dp - X1
  d1 = X1 + X2*wilke_phi( mu1, mu2, molmass1, molmass2 )
  d2 = X1*wilke_phi( mu2, mu1, molmass2, molmass1 ) + X2
  w1 = 0.0_dp
  w2 = 0.0_dp
  if ( d1 > 1.0e-30_dp ) w1 = X1/d1
  if ( d2 > 1.0e-30_dp ) w2 = X2/d2
end subroutine


pure real(dp) function mixture_viscosity(Y1, T)
  implicit none
  real(dp), intent(in) :: Y1, T
  real(dp) :: mu1, mu2, w1, w2

  if ( viscosity_law == 'constant' ) then
    mixture_viscosity = mu_const
    return
  endif
  mu1 = sutherland_viscosity( T, mu_ref1, T_ref1, S_suth1 )
  mu2 = sutherland_viscosity( T, mu_ref2, T_ref2, S_suth2 )
  call wilke_weights( Y1, mu1, mu2, w1, w2 )
  mixture_viscosity = w1*mu1 + w2*mu2
end function


pure real(dp) function mixture_conductivity(Y1, T)
  implicit none
  real(dp), intent(in) :: Y1, T
  real(dp) :: mu1, mu2, k1, k2, w1, w2

  if ( viscosity_law == 'constant' ) then
    mixture_conductivity = mu_const*mixture_cp(Y1)/Prandtl_const
    return
  endif
  mu1 = sutherland_viscosity( T, mu_ref1, T_ref1, S_suth1 )
  mu2 = sutherland_viscosity( T, mu_ref2, T_ref2, S_suth2 )
  k1 = mu1*cp1/Prandtl1
  k2 = mu2*cp2/Prandtl2
  call wilke_weights( Y1, mu1, mu2, w1, w2 )
  mixture_conductivity = w1*k1 + w2*k2
end function

end module dbmf_transport
