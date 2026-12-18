module dbmf_physics
!
! Purpose:
!   Thermodynamics of the two-fluid mixture: conversions between conservative and primitive state vectors,
!   mixture stiffened-gas equation of state, speed of sound, temperature and density from (p, T, alpha).
!
! Description:
!   Mixture rules for the volume fraction alpha of fluid 1 (Allaire et al. 2002):
!     Gamma(alpha) = alpha Gam1 + (1-alpha) Gam2,      Gam_k = 1/(gamma_k - 1)
!     Pi(alpha)    = alpha Pi1  + (1-alpha) Pi2,       Pi_k  = gamma_k pinf_k/(gamma_k - 1)
!     den*e = Gamma p + Pi        (e: internal energy of the mixture)
!   Speed of sound of the five-equation model (follows from Dp/Dt = -(den e + p)/Gamma div U, Dalpha/Dt = 0):
!     c^2 = ( (Gamma + 1) p + Pi ) / ( Gamma den )
!   For one stiffened gas this is gamma (p + pinf)/den. In a mixed cell it is NOT Wood's formula, which belongs to the
!   Kapila model (alpha equation with the term K div U): for air/helium den c^2 is lower by at most 1.4 % (c by 0.7 %)
!   at alpha = 0.6, and the difference exists only in the smeared interface.
!
!   Temperature (thermal equilibrium of the two fluids at the same p and T; used for transport properties and output):
!     den_k = (p + pinf_k)/(R_k T)  ->  den = [ alpha (p+pinf1)/R1 + (1-alpha) (p+pinf2)/R2 ] / T
!   It is only a diagnostic and plays no role in the pressure equilibrium of the scheme.
!
!   con = [ den, den*u, den*v, den*w, den*E, den*Y, alpha ]
!   prim = [ den, u, v, w, p, Y, alpha ]
!
use types
use dbmf_parameters

implicit none

real(dp), parameter :: den_floor = 1e-14_dp   ! positivity floors used only to avoid division by zero / sqrt of negative
real(dp) :: p_floor = 1e-14_dp                ! updated by init_physics (stiffened gas allows p > -pinf)

contains


subroutine init_physics
  implicit none
  p_floor = 1.0e-10_dp - 0.99_dp*min( pinf1, pinf2 )
end subroutine


pure real(dp) function mix_Gamma(alpha)
  implicit none
  real(dp), intent(in) :: alpha
  mix_Gamma = alpha*Gam1 + (1.0_dp-alpha)*Gam2
end function


pure real(dp) function mix_Pi(alpha)
  implicit none
  real(dp), intent(in) :: alpha
  mix_Pi = alpha*Pi1 + (1.0_dp-alpha)*Pi2
end function


pure function prim_from_con(con) result(prim)
!
! Primitive state from the conservative one. The mass fraction is bounded to [0,1]; the volume fraction is only kept in
! [-alpha_tol, 1+alpha_tol]: the quasi-conservative alpha equation is not monotone, and clipping alpha to [0,1] after
! every small overshoot would destroy the pressure equilibrium (for a stiff fluid a clip of 1e-4 is a pressure error of
! 1e-4 (Pi1-Pi2)/Gamma). Gamma and Pi are linear in alpha, so a slightly extended range is harmless. den and p are floored.
!
  implicit none
  real(dp), intent(in) :: con(nvar)
  real(dp) :: prim(nvar)
  real(dp) :: rr, alpha, rhoe

  prim(ieq_den) = max( con(ieq_den), den_floor )
  rr = 1.0_dp / prim(ieq_den)
  prim(ieq_mx) = con(ieq_mx)*rr
  prim(ieq_my) = con(ieq_my)*rr
  prim(ieq_mz) = con(ieq_mz)*rr
  alpha = min( max( con(ieq_al), -alpha_tol ), 1.0_dp+alpha_tol )
  prim(ieq_al) = alpha
  prim(ieq_Y)  = min( max( con(ieq_Y)*rr, 0.0_dp ), 1.0_dp )
  rhoe = con(ieq_en) - 0.5_dp*( con(ieq_mx)*prim(ieq_mx) + con(ieq_my)*prim(ieq_my) + con(ieq_mz)*prim(ieq_mz) )
  prim(ieq_en) = ( rhoe - mix_Pi(alpha) ) / mix_Gamma(alpha)
  prim(ieq_en) = max( prim(ieq_en), p_floor )
end function


pure function con_from_prim(prim) result(con)
  implicit none
  real(dp), intent(in) :: prim(nvar)
  real(dp) :: con(nvar)
  real(dp) :: alpha

  alpha = prim(ieq_al)
  con(ieq_den) = prim(ieq_den)
  con(ieq_mx)  = prim(ieq_den)*prim(ieq_mx)
  con(ieq_my)  = prim(ieq_den)*prim(ieq_my)
  con(ieq_mz)  = prim(ieq_den)*prim(ieq_mz)
  con(ieq_en)  = mix_Gamma(alpha)*prim(ieq_en) + mix_Pi(alpha) &
               + 0.5_dp*prim(ieq_den)*( prim(ieq_mx)**2 + prim(ieq_my)**2 + prim(ieq_mz)**2 )
  con(ieq_Y)   = prim(ieq_den)*prim(ieq_Y)
  con(ieq_al)  = alpha
end function


pure real(dp) function sound_speed(den, p, alpha)
  implicit none
  real(dp), intent(in) :: den, p, alpha
  real(dp) :: G
  real(dp) :: a
  a = min( max( alpha, 0.0_dp ), 1.0_dp )     ! wave speeds from the physical range of alpha
  G = mix_Gamma(a)
  sound_speed = sqrt( max( ( (G+1.0_dp)*p + mix_Pi(a) )/( G*max(den,den_floor) ), 1.0e-12_dp ) )
end function


pure real(dp) function total_enthalpy(prim)
! H = (den E + p)/den
  implicit none
  real(dp), intent(in) :: prim(nvar)
  real(dp) :: alpha
  alpha = prim(ieq_al)
  total_enthalpy = ( (mix_Gamma(alpha)+1.0_dp)*prim(ieq_en) + mix_Pi(alpha) )/prim(ieq_den) &
                 + 0.5_dp*( prim(ieq_mx)**2 + prim(ieq_my)**2 + prim(ieq_mz)**2 )
end function


pure real(dp) function temperature(den, p, alpha)
  implicit none
  real(dp), intent(in) :: den, p, alpha
  temperature = ( alpha*(p+pinf1)/Rgas1 + (1.0_dp-alpha)*(p+pinf2)/Rgas2 ) / max(den,den_floor)
end function


pure real(dp) function density_from_pTa(p, Temp, alpha)
  implicit none
  real(dp), intent(in) :: p, Temp, alpha
  density_from_pTa = ( alpha*(p+pinf1)/Rgas1 + (1.0_dp-alpha)*(p+pinf2)/Rgas2 ) / max(Temp,1.0e-10_dp)
end function


pure real(dp) function massfraction_from_pTa(p, Temp, alpha)
! Y = alpha den1/den for the two fluids in thermal equilibrium at (p, T)
  implicit none
  real(dp), intent(in) :: p, Temp, alpha
  real(dp) :: d1, d
  d1 = (p+pinf1)/( Rgas1*max(Temp,1.0e-10_dp) )
  d  = density_from_pTa( p, Temp, alpha )
  massfraction_from_pTa = min( max( alpha*d1/max(d,den_floor), 0.0_dp ), 1.0_dp )
end function


pure real(dp) function mixture_cp(Y)
! Specific heat at constant pressure of the mixture (mass fraction Y of fluid 1)
  implicit none
  real(dp), intent(in) :: Y
  mixture_cp = Y*cp1 + (1.0_dp-Y)*cp2
end function

end module dbmf_physics
