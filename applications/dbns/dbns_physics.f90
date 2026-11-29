module dbns_physics
!
! Purpose:
!   Perfect-gas thermodynamics and transport properties for the density-based solver:
!   conversions between conservative and primitive state vectors, speed of sound,
!   total enthalpy, temperature and viscosity (constant or Sutherland).
!
! Description:
!   con  = [ den, den*u, den*v, den*w, den*E ],  den*E = p/(gamma-1) + den*|U|^2/2
!   prim = [ den, u, v, w, p ]
!
use types
use dbns_parameters

implicit none

real(dp), parameter :: den_floor = 1e-14_dp   ! positivity floors used only to avoid division by zero / sqrt of negative
real(dp), parameter :: p_floor   = 1e-14_dp

contains


pure function prim_from_con(con) result(prim)
  implicit none
  real(dp), intent(in) :: con(nvar)
  real(dp) :: prim(nvar)
  real(dp) :: rr

  prim(ieq_den) = max( con(ieq_den), den_floor )
  rr = 1.0_dp / prim(ieq_den)
  prim(ieq_mx) = con(ieq_mx)*rr
  prim(ieq_my) = con(ieq_my)*rr
  prim(ieq_mz) = con(ieq_mz)*rr
  prim(ieq_en) = (gamma-1.0_dp) * ( con(ieq_en) - 0.5_dp*( con(ieq_mx)*prim(ieq_mx) &
                                                         + con(ieq_my)*prim(ieq_my) &
                                                         + con(ieq_mz)*prim(ieq_mz) ) )
  prim(ieq_en) = max( prim(ieq_en), p_floor )
end function


pure function con_from_prim(prim) result(con)
  implicit none
  real(dp), intent(in) :: prim(nvar)
  real(dp) :: con(nvar)

  con(ieq_den) = prim(ieq_den)
  con(ieq_mx)  = prim(ieq_den)*prim(ieq_mx)
  con(ieq_my)  = prim(ieq_den)*prim(ieq_my)
  con(ieq_mz)  = prim(ieq_den)*prim(ieq_mz)
  con(ieq_en)  = prim(ieq_en)/(gamma-1.0_dp) &
               + 0.5_dp*prim(ieq_den)*( prim(ieq_mx)**2 + prim(ieq_my)**2 + prim(ieq_mz)**2 )
end function


pure real(dp) function sound_speed(den, p)
  implicit none
  real(dp), intent(in) :: den, p
  sound_speed = sqrt( gamma*max(p,p_floor)/max(den,den_floor) )
end function


pure real(dp) function total_enthalpy(prim)
! H = gamma/(gamma-1) p/den + |U|^2/2
  implicit none
  real(dp), intent(in) :: prim(nvar)
  total_enthalpy = gamma/(gamma-1.0_dp)*prim(ieq_en)/prim(ieq_den) &
                 + 0.5_dp*( prim(ieq_mx)**2 + prim(ieq_my)**2 + prim(ieq_mz)**2 )
end function


pure real(dp) function temperature(den, p)
  implicit none
  real(dp), intent(in) :: den, p
  temperature = p / ( Rgas*max(den,den_floor) )
end function


pure real(dp) function dynamic_viscosity(Temp)
!
! Constant viscosity, or Sutherland law mu = mu_ref (T/T_ref)^1.5 (T_ref+S)/(T+S).
!
  implicit none
  real(dp), intent(in) :: Temp

  if ( viscosity_law == 'sutherland' ) then
    dynamic_viscosity = mu_ref * (Temp/T_ref)**1.5_dp * (T_ref+S_suth)/(Temp+S_suth)
  else
    dynamic_viscosity = mu_ref
  endif
end function


pure real(dp) function thermal_conductivity(mu)
  implicit none
  real(dp), intent(in) :: mu
  thermal_conductivity = mu*cp_gas/Prandtl
end function

end module dbns_physics
