module dbmf_fluxes
!
! Purpose:
!   Numerical fluxes of the five-equation multifluid model: HLLC (Johnsen & Colonius 2006, Coralic & Colonius 2014)
!   and Rusanov (local Lax-Friedrichs) for the quasi-conservative system
!
!     d(den)/dt + div(den U) = 0,  d(den U)/dt + div(den U U + p I) = 0,  d(den E)/dt + div((den E + p) U) = 0,
!     d(den Y)/dt + div(den Y U) = 0,   d(alpha)/dt + div(alpha U) - alpha div U = 0.
!
! Description:
!   All routines take PRIMITIVE left/right states qL, qR = [den,u,v,w,p,Y,alpha] - the reconstructed face states -
!   and a unit normal pointing from L to R. 'inviscid_flux' takes the face area vector, returns the flux of the
!   seven equations through the face (flux(ieq_al) = alpha_f u*_f |S|, upwinded by the contact) and
!   the face "volume flux" divu = u*_f |S| of the non-conservative term: the residual of the alpha equation of
!   the owner cell P is  -flux(ieq_al) + alpha_P divu  (neighbour: +flux(ieq_al) - alpha_N divu).
!
!   Pressure (and velocity) equilibrium across a contact discontinuity is preserved by the scheme: with uniform
!   p and U the HLLC contact speed equals U.n, the star states equal the upwind state, and the energy and alpha
!   fluxes use the same alpha_f (the energy flux contains Gamma(alpha_f) p), so Gamma dp/dt = 0 holds exactly in
!   every cell (also on unstructured meshes: sum_f u_n S_f = 0 for a uniform velocity).
!   This is the property that a purely conservative advection of the mixture gamma does NOT have (Karni 1994).
!
!   HLLC: Davis wave speeds S_L = min(unL-cL, unR-cR), S_R = max(unL+cL, unR+cR), contact speed S* of Toro (10.37).
!
use types
use dbmf_parameters
use dbmf_physics

implicit none

private

public :: inviscid_flux, physical_flux, hllc_flux, rusanov_flux

contains


subroutine inviscid_flux(qL, qR, arx, ary, arz, flux, divu, smax)
!
! Numerical flux through a face with area vector (arx,ary,arz) oriented from L to R.
!   flux  - flux of the seven equations through the face [per unit time]
!   divu  - u*_f |S| for the term alpha div(U) of the alpha equation
!   smax  - (optional) largest normal signal speed |u_n|+c of the two states [m/s]
!
  implicit none

  real(dp), intent(in) :: qL(nvar), qR(nvar)
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(out) :: flux(nvar), divu
  real(dp), intent(out), optional :: smax

  real(dp) :: are, nx, ny, nz, ustar, cL, cR

  are = sqrt( arx**2 + ary**2 + arz**2 )
  nx = arx/are
  ny = ary/are
  nz = arz/are

  select case ( flux_scheme )
    case ( 'rusanov' )
      call rusanov_flux( qL, qR, nx, ny, nz, flux, ustar )
    case default
      call hllc_flux( qL, qR, nx, ny, nz, flux, ustar )
  end select

  flux = flux*are
  divu = ustar*are

  if ( present(smax) ) then
    cL = sound_speed( qL(ieq_den), qL(ieq_en), qL(ieq_al) )
    cR = sound_speed( qR(ieq_den), qR(ieq_en), qR(ieq_al) )
    smax = max( abs( qL(2)*nx + qL(3)*ny + qL(4)*nz ) + cL, &
                abs( qR(2)*nx + qR(3)*ny + qR(4)*nz ) + cR )
  endif

end subroutine


pure subroutine physical_flux(q, nx, ny, nz, f)
!
! Physical flux of primitive state q in direction n (per unit area); f(ieq_al) = alpha u_n.
!
  implicit none
  real(dp), intent(in) :: q(nvar), nx, ny, nz
  real(dp), intent(out) :: f(nvar)
  real(dp) :: un, H

  un = q(2)*nx + q(3)*ny + q(4)*nz
  H  = total_enthalpy(q)

  f(1) = q(1)*un
  f(2) = q(1)*un*q(2) + q(5)*nx
  f(3) = q(1)*un*q(3) + q(5)*ny
  f(4) = q(1)*un*q(4) + q(5)*nz
  f(5) = q(1)*un*H
  f(ieq_Y)  = q(1)*q(ieq_Y)*un
  f(ieq_al) = q(ieq_al)*un

end subroutine


pure subroutine hllc_flux(qL, qR, nx, ny, nz, f, ustar)
!
! HLLC flux of the five-equation model. ustar - velocity of the face (contact speed S*, or u_n for supersonic faces).
!
  implicit none
  real(dp), intent(in) :: qL(nvar), qR(nvar), nx, ny, nz
  real(dp), intent(out) :: f(nvar), ustar

  real(dp) :: fK(nvar), uK(nvar), us(nvar)
  real(dp) :: cL, cR, unL, unR, sL, sR, ss, dss, dd

  cL = sound_speed( qL(ieq_den), qL(ieq_en), qL(ieq_al) )
  cR = sound_speed( qR(ieq_den), qR(ieq_en), qR(ieq_al) )
  unL = qL(2)*nx + qL(3)*ny + qL(4)*nz
  unR = qR(2)*nx + qR(3)*ny + qR(4)*nz

  sL = min( unL-cL, unR-cR )
  sR = max( unL+cL, unR+cR )

  if ( sL >= 0.0_dp ) then
    call physical_flux( qL, nx, ny, nz, f )
    ustar = unL
    return
  endif

  if ( sR <= 0.0_dp ) then
    call physical_flux( qR, nx, ny, nz, f )
    ustar = unR
    return
  endif

  ss = ( qR(5) - qL(5) + qL(1)*unL*(sL-unL) - qR(1)*unR*(sR-unR) ) &
     / ( qL(1)*(sL-unL) - qR(1)*(sR-unR) )
  ustar = ss

  ! The star-state increment U*_K - U_K is written analytically; every term is proportional to (S* - u_nK).
  ! This avoids the cancellation in U*_K - U_K which, multiplied by the wave speed, destroys the exact
  ! pressure equilibrium when the stiffened-gas energy is huge compared with the pressure.
  if ( ss >= 0.0_dp ) then
    call physical_flux( qL, nx, ny, nz, fK )
    uK = con_from_prim(qL)
    dss = ss - unL
    dd  = dss/(sL-ss)
    us(1) = qL(1)*dd
    us(2) = qL(1)*( dd*qL(2) + (1.0_dp+dd)*dss*nx )
    us(3) = qL(1)*( dd*qL(3) + (1.0_dp+dd)*dss*ny )
    us(4) = qL(1)*( dd*qL(4) + (1.0_dp+dd)*dss*nz )
    us(5) = qL(1)*( dd*uK(5)/qL(1) + (1.0_dp+dd)*dss*( ss + qL(5)/(qL(1)*(sL-unL)) ) )
    us(ieq_Y) = qL(1)*dd*qL(ieq_Y)
    f(1:6) = fK(1:6) + sL*us(1:6)
    f(ieq_al) = qL(ieq_al)*ss          ! alpha is transported by the contact wave
  else
    call physical_flux( qR, nx, ny, nz, fK )
    uK = con_from_prim(qR)
    dss = ss - unR
    dd  = dss/(sR-ss)
    us(1) = qR(1)*dd
    us(2) = qR(1)*( dd*qR(2) + (1.0_dp+dd)*dss*nx )
    us(3) = qR(1)*( dd*qR(3) + (1.0_dp+dd)*dss*ny )
    us(4) = qR(1)*( dd*qR(4) + (1.0_dp+dd)*dss*nz )
    us(5) = qR(1)*( dd*uK(5)/qR(1) + (1.0_dp+dd)*dss*( ss + qR(5)/(qR(1)*(sR-unR)) ) )
    us(ieq_Y) = qR(1)*dd*qR(ieq_Y)
    f(1:6) = fK(1:6) + sR*us(1:6)
    f(ieq_al) = qR(ieq_al)*ss
  endif

end subroutine


pure subroutine rusanov_flux(qL, qR, nx, ny, nz, f, ustar)
!
! Local Lax-Friedrichs flux; alpha: central flux + the same dissipation, face velocity = mean normal velocity.
!
  implicit none
  real(dp), intent(in) :: qL(nvar), qR(nvar), nx, ny, nz
  real(dp), intent(out) :: f(nvar), ustar

  real(dp) :: fL(nvar), fR(nvar), uL(nvar), uR(nvar), smax, unL, unR

  unL = qL(2)*nx + qL(3)*ny + qL(4)*nz
  unR = qR(2)*nx + qR(3)*ny + qR(4)*nz
  smax = max( abs(unL) + sound_speed( qL(ieq_den), qL(ieq_en), qL(ieq_al) ), &
              abs(unR) + sound_speed( qR(ieq_den), qR(ieq_en), qR(ieq_al) ) )

  call physical_flux( qL, nx, ny, nz, fL )
  call physical_flux( qR, nx, ny, nz, fR )
  uL = con_from_prim(qL)
  uR = con_from_prim(qR)

  f = 0.5_dp*( fL + fR - smax*( uR - uL ) )
  ustar = 0.5_dp*( unL + unR )

end subroutine

end module dbmf_fluxes
