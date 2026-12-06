module dbns_fluxes
!
! Purpose:
!   Numerical (approximate Riemann solver) fluxes for the Euler part of the compressible
!   Navier-Stokes equations.
!
! Description:
!   All routines take PRIMITIVE left/right states qL, qR = [den,u,v,w,p] - the reconstructed
!   face states - and a unit normal (nx,ny,nz) pointing from L to R. They return the flux per unit
!   area in the direction of the normal. 'inviscid_flux' is the driver: it takes the face area
!   vector (arx,ary,arz), selects the scheme and scales by the face area.
!
!   Implemented schemes:
!     'roe'     - Roe flux-difference splitting, Roe-Pike wave decomposition, Harten entropy fix,
!                 P.L. Roe, J. Comput. Phys. 43 (1981) 357-372.
!     'hllc'    - HLLC, Toro, Spruce & Speares, Shock Waves 4 (1994) 25-34,
!                 wave speeds of Davis (min/max of left/right u_n -+ c).
!     'ausm+'   - AUSM+, M.-S. Liou, J. Comput. Phys. 129 (1996) 364-382,
!                 alpha = 3/16, beta = 1/8, interface speed of sound from the critical speed of sound.
!     'ausm+up' - AUSM+-up for all speeds, M.-S. Liou, J. Comput. Phys. 214 (2006) 137-170,
!                 Kp = 0.25, Ku = 0.75, sigma = 1, cut-off Mach number = mach_floor.
!     'slau'    - SLAU, Shima & Kitamura, AIAA J. 49 (2011) 1693.
!     'slau2'   - SLAU2, Kitamura & Shima, J. Comput. Phys. 245 (2013) 62.
!     'rusanov' - local Lax-Friedrichs.
!
!   lowmach_fix = T scales the jump of the velocity vector between the face states by
!   z = min(1, max(M_L, M_R)) before the Riemann solver is called (Thornber, Mosedale, Drikakis,
!   Youngs & Williams, J. Comput. Phys. 227 (2008) 4873-4894). Upwind dissipation of the momentum
!   equations then scales with |u| instead of c, which removes the O(M) pressure error of Godunov-type
!   schemes at low Mach number; for M >= 1 nothing changes.
!
use types
use dbns_parameters
use dbns_physics

implicit none

private

public :: inviscid_flux, physical_flux, roe_flux, hllc_flux, ausm_plus_flux, ausm_plus_up_flux, rusanov_flux, slau_flux

contains


subroutine inviscid_flux(qL, qR, arx, ary, arz, flux, smax, smax_pc)
!
! Numerical flux through a face with area vector (arx,ary,arz) oriented from L to R.
! smax    (optional) - largest normal signal speed |u_n|+c of the two states [m/s],
! smax_pc (optional) - largest signal speed of the low-Mach preconditioned system (Turkel-type,
!                      beta = M_r c, M_r = min(1, max(|u|/c, mach_floor, u_unsteady/c))):
!                      0.5 [ (1+M_r^2)|u_n| + sqrt( (1-M_r^2)^2 u_n^2 + 4 M_r^2 c^2 ) ].
!
  implicit none

  real(dp), intent(in) :: qL(nvar), qR(nvar)
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(out) :: flux(nvar)
  real(dp), intent(out), optional :: smax, smax_pc

  real(dp) :: are, nx, ny, nz
  real(dp) :: qLf(nvar), qRf(nvar), cL, cR, z, ua(3), du(3)

  are = sqrt( arx**2 + ary**2 + arz**2 )
  nx = arx/are
  ny = ary/are
  nz = arz/are

  cL = sound_speed( qL(1), qL(5) )
  cR = sound_speed( qR(1), qR(5) )

  qLf = qL
  qRf = qR
  if ( lowmach_fix ) then
    z = min( 1.0_dp, max( sqrt(sum(qL(2:4)**2))/cL, sqrt(sum(qR(2:4)**2))/cR ) )
    ua = 0.5_dp*( qL(2:4) + qR(2:4) )
    du = 0.5_dp*( qL(2:4) - qR(2:4) )
    qLf(2:4) = ua + z*du
    qRf(2:4) = ua - z*du
  endif

  select case ( flux_scheme )
    case ( 'roe' )
      call roe_flux( qLf, qRf, nx, ny, nz, flux )
    case ( 'ausm+' )
      call ausm_plus_flux( qLf, qRf, nx, ny, nz, flux )
    case ( 'ausm+up' )
      call ausm_plus_up_flux( qLf, qRf, nx, ny, nz, flux )
    case ( 'slau' )
      call slau_flux( qLf, qRf, nx, ny, nz, .false., flux )
    case ( 'slau2' )
      call slau_flux( qLf, qRf, nx, ny, nz, .true., flux )
    case ( 'rusanov' )
      call rusanov_flux( qLf, qRf, nx, ny, nz, flux )
    case default
      call hllc_flux( qLf, qRf, nx, ny, nz, flux )
  end select

  flux = flux*are

  if ( present(smax) ) then
    smax = max( abs( qL(2)*nx + qL(3)*ny + qL(4)*nz ) + cL, &
                abs( qR(2)*nx + qR(3)*ny + qR(4)*nz ) + cR )
  endif

  if ( present(smax_pc) ) then
    smax_pc = max( precond_speed( qL, cL ), precond_speed( qR, cR ) )
  endif

  ! SLAU2: on faces with subsonic NORMAL velocity the pressure flux damps the jump of u_n with
  ! 0.75 rho |V| du_n, i.e. like an acoustic speed 1.5 |V|, whatever the normal Mach number. At high Mach
  ! number on stream-aligned faces this exceeds |u_n|+c: without it in the time step the scheme diverges.
  if ( flux_scheme == 'slau2' ) then
    if ( min( abs( qL(2)*nx + qL(3)*ny + qL(4)*nz )/cL, abs( qR(2)*nx + qR(3)*ny + qR(4)*nz )/cR ) < 1.0_dp ) then
      z = 1.5_dp*sqrt( 0.5_dp*( sum( qL(2:4)**2 ) + sum( qR(2:4)**2 ) ) )
      if ( present(smax) ) smax = max( smax, z )
      if ( present(smax_pc) ) smax_pc = max( smax_pc, z )
    endif
  endif

contains

  real(dp) function precond_speed( q, c )
    real(dp), intent(in) :: q(nvar), c
    real(dp) :: un, mr2
    un = abs( q(2)*nx + q(3)*ny + q(4)*nz )
    mr2 = min( 1.0_dp, max( sum(q(2:4)**2)/c**2, mach_floor**2, (u_unsteady/c)**2 ) )
    precond_speed = 0.5_dp*( (1.0_dp+mr2)*un + sqrt( ((1.0_dp-mr2)*un)**2 + 4.0_dp*mr2*c**2 ) )
  end function

end subroutine


pure subroutine physical_flux(q, nx, ny, nz, f)
!
! Exact Euler flux of primitive state q in direction n (per unit area).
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

end subroutine


pure subroutine roe_flux(qL, qR, nx, ny, nz, f)
!
! Roe flux:  F = 1/2 (F_L + F_R) - 1/2 sum_k |lambda_k| alpha_k r_k
! with the Roe-Pike decomposition (acoustic waves, entropy wave, shear waves) and
! Harten's entropy fix on the acoustic eigenvalues: |lambda| < delta -> (lambda^2+delta^2)/(2 delta),
! delta = entropy_fix * (|un|+c)_Roe.
!
  implicit none
  real(dp), intent(in) :: qL(nvar), qR(nvar), nx, ny, nz
  real(dp), intent(out) :: f(nvar)

  real(dp) :: fL(nvar), fR(nvar), d(nvar)
  real(dp) :: sL, sR, rs, den_r, u_r, v_r, w_r, H_r, q2_r, un_r, c_r, c2
  real(dp) :: HL, HR
  real(dp) :: dden, du, dv, dw, dp_, dun, dvtx, dvty, dvtz
  real(dp) :: a1, a2, a5, l1, l2, l5, delta

  call physical_flux( qL, nx, ny, nz, fL )
  call physical_flux( qR, nx, ny, nz, fR )

  HL = total_enthalpy(qL)
  HR = total_enthalpy(qR)

  sL = sqrt(qL(1))
  sR = sqrt(qR(1))
  rs = 1.0_dp/(sL+sR)

  den_r = sL*sR
  u_r = ( sL*qL(2) + sR*qR(2) )*rs
  v_r = ( sL*qL(3) + sR*qR(3) )*rs
  w_r = ( sL*qL(4) + sR*qR(4) )*rs
  H_r = ( sL*HL + sR*HR )*rs
  q2_r = u_r**2 + v_r**2 + w_r**2
  un_r = u_r*nx + v_r*ny + w_r*nz

  c2 = (gamma-1.0_dp)*( H_r - 0.5_dp*q2_r )
  if ( c2 <= 0.0_dp ) then
    call hllc_flux( qL, qR, nx, ny, nz, f )
    return
  endif
  c_r = sqrt(c2)

  dden = qR(1) - qL(1)
  du = qR(2) - qL(2)
  dv = qR(3) - qL(3)
  dw = qR(4) - qL(4)
  dp_ = qR(5) - qL(5)
  dun = du*nx + dv*ny + dw*nz
  dvtx = du - dun*nx
  dvty = dv - dun*ny
  dvtz = dw - dun*nz

  ! Wave strengths
  a1 = 0.5_dp*( dp_ - den_r*c_r*dun )/c2   ! u_n - c
  a5 = 0.5_dp*( dp_ + den_r*c_r*dun )/c2   ! u_n + c
  a2 = dden - dp_/c2                       ! entropy wave

  ! Eigenvalues with entropy fix
  l1 = abs(un_r - c_r)
  l2 = abs(un_r)
  l5 = abs(un_r + c_r)
  delta = entropy_fix*( abs(un_r) + c_r )
  if ( l1 < delta ) l1 = 0.5_dp*( l1**2 + delta**2 )/delta
  if ( l5 < delta ) l5 = 0.5_dp*( l5**2 + delta**2 )/delta

  d(1) = a1*l1 + a2*l2 + a5*l5
  d(2) = a1*l1*(u_r - c_r*nx) + a2*l2*u_r + a5*l5*(u_r + c_r*nx) + l2*den_r*dvtx
  d(3) = a1*l1*(v_r - c_r*ny) + a2*l2*v_r + a5*l5*(v_r + c_r*ny) + l2*den_r*dvty
  d(4) = a1*l1*(w_r - c_r*nz) + a2*l2*w_r + a5*l5*(w_r + c_r*nz) + l2*den_r*dvtz
  d(5) = a1*l1*(H_r - c_r*un_r) + a2*l2*0.5_dp*q2_r + a5*l5*(H_r + c_r*un_r) &
       + l2*den_r*( u_r*dvtx + v_r*dvty + w_r*dvtz )

  f = 0.5_dp*( fL + fR - d )

end subroutine


pure subroutine hllc_flux(qL, qR, nx, ny, nz, f)
!
! HLLC flux with Davis wave-speed estimates S_L = min(unL-cL, unR-cR), S_R = max(unL+cL, unR+cR)
! and contact speed S* from Toro (10.37).
!
  implicit none
  real(dp), intent(in) :: qL(nvar), qR(nvar), nx, ny, nz
  real(dp), intent(out) :: f(nvar)

  real(dp) :: fL(nvar), fR(nvar), uL(nvar), uR(nvar), us(nvar)
  real(dp) :: cL, cR, unL, unR, sL, sR, ss, den_s, fac

  cL = sound_speed( qL(1), qL(5) )
  cR = sound_speed( qR(1), qR(5) )
  unL = qL(2)*nx + qL(3)*ny + qL(4)*nz
  unR = qR(2)*nx + qR(3)*ny + qR(4)*nz

  sL = min( unL-cL, unR-cR )
  sR = max( unL+cL, unR+cR )

  if ( sL >= 0.0_dp ) then
    call physical_flux( qL, nx, ny, nz, f )
    return
  endif

  if ( sR <= 0.0_dp ) then
    call physical_flux( qR, nx, ny, nz, f )
    return
  endif

  ss = ( qR(5) - qL(5) + qL(1)*unL*(sL-unL) - qR(1)*unR*(sR-unR) ) &
     / ( qL(1)*(sL-unL) - qR(1)*(sR-unR) )

  if ( ss >= 0.0_dp ) then
    call physical_flux( qL, nx, ny, nz, fL )
    uL = con_from_prim(qL)
    fac = (sL-unL)/(sL-ss)
    den_s = qL(1)*fac
    us(1) = den_s
    us(2) = den_s*( qL(2) + (ss-unL)*nx )
    us(3) = den_s*( qL(3) + (ss-unL)*ny )
    us(4) = den_s*( qL(4) + (ss-unL)*nz )
    us(5) = den_s*( uL(5)/qL(1) + (ss-unL)*( ss + qL(5)/(qL(1)*(sL-unL)) ) )
    f = fL + sL*( us - uL )
  else
    call physical_flux( qR, nx, ny, nz, fR )
    uR = con_from_prim(qR)
    fac = (sR-unR)/(sR-ss)
    den_s = qR(1)*fac
    us(1) = den_s
    us(2) = den_s*( qR(2) + (ss-unR)*nx )
    us(3) = den_s*( qR(3) + (ss-unR)*ny )
    us(4) = den_s*( qR(4) + (ss-unR)*nz )
    us(5) = den_s*( uR(5)/qR(1) + (ss-unR)*( ss + qR(5)/(qR(1)*(sR-unR)) ) )
    f = fR + sR*( us - uR )
  endif

end subroutine


pure subroutine ausm_plus_flux(qL, qR, nx, ny, nz, f)
!
! AUSM+ (Liou 1996):
!   m_1/2 = a_1/2 ( M+(M_L) + M-(M_R) ),  p_1/2 = P+(M_L) p_L + P-(M_R) p_R
!   F = a_1/2 [ M_1/2^+ den_L psi_L + M_1/2^- den_R psi_R ] + p_1/2 [0,n,0],  psi = [1,u,v,w,H]
! Interface speed of sound (Liou eq. 40): a_1/2 = min( a~_L, a~_R ),
!   a~_L = a*_L^2/max(a*_L, u_nL),  a~_R = a*_R^2/max(a*_R, -u_nR),  a*^2 = 2(gamma-1)/(gamma+1) H.
!
  implicit none
  real(dp), intent(in) :: qL(nvar), qR(nvar), nx, ny, nz
  real(dp), intent(out) :: f(nvar)

  real(dp), parameter :: alpha = 3.0_dp/16.0_dp
  real(dp), parameter :: beta  = 1.0_dp/8.0_dp

  real(dp) :: HL, HR, unL, unR, csL, csR, aL, aR, a12, ML, MR
  real(dp) :: mpl, mmr, ppl, pmr, m12, p12, mflux

  HL = total_enthalpy(qL)
  HR = total_enthalpy(qR)
  unL = qL(2)*nx + qL(3)*ny + qL(4)*nz
  unR = qR(2)*nx + qR(3)*ny + qR(4)*nz

  csL = sqrt( 2.0_dp*(gamma-1.0_dp)/(gamma+1.0_dp)*HL )
  csR = sqrt( 2.0_dp*(gamma-1.0_dp)/(gamma+1.0_dp)*HR )
  aL = csL**2/max( csL, unL )
  aR = csR**2/max( csR, -unR )
  a12 = min( aL, aR )

  ML = unL/a12
  MR = unR/a12

  ! Split Mach numbers and pressures
  if ( abs(ML) >= 1.0_dp ) then
    mpl = 0.5_dp*( ML + abs(ML) )
    ppl = 0.5_dp*( 1.0_dp + sign(1.0_dp,ML) )
  else
    mpl = 0.25_dp*(ML+1.0_dp)**2 + beta*(ML**2-1.0_dp)**2
    ppl = 0.25_dp*(ML+1.0_dp)**2*(2.0_dp-ML) + alpha*ML*(ML**2-1.0_dp)**2
  endif

  if ( abs(MR) >= 1.0_dp ) then
    mmr = 0.5_dp*( MR - abs(MR) )
    pmr = 0.5_dp*( 1.0_dp - sign(1.0_dp,MR) )
  else
    mmr = -0.25_dp*(MR-1.0_dp)**2 - beta*(MR**2-1.0_dp)**2
    pmr = 0.25_dp*(MR-1.0_dp)**2*(2.0_dp+MR) - alpha*MR*(MR**2-1.0_dp)**2
  endif

  m12 = mpl + mmr
  p12 = ppl*qL(5) + pmr*qR(5)

  if ( m12 >= 0.0_dp ) then
    mflux = a12*m12*qL(1)
    f(1) = mflux
    f(2) = mflux*qL(2)
    f(3) = mflux*qL(3)
    f(4) = mflux*qL(4)
    f(5) = mflux*HL
  else
    mflux = a12*m12*qR(1)
    f(1) = mflux
    f(2) = mflux*qR(2)
    f(3) = mflux*qR(3)
    f(4) = mflux*qR(4)
    f(5) = mflux*HR
  endif

  f(2) = f(2) + p12*nx
  f(3) = f(3) + p12*ny
  f(4) = f(4) + p12*nz

end subroutine


pure subroutine ausm_plus_up_flux(qL, qR, nx, ny, nz, f)
!
! AUSM+-up (Liou 2006), all-speed version of AUSM+:
!   a_1/2 as in AUSM+, M_L,R = u_nL,R/a_1/2, Mbar^2 = (u_nL^2+u_nR^2)/(2 a_1/2^2),
!   M_o^2 = min(1, max(Mbar^2, M_co^2)), f_a = M_o (2 - M_o), M_co = max(mach_floor, u_unsteady/a_1/2),
!   i.e. the same reference Mach number as the preconditioner (Liou 2006, sec. 3.3); without preconditioning
!   M_o = f_a = 1 (the scaled dissipation is unstable with acoustic explicit time steps),
!   m_1/2 = M4+(M_L) + M4-(M_R) - Kp/f_a max(1 - sigma Mbar^2, 0) (p_R - p_L)/(den_1/2 a_1/2^2),
!   p_1/2 = P5+(M_L) p_L + P5-(M_R) p_R - Ku P5+ P5- (den_L+den_R) f_a a_1/2 (u_nR - u_nL),
!   alpha = 3/16 (-4 + 5 f_a^2), beta = 1/8, Kp = 0.25, Ku = 0.75, sigma = 1.
!
  implicit none
  real(dp), intent(in) :: qL(nvar), qR(nvar), nx, ny, nz
  real(dp), intent(out) :: f(nvar)

  real(dp), parameter :: beta = 1.0_dp/8.0_dp, Kp = 0.25_dp, Ku = 0.75_dp, sigma = 1.0_dp

  real(dp) :: HL, HR, unL, unR, csL, csR, aL, aR, a12, ML, MR, Mbar2, Mo2, Mo, fa, alpha
  real(dp) :: mpl, mmr, ppl, pmr, m12, p12, mflux, den12

  HL = total_enthalpy(qL)
  HR = total_enthalpy(qR)
  unL = qL(2)*nx + qL(3)*ny + qL(4)*nz
  unR = qR(2)*nx + qR(3)*ny + qR(4)*nz

  csL = sqrt( 2.0_dp*(gamma-1.0_dp)/(gamma+1.0_dp)*HL )
  csR = sqrt( 2.0_dp*(gamma-1.0_dp)/(gamma+1.0_dp)*HR )
  aL = csL**2/max( csL, unL )
  aR = csR**2/max( csR, -unR )
  a12 = min( aL, aR )

  ML = unL/a12
  MR = unR/a12

  Mbar2 = 0.5_dp*( unL**2 + unR**2 )/a12**2
  if ( preconditioning ) then
    Mo2 = min( 1.0_dp, max( Mbar2, mach_floor**2, (u_unsteady/a12)**2 ) )
  else
    Mo2 = 1.0_dp     ! no preconditioning: acoustic time steps, unscaled dissipation (f_a = 1)
  endif
  Mo = sqrt(Mo2)
  fa = Mo*( 2.0_dp - Mo )
  alpha = 3.0_dp/16.0_dp*( -4.0_dp + 5.0_dp*fa**2 )
  den12 = 0.5_dp*( qL(1) + qR(1) )

  if ( abs(ML) >= 1.0_dp ) then
    mpl = 0.5_dp*( ML + abs(ML) )
    ppl = 0.5_dp*( 1.0_dp + sign(1.0_dp,ML) )
  else
    mpl = 0.25_dp*(ML+1.0_dp)**2 + beta*(ML**2-1.0_dp)**2
    ppl = 0.25_dp*(ML+1.0_dp)**2*(2.0_dp-ML) + alpha*ML*(ML**2-1.0_dp)**2
  endif

  if ( abs(MR) >= 1.0_dp ) then
    mmr = 0.5_dp*( MR - abs(MR) )
    pmr = 0.5_dp*( 1.0_dp - sign(1.0_dp,MR) )
  else
    mmr = -0.25_dp*(MR-1.0_dp)**2 - beta*(MR**2-1.0_dp)**2
    pmr = 0.25_dp*(MR-1.0_dp)**2*(2.0_dp+MR) - alpha*MR*(MR**2-1.0_dp)**2
  endif

  m12 = mpl + mmr - Kp/fa*max( 1.0_dp - sigma*Mbar2, 0.0_dp )*( qR(5) - qL(5) )/( den12*a12**2 )
  p12 = ppl*qL(5) + pmr*qR(5) - Ku*ppl*pmr*( qL(1) + qR(1) )*fa*a12*( unR - unL )

  if ( m12 >= 0.0_dp ) then
    mflux = a12*m12*qL(1)
    f(1) = mflux
    f(2) = mflux*qL(2)
    f(3) = mflux*qL(3)
    f(4) = mflux*qL(4)
    f(5) = mflux*HL
  else
    mflux = a12*m12*qR(1)
    f(1) = mflux
    f(2) = mflux*qR(2)
    f(3) = mflux*qR(3)
    f(4) = mflux*qR(4)
    f(5) = mflux*HR
  endif

  f(2) = f(2) + p12*nx
  f(3) = f(3) + p12*ny
  f(4) = f(4) + p12*nz

end subroutine


pure subroutine slau_flux(qL, qR, nx, ny, nz, second, f)
!
! SLAU (second = F): E. Shima & K. Kitamura, AIAA J. 49 (2011) 1693-1709;
! SLAU2 (second = T): K. Kitamura & E. Shima, J. Comput. Phys. 245 (2013) 62-83. Parameter-free, all-speed.
!
!   c = (c_L+c_R)/2,  M_L,R = u_nL,R/c,  Mh = min(1, sqrt((|V_L|^2+|V_R|^2)/2)/c),  chi = (1-Mh)^2,
!   g = -max(min(M_L,0),-1) min(max(M_R,0),1),   |Vn| = (den_L |u_nL| + den_R |u_nR|)/(den_L+den_R),
!   |Vn|_L,R = (1-g) |Vn| + g |u_nL,R|,
!   m = 1/2 [ den_L (u_nL + |Vn|_L) + den_R (u_nR - |Vn|_R) - chi/c (p_R - p_L) ],
!   beta_L = (2-M_L)(M_L+1)^2/4, beta_R = (2+M_R)(M_R-1)^2/4 for |M| < 1, else the upwind step function,
!   p = (p_L+p_R)/2 + (beta_L-beta_R)/2 (p_L-p_R) + D (beta_L+beta_R-1),
!   D = (1-chi) (p_L+p_R)/2                                     (SLAU)
!   D = sqrt((|V_L|^2+|V_R|^2)/2) c (den_L+den_R)/2             (SLAU2)
!
  implicit none
  real(dp), intent(in) :: qL(nvar), qR(nvar), nx, ny, nz
  logical, intent(in) :: second
  real(dp), intent(out) :: f(nvar)

  real(dp) :: unL, unR, c, ML, MR, vrms, Mh, chi, g, vn, vnL, vnR, mdot, bL, bR, pf, diss

  unL = qL(2)*nx + qL(3)*ny + qL(4)*nz
  unR = qR(2)*nx + qR(3)*ny + qR(4)*nz
  c = 0.5_dp*( sound_speed( qL(1), qL(5) ) + sound_speed( qR(1), qR(5) ) )
  ML = unL/c
  MR = unR/c

  vrms = sqrt( 0.5_dp*( sum( qL(2:4)**2 ) + sum( qR(2:4)**2 ) ) )
  Mh = min( 1.0_dp, vrms/c )
  chi = (1.0_dp - Mh)**2
  g = -max( min(ML,0.0_dp), -1.0_dp )*min( max(MR,0.0_dp), 1.0_dp )

  vn = ( qL(1)*abs(unL) + qR(1)*abs(unR) )/( qL(1) + qR(1) )
  vnL = (1.0_dp-g)*vn + g*abs(unL)
  vnR = (1.0_dp-g)*vn + g*abs(unR)

  mdot = 0.5_dp*( qL(1)*(unL+vnL) + qR(1)*(unR-vnR) - chi/c*( qR(5)-qL(5) ) )

  if ( abs(ML) < 1.0_dp ) then
    bL = 0.25_dp*(2.0_dp-ML)*(ML+1.0_dp)**2
  else
    bL = 0.5_dp*( 1.0_dp + sign(1.0_dp,ML) )
  endif
  if ( abs(MR) < 1.0_dp ) then
    bR = 0.25_dp*(2.0_dp+MR)*(MR-1.0_dp)**2
  else
    bR = 0.5_dp*( 1.0_dp - sign(1.0_dp,MR) )
  endif

  if ( second ) then
    diss = vrms*c*0.5_dp*( qL(1) + qR(1) )
  else
    diss = (1.0_dp-chi)*0.5_dp*( qL(5) + qR(5) )
  endif
  pf = 0.5_dp*( qL(5)+qR(5) ) + 0.5_dp*( bL-bR )*( qL(5)-qR(5) ) + diss*( bL+bR-1.0_dp )

  if ( mdot >= 0.0_dp ) then
    f(1) = mdot
    f(2:4) = mdot*qL(2:4)
    f(5) = mdot*total_enthalpy(qL)
  else
    f(1) = mdot
    f(2:4) = mdot*qR(2:4)
    f(5) = mdot*total_enthalpy(qR)
  endif

  f(2) = f(2) + pf*nx
  f(3) = f(3) + pf*ny
  f(4) = f(4) + pf*nz

end subroutine


pure subroutine rusanov_flux(qL, qR, nx, ny, nz, f)
!
! Local Lax-Friedrichs: F = 1/2 (F_L + F_R) - 1/2 max(|un|+c) (U_R - U_L)
!
  implicit none
  real(dp), intent(in) :: qL(nvar), qR(nvar), nx, ny, nz
  real(dp), intent(out) :: f(nvar)
  real(dp) :: fL(nvar), fR(nvar), lam

  call physical_flux( qL, nx, ny, nz, fL )
  call physical_flux( qR, nx, ny, nz, fR )

  lam = max( abs( qL(2)*nx + qL(3)*ny + qL(4)*nz ) + sound_speed( qL(1), qL(5) ), &
             abs( qR(2)*nx + qR(3)*ny + qR(4)*nz ) + sound_speed( qR(1), qR(5) ) )

  f = 0.5_dp*( fL + fR - lam*( con_from_prim(qR) - con_from_prim(qL) ) )

end subroutine

end module dbns_fluxes
