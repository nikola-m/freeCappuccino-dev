module dbns_turbulence
!
! Purpose:
!   Menter k-omega SST (2003) model for the density-based solver, loosely coupled to the mean flow.
!
! Description:
!   Same model and constants as TurbulenceModels/k_omega_SST.f90, rewritten for the dbns data (ghost states,
!   pseudo / dual time, density-based mass fluxes). Loosely coupled and matrix free: k and omega are advanced in
!   every stage of the 4-stage pseudo-time scheme of the mean flow (dbns_dualtime:pseudo_time_step), with the mass
!   fluxes of the residual evaluation of that stage; no sparse matrix and no linear solver are used.
!
!   Non-conservative form (continuity subtracted), per cell:
!
!       V rho dphi/dtau + V rho (a0 phi + a1 phi^n + a2 phi^n-1)/dt = b - J phi,
!
!       b >= 0 : inflow of phi from the neighbours, diffusion from the neighbours, positive sources
!       J >  0 : the corresponding diagonal (upwind convection + diffusion) + linearised destruction
!
!   Point-implicit stage update (same structure as the point-implicit physical-time term of the mean flow):
!
!       phi^(s) = ( V rho phi^(0)/(alpha_s dtau) - V rho (a1 phi^n + a2 phi^n-1)/dt + b^(s-1) )
!               / ( V rho/(alpha_s dtau) + V rho a0/dt + J^(s-1) ),     dtau = turb_dtau_factor * dtau(flow)
!
!   which keeps phi positive for any dtau (BDF1; BDF2 is floored) and has the steady equations as fixed point.
!   Wall distance, gradients of k and omega, the blending functions, cross diffusion and the velocity-gradient
!   invariants are evaluated in the first stage and kept in the following ones; convection, diffusion, sources
!   and mu_t are updated in every stage.
!
!   Convection is first-order upwind, or (turb_second_order) upwind with the limited linear reconstruction added
!   to b and J (Patankar's rule: a negative contribution goes to the diagonal), which keeps positivity.
!
!     k    :  P = min(mut S^2, 10 betaStar rho omega k),       D = betaStar rho omega
!     omega:  P = alpha rho min(S^2, 10 betaStar k omega/nut) + (1-F1) 2 rho sigmaW2 (grad k . grad omega)/omega,
!             D = beta rho omega
!     mut  = rho a1 k / max(a1 omega, Sm F2)
!
!   S in the production terms is the vorticity magnitude (turb_production = 'vorticity', SST-V: no spurious
!   production in shock waves) or the strain magnitude ('strain', SST-2003); Sm likewise (turb_limiter).
!
!   Field layout: tk, tw, mu_t hold cell values and, in the boundary positions, FACE values
!   (wall: k = 0, omega = 60 nu/(0.075 d1^2) (Menter 1994), mu_t = 0).
!   Not included: 2/3 rho k in the momentum flux, k in the total energy, compressibility corrections,
!   turbulence equations on the coarse multigrid levels (they only receive the restricted mu_t).
!
!   Parallel run: process faces are inner faces with the halo cell (boundary slot) as neighbour; the halo values
!   of k, omega, mu_t, F1 (and the limited gradients of k, omega) are exchanged after every update.
!
use types
use geometry
use gradients, only: grad, slope_limiter_face_based
use dbns_parameters
use dbns_physics
use dbns_fields
use dbns_walldist, only: compute_wall_distance
use dbns_parallel
use mpi_module, only: myid, par_sum, par_min, par_max, fine_halo, halo_exchange

implicit none

private

real(dp), parameter :: betaStar = 0.09_dp
real(dp), parameter :: sigK1 = 0.85_dp, sigK2 = 1.0_dp, sigW1 = 0.5_dp, sigW2 = 0.856_dp
real(dp), parameter :: beta1 = 0.075_dp, beta2 = 0.0828_dp
real(dp), parameter :: alpha1 = 5.0_dp/9.0_dp, alpha2 = 0.44_dp

real(dp), allocatable :: tk0(:), tw0(:)             ! state at the start of the pseudo-time step
real(dp), allocatable :: tkn(:), twn(:), tknm1(:), twnm1(:)   ! physical time levels
real(dp), allocatable :: F1(:), F2(:), prodS2(:), mutS(:)
real(dp), allocatable :: dKdx(:,:), dWdx(:,:)
real(dp), allocatable :: dKlim(:,:), dWlim(:,:)     ! limited gradients (second-order convection)
real(dp), allocatable :: crossd(:)                  ! cross-diffusion source of omega (first stage)
real(dp), allocatable :: bk(:), jk(:), bw(:), jw(:) ! b and J of the two equations
real(dp) :: k_inf, w_inf

public :: turb_init, turb_stage, turb_new_step, turb_finish_step, turb_write_restart, turb_read_restart
public :: turb_residual

real(dp) :: turb_residual = 0.0_dp   ! RMS of the relative change of omega in the last pseudo-time step

contains


subroutine turb_init
!
! Allocation, wall distance, uniform initial field from the free-stream state of the first
! 'inlet' (or 'farfield') face: k = 1.5 (Tu |U|)^2, omega = rho k/(mut_ratio mu).
!
  implicit none
  integer :: ib, ibf, inp, iown
  real(dp) :: uref, rref, mref, fs(3)

  call compute_wall_distance

  allocate( tk(numTotal), tw(numTotal) )
  allocate( tk0(numCells), tw0(numCells), tkn(numCells), twn(numCells), tknm1(numCells), twnm1(numCells) )
  allocate( F1(numTotal), F2(numCells), prodS2(numCells), mutS(numCells), crossd(numCells) )
  allocate( bk(numCells), jk(numCells), bw(numCells), jw(numCells) )
  allocate( dKdx(3,numTotal), dWdx(3,numTotal) )
  dKdx = 0.0_dp; dWdx = 0.0_dp
  if ( turb_second_order ) then
    allocate( dKlim(3,numTotal), dWlim(3,numTotal) )
    dKlim = 0.0_dp; dWlim = 0.0_dp
  endif

  ibf = 0
  do ib = 1, numBoundaries
    if ( ( bctype(ib) == 'inlet' .or. bctype(ib) == 'farfield' .or. bctype(ib) == 'subsonicInlet' ) &
         .and. nfaces(ib) > 0 ) then
      ibf = iBndValueStart(ib) + 1 - numCells
      exit
    endif
  enddo
  ! Parallel: the free stream of the lowest-rank process that has such a patch
  iown = huge(1)
  if ( ibf > 0 ) iown = myid
  iown = par_min( iown )
  if ( iown == huge(1) ) then
    write(*,'(a)') '  dbns: the turbulence model takes its free stream from an inlet / farfield patch: none found'
    stop
  endif
  fs = 0.0_dp
  if ( myid == iown ) fs = [ qbnd(1,ibf), sqrt( sum( qbnd(2:4,ibf)**2 ) ), &
                             dynamic_viscosity( temperature( qbnd(1,ibf), qbnd(5,ibf) ) ) ]
  fs = par_sum( fs )
  rref = fs(1)
  uref = fs(2)
  mref = fs(3)
  k_inf = max( 1.5_dp*( turb_Tu*uref )**2, 1.0e-10_dp )
  w_inf = rref*k_inf/( turb_mut_ratio*mref )

  tk = k_inf; tw = w_inf
  do inp = 1, numCells
    mu_t(inp) = turb_mut_ratio*mref
  enddo
  tkn = k_inf; twn = w_inf; tknm1 = k_inf; twnm1 = w_inf

  call boundary_values
  call boundary_mut

  write(*,'(a)') '  Turbulence model: k-omega SST (2003)'
  write(*,'(4x,a,es11.4,a,es11.4)') 'free stream:  k = ', k_inf, '   omega = ', w_inf
  write(*,'(4x,a,es11.4,a,es11.4)') 'wall distance of the cell centres: min ', par_min(minval(wallDistance)), &
                                    ', max ', par_max(maxval(wallDistance))
  write(*,'(a)') ' '

end subroutine


subroutine turb_new_step
! Start of a physical time step (dual time).
  implicit none
  tkn = tk(1:numCells); twn = tw(1:numCells)
end subroutine


subroutine turb_finish_step
  implicit none
  tknm1 = tkn; twnm1 = twn
end subroutine


subroutine boundary_values
!
! Face values of k and omega in the boundary positions.
!
  implicit none
  integer :: ib, i, iface, ijp, ijb
  real(dp) :: un, are

  do ib = 1, numBoundaries
    if ( is_process(ib) ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      tk(ijb) = tk(ijp)
      tw(ijb) = tw(ijp)
      select case ( trim(bctype(ib)) )
        case ( 'wall' )
          tk(ijb) = 0.0_dp
          tw(ijb) = 60.0_dp*dynamic_viscosity( 0.5_dp*(T(ijp)+T(ijb)) ) &
                    /( 0.5_dp*(den(ijp)+den(ijb))*beta1*wallDistance(ijp)**2 )
        case ( 'inlet', 'subsonicInlet' )
          tk(ijb) = k_inf; tw(ijb) = w_inf
        case ( 'farfield' )
          are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
          un = ( u(ijp)*arx(iface) + v(ijp)*ary(iface) + w(ijp)*arz(iface) )/are
          if ( un < 0.0_dp ) then
            tk(ijb) = k_inf; tw(ijb) = w_inf
          endif
      end select
    enddo
  enddo

  ! halo cells
  call exchange_scalar( tk )
  call exchange_scalar( tw )

end subroutine


subroutine boundary_mut
  implicit none
  integer :: ib, i, iface, ijb
  do ib = 1, numBoundaries
    if ( is_process(ib) ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i
      if ( bctype(ib) == 'wall' ) then
        mu_t(ijb) = 0.0_dp
      else
        mu_t(ijb) = mu_t(owner(iface))
      endif
    enddo
  enddo
  call exchange_scalar( mu_t )
end subroutine


subroutine blending_and_rates
!
! F1, F2, and the velocity-gradient invariants from the unlimited gradients of the last residual evaluation.
!
  implicit none
  integer :: inp
  real(dp) :: s2, om2, d, nu, sq, a1_, a2_, cd, arg, sm
  real(dp) :: gu(3), gv(3), gw(3)

  do inp = 1, numCells
    gu = dUdxiv(:,inp); gv = dVdxiv(:,inp); gw = dWdxiv(:,inp)
    s2 = 2.0_dp*( gu(1)**2 + gv(2)**2 + gw(3)**2 ) + (gu(2)+gv(1))**2 + (gu(3)+gw(1))**2 + (gv(3)+gw(2))**2
    om2 = (gu(2)-gv(1))**2 + (gu(3)-gw(1))**2 + (gv(3)-gw(2))**2

    d = wallDistance(inp)
    nu = dynamic_viscosity( T(inp) )/den(inp)
    sq = sqrt( tk(inp) )/( betaStar*tw(inp)*d )
    a2_ = 500.0_dp*nu/( d**2*tw(inp) )
    cd = max( 2.0_dp*den(inp)*sigW2/tw(inp)*dot_product( dKdx(:,inp), dWdx(:,inp) ), 1.0e-10_dp )
    a1_ = 4.0_dp*den(inp)*sigW2*tk(inp)/( cd*d**2 )
    arg = min( max( sq, a2_ ), a1_ )
    F1(inp) = tanh( min(arg,10.0_dp)**4 )
    F2(inp) = tanh( min( max( 2.0_dp*sq, a2_ ), 100.0_dp )**2 )

    if ( turb_production == 'vorticity' ) then
      prodS2(inp) = om2
    else
      prodS2(inp) = s2
    endif
    if ( turb_limiter == 'vorticity' ) then
      sm = sqrt( om2 )
    else
      sm = sqrt( s2 )
    endif
    mutS(inp) = sm
    crossd(inp) = 2.0_dp*(1.0_dp-F1(inp))*den(inp)*sigW2*dot_product( dKdx(:,inp), dWdx(:,inp) )/tw(inp)
  enddo
  call exchange_scalar( F1 )

end subroutine


subroutine update_mut
  implicit none
  integer :: inp
  real(dp) :: mu, mt
  do inp = 1, numCells
    mu = dynamic_viscosity( T(inp) )
    mt = den(inp)*turb_a1*tk(inp)/max( turb_a1*tw(inp), mutS(inp)*F2(inp), 1.0e-30_dp )
    mu_t(inp) = min( mt, 1.0e5_dp*mu )
  enddo
  call boundary_mut
end subroutine


subroutine scalar_gradient(phi, dphi)
  implicit none
  real(dp), intent(in) :: phi(numTotal)
  real(dp), intent(inout) :: dphi(3,numTotal)
  phiw = phi
  call process_face_values( phi, phiw )
  call grad( phiw, dphi, trim(gradient_scheme) )
end subroutine


subroutine turb_stage(istage, alpha, dtau, a0, a1_, a2_, dt)
!
! Stage istage of the pseudo-time step: k, omega and mu_t. Must be called after compute_residual of the same
! stage (primitive fields, velocity gradients, mass fluxes mflux) and uses the pseudo time step dtau of the
! mean flow. a0 = 0: steady.
!
  implicit none
  integer,  intent(in) :: istage
  real(dp), intent(in) :: alpha, dtau(numCells), a0, a1_, a2_, dt

  integer :: inp
  real(dp) :: rn, denom, pt, ph, phys

  call boundary_values

  if ( istage == 1 ) then
    tk0 = tk(1:numCells)
    tw0 = tw(1:numCells)
    call scalar_gradient( tk, dKdx )
    call scalar_gradient( tw, dWdx )
    call blending_and_rates
    call update_mut
    if ( turb_second_order ) call limited_gradients
  endif

  call assemble

  do inp = 1, numCells
    pt = den(inp)*vol(inp)/( alpha*turb_dtau_factor*dtau(inp) )
    phys = 0.0_dp
    if ( a0 /= 0.0_dp ) phys = den(inp)*vol(inp)/dt
    denom = pt + phys*a0 + jw(inp)
    ph = ( pt*tw0(inp) - phys*( a1_*twn(inp) + a2_*twnm1(inp) ) + bw(inp) )/denom
    tw(inp) = max( ph, 1.0e-2_dp*w_inf )
    denom = pt + phys*a0 + jk(inp)
    ph = ( pt*tk0(inp) - phys*( a1_*tkn(inp) + a2_*tknm1(inp) ) + bk(inp) )/denom
    tk(inp) = max( ph, 1.0e-10_dp )
  enddo

  call update_mut

  if ( istage == 4 ) then
    rn = 0.0_dp
    do inp = 1, numCells
      rn = rn + ( (tw(inp)-tw0(inp))/tw0(inp) )**2
    enddo
    turb_residual = sqrt( par_sum(rn)/par_sum(numCells) )
    call boundary_values
  endif

end subroutine


subroutine limited_gradients
  implicit none
  integer :: inp
  dKlim = dKdx; dWlim = dWdx
  call slope_limiter_face_based( tk, dKlim, trim(slope_limiter), ghost_bounds=limiter_ghosts, venkat_K=venkat_K )
  call slope_limiter_face_based( tw, dWlim, trim(slope_limiter), ghost_bounds=limiter_ghosts, venkat_K=venkat_K )
  if ( limiter_pressure_damping .and. reconstruction == 'linear' ) then
    do inp = 1, numCells
      dKlim(:,inp) = pdamp(inp)*dKlim(:,inp)
      dWlim(:,inp) = pdamp(inp)*dWlim(:,inp)
    enddo
  endif
  if ( has_process ) then
    call halo_exchange( fine_halo, dKlim )
    call halo_exchange( fine_halo, dWlim )
  endif
end subroutine


subroutine assemble
!
! b and J of both equations for the current k, omega, mu_t (see the module header).
!
  implicit none
  integer :: inp, ib, i, iface, ijp, ijn, ijb, k
  real(dp) :: are, dn, flx, lam, mu_p, mu_n, mut_p, mut_n, ck, cw, f1f, mf, mtf, bet, alph, nut, prod

  ! Sources: production explicit, destruction linearised (omega: 2 beta rho omega, Newton)
  do inp = 1, numCells
    prod = min( mu_t(inp)*prodS2(inp), 10.0_dp*betaStar*den(inp)*tk(inp)*tw(inp) )
    bk(inp) = prod*vol(inp)
    jk(inp) = betaStar*den(inp)*tw(inp)*vol(inp)

    alph = F1(inp)*alpha1 + (1.0_dp-F1(inp))*alpha2
    bet  = F1(inp)*beta1  + (1.0_dp-F1(inp))*beta2
    nut = max( mu_t(inp)/den(inp), 1.0e-30_dp )
    prod = alph*den(inp)*min( prodS2(inp), 10.0_dp*betaStar*tk(inp)*tw(inp)/nut )
    bw(inp) = ( prod + max(crossd(inp),0.0_dp) + bet*den(inp)*tw(inp)**2 )*vol(inp)
    jw(inp) = ( 2.0_dp*bet*den(inp)*tw(inp) + max(-crossd(inp),0.0_dp)/tw(inp) )*vol(inp)
  enddo

  ! Inner faces: upwind convection (inflow part only) and diffusion
  do iface = 1, numInnerFaces
    ijp = owner(iface); ijn = neighbour(iface)
    lam = facint(iface)
    mu_p = dynamic_viscosity(T(ijp)); mu_n = dynamic_viscosity(T(ijn))
    mf = (1.0_dp-lam)*mu_p + lam*mu_n
    mut_p = mu_t(ijp); mut_n = mu_t(ijn)
    mtf = (1.0_dp-lam)*mut_p + lam*mut_n
    f1f = (1.0_dp-lam)*F1(ijp) + lam*F1(ijn)
    ck = ( mf + ( f1f*sigK1 + (1.0_dp-f1f)*sigK2 )*mtf )*Df(iface)
    cw = ( mf + ( f1f*sigW1 + (1.0_dp-f1f)*sigW2 )*mtf )*Df(iface)
    flx = mflux(iface)

    bk(ijp) = bk(ijp) + ( ck + max(-flx,0.0_dp) )*tk(ijn)
    jk(ijp) = jk(ijp) + ( ck + max(-flx,0.0_dp) )
    bw(ijp) = bw(ijp) + ( cw + max(-flx,0.0_dp) )*tw(ijn)
    jw(ijp) = jw(ijp) + ( cw + max(-flx,0.0_dp) )

    bk(ijn) = bk(ijn) + ( ck + max(flx,0.0_dp) )*tk(ijp)
    jk(ijn) = jk(ijn) + ( ck + max(flx,0.0_dp) )
    bw(ijn) = bw(ijn) + ( cw + max(flx,0.0_dp) )*tw(ijp)
    jw(ijn) = jw(ijn) + ( cw + max(flx,0.0_dp) )

    if ( turb_second_order ) then
      ! face value = upwind cell + limited increment; both cells see -F_out (phi_f - phi_P)
      if ( flx >= 0.0_dp ) then
        call high_order( iface, ijp, ijp, ijn, flx )
      else
        call high_order( iface, ijn, ijp, ijn, flx )
      endif
    endif
  enddo

  ! Process faces: inner faces with the halo cell as neighbour, only the own cell is updated
  do ib = 1, numBoundaries
    if ( .not. is_process(ib) ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      k = ijb - numCells
      lam = fpro(k)
      mu_p = dynamic_viscosity(T(ijp)); mu_n = dynamic_viscosity(T(ijb))
      mf = (1.0_dp-lam)*mu_p + lam*mu_n
      mtf = (1.0_dp-lam)*mu_t(ijp) + lam*mu_t(ijb)
      f1f = (1.0_dp-lam)*F1(ijp) + lam*F1(ijb)
      ck = ( mf + ( f1f*sigK1 + (1.0_dp-f1f)*sigK2 )*mtf )*dfpro(k)
      cw = ( mf + ( f1f*sigW1 + (1.0_dp-f1f)*sigW2 )*mtf )*dfpro(k)
      flx = mflux(iface)

      bk(ijp) = bk(ijp) + ( ck + max(-flx,0.0_dp) )*tk(ijb)
      jk(ijp) = jk(ijp) + ( ck + max(-flx,0.0_dp) )
      bw(ijp) = bw(ijp) + ( cw + max(-flx,0.0_dp) )*tw(ijb)
      jw(ijp) = jw(ijp) + ( cw + max(-flx,0.0_dp) )

      if ( turb_second_order ) call high_order_process( iface, k, ijp, ijb, flx )
    enddo
  enddo

  ! Boundary faces with a prescribed face value (wall diffusion, inflow)
  do ib = 1, numBoundaries
    if ( bctype(ib) == 'empty' .or. bctype(ib) == 'symmetry' .or. is_process(ib) ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      flx = mflux(iface)
      if ( bctype(ib) == 'wall' ) then
        are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
        dn = abs( (xf(iface)-xc(ijp))*arx(iface) + (yf(iface)-yc(ijp))*ary(iface) &
                + (zf(iface)-zc(ijp))*arz(iface) )/are
        ck = dynamic_viscosity( 0.5_dp*(T(ijp)+T(ijb)) )*are/dn + max(-flx,0.0_dp)
      else
        ck = max( -flx, 0.0_dp )
        if ( ck == 0.0_dp ) cycle
      endif
      bk(ijp) = bk(ijp) + ck*tk(ijb); jk(ijp) = jk(ijp) + ck
      bw(ijp) = bw(ijp) + ck*tw(ijb); jw(ijp) = jw(ijp) + ck
    enddo
  enddo

end subroutine


subroutine high_order(iface, iu, ijp, ijn, flx)
!
! Second-order part of the convective flux through inner face iface with upwind cell iu; flx = F out of ijp.
!
  implicit none
  integer,  intent(in) :: iface, iu, ijp, ijn
  real(dp), intent(in) :: flx

  real(dp) :: r(3), dk, dw

  r = [ xf(iface)-xc(iu), yf(iface)-yc(iu), zf(iface)-zc(iu) ]
  dk = dot_product( dKlim(:,iu), r )
  dw = dot_product( dWlim(:,iu), r )

  call add( bk(ijp), jk(ijp), -flx*dk, tk(ijp) )
  call add( bk(ijn), jk(ijn),  flx*dk, tk(ijn) )
  call add( bw(ijp), jw(ijp), -flx*dw, tw(ijp) )
  call add( bw(ijn), jw(ijn),  flx*dw, tw(ijn) )

contains

  subroutine add( b, d, s, phi )
    real(dp), intent(inout) :: b, d
    real(dp), intent(in) :: s, phi
    if ( s >= 0.0_dp ) then
      b = b + s
    else
      d = d - s/phi
    endif
  end subroutine

end subroutine


subroutine high_order_process(iface, k, ijp, ijb, flx)
!
! Second-order part of the convective flux through process face iface (boundary face k, halo slot ijb) for the
! own cell ijp; flx = F out of ijp. Upwind cell: ijp, or the halo cell (centre xcb) with its limited gradients.
!
  implicit none
  integer,  intent(in) :: iface, k, ijp, ijb
  real(dp), intent(in) :: flx

  real(dp) :: r(3), dk, dw

  if ( flx >= 0.0_dp ) then
    r = [ xf(iface)-xc(ijp), yf(iface)-yc(ijp), zf(iface)-zc(ijp) ]
    dk = dot_product( dKlim(:,ijp), r )
    dw = dot_product( dWlim(:,ijp), r )
  else
    r = [ xf(iface)-xcb(k), yf(iface)-ycb(k), zf(iface)-zcb(k) ]
    dk = dot_product( dKlim(:,ijb), r )
    dw = dot_product( dWlim(:,ijb), r )
  endif

  if ( -flx*dk >= 0.0_dp ) then
    bk(ijp) = bk(ijp) - flx*dk
  else
    jk(ijp) = jk(ijp) + flx*dk/tk(ijp)
  endif
  if ( -flx*dw >= 0.0_dp ) then
    bw(ijp) = bw(ijp) - flx*dw
  else
    jw(ijp) = jw(ijp) + flx*dw/tw(ijp)
  endif

end subroutine


subroutine turb_write_restart(runit)
  implicit none
  integer, intent(in) :: runit
  write( runit ) 'SST1'
  write( runit ) tk(1:numCells), tw(1:numCells), tknm1, twnm1, mu_t(1:numCells)
end subroutine


subroutine turb_read_restart(runit)
! A restart file without turbulence data (laminar run) keeps the free-stream initial field.
  implicit none
  integer, intent(in) :: runit
  character(len=4) :: tag
  integer :: ios
  read( runit, iostat=ios ) tag
  if ( ios /= 0 .or. tag /= 'SST1' ) then
    write(*,'(a)') '  dbns: no turbulence data in the restart file, starting from the free-stream values'
    return
  endif
  read( runit ) tk(1:numCells), tw(1:numCells), tknm1, twnm1, mu_t(1:numCells)
  call boundary_values
  call boundary_mut
end subroutine

end module dbns_turbulence
