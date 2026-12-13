module dbns_residual
!
! Purpose:
!   Spatial operator of the density-based solver: the reconstruction - fluxes - residual cycle.
!
! Description:
!   For the current conservative state con(:,1:numCells) the routine 'compute_residual'
!     1. recovers the primitive fields den,u,v,w,p,T in the cells,
!     2. fills the ghost states in the boundary positions of the field arrays (dbns_boundary),
!     3. computes limited gradients of den,u,v,w,p with the freeCappuccino 'gradients' module
!        (Gauss or least squares + face-based Barth-Jespersen/Venkatakrishnan/Michalak limiter,
!        bounds include the ghost cells),
!        and, for Navier-Stokes, unlimited gradients of u,v,w,T,
!     4. loops over inner faces (owner ijp / neighbour ijn) and boundary faces (owner ijp / ghost ijb):
!          - linear (MUSCL) reconstruction of the primitive states to the face centre,
!          - approximate Riemann solver (dbns_fluxes),
!          - viscous flux (central, with the usual non-orthogonal correction of the face gradient),
!          - accumulation  res(:,ijp) -= F,  res(:,ijn) += F,
!     5. accumulates the face spectral radii (|u_n|+c+2 nu_eff/d)*|S| for the explicit time step.
!   The result is the semi-discrete residual R(con), d(con)/dt = R/vol.
!
!   Parallel run (domain decomposition, module dbns_parallel): faces on 'process' boundaries are inner faces whose
!   neighbour is the halo cell in the boundary slot; the halo primitives are exchanged in update_primitive_fields,
!   the halo gradients (and the SGS eddy viscosity) during the inner-face loop (non-blocking exchange).
!
use types
use geometry
use gradients, only: grad, slope_limiter_face_based
use dbns_sgs, only: compute_sgs_viscosity
use dbns_parameters
use dbns_physics
use dbns_fluxes, only: inviscid_flux
use dbns_boundary, only: boundary_state
use dbns_fields
use dbns_parallel

implicit none

private

public :: compute_residual, update_primitive_fields

contains


subroutine update_primitive_fields
!
! Primitive variables in the cells from the conservative ones, then ghost states.
!
  implicit none

  integer :: inp, ib, i, iface, ijp, ijb
  real(dp) :: q(nvar), qg(nvar)

  do inp = 1, numCells
    q = prim_from_con( con(:,inp) )
    call prim_to_fields( inp, q )
    T(inp) = temperature( q(1), q(5) )
  enddo

  do ib = 1, numBoundaries
    if ( is_process(ib) ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      q = fields_to_prim(ijp)
      call boundary_state( ib, iface, ijb-numCells, q, qg )
      call prim_to_fields( ijb, qg )
      T(ijb) = temperature( qg(1), qg(5) )
    enddo
  enddo

  ! Halo cells of the process boundaries
  call exchange_primitives

end subroutine


subroutine field_gradient(phi, dPhidxi, limiter)
!
! Gradient of a cell + ghost field with the fC gradients module. The fC routines expect face values in the
! boundary positions, so the ghost values are replaced by the face averages 0.5*(phi_P + phi_ghost): Gauss uses
! them as face values, (W)LSQ as the value at the face centroid, which for a linear field is the same as using the
! ghost value at the point-reflected centre 2 r_f - r_P. The limiter is the face-based one (no CSR pattern):
! bounds over face neighbours and ghost cells, limiting at the face centroids of inner and boundary faces.
!
  implicit none
  real(dp), dimension(numTotal), intent(in) :: phi
  real(dp), dimension(3,numTotal), intent(inout) :: dPhidxi
  character(len=*), intent(in) :: limiter

  integer :: i, iface, ijb

  phiw(1:numCells) = phi(1:numCells)
  do i = 1, numBoundaryFaces
    iface = numInnerFaces + i
    ijb = numCells + i
    phiw(ijb) = 0.5_dp*( phi(owner(iface)) + phi(ijb) )
  enddo
  ! process faces: interpolated face value (Gauss) or halo value (LSQ), as for an inner face
  call process_face_values( phi, phiw )

  call grad( phiw, dPhidxi, trim(gradient_scheme) )

  call slope_limiter_face_based( phi, dPhidxi, limiter, ghost_bounds=limiter_ghosts, venkat_K=venkat_K )

end subroutine


subroutine pressure_damping
!
! Pressure-based damping of the limited reconstruction near strong shocks (used with 'Barth-Jespersen', valid
! with any limiter). Sensor of the shock-stable RoeM scheme (S.-S. Kim, C. Kim, O.-H. Rho & S.K. Hong,
! J. Comput. Phys. 185 (2003) 342): P_f = min(p_P/p_N, p_N/p_P) on a face, taken here as the minimum over all
! faces of the cell (ghost cells included with limiter_ghosts):
!
!   sigma_P = min_f P_f,      grad q_P <- sigma_P^power  psi_limiter  grad q_P,   q = den, u, v, w, p.
!
! sigma = 1 - O(h) in smooth flow (second order retained), sigma << 1 across a captured strong shock
! (reconstruction close to first order).
!
  implicit none
  integer :: iface, i, ijp, ijn, ijb, inp, ib
  real(dp) :: r

  pdamp = 1.0_dp
  do iface = 1, numInnerFaces
    ijp = owner(iface)
    ijn = neighbour(iface)
    r = min( p(ijp), p(ijn) )/max( p(ijp), p(ijn) )
    pdamp(ijp) = min( pdamp(ijp), r )
    pdamp(ijn) = min( pdamp(ijn), r )
  enddo
  do ib = 1, numBoundaries
    ! process faces (halo cells) always, as inner faces
    if ( .not. limiter_ghosts .and. .not. is_process(ib) ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      r = min( p(ijp), p(ijb) )/max( p(ijp), p(ijb), 1.0e-30_dp )
      pdamp(ijp) = min( pdamp(ijp), max( r, 0.0_dp ) )
    enddo
  enddo

  do inp = 1, numCells
    pdamp(inp) = pdamp(inp)**pressure_damping_power
    dDendxi(:,inp) = pdamp(inp)*dDendxi(:,inp)
    dUdxi(:,inp)   = pdamp(inp)*dUdxi(:,inp)
    dVdxi(:,inp)   = pdamp(inp)*dVdxi(:,inp)
    dWdxi(:,inp)   = pdamp(inp)*dWdxi(:,inp)
    dPdxi(:,inp)   = pdamp(inp)*dPdxi(:,inp)
  enddo

end subroutine


subroutine compute_residual
!
! res(:,1:numCells) = - sum over faces of (inviscid - viscous) numerical fluxes for the state in con.
!
  implicit none

  integer :: iface, ijp, ijn, ijb, ib, i, k
  logical :: linear, xsgs
  real(dp) :: qP(nvar), qN(nvar), qL(nvar), qR(nvar), flux(nvar), fvis(nvar)
  real(dp) :: smax, smax_pc, are, nu_eff, dist

  linear = ( reconstruction == 'linear' )

  !
  ! > Primitive variables and ghost states
  !
  call update_primitive_fields

  !
  ! > Gradients
  !
  if ( linear ) then
    call field_gradient( den, dDendxi, slope_limiter )
    call field_gradient( u,   dUdxi,   slope_limiter )
    call field_gradient( v,   dVdxi,   slope_limiter )
    call field_gradient( w,   dWdxi,   slope_limiter )
    call field_gradient( p,   dPdxi,   slope_limiter )
    if ( limiter_pressure_damping ) call pressure_damping
  endif

  if ( viscous ) then
    call field_gradient( u, dUdxiv, 'none' )
    call field_gradient( v, dVdxiv, 'none' )
    call field_gradient( w, dWdxiv, 'none' )
    call field_gradient( T, dTdxi,  'none' )
    if ( sgs_model /= 'none' ) call compute_sgs_viscosity
  endif

  ! Halo gradients (and SGS eddy viscosity): non-blocking exchange, completed after the inner faces
  xsgs = ( viscous .and. sgs_model /= 'none' )
  call exchange_gradients_start( linear, viscous, xsgs )

  res = 0.0_dp
  specrad = 0.0_dp
  specrad_pc = 0.0_dp

  !
  ! > Inner faces
  !
  do iface = 1, numInnerFaces

    ijp = owner(iface)
    ijn = neighbour(iface)

    qP = fields_to_prim(ijp)
    qN = fields_to_prim(ijn)

    if ( linear ) then
      call reconstruct( ijp, qP, xf(iface), yf(iface), zf(iface), qL )
      call reconstruct( ijn, qN, xf(iface), yf(iface), zf(iface), qR )
    else
      qL = qP
      qR = qN
    endif

    call inviscid_flux( qL, qR, arx(iface), ary(iface), arz(iface), flux, smax, smax_pc )
    mflux(iface) = flux(1)

    are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )

    if ( viscous ) then
      dist = sqrt( (xc(ijn)-xc(ijp))**2 + (yc(ijn)-yc(ijp))**2 + (zc(ijn)-zc(ijp))**2 )
      call viscous_flux_inner( iface, ijp, ijn, facint(iface), xc(ijn), yc(ijn), zc(ijn), fvis, nu_eff )
      flux = flux - fvis
      smax = smax + 2.0_dp*nu_eff/dist
      smax_pc = smax_pc + 2.0_dp*nu_eff/dist
    endif

    res(:,ijp) = res(:,ijp) - flux
    res(:,ijn) = res(:,ijn) + flux

    specrad(ijp) = specrad(ijp) + smax*are
    specrad(ijn) = specrad(ijn) + smax*are
    specrad_pc(ijp) = specrad_pc(ijp) + smax_pc*are
    specrad_pc(ijn) = specrad_pc(ijn) + smax_pc*are

  enddo

  call exchange_gradients_finish( linear, viscous, xsgs )

  !
  ! > Boundary faces: the ghost state plays the role of the neighbour
  !
  do ib = 1, numBoundaries

    if ( is_process(ib) ) then
      !
      ! > Process boundary: inner face with the halo cell ijb (centre xcb) as neighbour; only the own cell is updated
      !
      do i = 1, nfaces(ib)
        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i
        k = ijb - numCells

        qP = fields_to_prim(ijp)
        qN = fields_to_prim(ijb)
        if ( linear ) then
          call reconstruct( ijp, qP, xf(iface), yf(iface), zf(iface), qL )
          call reconstruct_from( ijb, xcb(k), ycb(k), zcb(k), qN, xf(iface), yf(iface), zf(iface), qR )
        else
          qL = qP
          qR = qN
        endif

        call inviscid_flux( qL, qR, arx(iface), ary(iface), arz(iface), flux, smax, smax_pc )
        mflux(iface) = flux(1)

        are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )

        if ( viscous ) then
          dist = sqrt( (xcb(k)-xc(ijp))**2 + (ycb(k)-yc(ijp))**2 + (zcb(k)-zc(ijp))**2 )
          call viscous_flux_inner( iface, ijp, ijb, fpro(k), xcb(k), ycb(k), zcb(k), fvis, nu_eff )
          flux = flux - fvis
          smax = smax + 2.0_dp*nu_eff/dist
          smax_pc = smax_pc + 2.0_dp*nu_eff/dist
        endif

        res(:,ijp) = res(:,ijp) - flux
        specrad(ijp) = specrad(ijp) + smax*are
        specrad_pc(ijp) = specrad_pc(ijp) + smax_pc*are
      enddo
      cycle
    endif

    do i = 1, nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i

      qP = fields_to_prim(ijp)

      if ( linear ) then
        call reconstruct( ijp, qP, xf(iface), yf(iface), zf(iface), qL )
      else
        qL = qP
      endif

      if ( bctype(ib) == 'empty' ) then
        ! 2D front/back plane: exact flux of a zero-normal-velocity face, no contribution to the time step.
        flux = [ 0.0_dp, qL(5)*arx(iface), qL(5)*ary(iface), qL(5)*arz(iface), 0.0_dp ]
        res(:,ijp) = res(:,ijp) - flux
        cycle
      endif

      ! Riemann problem between the reconstructed face state and its boundary image
      call boundary_state( ib, iface, ijb-numCells, qL, qR )

      call inviscid_flux( qL, qR, arx(iface), ary(iface), arz(iface), flux, smax, smax_pc )
      mflux(iface) = flux(1)

      are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )

      if ( viscous ) then
        call viscous_flux_boundary( ib, iface, ijp, ijb, fvis, nu_eff, dist )
        flux = flux - fvis
        smax = smax + 2.0_dp*nu_eff/dist
        smax_pc = smax_pc + 2.0_dp*nu_eff/dist
      endif

      res(:,ijp) = res(:,ijp) - flux
      specrad(ijp) = specrad(ijp) + smax*are
      specrad_pc(ijp) = specrad_pc(ijp) + smax_pc*are

    enddo

  enddo

end subroutine


subroutine reconstruct(inp, q, xface, yface, zface, qf)
!
! Linear reconstruction of the primitive state of cell inp to the point (xface,yface,zface) with the
! limited gradients. If the reconstructed density or pressure is not positive, the first-order value is used.
!
  implicit none
  integer, intent(in) :: inp
  real(dp), intent(in) :: q(nvar), xface, yface, zface
  real(dp), intent(out) :: qf(nvar)

  call reconstruct_from( inp, xc(inp), yc(inp), zc(inp), q, xface, yface, zface, qf )

end subroutine


subroutine reconstruct_from(inp, xcen, ycen, zcen, q, xface, yface, zface, qf)
!
! Linear reconstruction with the limited gradients of position inp (a cell, or a halo cell in a boundary slot)
! from the centre (xcen,ycen,zcen) to the point (xface,yface,zface).
!
  implicit none
  integer, intent(in) :: inp
  real(dp), intent(in) :: xcen, ycen, zcen, q(nvar), xface, yface, zface
  real(dp), intent(out) :: qf(nvar)

  real(dp) :: dx, dy, dz

  dx = xface - xcen
  dy = yface - ycen
  dz = zface - zcen

  qf(1) = q(1) + dDendxi(1,inp)*dx + dDendxi(2,inp)*dy + dDendxi(3,inp)*dz
  qf(2) = q(2) + dUdxi(1,inp)*dx   + dUdxi(2,inp)*dy   + dUdxi(3,inp)*dz
  qf(3) = q(3) + dVdxi(1,inp)*dx   + dVdxi(2,inp)*dy   + dVdxi(3,inp)*dz
  qf(4) = q(4) + dWdxi(1,inp)*dx   + dWdxi(2,inp)*dy   + dWdxi(3,inp)*dz
  qf(5) = q(5) + dPdxi(1,inp)*dx   + dPdxi(2,inp)*dy   + dPdxi(3,inp)*dz

  if ( qf(1) <= 0.0_dp .or. qf(5) <= 0.0_dp ) qf = q

end subroutine


subroutine stress_flux(mu, kc, gu, gv, gw, gT, uf, vf, wf, sx, sy, sz, fvis)
!
! Viscous flux through face area vector S: [0, tau.S, (tau.U).S + k gradT.S], Stokes hypothesis.
!
  implicit none
  real(dp), intent(in) :: mu, kc, gu(3), gv(3), gw(3), gT(3), uf, vf, wf, sx, sy, sz
  real(dp), intent(out) :: fvis(nvar)
  real(dp) :: divu, txx, tyy, tzz, txy, txz, tyz, fx, fy, fz

  divu = gu(1) + gv(2) + gw(3)
  txx = mu*( 2.0_dp*gu(1) - 2.0_dp/3.0_dp*divu )
  tyy = mu*( 2.0_dp*gv(2) - 2.0_dp/3.0_dp*divu )
  tzz = mu*( 2.0_dp*gw(3) - 2.0_dp/3.0_dp*divu )
  txy = mu*( gu(2) + gv(1) )
  txz = mu*( gu(3) + gw(1) )
  tyz = mu*( gv(3) + gw(2) )

  fx = txx*sx + txy*sy + txz*sz
  fy = txy*sx + tyy*sy + tyz*sz
  fz = txz*sx + tyz*sy + tzz*sz

  fvis(1) = 0.0_dp
  fvis(2) = fx
  fvis(3) = fy
  fvis(4) = fz
  fvis(5) = uf*fx + vf*fy + wf*fz + kc*( gT(1)*sx + gT(2)*sy + gT(3)*sz )

end subroutine


subroutine viscous_flux_inner(iface, ijp, ijn, lam, xn, yn, zn, fvis, nu_eff)
!
! Face gradient = interpolated cell gradients + correction along the line P-N:
!   grad_f = grad_avg + [ (phi_N-phi_P)/|d| - grad_avg.e ] e,   e = d/|d|.
! lam - interpolation factor of the face, (xn,yn,zn) - centre of N (ijn: a cell, or a halo cell slot).
!
  implicit none
  integer, intent(in) :: iface, ijp, ijn
  real(dp), intent(in) :: lam, xn, yn, zn
  real(dp), intent(out) :: fvis(nvar), nu_eff

  real(dp) :: e(3), dpn, gu(3), gv(3), gw(3), gT(3), uf, vf, wf, Tf, denf, mu, kc, mut

  e = [ xn-xc(ijp), yn-yc(ijp), zn-zc(ijp) ]
  dpn = sqrt( sum(e**2) )
  e = e/dpn

  gu = (1.0_dp-lam)*dUdxiv(:,ijp) + lam*dUdxiv(:,ijn)
  gv = (1.0_dp-lam)*dVdxiv(:,ijp) + lam*dVdxiv(:,ijn)
  gw = (1.0_dp-lam)*dWdxiv(:,ijp) + lam*dWdxiv(:,ijn)
  gT = (1.0_dp-lam)*dTdxi(:,ijp)  + lam*dTdxi(:,ijn)

  gu = gu + ( (u(ijn)-u(ijp))/dpn - dot_product(gu,e) )*e
  gv = gv + ( (v(ijn)-v(ijp))/dpn - dot_product(gv,e) )*e
  gw = gw + ( (w(ijn)-w(ijp))/dpn - dot_product(gw,e) )*e
  gT = gT + ( (T(ijn)-T(ijp))/dpn - dot_product(gT,e) )*e

  uf   = (1.0_dp-lam)*u(ijp)   + lam*u(ijn)
  vf   = (1.0_dp-lam)*v(ijp)   + lam*v(ijn)
  wf   = (1.0_dp-lam)*w(ijp)   + lam*w(ijn)
  Tf   = (1.0_dp-lam)*T(ijp)   + lam*T(ijn)
  denf = (1.0_dp-lam)*den(ijp) + lam*den(ijn)

  mu = dynamic_viscosity(Tf)
  kc = thermal_conductivity(mu)
  if ( has_mut ) then
    mut = (1.0_dp-lam)*mu_t(ijp) + lam*mu_t(ijn)
    mu = mu + mut
    kc = kc + mut*cp_gas/Pr_t
  endif

  call stress_flux( mu, kc, gu, gv, gw, gT, uf, vf, wf, arx(iface), ary(iface), arz(iface), fvis )

  nu_eff = max( 4.0_dp/3.0_dp, gamma*kc/(mu*cp_gas) )*mu/denf

end subroutine


subroutine viscous_flux_boundary(ibz, iface, ijp, ijb, fvis, nu_eff, dn)
!
! Boundary face: face value = 0.5*(owner + ghost); the normal derivative is (phi_f - phi_P)/dn,
! dn = normal distance of the owner centre to the face, the tangential part comes from the owner gradient.
!
  implicit none
  integer, intent(in) :: ibz, iface, ijp, ijb
  real(dp), intent(out) :: fvis(nvar), nu_eff, dn

  real(dp) :: are, n(3), gu(3), gv(3), gw(3), gT(3), uf, vf, wf, Tf, denf, mu, kc

  are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
  n = [ arx(iface), ary(iface), arz(iface) ]/are
  dn = (xf(iface)-xc(ijp))*n(1) + (yf(iface)-yc(ijp))*n(2) + (zf(iface)-zc(ijp))*n(3)

  uf   = 0.5_dp*( u(ijp)   + u(ijb) )
  vf   = 0.5_dp*( v(ijp)   + v(ijb) )
  wf   = 0.5_dp*( w(ijp)   + w(ijb) )
  Tf   = 0.5_dp*( T(ijp)   + T(ijb) )
  ! Isothermal wall: the face temperature is the wall temperature, also where the ghost value is limited
  if ( isothermal(ibz) ) Tf = Tbnd(iface-numInnerFaces)
  denf = 0.5_dp*( den(ijp) + den(ijb) )

  gu = dUdxiv(:,ijp) + ( (uf-u(ijp))/dn - dot_product(dUdxiv(:,ijp),n) )*n
  gv = dVdxiv(:,ijp) + ( (vf-v(ijp))/dn - dot_product(dVdxiv(:,ijp),n) )*n
  gw = dWdxiv(:,ijp) + ( (wf-w(ijp))/dn - dot_product(dWdxiv(:,ijp),n) )*n
  gT = dTdxi(:,ijp)  + ( (Tf-T(ijp))/dn - dot_product(dTdxi(:,ijp),n)  )*n

  mu = dynamic_viscosity(Tf)
  kc = thermal_conductivity(mu)
  if ( has_mut ) then
    ! mu_t(ijb) is the face value of the eddy viscosity (0 at walls), see dbns_sgs
    mu = mu + mu_t(ijb)
    kc = kc + mu_t(ijb)*cp_gas/Pr_t
  endif

  call stress_flux( mu, kc, gu, gv, gw, gT, uf, vf, wf, arx(iface), ary(iface), arz(iface), fvis )

  nu_eff = max( 4.0_dp/3.0_dp, gamma*kc/(mu*cp_gas) )*mu/denf
  dn = 2.0_dp*dn   ! distance owner centre - ghost centre, used in the viscous time-step limit

end subroutine

end module dbns_residual
