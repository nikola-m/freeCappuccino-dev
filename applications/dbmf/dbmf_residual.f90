module dbmf_residual
!
! Purpose:
!   Spatial operator of the density-based multifluid solver: the reconstruction - fluxes - residual cycle.
!
! Description:
!   For the current conservative state con(:,1:numCells) the routine 'compute_residual'
!     1. recovers the primitive fields den,u,v,w,p,Y,alpha,T in the cells,
!     2. fills the ghost states in the boundary positions of the field arrays (dbmf_boundary),
!     3. computes limited gradients of den,u,v,w,p,Y,alpha with the freeCappuccino 'gradients' module
!        (Gauss or least squares + face-based Barth-Jespersen/Venkatakrishnan/Michalak limiter,
!        bounds include the ghost cells), and, for Navier-Stokes, unlimited gradients of u,v,w,T,
!     4. loops over inner faces (owner ijp / neighbour ijn) and boundary faces (owner ijp / ghost ijb):
!          - linear (MUSCL) reconstruction of the PRIMITIVE states to the face centre (this, together with the
!            consistent flux of alpha and energy, is what keeps pressure equilibrium at material interfaces),
!          - optional THINC sharpening of alpha at the face (interface_sharpening = 'thinc'),
!          - HLLC / Rusanov flux (dbmf_fluxes), including the face velocity of the term alpha div(U),
!          - viscous flux (central, with the usual non-orthogonal correction of the face gradient),
!          - accumulation  res(:,ijp) -= F,  res(:,ijn) += F, and the quasi-conservative term of the alpha equation
!            res(ieq_al,ijp) += alpha_P*divu,  res(ieq_al,ijn) -= alpha_N*divu,
!     5. accumulates the face spectral radii (|u_n|+c+2 nu_eff/d)*|S| for the explicit time step.
!   The result is the semi-discrete residual R(con), d(con)/dt = R/vol.
!
use types
use geometry
use gradients, only: grad, slope_limiter_face_based
use dbmf_parameters
use dbmf_physics
use dbmf_transport, only: mixture_viscosity, mixture_conductivity
use dbmf_fluxes, only: inviscid_flux
use dbmf_boundary, only: boundary_state
use dbmf_fields

implicit none

private

public :: compute_residual, update_primitive_fields, compute_diagnostics

contains


subroutine update_primitive_fields
!
! Primitive variables in the cells from the conservative ones, then ghost states.
!
  implicit none

  integer :: inp, ib, i, iface, ijp, ijb
  real(dp) :: q(nvar), qg(nvar)

  !--------------------------------------------------------------------------
  ! Convert conservative states to primitive states.
  !--------------------------------------------------------------------------
  do inp = 1, numCells
    q = prim_from_con( con(:,inp) )
    call prim_to_fields( inp, q )
    T(inp) = temperature( q(ieq_den), q(ieq_en), q(ieq_al) )
  enddo

  !--------------------------------------------------------------------------
  ! Boundary ghost states.
  !--------------------------------------------------------------------------
  do ib = 1, numBoundaries
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      q = fields_to_prim(ijp)
      call boundary_state( ib, iface, ijb-numCells, q, qg )
      call prim_to_fields( ijb, qg )
      T(ijb) = temperature( qg(ieq_den), qg(ieq_en), qg(ieq_al) )
    enddo
  enddo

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

  call grad( phiw, dPhidxi, trim(gradient_scheme) )

  call slope_limiter_face_based( phi, dPhidxi, limiter, ghost_bounds=limiter_ghosts, venkat_K=venkat_K )

end subroutine


subroutine compute_residual
!
! res(:,1:numCells) = - sum over faces of (inviscid - viscous) numerical fluxes for the state in con,
! plus the non-conservative term of the alpha equation.
!
  implicit none

  integer :: iface, ijp, ijn, ijb, ib, i
  logical :: linear, sharpen
  real(dp) :: qP(nvar), qN(nvar), qL(nvar), qR(nvar), flux(nvar), fvis(nvar)
  real(dp) :: smax, are, nu_eff, dist, divu

  linear  = ( reconstruction == 'linear' )
  sharpen = ( interface_sharpening == 'thinc' )

  !
  ! > Primitive variables and ghost states
  !
  call update_primitive_fields

  !
  ! > Gradients: needed for second-order convection and for viscous fluxes.
  !
  if ( linear ) then
    call field_gradient( den, dDendxi, slope_limiter )
    call field_gradient( u,   dUdxi,   slope_limiter )
    call field_gradient( v,   dVdxi,   slope_limiter )
    call field_gradient( w,   dWdxi,   slope_limiter )
    call field_gradient( p,   dPdxi,   slope_limiter )
    call field_gradient( Ym,  dYdxi,   slope_limiter )
    call field_gradient( alf, dAdxi,   slope_limiter )
  endif

  if ( viscous ) then
    call field_gradient( u, dUdxiv, 'none' )
    call field_gradient( v, dVdxiv, 'none' )
    call field_gradient( w, dWdxiv, 'none' )
    call field_gradient( T, dTdxi,  'none' )
  endif

  res = 0.0_dp
  specrad = 0.0_dp

  !
  ! > Face flux loop: Inner faces
  !
  do iface = 1, numInnerFaces

    ijp = owner(iface)
    ijn = neighbour(iface)

    qP = fields_to_prim(ijp)
    qN = fields_to_prim(ijn)

    ! > Reconstruction. Left state from owner cell, right state from neighbour cell.
    if ( linear ) then
      call reconstruct( ijp, qP, xf(iface), yf(iface), zf(iface), qL )
      call reconstruct( ijn, qN, xf(iface), yf(iface), zf(iface), qR )
      if ( sharpen ) call thinc_face( ijp, ijn, arx(iface), ary(iface), arz(iface), qL, qR )
    else
      qL = qP
      qR = qN
    endif

    ! > Inviscid convective flux.
    call inviscid_flux( qL, qR, arx(iface), ary(iface), arz(iface), flux, divu, smax )

    are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )

    ! > Viscous flux.
    if ( viscous ) then
      dist = sqrt( (xc(ijn)-xc(ijp))**2 + (yc(ijn)-yc(ijp))**2 + (zc(ijn)-zc(ijp))**2 )
      call viscous_flux_inner( iface, ijp, ijn, fvis, nu_eff )
      flux = flux - fvis
      smax = smax + 2.0_dp*nu_eff/dist
    endif

    ! > Accumulate finite-volume residual.
    ! Face area vector points from owner to neighbour: the owner sees the outward flux +F, the neighbour -F.
    res(:,ijp) = res(:,ijp) - flux
    res(:,ijn) = res(:,ijn) + flux
    ! Non-conservative term alpha*div(U) of the quasi-conservative alpha equation
    res(ieq_al,ijp) = res(ieq_al,ijp) + alf(ijp)*divu
    res(ieq_al,ijn) = res(ieq_al,ijn) - alf(ijn)*divu

    specrad(ijp) = specrad(ijp) + smax*are
    specrad(ijn) = specrad(ijn) + smax*are

  enddo

  !
  ! > Boundary faces: the ghost state plays the role of the neighbour
  !
  do ib = 1, numBoundaries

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
        flux = 0.0_dp
        flux(2:4) = qL(5)*[ arx(iface), ary(iface), arz(iface) ]
        res(:,ijp) = res(:,ijp) - flux
        cycle
      endif

      ! Riemann problem between the reconstructed face state and its boundary image
      call boundary_state( ib, iface, ijb-numCells, qL, qR )

      call inviscid_flux( qL, qR, arx(iface), ary(iface), arz(iface), flux, divu, smax )

      are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )

      if ( viscous ) then
        call viscous_flux_boundary( iface, ijp, ijb, fvis, nu_eff, dist )
        flux = flux - fvis
        smax = smax + 2.0_dp*nu_eff/dist
      endif

      res(:,ijp) = res(:,ijp) - flux
      res(ieq_al,ijp) = res(ieq_al,ijp) + alf(ijp)*divu

      specrad(ijp) = specrad(ijp) + smax*are

    enddo

  enddo

end subroutine


subroutine reconstruct(inp, q, xface, yface, zface, qf)
!
! Linear reconstruction of the primitive state of cell inp to the point (xface,yface,zface) with the
! limited gradients. If the reconstructed density or pressure is not admissible, the first-order value is used;
! the volume and mass fractions are bounded to [0,1].
!
  implicit none
  integer, intent(in) :: inp
  real(dp), intent(in) :: q(nvar), xface, yface, zface
  real(dp), intent(out) :: qf(nvar)

  real(dp) :: dx, dy, dz

  dx = xface - xc(inp)
  dy = yface - yc(inp)
  dz = zface - zc(inp)

  qf(1) = q(1) + dDendxi(1,inp)*dx + dDendxi(2,inp)*dy + dDendxi(3,inp)*dz
  qf(2) = q(2) + dUdxi(1,inp)*dx   + dUdxi(2,inp)*dy   + dUdxi(3,inp)*dz
  qf(3) = q(3) + dVdxi(1,inp)*dx   + dVdxi(2,inp)*dy   + dVdxi(3,inp)*dz
  qf(4) = q(4) + dWdxi(1,inp)*dx   + dWdxi(2,inp)*dy   + dWdxi(3,inp)*dz
  qf(5) = q(5) + dPdxi(1,inp)*dx   + dPdxi(2,inp)*dy   + dPdxi(3,inp)*dz
  qf(ieq_Y)  = q(ieq_Y)  + dYdxi(1,inp)*dx + dYdxi(2,inp)*dy + dYdxi(3,inp)*dz
  qf(ieq_al) = q(ieq_al) + dAdxi(1,inp)*dx + dAdxi(2,inp)*dy + dAdxi(3,inp)*dz

  if ( qf(1) <= 0.0_dp .or. qf(5) <= p_floor ) then
    qf = q
  else
    qf(ieq_Y)  = min( max( qf(ieq_Y),  0.0_dp ), 1.0_dp )
    qf(ieq_al) = min( max( qf(ieq_al), 0.0_dp ), 1.0_dp )
  endif

end subroutine


subroutine thinc_face(ijp, ijn, sx, sy, sz, qL, qR)
!
! THINC sharpening of the volume fraction at an inner face (Xiao, Honma & Kono 2005; Xiao, Ii et al. 2011, along
! the line joining the cell centres). The upwind cell U (by the mean normal velocity) holds a hyperbolic-tangent
! profile along the line U -> D, alpha(x) = 1/2 (1 + theta tanh(beta (x - x0))), x in [0,1] across the cell, which
! has the cell average alpha_U. The face is at x = 1 and the sharpened face value is alpha_f = alpha(1).
! It is used where U is a mixed cell (thinc_eps < alpha_U < 1-thinc_eps) in a monotone region (the limited gradient
! of alpha in U has the sign of alpha_D - alpha_U); elsewhere the MUSCL value is kept.
!   B = exp(theta beta (2 alpha_U - 1)),  x0 = ln( a (B - a)/(1 - a B) )/(2 beta),  a = exp(beta).
! The same alpha_f is given to both face states. The face temperature of each state is kept, so that
! den and Y are recomputed with the sharpened alpha (thermal equilibrium at the same p, T): the states remain
! in pressure equilibrium and the fluxes of den, den*E and alpha use one consistent face composition.
!
  implicit none
  integer, intent(in) :: ijp, ijn
  real(dp), intent(in) :: sx, sy, sz
  real(dp), intent(inout) :: qL(nvar), qR(nvar)

  integer :: iu, id
  real(dp) :: are, unf, aU, aD, gd, theta, a, B, arg, x0, af, TL, TR

  are = sqrt( sx**2 + sy**2 + sz**2 )
  unf = 0.5_dp*( (qL(2)+qR(2))*sx + (qL(3)+qR(3))*sy + (qL(4)+qR(4))*sz )/are

  if ( unf >= 0.0_dp ) then
    iu = ijp; id = ijn
  else
    iu = ijn; id = ijp
  endif

  aU = alf(iu)
  aD = alf(id)
  if ( aU <= thinc_eps .or. aU >= 1.0_dp - thinc_eps ) return

  gd = dAdxi(1,iu)*( xc(id)-xc(iu) ) + dAdxi(2,iu)*( yc(id)-yc(iu) ) + dAdxi(3,iu)*( zc(id)-zc(iu) )
  if ( (aD-aU)*gd <= 0.0_dp ) return

  theta = sign( 1.0_dp, aD-aU )
  a = exp(thinc_beta)
  B = exp( theta*thinc_beta*(2.0_dp*aU-1.0_dp) )
  if ( abs(1.0_dp-a*B) < 1.0e-12_dp ) return
  arg = a*(B-a)/(1.0_dp-a*B)
  if ( arg <= 0.0_dp ) return
  x0 = log(arg)/(2.0_dp*thinc_beta)
  af = 0.5_dp*( 1.0_dp + theta*tanh( thinc_beta*(1.0_dp-x0) ) )
  af = min( max( af, 0.0_dp ), 1.0_dp )

  TL = temperature( qL(ieq_den), qL(ieq_en), qL(ieq_al) )
  TR = temperature( qR(ieq_den), qR(ieq_en), qR(ieq_al) )
  qL(ieq_al) = af
  qR(ieq_al) = af
  qL(ieq_den) = density_from_pTa( qL(ieq_en), TL, af )
  qR(ieq_den) = density_from_pTa( qR(ieq_en), TR, af )
  qL(ieq_Y) = massfraction_from_pTa( qL(ieq_en), TL, af )
  qR(ieq_Y) = massfraction_from_pTa( qR(ieq_en), TR, af )

end subroutine


subroutine stress_flux(mu, kc, gu, gv, gw, gT, uf, vf, wf, sx, sy, sz, fvis)
!
! Viscous flux through face area vector S: [0, tau.S, (tau.U).S + k gradT.S, 0, 0], Stokes hypothesis.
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

  fvis = 0.0_dp
  fvis(2) = fx
  fvis(3) = fy
  fvis(4) = fz
  fvis(5) = uf*fx + vf*fy + wf*fz + kc*( gT(1)*sx + gT(2)*sy + gT(3)*sz )

end subroutine


subroutine viscous_flux_inner(iface, ijp, ijn, fvis, nu_eff)
!
! Face gradient = interpolated cell gradients + correction along the line P-N:
!   grad_f = grad_avg + [ (phi_N-phi_P)/|d| - grad_avg.e ] e,   e = d/|d|.
! Mixture viscosity and conductivity from the face temperature and mass fraction (Sutherland + Wilke).
!
  implicit none
  integer, intent(in) :: iface, ijp, ijn
  real(dp), intent(out) :: fvis(nvar), nu_eff

  real(dp) :: lam, e(3), dpn, gu(3), gv(3), gw(3), gT(3), uf, vf, wf, Tf, Yff, denf, mu, kc

  lam = facint(iface)
  e = [ xc(ijn)-xc(ijp), yc(ijn)-yc(ijp), zc(ijn)-zc(ijp) ]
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
  Yff  = (1.0_dp-lam)*Ym(ijp)  + lam*Ym(ijn)
  denf = (1.0_dp-lam)*den(ijp) + lam*den(ijn)

  mu = mixture_viscosity( Yff, Tf )
  kc = mixture_conductivity( Yff, Tf )

  call stress_flux( mu, kc, gu, gv, gw, gT, uf, vf, wf, arx(iface), ary(iface), arz(iface), fvis )

  nu_eff = ( 4.0_dp/3.0_dp*mu + kc/mixture_cp(Yff) )/denf

end subroutine


subroutine viscous_flux_boundary(iface, ijp, ijb, fvis, nu_eff, dn)
!
! Boundary face: face value = 0.5*(owner + ghost); the normal derivative is (phi_f - phi_P)/dn,
! dn = normal distance of the owner centre to the face, the tangential part comes from the owner gradient.
!
  implicit none
  integer, intent(in) :: iface, ijp, ijb
  real(dp), intent(out) :: fvis(nvar), nu_eff, dn

  real(dp) :: are, n(3), gu(3), gv(3), gw(3), gT(3), uf, vf, wf, Tf, Yff, denf, mu, kc

  are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
  n = [ arx(iface), ary(iface), arz(iface) ]/are
  dn = (xf(iface)-xc(ijp))*n(1) + (yf(iface)-yc(ijp))*n(2) + (zf(iface)-zc(ijp))*n(3)

  uf   = 0.5_dp*( u(ijp)   + u(ijb) )
  vf   = 0.5_dp*( v(ijp)   + v(ijb) )
  wf   = 0.5_dp*( w(ijp)   + w(ijb) )
  Tf   = 0.5_dp*( T(ijp)   + T(ijb) )
  Yff  = 0.5_dp*( Ym(ijp)  + Ym(ijb) )
  denf = 0.5_dp*( den(ijp) + den(ijb) )

  gu = dUdxiv(:,ijp) + ( (uf-u(ijp))/dn - dot_product(dUdxiv(:,ijp),n) )*n
  gv = dVdxiv(:,ijp) + ( (vf-v(ijp))/dn - dot_product(dVdxiv(:,ijp),n) )*n
  gw = dWdxiv(:,ijp) + ( (wf-w(ijp))/dn - dot_product(dWdxiv(:,ijp),n) )*n
  gT = dTdxi(:,ijp)  + ( (Tf-T(ijp))/dn - dot_product(dTdxi(:,ijp),n)  )*n

  mu = mixture_viscosity( Yff, Tf )
  kc = mixture_conductivity( Yff, Tf )

  call stress_flux( mu, kc, gu, gv, gw, gT, uf, vf, wf, arx(iface), ary(iface), arz(iface), fvis )

  nu_eff = ( 4.0_dp/3.0_dp*mu + kc/mixture_cp(Yff) )/denf
  dn = 2.0_dp*dn   ! distance owner centre - ghost centre, used in the viscous time-step limit

end subroutine


subroutine compute_diagnostics(schlieren, vorticity)
!
! Post-processing fields from the current primitive state (call after update_primitive_fields):
!   schlieren - |grad den|  (numerical schlieren; unlimited gradient),
!   vorticity - |curl U|.
! Uses the work gradient arrays, so it must not be called inside the time step.
!
  implicit none
  real(dp), intent(out) :: schlieren(numCells), vorticity(numCells)

  integer :: inp
  real(dp) :: wx, wy, wz

  call field_gradient( den, dDendxi, 'none' )
  call field_gradient( u, dUdxiv, 'none' )
  call field_gradient( v, dVdxiv, 'none' )
  call field_gradient( w, dWdxiv, 'none' )

  do inp = 1, numCells
    schlieren(inp) = sqrt( sum( dDendxi(:,inp)**2 ) )
    wx = dWdxiv(2,inp) - dVdxiv(3,inp)
    wy = dUdxiv(3,inp) - dWdxiv(1,inp)
    wz = dVdxiv(1,inp) - dUdxiv(2,inp)
    vorticity(inp) = sqrt( wx**2 + wy**2 + wz**2 )
  enddo

end subroutine

end module dbmf_residual
