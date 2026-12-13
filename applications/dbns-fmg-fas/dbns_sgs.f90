module dbns_sgs
!
! Purpose:
!   Algebraic subgrid-scale (LES) eddy viscosity for the density-based solver.
!
! Description:
!   The models are those of the freeCappuccino TurbulenceModels folder (smagorinsky.f90, wale_sgs.f90,
!   sigmaSGS.f90, vremanSGS.f90), with the same constants and filter width Delta = vol^(1/3), evaluated
!   cell by cell from the unlimited velocity gradients g_ij = du_i/dx_j of the viscous fluxes:
!     'smagorinsky' : mu_t = den (C Delta)^2 |S|,  |S| = sqrt(2 S:S),                      C = 0.17
!     'wale'        : mu_t = den (C Delta)^2 (Sd:Sd)^(3/2) / ( (S:S)^(5/2) + (Sd:Sd)^(5/4) ),
!                     Sd = dev(sym(g.g)),  Nicoud & Ducros (1999),                         C = 0.325
!     'sigma'       : mu_t = den (C Delta)^2 s3 (s1-s2)(s2-s3)/s1^2, s1>=s2>=s3 singular values of g,
!                     Nicoud, Toda, Cabrit, Bose & Lee (2011),                             C = 1.35
!     'vreman'      : mu_t = den C Delta^2 sqrt( B_beta / (a:a) ), a = g^T, beta = a^T a,
!                     B_beta = b11 b22 - b12^2 + b11 b33 - b13^2 + b22 b33 - b23^2, Vreman (2004), C = 0.0681
!   Heat flux: k_t = mu_t cp / Pr_t.
!
!   Boundaries. The fC routines live in a solver whose boundary positions hold face values; here they hold
!   ghost states. Two things compensate for that:
!   - the gradients used here are computed by dbns_residual from the face values 0.5*(phi_P + phi_ghost),
!     so near a no-slip wall they contain the wall shear exactly as the fC gradients do;
!   - the boundary positions of mu_t hold the FACE value of the eddy viscosity (not a ghost value):
!     0 on walls (as fC: vis(ijb) = laminar viscosity there), the owner value elsewhere. The viscous
!     boundary flux uses this face value directly.
!
use types
use geometry, only: numCells, numBoundaries, nfaces, startFace, iBndValueStart, owner, bctype, vol
use dbns_parameters, only: sgs_model, C_sgs
use dbns_fields, only: den, mu_t, dUdxiv, dVdxiv, dWdxiv

implicit none

private

public :: compute_sgs_viscosity

contains


subroutine compute_sgs_viscosity
  implicit none

  integer :: inp, ib, i, iface, ijb
  real(dp) :: g(3,3), delta2, nut

  do inp = 1, numCells

    g(1,:) = dUdxiv(:,inp)
    g(2,:) = dVdxiv(:,inp)
    g(3,:) = dWdxiv(:,inp)
    delta2 = vol(inp)**(2.0_dp/3.0_dp)

    select case ( sgs_model )
      case ( 'smagorinsky' ); nut = C_sgs**2*delta2*smagorinsky_op( g )
      case ( 'wale' );        nut = C_sgs**2*delta2*wale_op( g )
      case ( 'sigma' );       nut = C_sgs**2*delta2*sigma_op( g )
      case ( 'vreman' );      nut = C_sgs*delta2*vreman_op( g )
      case default;           nut = 0.0_dp
    end select

    mu_t(inp) = den(inp)*max( nut, 0.0_dp )

  enddo

  ! Face values in the boundary positions: 0 at walls, owner value elsewhere
  ! (process boundaries: the halo values are exchanged by dbns_residual together with the gradients)
  do ib = 1, numBoundaries
    if ( bctype(ib) == 'process' ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i
      if ( bctype(ib) == 'wall' ) then
        mu_t(ijb) = 0.0_dp
      else
        mu_t(ijb) = mu_t( owner(iface) )
      endif
    enddo
  enddo

end subroutine


pure real(dp) function smagorinsky_op(g)
  real(dp), intent(in) :: g(3,3)
  real(dp) :: S(3,3)
  S = 0.5_dp*( g + transpose(g) )
  smagorinsky_op = sqrt( 2.0_dp*sum(S*S) )
end function


pure real(dp) function wale_op(g)
  real(dp), intent(in) :: g(3,3)
  real(dp) :: S(3,3), g2(3,3), Sd(3,3), ss, sdsd, tr
  integer :: k
  S = 0.5_dp*( g + transpose(g) )
  g2 = matmul( g, g )
  Sd = 0.5_dp*( g2 + transpose(g2) )
  tr = Sd(1,1) + Sd(2,2) + Sd(3,3)
  do k = 1, 3
    Sd(k,k) = Sd(k,k) - tr/3.0_dp
  enddo
  ss = sum(S*S)
  sdsd = sum(Sd*Sd)
  if ( ss**2.5_dp + sdsd**1.25_dp <= 1.0e-300_dp ) then
    wale_op = 0.0_dp
  else
    wale_op = sdsd**1.5_dp/( ss**2.5_dp + sdsd**1.25_dp )
  endif
end function


pure real(dp) function sigma_op(g)
!
! Singular values of g from the eigenvalues of G = g^T g (invariants, trigonometric solution).
!
  real(dp), intent(in) :: g(3,3)
  real(dp), parameter :: pi = 3.14159265358979323846_dp
  real(dp) :: GG(3,3), I1, I2, I3, a1, a2, a3, s1, s2, s3, arg
  GG = matmul( transpose(g), g )
  I1 = GG(1,1) + GG(2,2) + GG(3,3)
  I2 = 0.5_dp*( I1**2 - sum( GG*transpose(GG) ) )
  I3 = GG(1,1)*( GG(2,2)*GG(3,3) - GG(2,3)*GG(3,2) ) - GG(1,2)*( GG(2,1)*GG(3,3) - GG(2,3)*GG(3,1) ) &
     + GG(1,3)*( GG(2,1)*GG(3,2) - GG(2,2)*GG(3,1) )
  a1 = I1**2/9.0_dp - I2/3.0_dp
  if ( a1 <= 1.0e-30_dp*max(I1**2, 1.0e-300_dp) ) then
    sigma_op = 0.0_dp                        ! isotropic: s1 = s2 = s3 -> model is zero
    return
  endif
  a2 = I1**3/27.0_dp - I1*I2/6.0_dp + I3/2.0_dp
  arg = max( -1.0_dp, min( 1.0_dp, a2/a1**1.5_dp ) )
  a3 = acos(arg)/3.0_dp
  s1 = sqrt( max( I1/3.0_dp + 2.0_dp*sqrt(a1)*cos(a3), 0.0_dp ) )
  s2 = sqrt( max( I1/3.0_dp - 2.0_dp*sqrt(a1)*cos(pi/3.0_dp + a3), 0.0_dp ) )
  s3 = sqrt( max( I1/3.0_dp - 2.0_dp*sqrt(a1)*cos(pi/3.0_dp - a3), 0.0_dp ) )
  if ( s1 <= 1.0e-150_dp ) then
    sigma_op = 0.0_dp
  else
    sigma_op = max( s3*(s1-s2)*(s2-s3)/s1**2, 0.0_dp )
  endif
end function


pure real(dp) function vreman_op(g)
  real(dp), intent(in) :: g(3,3)
  real(dp) :: a(3,3), b(3,3), bb, aa
  a = transpose(g)                 ! a_ij = du_j/dx_i
  b = matmul( transpose(a), a )    ! beta_ij = sum_m a_mi a_mj (Delta^2 applied outside)
  bb = b(1,1)*b(2,2) - b(1,2)**2 + b(1,1)*b(3,3) - b(1,3)**2 + b(2,2)*b(3,3) - b(2,3)**2
  aa = sum(a*a)
  if ( aa <= 1.0e-300_dp ) then
    vreman_op = 0.0_dp
  else
    vreman_op = sqrt( max( bb, 0.0_dp )/aa )
  endif
end function

end module dbns_sgs
