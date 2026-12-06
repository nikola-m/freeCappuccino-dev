module turb_wall
!
! Purpose:
!   Shared wall treatment of the RANS models: everything that is not a source term of a transport equation but is needed
!   at, or near, a wall. The k-epsilon family (standard, RNG, realizable, two-layer enhanced wall treatment), the k-omega SST
!   family (SST, DDES, IDDES, EARSM) and Spalart-Allmaras used to carry their own copies of these formulas; they differed
!   in details that were not intended (see the review notes in the commit messages).
!
! Contents:
!
!   1) 'wall_update(mode, cmu25)'. Loop over wall faces; sets y+ (ypl), the wall shear stress (tau), the effective viscosity of the
!      wall face (visw, vis(ijb)) which the momentum equation uses to obtain the wall shear stress, visw*Ut/y = tau.
!      The mode is the wall law:
!
!        WALL_LOGLAW         standard wall function, hard switch at y* = ctrans:
!                              y* = rho Cmu^1/4 sqrt(k) y / mu
!                              y* > ctrans: tau = kappa rho Ut Cmu^1/4 sqrt(k)/ln(E y*),   otherwise tau = mu Ut / y
!        WALL_AUTOMATIC      Menter's 'automatic wall treatment' - u+ = ( y+^4 + (ln(E y+)/kappa)^4 )^1/4, with the blended
!                              friction velocity u* = sqrt( nu Ut/y + Cmu^1/2 k )
!        WALL_REICHARDT      Reichardt's law for the whole range of y+, same u*, this is the 'enhanced wall treatment'
!        WALL_REICHARDT_UTAU Reichardt's law with u_tau obtained from the velocity Ut of the first cell by a root finder,
!                              u+(y+) = Ut/u_tau. For models without k (Spalart-Allmaras).
!      All but the first are 'blended' laws:  visw = rho u* y/u+,  tau = rho Ut u*/u+ = visw Ut/y.
!
!   2) Modification of the wall-adjacent cell values of the turbulence quantities in the wall-function region:
!        'wall_apply_production'  k production  tau u*/(kappa y)  (log-law, equilibrium),
!        'wall_epsilon'           epsilon fixed to the log-law (or, for y* < ctrans, viscous sublayer) value,
!        'wall_omega'             omega fixed to the automatic wall treatment value sqrt( omega_vis^2 + omega_log^2 ),
!        'wall_nutilda'           Spalart-Allmaras nu_tilda = kappa u_tau y in wall-adjacent cells that are in the log layer.
!      All return logical mask 'fixed' and values 'fixval' to be passed to 'transport_scalar' of turb_transport.
!
!   3) Two-layer model (Wolfstein, Chen & Patel; ANSYS Fluent Theory Guide - 'two-layer approach'):
!        Re_y = rho y sqrt(k) / mu,   region Re_y < Re_y*  is viscosity-affected,
!        l_mu  = c_l y ( 1 - exp(-Re_y/A_mu) ),  l_eps = c_l y ( 1 - exp(-Re_y/A_eps) ),  c_l = kappa/Cmu^3/4, A_mu = 70, A_eps = 2 c_l
!        'twolayer_epsilon'     eps = k^3/2 / l_eps prescribed in the viscosity-affected region,
!        'twolayer_viscosity'   Jongen blending of the outer eddy viscosity and the one-equation one, mu_t,2l = rho Cmu l_mu sqrt(k):
!                                 lambda = 0.5 ( 1 + tanh( (Re_y - Re_y*)/A ) ),  A = dRe/atanh(0.98).
!      Re_y* = 'Reyst' is set here, once, for all two-layer models (Fluent: 200; the k_epsilon_std_2lewt file used 75, the
!      realizable one 200).
!
! Licensing:
!   This code is distributed under the GNU GPL license.
!
  use types
  use parameters
  use geometry
  use variables
  use turb_transport, only: wall_normal_tangent

  implicit none

  private

  ! Wall laws
  integer, parameter, public :: WALL_LOGLAW = 1, WALL_AUTOMATIC = 2, WALL_REICHARDT = 3, WALL_REICHARDT_UTAU = 4

  ! Where the wall-adjacent cell is 'in the wall-function region'
  integer, parameter, public :: WCRIT_YSTAR = 1  ! y* > ctrans,           log-law/viscous sublayer value of eps
  integer, parameter, public :: WCRIT_YPLUS = 2  ! blended y+ > ctrans (the k-omega models; y+ is set by wall_update)
  integer, parameter, public :: WCRIT_REY   = 3  ! Re_y >= Re_y*,        two-layer model

  ! Two-layer model parameters
  real(dp), public :: Reyst = 200.0_dp      ! Re_y* at which the two layers meet. Fluent: 200. Chen-Patel/Wolfstein codes often use 75.
  real(dp), public :: dReyfac = 0.15_dp     ! Width of the Jongen blending as a fraction of Re_y* (Fluent suggests 0.05-0.2)
  real(dp), parameter, public :: Amu = 70.0_dp
  real(dp), parameter :: cmu_2l = 0.09_dp   ! C_mu of the one-equation (inner) layer, always the standard value
  real(dp), parameter :: cmu25_2l = sqrt(sqrt(cmu_2l))
  real(dp), parameter :: Clst = cappa/cmu25_2l**3
  real(dp), parameter :: Aeps = 2.0_dp*Clst

  public :: wall_update
  public :: wall_apply_production, wall_epsilon, wall_omega, wall_nutilda
  public :: twolayer_epsilon, twolayer_viscosity, twolayer_report
  public :: utau_reichardt, uplus_reichardt

contains


subroutine wall_update( mode, cmu25 )
!
! y+, wall shear stress and wall-face viscosity for every wall face, see the module header. Sets ypl, tau, visw, vis(ijb).
!
  implicit none
  integer, intent(in) :: mode
  real(dp), intent(in) :: cmu25   ! Cmu^1/4 (0.09^0.25 for all models of the code); not used by WALL_REICHARDT_UTAU

  integer :: ib, i, iface, ijp, ijb, iWall
  real(dp) :: nxf, nyf, nzf, vtp, xtp, ytp, ztp, ut2
  real(dp) :: rho, y, utau, upl, viscw, tauw, yst

  iWall = 0

  do ib=1,numBoundaries

    if ( bctype(ib) /= 'wall' ) cycle

    do i=1,nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      iWall = iWall + 1

      ! Wall-parallel velocity of the wall-adjacent cell. (Safe for zero tangential velocity - e.g. the start of the run.)
      call wall_normal_tangent( iface, ijp, nxf, nyf, nzf, vtp, xtp, ytp, ztp )

      rho = den(ijp)
      y = dnw(iWall)

      select case ( mode )

      case ( WALL_LOGLAW )

        ut2 = abs( (u(ijb)-u(ijp))*xtp + (v(ijb)-v(ijp))*ytp + (w(ijb)-w(ijp))*ztp )

        yst = rho*cmu25*sqrt(te(ijp))*y/viscos
        ypl(iWall) = yst
        viscw = zero

        if ( yst > ctrans ) then
          viscw = yst*viscos*cappa/log(Elog*yst)
          tau(iWall) = cappa*rho*vtp*cmu25*sqrt(te(ijp))/log(Elog*yst)
        else
          ! Viscous sublayer
          tau(iWall) = viscos*ut2/y
          utau = sqrt( tau(iWall)/den(ijb) )
          ypl(iWall) = den(ijb)*utau*y/viscos
        endif

      case default

        if ( mode == WALL_REICHARDT_UTAU ) then
          utau = utau_reichardt( vtp, y, viscos/rho )
        else
          ! Blended friction velocity: u*^2 = nu*Ut/y (laminar limit) + sqrt(Cmu)*k (turbulent limit, u* = Cmu^1/4 sqrt(k)).
          utau = sqrt( viscos*vtp/(rho*y) + cmu25*cmu25*te(ijp) )
        endif

        ypl(iWall) = rho*utau*y/viscos

        select case ( mode )
        case ( WALL_AUTOMATIC )
          upl = sqrt(sqrt( ypl(iWall)**4 + (log(Elog*ypl(iWall))/cappa)**4 ))
        case ( WALL_REICHARDT )
          upl = uplus_reichardt( ypl(iWall) )
        case default ! WALL_REICHARDT_UTAU
          upl = vtp/max(utau,small)
        end select

        ! visw*Vt/y = rho*u*(Vt/u+) = tau - the shear stress the momentum equation applies with the wall viscosity.
        if ( vtp > small .and. upl > small ) then
          viscw = rho*utau*y/upl
          tau(iWall) = rho*vtp*utau/upl
        else
          viscw = viscos
          tau(iWall) = zero
        endif

      end select

      visw(iWall) = max(viscos,viscw)
      vis(ijb) = visw(iWall)

    enddo

  enddo

end subroutine


pure function uplus_reichardt( yp ) result( up )
!
! Reichardt's law of the wall, valid from the viscous sublayer to the log layer.
!
  implicit none
  real(dp), intent(in) :: yp
  real(dp) :: up

  up = log(1.0_dp + cappa*yp)/cappa + 7.8_dp*( 1.0_dp - exp(-yp/11.0_dp) - (yp/11.0_dp)*exp(-yp/3.0_dp) )

end function


pure function utau_reichardt( vt, y, nu ) result( utau )
!
! Friction velocity from the tangential velocity 'vt' at distance 'y' from the wall: root of u*u+(u*y/nu) - vt = 0 for Reichardt's u+.
! f(u) = u u+(u y/nu) increases monotonically with u, so bracketing + bisection is safe; a few Newton-like secant steps
! would be faster but this is evaluated for the wall faces only.
!
  implicit none
  real(dp), intent(in) :: vt, y, nu
  real(dp) :: utau
  real(dp) :: ulo, uhi, umid, f
  integer :: it

  if ( vt <= small ) then
    utau = 0.0_dp
    return
  endif

  ulo = 0.0_dp
  uhi = max( vt, sqrt(nu*vt/y) )
  do it=1,60
    if ( uhi*uplus_reichardt(uhi*y/nu) >= vt ) exit
    uhi = 2.0_dp*uhi
  enddo

  do it=1,60
    umid = 0.5_dp*(ulo+uhi)
    f = umid*uplus_reichardt(umid*y/nu) - vt
    if ( f > 0.0_dp ) then
      uhi = umid
    else
      ulo = umid
    endif
    if ( uhi-ulo <= 1.0e-10_dp*uhi ) exit
  enddo

  utau = 0.5_dp*(ulo+uhi)

end function


subroutine wall_apply_production( g, crit, cmu25 )
!
! Equilibrium (log-law) production of k in wall-adjacent cells,  G = tau_w u*/(kappa y) with u* = Cmu^1/4 sqrt(k),
! replacing the cell's own mu_t S^2 - but only where the cell is in the wall-function region (see WCRIT_*).
! In the viscous sublayer the log-law value is wrong (k ~ y^2, G ~ 0) and it was applied there before.
! Wall shear stress is that of the wall viscosity used by the momentum equations.
!
  implicit none
  real(dp), dimension(numCells), intent(inout) :: g
  integer, intent(in) :: crit
  real(dp), intent(in) :: cmu25

  integer :: ib, i, iface, ijp, ijb, iWall
  real(dp) :: nxf, nyf, nzf, vtp, xtp, ytp, ztp, ut2, tauw

  iWall = 0

  do ib=1,numBoundaries

    if ( bctype(ib) /= 'wall' ) cycle

    do i=1,nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      iWall = iWall + 1

      if ( .not. in_wall_function_region( crit, ijp, iWall, cmu25 ) ) cycle

      call wall_normal_tangent( iface, ijp, nxf, nyf, nzf, vtp, xtp, ytp, ztp )
      ut2 = abs( (u(ijb)-u(ijp))*xtp + (v(ijb)-v(ijp))*ytp + (w(ijb)-w(ijp))*ztp )
      tauw = max(viscos,visw(iWall))*ut2/dnw(iWall)

      g(ijp) = abs(tauw)*cmu25*sqrt(te(ijp))/(dnw(iWall)*cappa)

    enddo

  enddo

end subroutine


subroutine wall_epsilon( fixed, fixval, crit, cmu25 )
!
! Prescribed epsilon in wall-adjacent cells.
!   WCRIT_YSTAR: always - log law for y* > ctrans, 2 nu k / y^2 in the viscous sublayer (the log-law value is wrong there);
!   WCRIT_REY:   only where Re_y >= Re_y* (the two-layer model sets the remaining cells, see 'twolayer_epsilon').
!
  implicit none
  logical, dimension(numCells), intent(inout) :: fixed
  real(dp), dimension(numCells), intent(inout) :: fixval
  integer, intent(in) :: crit
  real(dp), intent(in) :: cmu25

  integer :: ib, i, iface, ijp, iWall
  real(dp) :: yst, rey

  iWall = 0

  do ib=1,numBoundaries

    if ( bctype(ib) /= 'wall' ) cycle

    do i=1,nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)
      iWall = iWall + 1

      yst = den(ijp)*cmu25*sqrt(te(ijp))*dnw(iWall)/viscos

      if ( crit == WCRIT_REY ) then
        rey = den(ijp)*wallDistance(ijp)*sqrt(abs(te(ijp)))/viscos
        if ( rey < Reyst ) cycle
        fixval(ijp) = cmu25**3*te(ijp)**1.5_dp/(cappa*dnw(iWall))
      else
        if ( yst > ctrans ) then
          fixval(ijp) = cmu25**3*te(ijp)**1.5_dp/(cappa*dnw(iWall))
        else
          fixval(ijp) = 2.0_dp*(viscos/den(ijp))*te(ijp)/dnw(iWall)**2
        endif
      endif

      fixed(ijp) = .true.

    enddo

  enddo

end subroutine


subroutine wall_omega( fixed, fixval, cmu25, beta1 )
!
! Prescribed omega in wall-adjacent cells, Menter's automatic wall treatment: quadratic blend of the viscous sublayer value
! omega_vis = 6 nu/(beta1 y^2) and the log-layer value omega_log = sqrt(k)/(Cmu^1/4 kappa y).
!
  implicit none
  logical, dimension(numCells), intent(inout) :: fixed
  real(dp), dimension(numCells), intent(inout) :: fixval
  real(dp), intent(in) :: cmu25, beta1

  integer :: ib, i, iface, ijp, iWall
  real(dp) :: wlog, wvis

  iWall = 0

  do ib=1,numBoundaries

    if ( bctype(ib) /= 'wall' ) cycle

    do i=1,nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)
      iWall = iWall + 1

      wlog = sqrt(te(ijp))/(cmu25*cappa*dnw(iWall))
      wvis = 6.0_dp*(viscos/den(ijp))/(beta1*dnw(iWall)**2)

      fixed(ijp) = .true.
      fixval(ijp) = sqrt(wvis**2 + wlog**2)

    enddo

  enddo

end subroutine


subroutine wall_nutilda( fixed, fixval, ypl_min )
!
! Spalart-Allmaras variable in wall-adjacent cells in the log layer, y+ > ypl_min (30 is typical): nu_t = kappa u_tau y there,
! and nu_t = nu_tilda f_v1 with f_v1 ~ 1, so nu_tilda = kappa u_tau y. On a mesh with y+ ~ 1 nothing is fixed
! (the wall value nu_tilda = 0 is a Dirichlet condition then). Uses the y+ set by 'wall_update'.
!
  implicit none
  logical, dimension(numCells), intent(inout) :: fixed
  real(dp), dimension(numCells), intent(inout) :: fixval
  real(dp), intent(in) :: ypl_min

  integer :: ib, i, iface, ijp, iWall
  real(dp) :: utau

  iWall = 0

  do ib=1,numBoundaries

    if ( bctype(ib) /= 'wall' ) cycle

    do i=1,nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)
      iWall = iWall + 1

      if ( ypl(iWall) > ypl_min ) then
        utau = ypl(iWall)*viscos/(den(ijp)*dnw(iWall))
        fixed(ijp) = .true.
        fixval(ijp) = cappa*utau*dnw(iWall)
      endif

    enddo

  enddo

end subroutine


subroutine twolayer_epsilon( fixed, fixval )
!
! Viscosity-affected region of the two-layer model, Re_y < Re_y*: epsilon is not solved from its transport equation but prescribed,
! eps = k^3/2 / l_eps, with the Chen-Patel length scale. (It used to be 'blended' with its own previous-iteration value, which
! did nothing but make the result depend on the iteration history: the matrix row of these cells is fixed anyway.)
!
  implicit none
  logical, dimension(numCells), intent(inout) :: fixed
  real(dp), dimension(numCells), intent(inout) :: fixval

  integer :: inp
  real(dp) :: sqrtk, rey, leps

  do inp=1,numCells

    sqrtk = sqrt(abs(te(inp)))
    rey = den(inp)*wallDistance(inp)*sqrtk/viscos

    if ( rey < Reyst ) then
      leps = wallDistance(inp)*Clst*( 1.0_dp - exp(-rey/Aeps) )
      fixed(inp) = .true.
      fixval(inp) = sqrtk**3/max(leps,small)
    endif

  enddo

end subroutine


function twolayer_viscosity( inp, mut_outer ) result( mut )
!
! Turbulent viscosity of a cell, Jongen blend of the outer layer value 'mut_outer' (from k and epsilon) and the viscosity of
! the Wolfstein one-equation model.
!
  implicit none
  integer, intent(in) :: inp
  real(dp), intent(in) :: mut_outer
  real(dp) :: mut

  real(dp) :: sqrtk, rey, lmu, mut2l, lambda

  sqrtk = sqrt(abs(te(inp)))
  rey = den(inp)*wallDistance(inp)*sqrtk/viscos

  lmu = wallDistance(inp)*Clst*( 1.0_dp - exp(-rey/Amu) )
  mut2l = den(inp)*cmu_2l*lmu*sqrtk

  lambda = 0.5_dp*( 1.0_dp + tanh( (rey-Reyst)/(dReyfac*Reyst/atanh(0.98_dp)) ) )

  mut = lambda*mut_outer + (1.0_dp-lambda)*mut2l

end function


subroutine twolayer_report
!
! Number of cells in the viscosity-affected region.
!
  implicit none
  integer :: inp, n
  n = 0
  do inp=1,numCells
    if ( den(inp)*wallDistance(inp)*sqrt(abs(te(inp)))/viscos < Reyst ) n = n + 1
  enddo
  write(*,'(a,i0,a)') '  Two-layer model: Rey < Rey* in ',n,' cells.'
end subroutine


logical function in_wall_function_region( crit, ijp, iWall, cmu25 )
  implicit none
  integer, intent(in) :: crit, ijp, iWall
  real(dp), intent(in) :: cmu25

  select case ( crit )
  case ( WCRIT_YSTAR )
    in_wall_function_region = den(ijp)*cmu25*sqrt(te(ijp))*dnw(iWall)/viscos > ctrans
  case ( WCRIT_YPLUS )
    in_wall_function_region = ypl(iWall) > ctrans
  case ( WCRIT_REY )
    in_wall_function_region = den(ijp)*wallDistance(ijp)*sqrt(abs(te(ijp)))/viscos >= Reyst
  case default
    in_wall_function_region = .false.
  end select

end function

end module
