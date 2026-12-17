module curvature_sensor
!
! "Poor man's curvature" sensor for hybrid RANS-LES models.
!
! 1. Poor man's curvature of a velocity component, cell P:
!
!        kappa_i = u_i,P - ( sum_f w_f u_i,f / sum_f w_f  -  grad(u_i)_P . rbar ),    rbar = sum_f w_f (x_f - x_P) / sum_f w_f
!
!    with face weights w_f = A_f/d_f (d_f: distance from the cell centre to the face). The proposal used w_f = A_f; on stretched
!    cells that average is dominated by the large faces, which sees the second derivative along the LONG cell edge with the
!    weight h_long h_short but the one along the short edge with h_short^2: in a boundary layer cell with an aspect ratio of 250
!    the cross-stream curvature was recovered at 1/250 (measured). Weights A_f/d_f weigh all directions equally.
!
!    u_i,f is the linearly interpolated face value (boundary face: the boundary value, empty faces of 2D meshes are skipped).
!    The term with the gradient removes the first derivative contribution that does not vanish when the cell centre is not the
!    centroid of its faces (stretched meshes, boundary cells); without it the stencil is dominated by du/dx in a boundary layer
!    mesh. The Taylor expansion of the stencil gives
!
!        kappa_i = - C_geo laplacian(u_i),     C_geo = [ 1/2 sum w_f |r_f|^2 + 1/2 sum_inner w_f d_Pf d_Nf ] / ( nd sum w_f )
!
!    (nd = 3, or 2 for a 2D mesh), i.e. V/sum(w_f) (h^2/12 for a cubic cell): the stencil IS a laplacian scaled by the cell size squared, and
!    it is converted here into the laplacian estimate  lap_i = - kappa_i / C_geo  (no second differentiation of gradients).
!
! 2. Dimensionless sensor (variant 1). The raw ratio kappa/U_ref is of the order (h/L)^2: it tends to ZERO when the mesh is
!    refined, i.e. it is a measure of how badly the curvature is resolved, not of how much of it there is. The grid-independent
!    form uses the laplacian:
!
!        Xi = d_w |lap U| / max( S, sqrt(beta*) omega ),     S = sqrt(2 S_ij S_ij)
!
!    In the equilibrium log layer U' = u_tau/(kappa d), U'' = -u_tau/(kappa d^2), omega = u_tau/(sqrt(beta*) kappa d), hence
!    Xi = 1 there (the denominator is the shear rate, bounded from below by the turbulence frequency so that the sensor does
!    not blow up where S -> 0, such as a channel centreline). The dynamic threshold is this equilibrium value, no calibration:
!
!        f_kappa = tanh( max( Xi/Xi_eq - 1, 0 )^2 ),   Xi_eq = 1.5 (log layer 1, channel boundary layer measured 1.2-1.3, noise margin)
!
!    The sensor is multiplied by min( S/(sqrt(beta*) omega), 1 ): curvature of a profile without shear (a channel centreline,
!    where Xi is about 3 and a DDES override would act on the core flow) does not make a shear layer.
!
!    f_kappa = 0 in equilibrium boundary layers (also near walls, d_w -> 0), -> 1 where the mean-flow curvature exceeds the
!    equilibrium one: separation bubbles, shear layers, wakes, hill crests.
!
!    Variant 2 is the sensor as originally proposed: f = tanh( C_kappa ( |kappa|/(|U|+eps) )^2 ). Kept for comparison only.
!
  use types
  use parameters
  use geometry
  use variables
  use gradients
  use mpi_module, only: halo_exchange, fine_halo, isproc, par_sum, par_max, par_min

  implicit none

  integer :: sensor_variant = 1        ! 1: Xi (grid independent, default), 2: original kappa/U_ref sensor
  real(dp) :: xi_eq = 1.5_dp           ! Threshold: equilibrium value of Xi (1 in an ideal log layer; 1.2-1.3 measured in a channel) plus a margin
  real(dp) :: c_kappa = 10.0_dp        ! Variant 2 constant
  logical :: grad_correction = .true.  ! Remove du/dx contamination of the stencil

  real(dp), dimension(:), allocatable :: fkappa      ! Blending function [0,1]
  real(dp), dimension(:), allocatable :: xi_sensor   ! Dimensionless sensor
  real(dp), dimension(:,:), allocatable :: lap_pm    ! Laplacian of velocity from the stencil
  real(dp), dimension(:), allocatable :: kappa_mag   ! |kappa|

  real(dp), dimension(:), allocatable, private :: sumA, cgeo, wp, wn, wb
  logical, dimension(:), allocatable, private :: bndcell   ! cell with a boundary face (excluded from the check)
  real(dp), dimension(:,:), allocatable, private :: rbar
  integer, private :: ncalls = 0
  logical, private :: ready = .false.

  private :: setup
  public :: curvature_sensor_update, curvature_sensor_check, pm_laplacian_scalar
  public :: sensor_variant, xi_eq, c_kappa, grad_correction, fkappa, xi_sensor, lap_pm, kappa_mag

contains


subroutine setup
  implicit none
  integer :: i, ib, ijp, ijn, iface, nd
  real(dp) :: a, dp_f, dn_f, rp(3), rn(3)
  real(dp), dimension(:), allocatable :: r2, ie

  allocate( fkappa(numCells), xi_sensor(numCells), lap_pm(3,numCells), kappa_mag(numCells) )
  allocate( sumA(numCells), cgeo(numCells), rbar(3,numCells), r2(numCells), ie(numCells) )
  allocate( wp(numInnerFaces), wn(numInnerFaces), wb(numFaces) )
  wb = 0.0_dp
  allocate( bndcell(numCells) )
  bndcell = .false.
  fkappa = 0.0_dp; xi_sensor = 0.0_dp; lap_pm = 0.0_dp; kappa_mag = 0.0_dp
  sumA = 0.0_dp; rbar = 0.0_dp; r2 = 0.0_dp; ie = 0.0_dp

  nd = 3
  do ib=1,numBoundaries
    if ( bctype(ib) == 'empty' ) nd = 2
  enddo
  nd = par_min( nd )

  do i=1,numInnerFaces
    ijp = owner(i); ijn = neighbour(i)
    a = sqrt( arx(i)**2 + ary(i)**2 + arz(i)**2 )
    rp = (/ xf(i)-xc(ijp), yf(i)-yc(ijp), zf(i)-zc(ijp) /)
    rn = (/ xf(i)-xc(ijn), yf(i)-yc(ijn), zf(i)-zc(ijn) /)
    dp_f = sqrt(sum(rp**2)); dn_f = sqrt(sum(rn**2))
    wp(i) = a/dp_f;  wn(i) = a/dn_f      ! weights A_f/d_f make the stencil isotropic on stretched cells
    sumA(ijp) = sumA(ijp) + wp(i);  rbar(:,ijp) = rbar(:,ijp) + wp(i)*rp;  r2(ijp) = r2(ijp) + wp(i)*dp_f**2
    ie(ijp) = ie(ijp) + wp(i)*dp_f*dn_f
    sumA(ijn) = sumA(ijn) + wn(i);  rbar(:,ijn) = rbar(:,ijn) + wn(i)*rn;  r2(ijn) = r2(ijn) + wn(i)*dn_f**2
    ie(ijn) = ie(ijn) + wn(i)*dp_f*dn_f
  enddo

  ! Process faces (parallel run): the neighbour is the halo cell, only the owner side of the stencil is accumulated
  do ib=1,numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijn = iBndValueStart(ib) + i
      a = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
      rp = (/ xf(iface)-xc(ijp), yf(iface)-yc(ijp), zf(iface)-zc(ijp) /)
      rn = (/ xf(iface)-xc(ijn), yf(iface)-yc(ijn), zf(iface)-zc(ijn) /)
      dp_f = sqrt(sum(rp**2)); dn_f = sqrt(sum(rn**2))
      wb(iface) = a/dp_f
      sumA(ijp) = sumA(ijp) + wb(iface);  rbar(:,ijp) = rbar(:,ijp) + wb(iface)*rp;  r2(ijp) = r2(ijp) + wb(iface)*dp_f**2
      ie(ijp) = ie(ijp) + wb(iface)*dp_f*dn_f
    enddo
  enddo

  do ib=1,numBoundaries
    if ( bctype(ib) == 'empty' .or. bctype(ib) == 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      a = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
      rp = (/ xf(iface)-xc(ijp), yf(iface)-yc(ijp), zf(iface)-zc(ijp) /)
      wb(iface) = a/sqrt(sum(rp**2))
      bndcell(ijp) = .true.
      sumA(ijp) = sumA(ijp) + wb(iface);  rbar(:,ijp) = rbar(:,ijp) + wb(iface)*rp;  r2(ijp) = r2(ijp) + wb(iface)*sum(rp**2)
    enddo
  enddo

  do i=1,numCells
    rbar(:,i) = rbar(:,i)/sumA(i)
    cgeo(i) = 0.5_dp*( r2(i) + ie(i) )/( nd*sumA(i) )   ! = V/sum(w) for a brick cell
  enddo

  deallocate( r2, ie )
  ready = .true.

end subroutine


subroutine curvature_sensor_update
!
! Evaluate the stencil, laplacian estimate, Xi and f_kappa. Uses the velocity gradient 'dUdxi' etc. (up to date after the
! momentum equations) and F-independent turbulence fields te, ed (omega).
!
  implicit none
  integer :: i, ib, ijp, ijn, iface, ijb, inp
  real(dp) :: a, uf, vf, wf, s, st, lapmag, umag, xmax
  integer :: nc1, nc2, ncg
  real(dp), dimension(:,:), allocatable :: su

  if ( .not. ready ) call setup

  allocate( su(3,numCells) )
  su = 0.0_dp

  call halo_exchange( fine_halo, u )
  call halo_exchange( fine_halo, v )
  call halo_exchange( fine_halo, w )

  do i=1,numInnerFaces
    ijp = owner(i); ijn = neighbour(i)
    uf = u(ijp) + (u(ijn)-u(ijp))*facint(i)
    vf = v(ijp) + (v(ijn)-v(ijp))*facint(i)
    wf = w(ijp) + (w(ijn)-w(ijp))*facint(i)
    su(1,ijp) = su(1,ijp) + wp(i)*uf; su(2,ijp) = su(2,ijp) + wp(i)*vf; su(3,ijp) = su(3,ijp) + wp(i)*wf
    su(1,ijn) = su(1,ijn) + wn(i)*uf; su(2,ijn) = su(2,ijn) + wn(i)*vf; su(3,ijn) = su(3,ijn) + wn(i)*wf
  enddo

  do ib=1,numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijn = iBndValueStart(ib) + i
      ijp = owner(iface)
      uf = u(ijp) + (u(ijn)-u(ijp))*facint(iface)
      vf = v(ijp) + (v(ijn)-v(ijp))*facint(iface)
      wf = w(ijp) + (w(ijn)-w(ijp))*facint(iface)
      su(1,ijp) = su(1,ijp) + wb(iface)*uf; su(2,ijp) = su(2,ijp) + wb(iface)*vf; su(3,ijp) = su(3,ijp) + wb(iface)*wf
    enddo
  enddo

  do ib=1,numBoundaries
    if ( bctype(ib) == 'empty' .or. bctype(ib) == 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i
      ijp = owner(iface)
      su(1,ijp) = su(1,ijp) + wb(iface)*u(ijb); su(2,ijp) = su(2,ijp) + wb(iface)*v(ijb); su(3,ijp) = su(3,ijp) + wb(iface)*w(ijb)
    enddo
  enddo

  do inp=1,numCells

    su(:,inp) = su(:,inp)/sumA(inp)

    if ( grad_correction ) then
      su(1,inp) = su(1,inp) - sum(dUdxi(:,inp)*rbar(:,inp))
      su(2,inp) = su(2,inp) - sum(dVdxi(:,inp)*rbar(:,inp))
      su(3,inp) = su(3,inp) - sum(dWdxi(:,inp)*rbar(:,inp))
    endif

    ! kappa_i = u_P - average
    su(1,inp) = u(inp) - su(1,inp)
    su(2,inp) = v(inp) - su(2,inp)
    su(3,inp) = w(inp) - su(3,inp)

    kappa_mag(inp) = sqrt( sum(su(:,inp)**2) )
    lap_pm(:,inp) = -su(:,inp)/cgeo(inp)
    lapmag = sqrt( sum(lap_pm(:,inp)**2) )

    if ( sensor_variant == 2 ) then
      umag = sqrt( u(inp)**2 + v(inp)**2 + w(inp)**2 )
      fkappa(inp) = tanh( c_kappa*( kappa_mag(inp)/(umag+small) )**2 )
      xi_sensor(inp) = kappa_mag(inp)/(umag+small)
    else
      s  = magStrain(inp)
      st = sqrt(0.09_dp)*ed(inp)
      xi_sensor(inp) = walldistance(inp)*lapmag/( max(s,st) + small )
      ! shear gate: curvature of a profile without shear (channel centreline, free stream) is not a shear layer
      fkappa(inp) = tanh( max( xi_sensor(inp)/xi_eq - 1.0_dp, 0.0_dp )**2 )*min( s/(st+small), 1.0_dp )
    endif

  enddo

  deallocate( su )

  ncalls = ncalls + 1
  if ( mod(ncalls,50) == 1 ) then
    nc1 = par_sum( count(fkappa>0.5_dp) );  nc2 = par_sum( count(fkappa>0.05_dp) );  ncg = par_sum( numCells )
    xmax = par_max( maxval(xi_sensor) )
    write(*,'(a,f6.2,a,f6.2,a,es10.3)') '  Curvature sensor: cells with f_kappa > 0.5: ',100.0_dp*nc1/ncg, &
          ' %,  f_kappa > 0.05: ',100.0_dp*nc2/ncg,' %,  max Xi: ',xmax
  endif

end subroutine


subroutine pm_laplacian_scalar( phi, dphidxi, lap )
!
! Laplacian of a scalar field from the poor man's curvature stencil (weights A_f/d_f, gradient corrected):
!   lap = - ( phi_P - ( sum_f w_f phi_f / sum_f w_f - grad(phi)_P . rbar ) ) / C_geo
! phi: cells and boundary faces (numTotal), dphidxi: its cell gradient.
!
  implicit none
  real(dp), dimension(numTotal), intent(in) :: phi
  real(dp), dimension(3,numTotal), intent(in) :: dphidxi
  real(dp), dimension(numCells), intent(out) :: lap
  integer :: i, ib, ijp, ijn, iface, ijb, inp
  real(dp) :: pf

  if ( .not. ready ) call setup

  lap = 0.0_dp

  do i=1,numInnerFaces
    ijp = owner(i); ijn = neighbour(i)
    pf = phi(ijp) + (phi(ijn)-phi(ijp))*facint(i)
    lap(ijp) = lap(ijp) + wp(i)*pf
    lap(ijn) = lap(ijn) + wn(i)*pf
  enddo

  do ib=1,numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i
      ijp = owner(iface)
      pf = phi(ijp) + (phi(ijb)-phi(ijp))*facint(iface)
      lap(ijp) = lap(ijp) + wb(iface)*pf
    enddo
  enddo

  do ib=1,numBoundaries
    if ( bctype(ib) == 'empty' .or. bctype(ib) == 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i
      ijp = owner(iface)
      lap(ijp) = lap(ijp) + wb(iface)*phi(ijb)
    enddo
  enddo

  do inp=1,numCells
    lap(inp) = lap(inp)/sumA(inp)
    if ( grad_correction ) lap(inp) = lap(inp) - sum(dphidxi(:,inp)*rbar(:,inp))
    lap(inp) = -( phi(inp) - lap(inp) )/cgeo(inp)
  enddo

end subroutine


subroutine curvature_sensor_check
!
! Verification of the stencil: compare |lap U| from the stencil with the laplacian computed as divergence of the gradient of
! the velocity gradient (what SAS uses). Prints the quartiles of the ratio over cells with a non-negligible laplacian.
! Costs 9 gradient evaluations; use for tests only.
!
  implicit none
  integer :: j, inp, n, ib
  real(dp), dimension(:), allocatable :: phic, ratio
  real(dp), dimension(:,:), allocatable :: g, lap
  real(dp) :: le, lp, lmax, q(3)
  integer :: hist(1000), st
  character(len=8) :: envd

  allocate( phic(numTotal), g(3,numTotal), lap(3,numCells), ratio(numCells) )
  lap = 0.0_dp
  do j=1,3
    phic = dUdxi(j,:); call grad(phic,g); lap(1,:) = lap(1,:) + g(j,1:numCells)
    phic = dVdxi(j,:); call grad(phic,g); lap(2,:) = lap(2,:) + g(j,1:numCells)
    phic = dWdxi(j,:); call grad(phic,g); lap(3,:) = lap(3,:) + g(j,1:numCells)
  enddo

  lmax = 0.0_dp
  do inp=1,numCells
    if ( .not. bndcell(inp) ) lmax = max( lmax, sqrt(sum(lap(:,inp)**2)) )
  enddo

  call get_environment_variable( 'CA_DUMP', envd, status=st )
  if ( st == 0 ) then
    open(unit=77,file='ca_dump.txt')
    do inp=1,numCells
      write(77,'(10es14.6)') xc(inp), yc(inp), xi_sensor(inp), fkappa(inp), sqrt(sum(lap_pm(:,inp)**2)), &
                             sqrt(sum(lap(:,inp)**2)), magStrain(inp), walldistance(inp), te(inp), ed(inp)
    enddo
    close(77)
  endif

  n = 0
  do inp=1,numCells
    le = sqrt(sum(lap(:,inp)**2)); lp = sqrt(sum(lap_pm(:,inp)**2))
    if ( le > 0.05_dp*lmax .and. .not. bndcell(inp) ) then
      n = n + 1
      ratio(n) = lp/le
    endif
  enddo

  if ( n > 4 ) then
    hist = 0
    do inp=1,n
      ib = min( int(ratio(inp)*100.0_dp) + 1, 1000 )
      hist(ib) = hist(ib) + 1
    enddo
    q(1) = bin_quantile(0.25_dp); q(2) = bin_quantile(0.50_dp); q(3) = bin_quantile(0.75_dp)
    write(*,'(a,i7,a,3f7.3)') '  Curvature stencil check: cells ',n,',  |lap_pm|/|lap_exact| quartiles 25/50/75 %: ', q
  endif

  deallocate( phic, g, lap, ratio )

contains

  function bin_quantile( p ) result( r )
    real(dp), intent(in) :: p
    real(dp) :: r
    integer :: m, cum
    cum = 0
    do m=1,1000
      cum = cum + hist(m)
      if ( cum >= p*n ) exit
    enddo
    r = (min(m,1000)-0.5_dp)/100.0_dp
  end function

end subroutine


end module
