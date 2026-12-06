module dbns_fields
!
! Purpose:
!   Field arrays of the density-based solver.
!
! Description:
!   Primitive fields follow the freeCappuccino layout: 
!   arrays of length numTotal = numCells+numBoundaryFaces.
!   Positions 1..numCells hold cell-centre values. 
!   Position ijb = iBndValueStart(ib)+i (= numCells + boundary face number)
!   holds the GHOST-CELL state of boundary face iface = startFace(ib)+i: the state "on the other side" of the boundary face,
!   produced by the boundary condition (module dbns_boundary). 
!   In this way a boundary face is treated exactly as an inner face whose neighbour is ijb.
!
!   Note: freeCappuccino gradient routines expect FACE values in the boundary positions; dbns passes them
!   the face value 0.5*(phi(ijp)+phi(ijb)) through a work array (see dbns_residual:primitive_gradients).
!
!   Conservative variables con(nvar,numCells) are the unknowns of the time integration.
!   Reference boundary data (read from the boundary part of 0/U, 0/p, 0/T) are kept in qbnd and Tbnd.
!
use types
use geometry, only: numCells, numTotal, numFaces, numBoundaryFaces, numBoundaries
use dbns_parameters, only: nvar

implicit none

! Primitive variables, cell centres + ghost states [numTotal]
real(dp), dimension(:), allocatable :: den, u, v, w, p, T

! Limited gradients of the primitive variables used for linear reconstruction [3,numTotal]
real(dp), dimension(:,:), allocatable :: dDendxi, dUdxi, dVdxi, dWdxi, dPdxi

! Unlimited gradients of velocity and temperature for viscous fluxes [3,numTotal]
real(dp), dimension(:,:), allocatable :: dUdxiv, dVdxiv, dWdxiv, dTdxi

! Conservative variables and time-integration storage [nvar,numCells]
real(dp), dimension(:,:), allocatable :: con     ! current solution / stage value
real(dp), dimension(:,:), allocatable :: con0    ! solution at time level n
real(dp), dimension(:,:), allocatable :: conk    ! RK4 accumulator
real(dp), dimension(:,:), allocatable :: res     ! residual  R = -sum_f F_f.S_f  (dcon/dt = R/vol)

! Sum over cell faces of (spectral radius)*(face area) - for the explicit time step [numCells]
real(dp), dimension(:), allocatable :: specrad
! Same with the signal speeds of the low-Mach preconditioned system (pseudo-time step) [numCells]
real(dp), dimension(:), allocatable :: specrad_pc

! Dual time stepping: solution at time level n-1, pseudo-time residual [nvar,numCells]
real(dp), dimension(:,:), allocatable :: con_nm1, gres

! Subgrid-scale eddy viscosity [numTotal] (ghost positions: wall -> 0, else copy of the owner)
real(dp), dimension(:), allocatable :: mu_t

! RANS model: k, omega [numTotal] (boundary positions: face values), face mass fluxes [numFaces]
real(dp), dimension(:), allocatable :: tk, tw, mflux

! Reference boundary states (primitive) from the 0/ files, and wall temperature [.,numBoundaryFaces]
real(dp), dimension(:,:), allocatable :: qbnd
real(dp), dimension(:), allocatable :: Tbnd
logical,  dimension(:), allocatable :: isothermal   ! per boundary region: T Dirichlet in 0/T on a wall

! Pressure shock sensor of the limiter damping, sigma^power [numCells]
real(dp), dimension(:), allocatable :: pdamp

! Work array
real(dp), dimension(:), allocatable :: phiw

! Multigrid: agglomerate index of every fine cell on levels 2..mg_levels (for visualisation)
real(dp), dimension(:,:), allocatable :: agg_map

contains


subroutine allocate_dbns_fields
  implicit none

  allocate( den(numTotal), u(numTotal), v(numTotal), w(numTotal), p(numTotal), T(numTotal) )
  allocate( dDendxi(3,numTotal), dUdxi(3,numTotal), dVdxi(3,numTotal), dWdxi(3,numTotal), dPdxi(3,numTotal) )
  allocate( dUdxiv(3,numTotal), dVdxiv(3,numTotal), dWdxiv(3,numTotal), dTdxi(3,numTotal) )
  allocate( con(nvar,numCells), con0(nvar,numCells), res(nvar,numCells), conk(nvar,numCells) )
  allocate( specrad(numCells), specrad_pc(numCells) )
  allocate( con_nm1(nvar,numCells), gres(nvar,numCells), mu_t(numTotal) )
  allocate( qbnd(nvar,numBoundaryFaces), Tbnd(numBoundaryFaces), isothermal(numBoundaries) )
  allocate( phiw(numTotal) )
  allocate( pdamp(numCells) )
  pdamp = 1.0_dp
  allocate( mflux(numFaces) )
  mflux = 0.0_dp

  den = 0.0_dp; u = 0.0_dp; v = 0.0_dp; w = 0.0_dp; p = 0.0_dp; T = 0.0_dp
  dDendxi = 0.0_dp; dUdxi = 0.0_dp; dVdxi = 0.0_dp; dWdxi = 0.0_dp; dPdxi = 0.0_dp
  dUdxiv = 0.0_dp; dVdxiv = 0.0_dp; dWdxiv = 0.0_dp; dTdxi = 0.0_dp
  con = 0.0_dp; con0 = 0.0_dp; res = 0.0_dp; conk = 0.0_dp
  specrad = 0.0_dp; specrad_pc = 0.0_dp
  con_nm1 = 0.0_dp; gres = 0.0_dp; mu_t = 0.0_dp
  qbnd = 0.0_dp; Tbnd = 0.0_dp; isothermal = .false.
  phiw = 0.0_dp

end subroutine


subroutine prim_to_fields(inp, q)
! Store primitive state q into position inp of the field arrays (cell or ghost).
  implicit none
  integer, intent(in) :: inp
  real(dp), intent(in) :: q(nvar)
  den(inp) = q(1)
  u(inp)   = q(2)
  v(inp)   = q(3)
  w(inp)   = q(4)
  p(inp)   = q(5)
end subroutine


pure function fields_to_prim(inp) result(q)
! Primitive state at position inp of the field arrays (cell or ghost).
  implicit none
  integer, intent(in) :: inp
  real(dp) :: q(nvar)
  q = [ den(inp), u(inp), v(inp), w(inp), p(inp) ]
end function

end module dbns_fields
