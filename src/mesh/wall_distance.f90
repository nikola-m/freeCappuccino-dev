module wall_distance

!********************************************************************************************************************************132 
!
!  Purpose: 
!
!    A module containing subroutines that compute cell center distance to the nearest wall.
!
!  Discussion:
!
!    Some turbulence models, such as k-omega SST, use wall distance field, where
!    by wall distance we consider distance to the nearest wall.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
  ! use output, only: vtu_write_scalar_field

  implicit none


  private

  public :: wall_distance_poisson 

contains

subroutine wall_distance_poisson
!
!  Purpose: 
!
!    This subroutine calculates distance to the nearest wall using solution of Poisson equation.
!
!  Discussion:
!
!    The method where Poisson eqn is solved for wall distance is atributed to Brian Spalding.
!    If anyone knows the original reference, please let me know.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
!  Modified:
!   
!    xx/2015
!    12/2020
!
!  Author:
!
!    Nikola Mirkov/Email: largeddysimulation@gmail.com
!
!  Reference:
!
!    Referened on many places, but I'm not sure which one is original.
!
!  Parameters:
!
!    -
!
  use types
  use parameters
  use geometry
  use linear_solvers
  use sparse_matrix
  use gradients, only: grad_gauss

  implicit none

!
! Local variables
!
  integer :: i,ib,iface,ijp,ijb
  integer :: maxiter
  real(dp) :: resn,tolAbs,tolRel
  real(dp) :: are,dfn
  real(dp), dimension(:), allocatable :: q ! Source for the Poisson eqn.
  real(dp), dimension(:), allocatable :: mu
  real(dp), dimension(:), allocatable :: phi
  real(dp), dimension(:,:), allocatable :: dPdxi

  write(*,*) ' '
  write(*,*) ' Computing distance to the nearest wall:'
  write(*,*) ' '

  allocate( q(numCells), mu(numCells), phi(numTotal), dPdxi(3,numTotal) )

  ! Source term
  q = -Vol(1:numCells)

  ! Initialize solution
  phi = 0.0_dp

  !  Coefficient array for Laplacian
  mu = 1.0_dp       

  ! Laplacian operator and BCs         
  call laplacian(mu,phi) 

  ! 'laplacian' imposes the Dirichlet value phi = 0 on EVERY boundary face. The distance to the nearest wall needs it at the walls
  ! only, everywhere else (inlet, outlet, symmetry, and the 'empty' faces of a 2D mesh!) the condition is zero gradient.
  ! With Dirichlet zero on the empty faces of a mesh that is one cell thick in the third direction (dz) the 'wall distance'
  ! saturated at dz/2 - e.g. 0.07 in a channel of height 1, which made the turbulence models that use it (two-layer k-epsilon,
  ! SST blending functions, DDES, Spalart-Allmaras...) see the whole flow as near-wall. The contribution of the non-wall boundary
  ! faces is taken out of the matrix again here.
  do ib=1,numBoundaries

    if ( bctype(ib) == 'wall' .or. bctype(ib) == 'process' ) cycle

    do i=1,nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)

      are = sqrt(arx(iface)**2+ary(iface)**2+arz(iface)**2)
      dfn = ( (xf(iface)-xc(ijp))*arx(iface) + (yf(iface)-yc(ijp))*ary(iface) + (zf(iface)-zc(ijp))*arz(iface) )/are

      a( diag(ijp) ) = a( diag(ijp) ) + mu(ijp)*are/dfn

    enddo

  enddo

  ! We can hardcode these values related to linear solution of the discrete Poisson equation
  maxiter = 500
  tolAbs = 1e-12
  tolRel = 1e-10

  ! Solve linear system of equations
  call csrsolve('iccg', phi, q, resn, maxiter, tolAbs, tolRel, 'Wdis')

  ! Update values at constant gradient bc faces - we need these values for correct gradients

  do ib=1,numBoundaries

    if ( bctype(ib) /= 'wall' .and. bctype(ib) /= 'process' ) then
    ! All other boundary faces besides wall which has to be zero (process faces keep the halo cell values).

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i

        phi(ijb) = phi(ijp)

      enddo

    endif
  enddo


  ! Gradient of solution field stored in phi:
  call grad_gauss(phi,dPdxi)

  ! Wall distance computation from Poisson eq. solution stored in pp:
  wallDistance(1:numCells) = &
       -sqrt(  dPdxi(1,1:numCells)**2+dPdxi(2,1:numCells)**2+dPdxi(3,1:numCells)**2 ) + &
        sqrt(  dPdxi(1,1:numCells)**2+dPdxi(2,1:numCells)**2+dPdxi(3,1:numCells)**2 + 2*phi(1:numCells) )


  deallocate(phi,dPdxi,mu,q)

  ! open(unit=8, file='wall_distance.vtu')
  ! rewind 8
  ! call vtu_write_scalar_field ( 8, 'wall_dist', wallDistance )
  ! close(8)

end subroutine

end module




