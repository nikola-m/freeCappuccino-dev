module node_interpolation

!********************************************************************************************************************************132 
!
!  Purpose: 
!
!    Functions for field interpolation from cell centers to nodes.
!
!  Discussion:
!
!    There are various ways to interpolate to a mesh node(vertex) from surrounding cells. 
!    One of the ways is inverse distace weighted interpolation, commonly used in CFD.
!    This is iportant for e.g. postprocessing, when values are interpolated to nodes
!    for visualisation in Paraview.
!
!    At the moment we have two options:
!      1) inverse distance weights, c2n = 'ids'
!      2) pseudo laplacian weights, c2n = 'psl' 
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
  use types
  use geometry, only: numTotal,numCells,numNodes,numFaces,numInnerFaces,owner,neighbour,xc,yc,zc,xf,yf,zf,x,y,z,node,nnodes,tiny
  use mpi_module, only: parallel, isproc, fine_halo, allgather_real, par_sum

  implicit none



  integer :: nCellToNode, nFaceToNode

  real(dp), dimension(:), allocatable, save :: wCellToNode,wFaceToNode

  ! Parallel run (domain decomposition). A 'process' face is an inner face of the undecomposed mesh: each of the two processes
  ! contributes the weight of its own cell (wProcToNode, order: process faces, nodes of the face). The nodes that belong to
  ! 'process' faces are shared by processes: sums over the cells around such a node are completed by a reduction over all
  ! processes, on the list of the shared nodes (ishare = index on the list, 0 if the node is not shared). That makes the nodal
  ! values equal to those of the serial run. nodeBnd: the node belongs to a face of a physical boundary patch (on any process).
  integer :: nProcToNode = 0, nShared = 0
  logical :: hasproc = .false.
  real(dp), dimension(:), allocatable, save :: wProcToNode
  integer,  dimension(:), allocatable, save :: ishare
  logical,  dimension(:), allocatable, save :: nodeBnd

  character( len=3 ) :: c2n = 'psl'  ! Cell-to-node method: 'ids', 'psl'

  private 

  public :: c2n ! param
  public :: set_interpolation_weights, interpolate_to_nodes 


contains


subroutine set_interpolation_weights
!
!  Purpose: 
!  
!   Driver subroutine for cell-to-node interpolation weights calculation.
!
!  Discussion:
!
!   At the moment we have two options:
!     1) inverse distance weights
!     2) pseudo laplacian weights
!
  ! integer :: i

  call setup_shared_nodes

  if (c2n == 'ids') then
    call weights_inverse_distance

  elseif (c2n == 'psl') then
    call weights_pseudolaplacian

  else

    write(*,*) " "
    write(*,*) "  Unknown method for cell to node interpolation!"
    write(*,*) "  => Setting default: inverse distance interpolation."
    call weights_inverse_distance

  endif 

  write(*,*) " "
  write(*,'(2a)') "  Cell-to-node interpolation weights are set. Method: ",c2n

  ! do i=1,nFaceToNode
  !   write(*,*) wFaceToNode(i)
  ! enddo
  ! stop


end subroutine





logical function skipface( iface )
!
! Boundary face iface (numInnerFaces < iface <= numFaces) is on a 'process' patch
!
  implicit none
  integer, intent(in) :: iface
  skipface = .false.
  if( hasproc ) skipface = isproc( iface-numInnerFaces )
end function


pure logical function before( x1, y1, z1, x2, y2, z2 )
!
! Lexicographic order of two points
!
  implicit none
  real(dp), intent(in) :: x1, y1, z1, x2, y2, z2
  if( x1 /= x2 ) then
    before = x1 < x2
  elseif( y1 /= y2 ) then
    before = y1 < y2
  else
    before = z1 < z2
  endif
end function


subroutine setup_shared_nodes
!
! Parallel run: the list of nodes that belong to 'process' faces, the same on every process (sorted by coordinates, duplicates
! merged), and the index on the list of every local node. In a serial run nothing is done.
!
  implicit none

  integer :: i, k, iface, ino, nl, ng, nu, lo, hi, mid, itmp
  logical, dimension(:), allocatable :: flag
  real(dp), dimension(:), allocatable :: sendbuf, recvbuf, sx, sy, sz
  integer, dimension(:), allocatable :: idx

  hasproc = fine_halo%n > 0
  nShared = 0

  if( allocated(ishare) ) deallocate( ishare )
  if( allocated(nodeBnd) ) deallocate( nodeBnd )
  allocate( ishare(numNodes), nodeBnd(numNodes) )
  ishare = 0
  nodeBnd = .false.

  allocate( flag(numNodes) )
  flag = .false.
  do iface=numInnerFaces+1,numFaces
    do k=1,nnodes(iface)
      ino = node(k,iface)
      if( skipface(iface) ) then
        flag(ino) = .true.
      else
        nodeBnd(ino) = .true.
      endif
    enddo
  enddo

  if( .not. parallel ) then
    deallocate( flag )
    return
  endif

  nl = count( flag )
  allocate( sendbuf(max(3*nl,1)) )
  k = 0
  do ino=1,numNodes
    if( flag(ino) ) then
      sendbuf(3*k+1) = x(ino);  sendbuf(3*k+2) = y(ino);  sendbuf(3*k+3) = z(ino)
      k = k + 1
    endif
  enddo
  call allgather_real( 3*nl, sendbuf, ng, recvbuf )
  ng = ng/3

  ! Index sort by coordinates (heap sort)
  allocate( idx(max(ng,1)) )
  do i=1,ng
    idx(i) = i
  enddo
  do i=ng/2,1,-1
    call sift( i, ng )
  enddo
  do i=ng,2,-1
    itmp = idx(1); idx(1) = idx(i); idx(i) = itmp
    call sift( 1, i-1 )
  enddo

  ! Merge duplicates
  allocate( sx(max(ng,1)), sy(max(ng,1)), sz(max(ng,1)) )
  nu = 0
  do i=1,ng
    k = idx(i)
    if( nu > 0 ) then
      if( recvbuf(3*(k-1)+1) == sx(nu) .and. recvbuf(3*(k-1)+2) == sy(nu) .and. recvbuf(3*(k-1)+3) == sz(nu) ) cycle
    endif
    nu = nu + 1
    sx(nu) = recvbuf(3*(k-1)+1);  sy(nu) = recvbuf(3*(k-1)+2);  sz(nu) = recvbuf(3*(k-1)+3)
  enddo
  nShared = nu

  ! Index of the local nodes on the list (bisection on the exact coordinates)
  do ino=1,numNodes
    if( .not. flag(ino) ) cycle
    lo = 1
    hi = nShared
    do while( lo <= hi )
      mid = (lo+hi)/2
      if( sx(mid) == x(ino) .and. sy(mid) == y(ino) .and. sz(mid) == z(ino) ) then
        ishare(ino) = mid
        exit
      elseif( before( sx(mid), sy(mid), sz(mid), x(ino), y(ino), z(ino) ) ) then
        lo = mid + 1
      else
        hi = mid - 1
      endif
    enddo
    if( ishare(ino) == 0 ) then
      write(*,'(a)') '  node_interpolation: a node of a process face is not found on the list of shared nodes.'
      stop
    endif
  enddo

  ! A node is a boundary node if it belongs to a physical boundary face on any process
  call reduce_shared_flag( nodeBnd )

  deallocate( flag, sendbuf, recvbuf, idx, sx, sy, sz )

contains

  logical function lessp( ia, ib )
    ! point ia of the gathered list is before point ib
    integer, intent(in) :: ia, ib
    lessp = before( recvbuf(3*(ia-1)+1), recvbuf(3*(ia-1)+2), recvbuf(3*(ia-1)+3), &
                    recvbuf(3*(ib-1)+1), recvbuf(3*(ib-1)+2), recvbuf(3*(ib-1)+3) )
  end function

  subroutine sift( istart, iend )
    integer, intent(in) :: istart, iend
    integer :: root, child, tmp
    root = istart
    do while( 2*root <= iend )
      child = 2*root
      if( child < iend ) then
        if( lessp( idx(child), idx(child+1) ) ) child = child + 1
      endif
      if( lessp( idx(root), idx(child) ) ) then
        tmp = idx(root); idx(root) = idx(child); idx(child) = tmp
        root = child
      else
        return
      endif
    enddo
  end subroutine sift

end subroutine setup_shared_nodes


subroutine reduce_shared( nv, a )
!
! Sum over processes of the node values a(1:nv,ino) on the shared nodes. Collective: call on every process.
!
  implicit none
  integer, intent(in) :: nv
  real(dp), dimension(nv,numNodes), intent(inout) :: a
  real(dp), dimension(:,:), allocatable :: s
  real(dp), dimension(:), allocatable :: t
  integer :: ino

  if( nShared == 0 ) return

  allocate( s(nv,nShared) )
  s = 0.0_dp
  do ino=1,numNodes
    if( ishare(ino) > 0 ) s(:,ishare(ino)) = a(:,ino)
  enddo
  allocate( t(nv*nShared) )
  t = par_sum( reshape( s, [nv*nShared] ) )
  s = reshape( t, [nv,nShared] )
  do ino=1,numNodes
    if( ishare(ino) > 0 ) a(:,ino) = s(:,ishare(ino))
  enddo
  deallocate( s, t )

end subroutine


subroutine reduce_shared1( a )
  implicit none
  real(dp), dimension(numNodes), intent(inout) :: a
  real(dp), dimension(:,:), allocatable :: w
  if( nShared == 0 ) return
  allocate( w(1,numNodes) )
  w(1,:) = a
  call reduce_shared( 1, w )
  a = w(1,:)
  deallocate( w )
end subroutine


subroutine reduce_shared_flag( f )
  implicit none
  logical, dimension(numNodes), intent(inout) :: f
  real(dp), dimension(:), allocatable :: a
  if( nShared == 0 ) return
  allocate( a(numNodes) )
  a = 0.0_dp
  where( f ) a = 1.0_dp
  call reduce_shared1( a )
  f = a > 0.5_dp
  deallocate( a )
end subroutine


subroutine weights_inverse_distance
!
!  Purpose: 
!
!    Computes weights for interpolation from surrounding cells and boundary faces.
!    It allocates and sets values for module private arrays wCellToNode and wFaceToNode.
!
!  Discussion:
!
!    The implementation uses inverse distance weights for interpolation.
!    Weights are calculated as: wi = li/lsum 
!    (inverse distance from cell to node )/ (sum of inverse distances from all surrounding cells to this node)
!
!    Parallel run: the sums at the nodes shared by processes are completed by reduce_shared.
!
  implicit none

  integer :: i,k,ijp,ijn,ino,iface
  real(dp) :: dcp
  real(dp), dimension(:), allocatable :: dsum

  allocate( dsum(numNodes) )

  dsum = 0.0_dp ! Initialize sum of cell-to-node distances

  nCellToNode = 0
  nProcToNode = 0

  do iface=1,numInnerFaces

    ijp = owner(iface)
    ijn = neighbour(iface)

    do k=1,nnodes(iface)

      ino = node(k,iface)

      ! Owner cell center to node
      dcp = sqrt( ( xc(ijp)-x(ino) )**2 + ( yc(ijp)-y(ino) )**2 + ( zc(ijp)-z(ino) )**2 )
      dsum( ino ) =  dsum( ino ) + 1./dcp 
      nCellToNode = nCellToNode + 1

      ! Neighbor cell center to node
      dcp = sqrt( ( xc(ijn)-x(ino) )**2 + ( yc(ijn)-y(ino) )**2 + ( zc(ijn)-z(ino) )**2 )
      dsum( ino ) =  dsum( ino ) + 1./dcp 
      nCellToNode = nCellToNode + 1

    enddo
  
  enddo 

  ! Process faces: own cell only
  if( hasproc ) then
    do iface=numInnerFaces+1,numFaces
      if( .not. skipface(iface) ) cycle
      ijp = owner(iface)
      do k=1,nnodes(iface)
        ino = node(k,iface)
        dcp = sqrt( ( xc(ijp)-x(ino) )**2 + ( yc(ijp)-y(ino) )**2 + ( zc(ijp)-z(ino) )**2 )
        dsum( ino ) =  dsum( ino ) + 1./dcp 
        nProcToNode = nProcToNode + 1
      enddo
    enddo
  endif

  call reduce_shared1( dsum )

  allocate( wCellToNode( nCellToNode ), wProcToNode( nProcToNode ) )
  wCellToNode = 0.
  wProcToNode = 0.

  i = 0

  do iface=1,numInnerFaces

    ijp = owner(iface)
    ijn = neighbour(iface)

    do k=1,nnodes(iface)

      ino = node(k,iface)

      dcp = sqrt( ( xc(ijp)-x(ino) )**2 + ( yc(ijp)-y(ino) )**2 + ( zc(ijp)-z(ino) )**2 )
      i = i + 1
      wCellToNode(i) = 1. / ( dcp*dsum(ino) ) 

      dcp = sqrt( ( xc(ijn)-x(ino) )**2 + ( yc(ijn)-y(ino) )**2 + ( zc(ijn)-z(ino) )**2 )
      i = i + 1
      wCellToNode(i) = 1. / ( dcp*dsum(ino) ) 

    enddo
  
  enddo 

  if( hasproc ) then
    i = 0
    do iface=numInnerFaces+1,numFaces
      if( .not. skipface(iface) ) cycle
      ijp = owner(iface)
      do k=1,nnodes(iface)
        ino = node(k,iface)
        dcp = sqrt( ( xc(ijp)-x(ino) )**2 + ( yc(ijp)-y(ino) )**2 + ( zc(ijp)-z(ino) )**2 )
        i = i + 1
        wProcToNode(i) = 1. / ( dcp*dsum(ino) ) 
      enddo
    enddo
  endif

  !
  ! Boundary faces loop (physical boundaries only)
  !
  nFaceToNode = 0

  dsum = 0.0_dp ! clean arrays becasue we have contaminated some nodes that are on the boundary - from inner faces that touch boundary

  do iface=numInnerFaces+1,numFaces

    if( skipface(iface) ) cycle

    do k=1,nnodes(iface)

      ino = node(k,iface)

      ! Face center to node
      dcp = sqrt( ( xf(iface)-x(ino) )**2 + ( yf(iface)-y(ino) )**2 + ( zf(iface)-z(ino) )**2 )
      dsum( ino ) =  dsum( ino ) + 1./dcp 
      nFaceToNode = nFaceToNode + 1

    enddo

  enddo

  call reduce_shared1( dsum )

  allocate( wFaceToNode( nFaceToNode ) )

  wFaceToNode = 0.

  i = 0

  do iface=numInnerFaces+1,numFaces

    if( skipface(iface) ) cycle

    do k=1,nnodes(iface)

      ino = node(k,iface)

      dcp = sqrt( ( xf(iface)-x(ino) )**2 + ( yf(iface)-y(ino) )**2 + ( zf(iface)-z(ino) )**2 )
      i = i + 1
      wFaceToNode(i) = 1. / ( dcp*dsum(ino) ) 

    end do

  enddo

  deallocate(dsum)

end subroutine




subroutine weights_pseudolaplacian
!
! Purpose:
! Calculating weights for cell center to cell node weighted interpolation
! used for e.g. Gauss Node based gradients or for post processing.
!
! Description:
! Implementation based on pseudo_laplacian weighted interpolation method,
! proposed by Holmes and Connell, which is 2nd order accurate on unstructured meshes.
!
!  Reference:
!
!    Holmes and Conell 
!
!  Parallel run: the nodal sums (r, I) and the sums of weights at the nodes shared by processes are completed by reduce_shared.
!
  implicit none

  integer :: i,k,ijp,ijn,ino,iface
  real(dp),dimension(:), allocatable :: rx,ry,rz,ixx,iyy,izz,ixy,ixz,iyz,cnt,wsum
  real(dp) , parameter :: one = 1.0_dp

  allocate( rx(numNodes),ry(numNodes),rz(numNodes) )
  allocate( ixx(numNodes),iyy(numNodes),izz(numNodes) )
  allocate( ixy(numNodes),ixz(numNodes),iyz(numNodes), cnt(numNodes) )
  allocate( wsum( numNodes ) ) 

  rx = 0.
  ry = 0.
  rz = 0.
  ixx = 0.
  iyy = 0.
  izz = 0.
  ixy = 0.
  ixz = 0. 
  iyz = 0.
  cnt = 0.

  nCellToNode = 0
  nProcToNode = 0

  do iface=1,numInnerFaces

    ijp = owner(iface)
    ijn = neighbour(iface)

    do k=1,nnodes(iface)

      ino = node(k,iface)

      call accumulate( ino, xc(ijp), yc(ijp), zc(ijp) )
      nCellToNode = nCellToNode + 1

      call accumulate( ino, xc(ijn), yc(ijn), zc(ijn) )
      nCellToNode = nCellToNode + 1

    enddo
  
  enddo 

  ! Process faces: own cell only
  if( hasproc ) then
    do iface=numInnerFaces+1,numFaces
      if( .not. skipface(iface) ) cycle
      ijp = owner(iface)
      do k=1,nnodes(iface)
        ino = node(k,iface)
        call accumulate( ino, xc(ijp), yc(ijp), zc(ijp) )
        nProcToNode = nProcToNode + 1
      enddo
    enddo
  endif

  call reduce_sums

  allocate( wCellToNode( nCellToNode ), wProcToNode( nProcToNode ) )
  wProcToNode = 0.

  i = 0

  do iface=1,numInnerFaces

    ijp = owner(iface)
    ijn = neighbour(iface)

    do k=1,nnodes(iface)

      ino = node(k,iface)

      i = i + 1
      wCellToNode(i) = pslweight( ino, xc(ijp), yc(ijp), zc(ijp) )

      i = i + 1
      wCellToNode(i) = pslweight( ino, xc(ijn), yc(ijn), zc(ijn) )

    enddo
  
  enddo 

  if( hasproc ) then
    i = 0
    do iface=numInnerFaces+1,numFaces
      if( .not. skipface(iface) ) cycle
      ijp = owner(iface)
      do k=1,nnodes(iface)
        ino = node(k,iface)
        i = i + 1
        wProcToNode(i) = pslweight( ino, xc(ijp), yc(ijp), zc(ijp) )
      enddo
    enddo
  endif

  !
  ! Accumulate sum of weights for a node
  ! 
  wSum = 0.

  i = 0

  do iface=1,numInnerFaces

    do k=1,nnodes(iface)

      ino = node(k,iface)

      i = i + 1
      wSum(ino) = wSum(ino) + wCellToNode(i) 

      i = i + 1
      wSum(ino) = wSum(ino) + wCellToNode(i) 

    enddo
    
  enddo 

  if( hasproc ) then
    i = 0
    do iface=numInnerFaces+1,numFaces
      if( .not. skipface(iface) ) cycle
      do k=1,nnodes(iface)
        ino = node(k,iface)
        i = i + 1
        wSum(ino) = wSum(ino) + wProcToNode(i) 
      enddo
    enddo
  endif

  call reduce_shared1( wSum )

  !
  ! wi/sum_i weights as in Rausch Batina Yang, NASA TM 104039, Fig.1
  !
  i = 0

  do iface=1,numInnerFaces

    do k=1,nnodes(iface)

      ino = node(k,iface)

      i = i + 1
      wCellToNode(i) =  wCellToNode(i) / wSum(ino)

      i = i + 1
      wCellToNode(i) = wCellToNode(i) / wSum(ino)

    enddo
    
  enddo 

  if( hasproc ) then
    i = 0
    do iface=numInnerFaces+1,numFaces
      if( .not. skipface(iface) ) cycle
      do k=1,nnodes(iface)
        ino = node(k,iface)
        i = i + 1
        wProcToNode(i) = wProcToNode(i) / wSum(ino)
      enddo
    enddo
  endif

  !
  ! Boundary faces loop (physical boundaries only)
  !
  rx = 0.
  ry = 0.
  rz = 0.
  ixx = 0.
  iyy = 0.
  izz = 0.
  ixy = 0.
  ixz = 0. 
  iyz = 0.
  cnt = 0.

  nFaceToNode = 0

  do iface=numInnerFaces+1,numFaces

    if( skipface(iface) ) cycle

    do k=1,nnodes(iface)

      ino = node(k,iface)

      ! Face center to node
      call accumulate( ino, xf(iface), yf(iface), zf(iface) )
      nFaceToNode = nFaceToNode + 1

    enddo

  enddo

  call reduce_sums

  allocate( wFaceToNode( nFaceToNode ) )

  wFaceToNode = 0.

  i = 0

  do iface=numInnerFaces+1,numFaces

    if( skipface(iface) ) cycle

    do k=1,nnodes(iface)

      ino = node(k,iface)

      ! Face center to node
      i = i + 1
      wFaceToNode(i) = pslweight( ino, xf(iface), yf(iface), zf(iface) )

    end do

  enddo

  !
  ! Accumulate sum weights at boundary nodes
  !
  wSum = 0. ! clean

  i = 0

  do iface=numInnerFaces+1,numFaces

    if( skipface(iface) ) cycle

    do k=1,nnodes(iface)

      ino = node(k,iface)

      i = i + 1
      wSum(ino) = wSum(ino) + wFaceToNode(i) 

    end do

  enddo

  call reduce_shared1( wSum )

  i = 0

  do iface=numInnerFaces+1,numFaces

    if( skipface(iface) ) cycle

    do k=1,nnodes(iface)

      ino = node(k,iface)

      i = i + 1
      wFaceToNode(i) = wFaceToNode(i) / wSum(ino)  

    end do

  enddo


  deallocate( rx,ry,rz )
  deallocate( ixx,iyy,izz )
  deallocate( ixy,ixz,iyz,cnt )
  deallocate( wsum )

contains

  subroutine accumulate( ino, xp, yp, zp )
    ! Add the point (xp,yp,zp) to the sums at the node ino
    integer, intent(in) :: ino
    real(dp), intent(in) :: xp, yp, zp

    rx( ino ) = rx( ino ) + ( xp - x( ino ) )
    ry( ino ) = ry( ino ) + ( yp - y( ino ) )
    rz( ino ) = rz( ino ) + ( zp - z( ino ) )

    ixx( ino ) = ixx( ino ) + ( xp - x( ino ) )**2
    iyy( ino ) = iyy( ino ) + ( yp - y( ino ) )**2
    izz( ino ) = izz( ino ) + ( zp - z( ino ) )**2

    ixy( ino ) = ixy( ino ) + ( xp - x( ino ) )*( yp - y( ino ) )
    ixz( ino ) = ixz( ino ) + ( xp - x( ino ) )*( zp - z( ino ) )
    iyz( ino ) = iyz( ino ) + ( yp - y( ino ) )*( zp - z( ino ) )

    cnt( ino ) = cnt( ino ) + 1.0_dp
  end subroutine

  subroutine reduce_sums
    ! Parallel run: complete the nodal sums on the shared nodes
    real(dp), dimension(:,:), allocatable :: a
    if( nShared == 0 ) return
    allocate( a(10,numNodes) )
    a(1,:) = rx;  a(2,:) = ry;  a(3,:) = rz
    a(4,:) = ixx; a(5,:) = iyy; a(6,:) = izz
    a(7,:) = ixy; a(8,:) = ixz; a(9,:) = iyz; a(10,:) = cnt
    call reduce_shared( 10, a )
    rx = a(1,:);  ry = a(2,:);  rz = a(3,:)
    ixx = a(4,:); iyy = a(5,:); izz = a(6,:)
    ixy = a(7,:); ixz = a(8,:); iyz = a(9,:); cnt = a(10,:)
    deallocate( a )
  end subroutine

  real(dp) function pslweight( ino, xp, yp, zp )
    ! Pseudo-Laplacian weight of the point (xp,yp,zp) for the node ino
    integer, intent(in) :: ino
    real(dp), intent(in) :: xp, yp, zp
    real(dp) :: D,lamx,lamy,lamz

    D = ixx(ino)*(iyy(ino)*izz(ino)-iyz(ino)**2) &
       -ixy(ino)*(ixy(ino)*izz(ino)-ixz(ino)*iyz(ino)) &
       +ixz(ino)*(ixy(ino)*iyz(ino)-iyy(ino)*ixz(ino)) + tiny
    
    lamx = (-rx(ino)*(ixx(ino)*izz(ino)-iyz(ino)**2) & 
           + ry(ino)*(ixy(ino)*izz(ino)-ixz(ino)*iyz(ino)) &
           - rz(ino)*(ixy(ino)*iyz(ino)-iyy(ino)*ixz(ino)) ) / D

    lamy = ( rx(ino)*(ixy(ino)*izz(ino)-ixz(ino)*iyz(ino)) &
           - ry(ino)*(ixx(ino)*izz(ino)-ixz(ino)**2)  &
           + rz(ino)*(ixx(ino)*iyz(ino)-ixy(ino)*ixz(ino)) ) / D
    
    lamz = (-rx(ino)*(ixy(ino)*iyz(ino)-iyy(ino)*ixz(ino)) &
           + ry(ino)*(ixx(ino)*iyz(ino)-ixy(ino)*ixz(ino)) &
           - rz(ino)*(ixx(ino)*iyy(ino)-ixy(ino)**2)  ) / D

    ! The raw weights of the points around the node sum to cnt + lambda.r. When that sum vanishes (e.g. a corner node of a
    ! Cartesian mesh, which has only three face points around it) all weights are zero and the normalisation by the sum of
    ! weights is 0/0: such a node is interpolated with inverse distance weights.
    if( abs( cnt(ino) + lamx*rx(ino) + lamy*ry(ino) + lamz*rz(ino) ) < 1e-6_dp*cnt(ino) ) then
      pslweight = 1.0_dp / sqrt( ( xp - x(ino) )**2 + ( yp - y(ino) )**2 + ( zp - z(ino) )**2 + tiny )
      return
    endif

    pslweight = 1.0_dp + lamx*( xp - x( ino ) ) &
                       + lamy*( yp - y( ino ) ) &
                       + lamz*( zp - z( ino ) )

    pslweight = min( abs( pslweight ), one)
  end function

end subroutine



subroutine interpolate_to_nodes(phiC, phiN)
!
!  Purpose: 
!
!    Performs interpolation from cells and boundary faces to node.
!
!  Discussion:
!
!    This is general procedure in the sense that it doesn't matter how you set weights,
!    inverse distance weighted or pseudo laplacian.
!
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
!  Modified:
!
!    Aug 10th, 2022.
!
!  Author:
!
!    Nikola Mirkov/Email: largeddysimulation@gmail.com
!
!  Reference:
!
!    -
!
!  Parameters:
!
!    Input, real(dp), phiC( numTotal ), Field variable which we interpolate to nodes.
!    Output, real(dp), phiN( numNodes ), nodal, interpolated, values of the field.
!

  implicit none

!
! Parameters
!
  real(dp), dimension(numTotal), intent(in) :: phiC
  real(dp), dimension(numNodes), intent(inout) :: phiN
!
! Local variables
!
  integer :: i,k,ib,ijp,ijn,ino,iface
  real(dp), dimension(:), allocatable :: phiB


phiN = 0.

i = 0

do iface=1,numInnerFaces

  ijp = owner(iface)
  ijn = neighbour(iface)

  do k=1,nnodes(iface)

    ino = node(k,iface) !\\ true global index of the node

    i = i + 1

    phiN(ino) = phiN(ino) + wCellToNode(i)*phiC(ijp)

    i = i + 1

    phiN(ino) = phiN(ino) + wCellToNode(i)*phiC(ijn)


  enddo
  
enddo 

! Process faces (parallel run): own cell of the face
if( hasproc ) then
  i = 0
  do iface=numInnerFaces+1,numFaces
    if( .not. skipface(iface) ) cycle
    ijp = owner(iface)
    do k=1,nnodes(iface)
      ino = node(k,iface)
      i = i + 1
      phiN(ino) = phiN(ino) + wProcToNode(i)*phiC(ijp)
    enddo
  enddo
endif

! Nodes of the physical boundary: the value is interpolated from the boundary faces only.
allocate( phiB(numNodes) )
phiB = 0.

i = 0

do iface=numInnerFaces+1,numFaces

  if( skipface(iface) ) cycle

  ib = numCells+(iface-numInnerFaces) ! \\ boundary values are from [numCells+1 : numTotal]; (iface-numInnerFaces) is a boundary face.

  do k=1,nnodes(iface)

    ino = node(k,iface) !\\ true global index of the node

    i = i + 1

    phiB(ino) = phiB(ino) + wFaceToNode(i)*phiC(ib)

  end do

enddo

! Parallel run: complete the sums at the nodes shared by processes
call reduce_shared1( phiN )
call reduce_shared1( phiB )

do ino=1,numNodes
  if( nodeBnd(ino) ) phiN(ino) = phiB(ino)
enddo

deallocate( phiB )

end subroutine



end module