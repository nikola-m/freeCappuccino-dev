module refinement_tree
!
! Purpose:
!   Refinement tree (REFTREE) for adaptive mesh refinement of polyhedral meshes.
!
! Description:
!   The tree follows the idea of W.F. Mitchell: every cell of the initial (coarse) mesh is the root of a
!   binary tree. Refining a cell means bisecting it by a plane, which turns a leaf of the tree into an
!   internal node with two new leaves. Coarsening is the inverse operation: two sibling leaves are merged
!   back into their parent. The leaves of the tree are the cells of the current mesh.
!
!   Binary bisection is used because it is independent of the cell shape (any polyhedron can be cut by a plane)
!   and it gives anisotropic refinement for free: one bisection halves a cell in one direction only,
!   isotropic refinement of a hexahedron is a sequence of three bisections.
!
!   Each tree node stores only:
!     parent, two children, level (depth from the root), and the cutting plane  n.x = d  of an internal node.
!   That is 8 integers/reals per node, no pointers or per-node allocations, so the memory cost is about
!   48 bytes per node and a tree can be copied, written to a file and read back cheaply.
!   The cutting planes make the tree a complete description of the refinement: the refined mesh is obtained
!   by replaying the cuts, in node order, on the initial mesh (see module mesh_cutter and amr).
!
!   For parallel runs the tree gives a partitioning method (Mitchell's refinement-tree partitioning, RTK):
!   leaves are numbered by a depth-first traversal of the trees, with the roots visited along a space filling
!   curve (here Morton order). Cutting this one-dimensional list of leaves into pieces of equal weight gives
!   partitions that are compact, and a refinement or coarsening moves only the cut points.
!
! Reference:
!   W.F. Mitchell, A refinement-tree based partitioning method for dynamic load balancing with adaptively
!   refined grids, J. Parallel Distrib. Comput. 67 (2007) 417-429.
!
! Licensing:
!   This code is distributed under the GNU GPL license.
!
  use types

  implicit none

  private

  ! The refinement tree. Nodes 1..nRoots are the roots (cells of the initial mesh) and are never removed.
  ! Removed nodes are flagged by level = -1 and disappear from the arrays at reftree_compact.
  type, public :: reftree_type
    integer :: nRoots = 0                                 ! number of root nodes = cells of the initial mesh
    integer :: nNodes = 0                                 ! number of nodes in use (live and flagged as removed)
    integer :: nLeaves = 0                                ! number of leaves = cells of the current mesh
    integer :: maxLevel = 0                               ! deepest level of live nodes
    integer, dimension(:), allocatable :: parent          ! parent node, 0 for a root
    integer, dimension(:,:), allocatable :: child         ! (2,node) children, 0 for a leaf
    integer, dimension(:), allocatable :: level           ! depth in the tree, -1 for a removed node
    integer, dimension(:), allocatable :: rootOrder       ! order of roots in traversal (space filling curve)
    real(dp), dimension(:,:), allocatable :: plane        ! (4,node) cutting plane nx*x+ny*y+nz*z = d of internal node
  end type

  public :: reftree_init, reftree_destroy
  public :: reftree_bisect, reftree_collapse, reftree_compact
  public :: reftree_is_leaf, reftree_is_live
  public :: reftree_leaves, reftree_subtree_leaves, reftree_find_leaf_ancestor
  public :: reftree_partition
  public :: reftree_sfc_order
  public :: reftree_write, reftree_read
  public :: reftree_memory
  public :: sort_keys

contains


subroutine reftree_init(tree,nRoots,capacity)
!
! Purpose:
!   Creates a tree of nRoots roots. Roots are visited in the order 1..nRoots until reftree_sfc_order is used.
!
  implicit none
  type(reftree_type), intent(inout) :: tree
  integer, intent(in) :: nRoots
  integer, intent(in), optional :: capacity

  integer :: i,cap

  call reftree_destroy( tree )

  cap = 2*nRoots+16
  if( present(capacity) ) cap = max( cap, capacity )

  allocate( tree%parent(cap) )
  allocate( tree%child(2,cap) )
  allocate( tree%level(cap) )
  allocate( tree%plane(4,cap) )
  allocate( tree%rootOrder(nRoots) )

  tree%parent = 0
  tree%child = 0
  tree%level = -1
  tree%plane = 0.0_dp

  do i=1,nRoots
    tree%level(i) = 0
    tree%rootOrder(i) = i
  enddo

  tree%nRoots = nRoots
  tree%nNodes = nRoots
  tree%nLeaves = nRoots
  tree%maxLevel = 0

end subroutine


subroutine reftree_destroy(tree)
  implicit none
  type(reftree_type), intent(inout) :: tree

  if( allocated(tree%parent) ) deallocate( tree%parent )
  if( allocated(tree%child) ) deallocate( tree%child )
  if( allocated(tree%level) ) deallocate( tree%level )
  if( allocated(tree%plane) ) deallocate( tree%plane )
  if( allocated(tree%rootOrder) ) deallocate( tree%rootOrder )

  tree%nRoots = 0
  tree%nNodes = 0
  tree%nLeaves = 0
  tree%maxLevel = 0

end subroutine


subroutine reftree_grow(tree)
!
! Purpose:
!   Doubles the capacity of the node arrays.
!
  implicit none
  type(reftree_type), intent(inout) :: tree

  integer :: cap
  integer, dimension(:), allocatable :: itmp
  integer, dimension(:,:), allocatable :: i2tmp
  real(dp), dimension(:,:), allocatable :: rtmp

  cap = size( tree%parent )

  allocate( itmp(2*cap) )
  itmp = 0
  itmp(1:cap) = tree%parent
  call move_alloc( itmp, tree%parent )

  allocate( itmp(2*cap) )
  itmp = -1
  itmp(1:cap) = tree%level
  call move_alloc( itmp, tree%level )

  allocate( i2tmp(2,2*cap) )
  i2tmp = 0
  i2tmp(:,1:cap) = tree%child
  call move_alloc( i2tmp, tree%child )

  allocate( rtmp(4,2*cap) )
  rtmp = 0.0_dp
  rtmp(:,1:cap) = tree%plane
  call move_alloc( rtmp, tree%plane )

end subroutine


pure logical function reftree_is_live(tree,node)
  implicit none
  type(reftree_type), intent(in) :: tree
  integer, intent(in) :: node

  reftree_is_live = ( node >= 1 .and. node <= tree%nNodes )
  if( reftree_is_live ) reftree_is_live = ( tree%level(node) >= 0 )

end function


pure logical function reftree_is_leaf(tree,node)
  implicit none
  type(reftree_type), intent(in) :: tree
  integer, intent(in) :: node

  reftree_is_leaf = ( tree%level(node) >= 0 .and. tree%child(1,node) == 0 )

end function


subroutine reftree_bisect(tree,node,nx,ny,nz,d,c1,c2)
!
! Purpose:
!   Turns the leaf 'node' into an internal node cut by the plane nx*x+ny*y+nz*z = d (unit normal n).
!   The first child c1 is the part of the cell on the negative side of the plane, c2 on the positive side.
!
  implicit none
  type(reftree_type), intent(inout) :: tree
  integer, intent(in) :: node
  real(dp), intent(in) :: nx,ny,nz,d
  integer, intent(out) :: c1,c2

  if( .not. reftree_is_leaf(tree,node) ) then
    write(*,'(a,i0,a)') ' reftree_bisect: node ',node,' is not a leaf!'
    stop
  endif

  do while( tree%nNodes+2 > size(tree%parent) )
    call reftree_grow( tree )
  enddo

  c1 = tree%nNodes + 1
  c2 = tree%nNodes + 2
  tree%nNodes = tree%nNodes + 2

  tree%parent(c1) = node
  tree%parent(c2) = node
  tree%child(:,c1) = 0
  tree%child(:,c2) = 0
  tree%level(c1) = tree%level(node) + 1
  tree%level(c2) = tree%level(node) + 1

  tree%child(1,node) = c1
  tree%child(2,node) = c2
  tree%plane(:,node) = [ nx, ny, nz, d ]

  tree%nLeaves = tree%nLeaves + 1
  tree%maxLevel = max( tree%maxLevel, tree%level(c1) )

end subroutine


subroutine reftree_collapse(tree,node,ok)
!
! Purpose:
!   Merges the two children of 'node' back into it (coarsening). It is possible only if both children are
!   leaves, otherwise ok = .false. and nothing is changed. The children are flagged as removed.
!
  implicit none
  type(reftree_type), intent(inout) :: tree
  integer, intent(in) :: node
  logical, intent(out) :: ok

  integer :: c1,c2

  ok = .false.

  if( .not. reftree_is_live(tree,node) ) return

  c1 = tree%child(1,node)
  c2 = tree%child(2,node)

  if( c1 == 0 ) return
  if( .not. ( reftree_is_leaf(tree,c1) .and. reftree_is_leaf(tree,c2) ) ) return

  tree%level(c1) = -1
  tree%level(c2) = -1
  tree%parent(c1) = 0
  tree%parent(c2) = 0

  tree%child(:,node) = 0
  tree%plane(:,node) = 0.0_dp

  tree%nLeaves = tree%nLeaves - 1

  ok = .true.

end subroutine


subroutine reftree_compact(tree,old2new)
!
! Purpose:
!   Removes the nodes flagged as removed and renumbers the rest keeping their relative order, so that
!   parents are always before their children. old2new(i) is the new number of node i, or 0 if it was removed.
!
  implicit none
  type(reftree_type), intent(inout) :: tree
  integer, dimension(:), allocatable, intent(out) :: old2new

  integer :: i,n,j
  integer :: c1,c2,pa
  integer, dimension(:), allocatable :: new2old

  allocate( old2new(tree%nNodes) )
  allocate( new2old(tree%nNodes) )

  n = 0
  do i=1,tree%nNodes
    if( tree%level(i) >= 0 ) then
      n = n + 1
      old2new(i) = n
      new2old(n) = i
    else
      old2new(i) = 0
    endif
  enddo

  ! Roots are the first nRoots nodes and are always alive, so they keep their numbers.
  do j=1,n
    i = new2old(j)
    pa = tree%parent(i)
    c1 = tree%child(1,i)
    c2 = tree%child(2,i)
    if( pa > 0 ) pa = old2new(pa)
    if( c1 > 0 ) c1 = old2new(c1)
    if( c2 > 0 ) c2 = old2new(c2)
    tree%parent(j) = pa
    tree%child(1,j) = c1
    tree%child(2,j) = c2
    tree%level(j) = tree%level(i)
    tree%plane(:,j) = tree%plane(:,i)
  enddo

  do j=n+1,tree%nNodes
    tree%parent(j) = 0
    tree%child(:,j) = 0
    tree%level(j) = -1
    tree%plane(:,j) = 0.0_dp
  enddo

  tree%nNodes = n

  tree%maxLevel = 0
  do j=1,n
    tree%maxLevel = max( tree%maxLevel, tree%level(j) )
  enddo

  deallocate( new2old )

end subroutine


subroutine reftree_leaves(tree,leaf,nleaf)
!
! Purpose:
!   Lists the leaves in the order of the depth-first traversal of the trees, roots visited in rootOrder.
!   The first child (negative side of the cutting plane) is visited first.
!   This is the order used for partitioning (and for numbering the cells of the refined mesh).
!
  implicit none
  type(reftree_type), intent(in) :: tree
  integer, dimension(:), allocatable, intent(out) :: leaf
  integer, intent(out) :: nleaf

  integer :: ir,node,top
  integer, dimension(:), allocatable :: stack

  allocate( leaf(tree%nLeaves) )
  allocate( stack(tree%maxLevel+3) )

  nleaf = 0

  do ir=1,tree%nRoots

    top = 1
    stack(1) = tree%rootOrder(ir)

    do while( top > 0 )

      node = stack(top)
      top = top - 1

      if( tree%child(1,node) == 0 ) then
        nleaf = nleaf + 1
        leaf(nleaf) = node
      else
        ! push second child first so that the first child is popped first
        top = top + 1
        stack(top) = tree%child(2,node)
        top = top + 1
        stack(top) = tree%child(1,node)
      endif

    enddo

  enddo

  deallocate( stack )

end subroutine


subroutine reftree_subtree_leaves(tree,node,leaf,nleaf)
!
! Purpose:
!   Lists the leaves below 'node' (the node itself if it is a leaf). 'leaf' must be large enough.
!
  implicit none
  type(reftree_type), intent(in) :: tree
  integer, intent(in) :: node
  integer, dimension(:), intent(inout) :: leaf
  integer, intent(out) :: nleaf

  integer :: top,nd
  integer, dimension(:), allocatable :: stack

  allocate( stack(tree%maxLevel+3) )

  nleaf = 0
  top = 1
  stack(1) = node

  do while( top > 0 )

    nd = stack(top)
    top = top - 1

    if( tree%child(1,nd) == 0 ) then
      nleaf = nleaf + 1
      leaf(nleaf) = nd
    else
      top = top + 1
      stack(top) = tree%child(2,nd)
      top = top + 1
      stack(top) = tree%child(1,nd)
    endif

  enddo

  deallocate( stack )

end subroutine


function reftree_find_leaf_ancestor(tree,node,flag) result(anc)
!
! Purpose:
!   Walks from 'node' towards the root and returns the first node (the node itself included) with flag > 0,
!   or 0 if there is none. Used to find which cell of an old mesh contains a cell of the new mesh:
!   flag(node) > 0 for the leaves of the old mesh.
!
  implicit none
  type(reftree_type), intent(in) :: tree
  integer, intent(in) :: node
  integer, dimension(:), intent(in) :: flag
  integer :: anc

  anc = node
  do while( anc > 0 )
    if( flag(anc) > 0 ) return
    anc = tree%parent(anc)
  enddo

end function


subroutine reftree_partition(weight,nparts,part,imbalance)
!
! Purpose:
!   Refinement tree partitioning. weight(i) is the work of the i-th leaf in the depth-first order given by
!   reftree_leaves. The list is cut into nparts consecutive pieces of (nearly) equal total weight,
!   part(i) = 0..nparts-1 is the owner of the i-th leaf. The optional imbalance is max(load)/mean(load).
!
  implicit none
  real(dp), dimension(:), intent(in) :: weight
  integer, intent(in) :: nparts
  integer, dimension(:), intent(out) :: part
  real(dp), intent(out), optional :: imbalance

  integer :: i,n
  real(dp) :: wtot,cs
  real(dp), dimension(:), allocatable :: load

  n = size(weight)
  wtot = sum( weight )

  allocate( load(nparts) )
  load = 0.0_dp

  cs = 0.0_dp
  do i=1,n
    ! position of the middle of the leaf inside the total weight
    part(i) = min( nparts-1, int( (cs + 0.5_dp*weight(i)) / max(wtot,tiny(1.0_dp)) * nparts ) )
    cs = cs + weight(i)
    load( part(i)+1 ) = load( part(i)+1 ) + weight(i)
  enddo

  if( present(imbalance) ) imbalance = maxval(load) / max( wtot/nparts, tiny(1.0_dp) )

  deallocate( load )

end subroutine


subroutine reftree_sfc_order(x,y,z,order)
!
! Purpose:
!   Orders points (here cell centres of the initial mesh) along the Morton (Z-order) space filling curve.
!   order(k) is the index of the k-th point on the curve. The coordinates are scaled by the bounding box
!   and truncated to 21 bits per direction.
!
  implicit none
  real(dp), dimension(:), intent(in) :: x,y,z
  integer, dimension(:), intent(out) :: order

  integer :: i,n,b
  integer(8) :: ix,iy,iz,key
  real(dp) :: xmin,xmax,ymin,ymax,zmin,zmax,sx,sy,sz
  integer(8), dimension(:), allocatable :: keys

  n = size(x)

  allocate( keys(n) )

  xmin = minval(x); xmax = maxval(x)
  ymin = minval(y); ymax = maxval(y)
  zmin = minval(z); zmax = maxval(z)

  sx = 2097151.0_dp / max( xmax-xmin, tiny(1.0_dp) )
  sy = 2097151.0_dp / max( ymax-ymin, tiny(1.0_dp) )
  sz = 2097151.0_dp / max( zmax-zmin, tiny(1.0_dp) )

  do i=1,n

    ix = int( (x(i)-xmin)*sx, 8 )
    iy = int( (y(i)-ymin)*sy, 8 )
    iz = int( (z(i)-zmin)*sz, 8 )

    key = 0_8
    do b=0,20
      key = ior( key, ishft( iand( ishft(ix,-b), 1_8 ), 3*b   ) )
      key = ior( key, ishft( iand( ishft(iy,-b), 1_8 ), 3*b+1 ) )
      key = ior( key, ishft( iand( ishft(iz,-b), 1_8 ), 3*b+2 ) )
    enddo

    keys(i) = key
    order(i) = i

  enddo

  call sort_keys( keys, order )

  deallocate( keys )

end subroutine


subroutine sort_keys(key,idx)
!
! Purpose:
!   Heap sort of the integer(8) array 'key' in ascending order, the integer array 'idx' is permuted together
!   with it (initialise it to 1..n to get a sorting permutation). The sort is not stable, so make keys unique
!   if the order of equal keys matters.
!
  implicit none
  integer(8), dimension(:), intent(inout) :: key
  integer, dimension(:), intent(inout) :: idx

  integer :: n,i

  n = size(key)

  do i=n/2,1,-1
    call sift_down( i, n )
  enddo

  do i=n,2,-1
    call swap( 1, i )
    call sift_down( 1, i-1 )
  enddo

contains

  subroutine swap(a,b)
    integer, intent(in) :: a,b
    integer(8) :: kt
    integer :: it
    kt = key(a); key(a) = key(b); key(b) = kt
    it = idx(a); idx(a) = idx(b); idx(b) = it
  end subroutine

  subroutine sift_down(start,last)
    integer, intent(in) :: start,last
    integer :: root,ch
    root = start
    do
      ch = 2*root
      if( ch > last ) exit
      if( ch < last ) then
        if( key(ch) < key(ch+1) ) ch = ch + 1
      endif
      if( key(root) < key(ch) ) then
        call swap( root, ch )
        root = ch
      else
        exit
      endif
    enddo
  end subroutine

end subroutine


subroutine reftree_write(tree,unit)
!
! Purpose:
!   Writes the tree to an open formatted file unit.
!
  implicit none
  type(reftree_type), intent(in) :: tree
  integer, intent(in) :: unit

  integer :: i

  write(unit,'(2(i0,1x))') tree%nRoots, tree%nNodes
  do i=1,tree%nRoots
    write(unit,'(i0)') tree%rootOrder(i)
  enddo
  do i=1,tree%nNodes
    write(unit,'(4(i0,1x),4(es24.16,1x))') tree%parent(i), tree%child(1,i), tree%child(2,i), tree%level(i), tree%plane(:,i)
  enddo

end subroutine


subroutine reftree_read(tree,unit)
!
! Purpose:
!   Reads a tree written by reftree_write.
!
  implicit none
  type(reftree_type), intent(inout) :: tree
  integer, intent(in) :: unit

  integer :: i,nr,nn

  read(unit,*) nr, nn

  call reftree_init( tree, nr, nn )

  do i=1,nr
    read(unit,*) tree%rootOrder(i)
  enddo

  tree%nNodes = nn
  tree%nLeaves = 0
  tree%maxLevel = 0

  do i=1,nn
    read(unit,*) tree%parent(i), tree%child(1,i), tree%child(2,i), tree%level(i), tree%plane(:,i)
    if( tree%level(i) >= 0 ) then
      tree%maxLevel = max( tree%maxLevel, tree%level(i) )
      if( tree%child(1,i) == 0 ) tree%nLeaves = tree%nLeaves + 1
    endif
  enddo

end subroutine


pure function reftree_memory(tree) result(bytes)
!
! Purpose:
!   Memory used by the node arrays, in bytes.
!
  implicit none
  type(reftree_type), intent(in) :: tree
  integer(8) :: bytes

  bytes = int(tree%nNodes,8) * ( 4_8*4_8 + 4_8*8_8 ) + int(tree%nRoots,8)*4_8

end function


end module
