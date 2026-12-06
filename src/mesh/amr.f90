module amr
!
! Purpose:
!   Adaptive mesh refinement driver: keeps the refinement tree together with the initial mesh, applies the
!   refinement and the coarsening selected by the module candidates_hessian, regenerates the mesh with the module
!   mesh_cutter and transfers the fields from the old to the new mesh.
!
! Description:
!   State of the adaptation (type amr_type):
!     base      - the initial (coarse) mesh. It is never changed.
!     tree      - the refinement tree, a root for every cell of the initial mesh, the leaves are the cells of the
!                 current mesh (module refinement_tree).
!     cur       - the current mesh, finalized in the form of the 'geometry' module.
!     cellnode  - the leaf of the tree that is the cell of the current mesh.
!
!   Adaptation (amr_adapt):
!     1. Candidates for refinement and coarsening are selected (candidates_select_cells).
!     2. Leaves selected for refinement are bisected in the tree (the cutting plane is stored in the node),
!        pairs of sibling leaves selected for coarsening are merged.
!     3. The mesh is generated again from the initial mesh by replaying the cuts of the tree, in the order of
!        the nodes (amr_replay). This is what makes coarsening possible: a cell that was split in a previous
!        adaptation step is restored by not cutting it. If a cut is refused by the mesh cutter the node
!        is turned back into a leaf (pruned), so the tree always describes the mesh that exists.
!     4. The map between the cells of the old and of the new mesh is built from the two trees: a new cell is the same
!        cell as an old one, a part of an old cell (prolongation), or is made of several old cells (restriction).
!        Fields are transferred with amr_map_field: the prolongation is a linear reconstruction with the
!        gradient limited so that no new extremum is created, the restriction is the volume weighted average, both
!        conserve the integral of the field over every old cell exactly (up to the accuracy of the cell centroids).
!        Values on boundary faces are taken from the boundary face of the old mesh with the same ancestor in the
!        initial mesh that is the closest.
!
!   The partition of the cells to processes, using the leaves in the depth-first order of the tree and the Morton
!   order of the roots (Mitchell's refinement-tree partitioning), is given by amr_partition.
!
! Licensing:
!   This code is distributed under the GNU GPL license.
!
  use types
  use geometry, only: nomax
  use refinement_tree
  use mesh_cutter
  use candidates_hessian

  implicit none

  private

  ! State of the adaptation.
  type, public :: amr_type
    type(polymesh_type) :: base                           ! initial mesh
    type(polymesh_type) :: cur                            ! current mesh
    type(reftree_type) :: tree                            ! refinement tree
    integer, dimension(:), allocatable :: cellnode        ! leaf of the tree of every cell of the current mesh
    integer :: nAdapt = 0                                 ! number of adaptation steps done
  end type

  ! Result of an adaptation step.
  type, public :: amr_stats_type
    integer :: nCellsOld = 0
    integer :: nCellsNew = 0
    integer :: nRefineSelected = 0                        ! cells selected for refinement
    integer :: nRefineDone = 0                            ! cells refined (the cutter can refuse a cut)
    integer :: nCoarsenSelected = 0                       ! pairs of cells selected for coarsening
    integer :: nCoarsenDone = 0
    integer :: nPruned = 0                                ! cuts of the replay that were refused
    integer :: maxLevel = 0
    real(dp) :: thrRefine = 0.0_dp                        ! threshold of the error estimate used
    real(dp) :: replayTime = 0.0_dp                       ! time spent in regenerating the mesh, seconds
  end type

  ! Map between the cells of the old and the new mesh.
  type, public :: amr_map_type
    integer :: nOld = 0, nNew = 0                         ! number of cells
    integer :: nOldB = 0, nNewB = 0                       ! number of boundary faces
    integer :: nCopy = 0, nProlong = 0, nRestrict = 0
    integer, dimension(:), allocatable :: kind            ! (new cell) 0: same cell, 1: part of an old cell, 2: made of old cells
    integer, dimension(:), allocatable :: src             ! (new cell) old cell for kind 0 and 1
    integer, dimension(:), allocatable :: rptr,rlist      ! old cells of the new cell of kind 2: rlist(rptr(i):rptr(i+1)-1)
    integer, dimension(:), allocatable :: bsrc            ! (new boundary face) old boundary face, 1..nOldB
    type(polymesh_type) :: pmOld                          ! old mesh
    type(meshgeom_type) :: gOld,gNew                      ! geometry of the old and of the new mesh
  end type

  ! One record of an unformatted sequential file of the solver, kept as bytes.
  type, public :: record_type
    integer :: kind = 0                              ! 0: copy, 1: cell field, 2: flux
    integer(1), dimension(:), allocatable :: raw
  end type

  public :: amr_init, amr_destroy
  public :: amr_read_state, amr_write_state
  public :: amr_replay
  public :: amr_adapt
  public :: amr_map_destroy, amr_map_field
  public :: amr_reconstruct_flux, amr_map_flux
  public :: amr_map_restart, amr_restart_field
  public :: amr_read_records, amr_write_records
  public :: amr_partition
  public :: amr_memory

contains


subroutine amr_destroy(a)
  implicit none
  type(amr_type), intent(inout) :: a

  call polymesh_destroy( a%base )
  call polymesh_destroy( a%cur )
  call reftree_destroy( a%tree )
  if( allocated(a%cellnode) ) deallocate( a%cellnode )
  a%nAdapt = 0

end subroutine


subroutine amr_init(a)
!
! Purpose:
!   Starts the adaptation from the mesh in the 'geometry' module, which becomes the initial mesh.
!
  use geometry, only: numCells,xc,yc,zc
  implicit none
  type(amr_type), intent(inout) :: a

  integer :: i
  integer, dimension(:), allocatable :: order

  call amr_destroy( a )

  call polymesh_from_geometry( a%base )
  call polymesh_build_cellfaces( a%base )
  call polymesh_finalize( a%base, a%cur )

  call reftree_init( a%tree, numCells )

  allocate( order(numCells) )
  call reftree_sfc_order( xc(1:numCells), yc(1:numCells), zc(1:numCells), order )
  a%tree%rootOrder = order
  deallocate( order )

  allocate( a%cellnode(numCells) )
  do i=1,numCells
    a%cellnode(i) = i
  enddo

end subroutine


subroutine amr_write_state(a,dir)
!
! Purpose:
!   Writes the initial mesh (native format, directory dir/base) and the refinement tree (file dir/tree),
!   which is all that is needed to continue the adaptation later.
!
  implicit none
  type(amr_type), intent(in) :: a
  character(len=*), intent(in) :: dir

  integer :: iu

  call execute_command_line( 'mkdir -p '//trim(dir)//'/base' )

  call polymesh_write_native( a%base, trim(dir)//'/base' )

  open( newunit=iu, file=trim(dir)//'/tree', form='formatted', status='replace' )
  write(iu,*) a%nAdapt
  call reftree_write( a%tree, iu )
  close( iu )

end subroutine


subroutine amr_read_state(a,dir,ok)
!
! Purpose:
!   Reads the state written by amr_write_state and generates the current mesh from it. ok = .false. if
!   there is no state in dir.
!
  implicit none
  type(amr_type), intent(inout) :: a
  character(len=*), intent(in) :: dir
  logical, intent(out) :: ok

  integer :: iu,nfail

  inquire( file=trim(dir)//'/tree', exist=ok )
  if( .not. ok ) return

  call amr_destroy( a )

  call polymesh_read_native( a%base, trim(dir)//'/base/polyMesh' )
  call polymesh_build_cellfaces( a%base )

  open( newunit=iu, file=trim(dir)//'/tree', form='formatted', status='old' )
  read(iu,*) a%nAdapt
  call reftree_read( a%tree, iu )
  close( iu )

  call amr_replay( a%base, a%tree, a%cur, a%cellnode, nfail )

  if( nfail > 0 ) write(*,'(a,i0,a)') ' amr_read_state: ',nfail,' cuts of the stored tree were refused.'

end subroutine


subroutine amr_replay(base,tree,cur,cellnode,nPruned)
!
! Purpose:
!   Generates the mesh from the initial mesh and the refinement tree: every internal node of the tree, in
!   the order of the nodes, cuts the cell of its first child by the plane stored in the node. Cut refused by
!   the mesh cutter are pruned from the tree (the node becomes a leaf); nPruned is their number.
!   On exit cur is the finalized mesh and cellnode(c) the leaf of the tree that is the cell c.
!
  implicit none
  type(polymesh_type), intent(in) :: base
  type(reftree_type), intent(inout) :: tree
  type(polymesh_type), intent(inout) :: cur
  integer, dimension(:), allocatable, intent(inout) :: cellnode
  integer, intent(out) :: nPruned

  integer :: n,c,c1,c2,newCell,nl
  logical :: ok
  type(polymesh_type) :: work
  integer, dimension(:), allocatable :: nodeCell,leaf

  nPruned = 0

  call polymesh_copy( base, work, 4*base%nPoints/10+100, 2*tree%nLeaves+100, tree%nLeaves-base%nCells+10 )
  if( .not. allocated(work%cface) ) call polymesh_build_cellfaces( work )

  allocate( nodeCell(tree%nNodes) )
  nodeCell = 0
  do n=1,tree%nRoots
    nodeCell(n) = n
  enddo

  allocate( leaf(tree%nNodes) )

  do n=1,tree%nNodes

    if( tree%level(n) < 0 ) cycle
    if( nodeCell(n) == 0 ) cycle
    if( tree%child(1,n) == 0 ) cycle

    c = nodeCell(n)
    c1 = tree%child(1,n)
    c2 = tree%child(2,n)

    call polymesh_cut_cell( work, c, tree%plane(1,n), tree%plane(2,n), tree%plane(3,n), tree%plane(4,n), ok, newCell )

    if( ok ) then
      nodeCell(c1) = c
      nodeCell(c2) = newCell
    else
      ! prune the subtree of n
      call reftree_subtree_leaves( tree, n, leaf, nl )
      nPruned = nPruned + 1
      call prune_subtree( n )
      tree%nLeaves = tree%nLeaves - ( nl - 1 )
    endif

  enddo

  call polymesh_finalize( work, cur )

  if( allocated(cellnode) ) deallocate( cellnode )
  allocate( cellnode(cur%nCells) )
  cellnode = 0
  do n=1,tree%nNodes
    if( tree%level(n) < 0 ) cycle
    if( tree%child(1,n) /= 0 ) cycle
    if( nodeCell(n) > 0 ) cellnode( nodeCell(n) ) = n
  enddo

  if( any( cellnode == 0 ) .or. cur%nCells /= tree%nLeaves ) then
    write(*,'(a,2i10)') ' amr_replay: inconsistent tree and mesh, cells, leaves: ',cur%nCells,tree%nLeaves
    stop
  endif

  call polymesh_destroy( work )
  deallocate( nodeCell, leaf )

contains

  subroutine prune_subtree(root)
    ! Flags the nodes below root as removed and makes root a leaf.
    integer, intent(in) :: root
    integer :: top,nd
    integer, dimension(:), allocatable :: stack

    allocate( stack(tree%nNodes) )
    top = 0
    if( tree%child(1,root) /= 0 ) then
      top = top + 1; stack(top) = tree%child(1,root)
      top = top + 1; stack(top) = tree%child(2,root)
    endif
    do while( top > 0 )
      nd = stack(top)
      top = top - 1
      if( tree%child(1,nd) /= 0 ) then
        top = top + 1; stack(top) = tree%child(1,nd)
        top = top + 1; stack(top) = tree%child(2,nd)
      endif
      tree%level(nd) = -1
      tree%parent(nd) = 0
      tree%child(:,nd) = 0
    enddo
    tree%child(:,root) = 0
    tree%plane(:,root) = 0.0_dp
    deallocate( stack )
  end subroutine

end subroutine


subroutine amr_adapt(a,eta,ndir,opt,map,stats)
!
! Purpose:
!   One step of adaptation: selects the cells to refine and to coarsen from the error estimate eta (and the split
!   directions ndir) of the cells of the current mesh, changes the tree, generates the new mesh and builds the map
!   from the old to the new mesh. The cells of the 'geometry' module and the arrays eta, ndir must be those of a%cur.
!
  implicit none
  type(amr_type), intent(inout) :: a
  real(dp), dimension(:), intent(in) :: eta
  real(dp), dimension(:,:), intent(in) :: ndir
  type(candidate_options_type), intent(in) :: opt
  type(amr_map_type), intent(inout) :: map
  type(amr_stats_type), intent(out) :: stats

  integer :: i,c,n,nref,nco,nOld,c1,c2,nPruned
  logical :: ok
  real(dp) :: t0,t1
  type(reftree_type) :: oldtree
  type(polymesh_type) :: oldcur
  integer, dimension(:), allocatable :: refCell,coNode,oldnode,old2new
  real(dp), dimension(:), allocatable :: refD,cvol
  type(meshgeom_type) :: g

  nOld = a%cur%nCells
  stats%nCellsOld = nOld

  call polymesh_geometry( a%cur, g )
  allocate( cvol(nOld) )
  cvol = g%vol(1:nOld)

  call candidates_select_cells( a%cur, a%tree, a%cellnode, cvol, eta, ndir, opt, nref, refCell, refD, nco, coNode, stats%thrRefine )

  stats%nRefineSelected = nref
  stats%nCoarsenSelected = nco

  ! Keep the old state for the map
  oldtree = a%tree
  call polymesh_copy( a%cur, oldcur )
  allocate( oldnode(nOld) )
  oldnode = a%cellnode

  ! Coarsening first, the leaves to refine are not among the merged ones
  do i=1,nco
    call reftree_collapse( a%tree, coNode(i), ok )
    if( ok ) stats%nCoarsenDone = stats%nCoarsenDone + 1
  enddo

  do i=1,nref
    n = a%cellnode( refCell(i) )
    call reftree_bisect( a%tree, n, ndir(1,refCell(i)), ndir(2,refCell(i)), ndir(3,refCell(i)), refD(i), c1, c2 )
  enddo

  ! Generate the new mesh
  call cpu_time( t0 )
  call amr_replay( a%base, a%tree, a%cur, a%cellnode, nPruned )
  call cpu_time( t1 )

  stats%replayTime = t1 - t0
  stats%nPruned = nPruned
  stats%nRefineDone = max( nref - nPruned, 0 )
  stats%nCellsNew = a%cur%nCells

  ! Map between the old and the new mesh (node numbers are those of oldtree and of the not yet compacted tree)
  call build_map( oldcur, oldtree, oldnode, a%cur, a%tree, a%cellnode, map )

  call reftree_compact( a%tree, old2new )
  do c=1,a%cur%nCells
    a%cellnode(c) = old2new( a%cellnode(c) )
  enddo
  deallocate( old2new )

  stats%maxLevel = a%tree%maxLevel
  a%nAdapt = a%nAdapt + 1

  call reftree_destroy( oldtree )
  call polymesh_destroy( oldcur )
  deallocate( refCell, refD, coNode, oldnode, cvol )

end subroutine


subroutine build_map(pmOld,oldtree,oldnode,pmNew,newtree,newnode,map)
!
! Purpose:
!   Builds the map from the old to the new mesh from the old tree and the new (not compacted) tree, which
!   share the numbering of the nodes.
!
  implicit none
  type(polymesh_type), intent(in) :: pmOld,pmNew
  type(reftree_type), intent(in) :: oldtree,newtree
  integer, dimension(:), intent(in) :: oldnode,newnode
  type(amr_map_type), intent(inout) :: map

  integer :: c,n,anc,nl,k,nOld,nNew,nnz,j,f,ib,fb,lo,hi,mid,best
  integer, dimension(:), allocatable :: oldCellOfNode,leaf,cnt
  integer(8), dimension(:), allocatable :: key
  integer, dimension(:), allocatable :: idx
  real(dp) :: dmin,dd
  integer(8) :: kq

  call amr_map_destroy( map )

  nOld = pmOld%nCells
  nNew = pmNew%nCells

  map%nOld = nOld
  map%nNew = nNew
  map%nOldB = pmOld%nBoundary
  map%nNewB = pmNew%nBoundary

  allocate( map%kind(nNew), map%src(nNew), map%rptr(nNew+1) )
  map%kind = 0
  map%src = 0
  map%rptr = 0

  allocate( oldCellOfNode(oldtree%nNodes) )
  oldCellOfNode = 0
  do c=1,nOld
    oldCellOfNode( oldnode(c) ) = c
  enddo

  allocate( leaf(oldtree%nNodes) )
  allocate( cnt(nNew) )
  cnt = 0

  ! First pass: kinds and the sizes of the lists
  do c=1,nNew
    n = newnode(c)
    anc = n
    do while( anc > 0 )
      if( anc <= oldtree%nNodes ) then
        if( oldCellOfNode(anc) > 0 ) exit
      endif
      anc = newtree%parent(anc)
    enddo
    if( anc > 0 ) then
      map%src(c) = oldCellOfNode(anc)
      if( anc == n ) then
        map%kind(c) = 0
        map%nCopy = map%nCopy + 1
      else
        map%kind(c) = 1
        map%nProlong = map%nProlong + 1
      endif
    else
      map%kind(c) = 2
      map%nRestrict = map%nRestrict + 1
      call reftree_subtree_leaves( oldtree, n, leaf, nl )
      cnt(c) = nl
    endif
  enddo

  map%rptr(1) = 1
  do c=1,nNew
    map%rptr(c+1) = map%rptr(c) + cnt(c)
  enddo
  allocate( map%rlist(max(map%rptr(nNew+1)-1,1)) )

  do c=1,nNew
    if( map%kind(c) /= 2 ) cycle
    call reftree_subtree_leaves( oldtree, newnode(c), leaf, nl )
    do k=1,nl
      map%rlist( map%rptr(c)+k-1 ) = oldCellOfNode( leaf(k) )
    enddo
  enddo

  deallocate( oldCellOfNode, leaf, cnt )

  ! Boundary faces: old boundary face of the same face of the initial mesh, the closest one
  call polymesh_copy( pmOld, map%pmOld )
  call polymesh_geometry( pmOld, map%gOld )
  call polymesh_geometry( pmNew, map%gNew )

  allocate( map%bsrc(max(map%nNewB,1)) )
  map%bsrc = 0

  nnz = map%nOldB
  allocate( key(max(nnz,1)), idx(max(nnz,1)) )
  do j=1,nnz
    f = pmOld%nInner + j
    key(j) = int( pmOld%fbase(f), 8 )*4294967296_8 + int( j, 8 )
    idx(j) = j
  enddo
  if( nnz > 0 ) call sort_keys( key(1:nnz), idx(1:nnz) )

  do j=1,map%nNewB
    f = pmNew%nInner + j
    fb = pmNew%fbase(f)
    ! first old boundary face with the same fbase
    lo = 1
    hi = nnz + 1
    kq = int( fb, 8 )*4294967296_8
    do while( lo < hi )
      mid = ( lo + hi )/2
      if( key(mid) < kq ) then
        lo = mid + 1
      else
        hi = mid
      endif
    enddo
    best = 0
    dmin = huge(1.0_dp)
    k = lo
    do while( k <= nnz )
      if( key(k)/4294967296_8 /= int( fb, 8 ) ) exit
      ib = idx(k)
      dd = ( map%gOld%xf(pmOld%nInner+ib) - map%gNew%xf(f) )**2 + ( map%gOld%yf(pmOld%nInner+ib) - map%gNew%yf(f) )**2 &
         + ( map%gOld%zf(pmOld%nInner+ib) - map%gNew%zf(f) )**2
      if( dd < dmin ) then
        dmin = dd
        best = ib
      endif
      k = k + 1
    enddo
    if( best == 0 ) then
      ! no old face with the same ancestor (cannot happen for a consistent tree): closest face of the same patch
      best = 1
    endif
    map%bsrc(j) = best
  enddo

  deallocate( key, idx )

end subroutine


subroutine amr_map_destroy(map)
  implicit none
  type(amr_map_type), intent(inout) :: map

  if( allocated(map%kind) ) deallocate( map%kind )
  if( allocated(map%src) ) deallocate( map%src )
  if( allocated(map%rptr) ) deallocate( map%rptr )
  if( allocated(map%rlist) ) deallocate( map%rlist )
  if( allocated(map%bsrc) ) deallocate( map%bsrc )
  call polymesh_destroy( map%pmOld )
  map%nOld = 0
  map%nNew = 0
  map%nCopy = 0
  map%nProlong = 0
  map%nRestrict = 0

end subroutine


subroutine amr_map_field(map,phiOld,phiNew,limit)
!
! Purpose:
!   Transfers a field from the old to the new mesh. phiOld(1:nOld) are the cell values and phiOld(nOld+1:nOld+nOldB)
!   the values on the boundary faces (the layout of the arrays of the 'geometry' module, numTotal values).
!   Prolongation is the linear reconstruction phi_P + alpha grad(phi).(x - x_P) with the least squares gradient and the
!   Barth-Jespersen limiter alpha (limit = .false. switches the limiter off), restriction is the volume weighted
!   average.
!
  implicit none
  type(amr_map_type), intent(in) :: map
  real(dp), dimension(:), intent(in) :: phiOld
  real(dp), dimension(:), intent(out) :: phiNew
  logical, intent(in), optional :: limit

  integer :: i,c,o,f,k,ijp,ijn,nOld,nInner
  real(dp) :: fi,delta,al,pmin,pmax,s,vsum
  logical :: lim
  real(dp), dimension(:,:), allocatable :: g,amat,bvec
  real(dp), dimension(:), allocatable :: alpha,phimn,phimx

  lim = .true.
  if( present(limit) ) lim = limit

  nOld = map%nOld
  nInner = map%pmOld%nInner

  if( map%nProlong > 0 ) then

    allocate( g(3,nOld), alpha(nOld), phimn(nOld), phimx(nOld) )
    allocate( amat(6,nOld), bvec(3,nOld) )
    amat = 0.0_dp
    bvec = 0.0_dp
    phimn = phiOld(1:nOld)
    phimx = phiOld(1:nOld)

    ! Weighted least squares gradient (exact for a linear field on any mesh): the neighbours are the cells
    ! across the inner faces and the boundary faces, weight 1/distance^2.
    do f=1,map%pmOld%nFaces
      ijp = map%pmOld%fown(f)
      ijn = map%pmOld%fnbr(f)
      if( ijn > 0 ) then
        call lsq_add( ijp, map%gOld%xc(ijn)-map%gOld%xc(ijp), map%gOld%yc(ijn)-map%gOld%yc(ijp), &
                      map%gOld%zc(ijn)-map%gOld%zc(ijp), phiOld(ijn)-phiOld(ijp) )
        call lsq_add( ijn, map%gOld%xc(ijp)-map%gOld%xc(ijn), map%gOld%yc(ijp)-map%gOld%yc(ijn), &
                      map%gOld%zc(ijp)-map%gOld%zc(ijn), phiOld(ijp)-phiOld(ijn) )
        phimn(ijp) = min( phimn(ijp), phiOld(ijn) )
        phimx(ijp) = max( phimx(ijp), phiOld(ijn) )
        phimn(ijn) = min( phimn(ijn), phiOld(ijp) )
        phimx(ijn) = max( phimx(ijn), phiOld(ijp) )
      else
        fi = phiOld( nOld + f - nInner )
        call lsq_add( ijp, map%gOld%xf(f)-map%gOld%xc(ijp), map%gOld%yf(f)-map%gOld%yc(ijp), &
                      map%gOld%zf(f)-map%gOld%zc(ijp), fi-phiOld(ijp) )
        phimn(ijp) = min( phimn(ijp), fi )
        phimx(ijp) = max( phimx(ijp), fi )
      endif
    enddo

    do c=1,nOld
      call lsq_solve( c )
    enddo

    alpha = 1.0_dp
    if( lim ) then
      do f=1,map%pmOld%nFaces
        ijp = map%pmOld%fown(f)
        ijn = map%pmOld%fnbr(f)
        call limit_cell( ijp )
        if( ijn > 0 ) call limit_cell( ijn )
      enddo
    endif

  endif

  do c=1,map%nNew

    select case( map%kind(c) )

      case( 0 )
        phiNew(c) = phiOld( map%src(c) )

      case( 1 )
        o = map%src(c)
        phiNew(c) = phiOld(o) + alpha(o) * ( g(1,o)*( map%gNew%xc(c) - map%gOld%xc(o) ) &
                                           + g(2,o)*( map%gNew%yc(c) - map%gOld%yc(o) ) &
                                           + g(3,o)*( map%gNew%zc(c) - map%gOld%zc(o) ) )

      case default
        s = 0.0_dp
        vsum = 0.0_dp
        do k=map%rptr(c),map%rptr(c+1)-1
          o = map%rlist(k)
          s = s + map%gOld%vol(o)*phiOld(o)
          vsum = vsum + map%gOld%vol(o)
        enddo
        phiNew(c) = s / vsum

    end select

  enddo

  do i=1,map%nNewB
    phiNew( map%nNew + i ) = phiOld( nOld + map%bsrc(i) )
  enddo

  if( allocated(g) ) deallocate( g, alpha, phimn, phimx, amat, bvec )

contains

  subroutine lsq_add(cc,dx,dy,dz,dphi)
    integer, intent(in) :: cc
    real(dp), intent(in) :: dx,dy,dz,dphi
    real(dp) :: wt
    wt = 1.0_dp / ( dx*dx + dy*dy + dz*dz )
    amat(1,cc) = amat(1,cc) + wt*dx*dx
    amat(2,cc) = amat(2,cc) + wt*dx*dy
    amat(3,cc) = amat(3,cc) + wt*dx*dz
    amat(4,cc) = amat(4,cc) + wt*dy*dy
    amat(5,cc) = amat(5,cc) + wt*dy*dz
    amat(6,cc) = amat(6,cc) + wt*dz*dz
    bvec(1,cc) = bvec(1,cc) + wt*dx*dphi
    bvec(2,cc) = bvec(2,cc) + wt*dy*dphi
    bvec(3,cc) = bvec(3,cc) + wt*dz*dphi
  end subroutine

  subroutine lsq_solve(cc)
    ! 3x3 symmetric system, a ridge is added only if it is nearly singular (a flat, one layer mesh): the gradient normal to it is zero
    integer, intent(in) :: cc
    real(dp) :: m(3,3),r,det,tr,x(3),inv(3,3)
    m(1,1) = amat(1,cc); m(1,2) = amat(2,cc); m(1,3) = amat(3,cc)
    m(2,1) = amat(2,cc); m(2,2) = amat(4,cc); m(2,3) = amat(5,cc)
    m(3,1) = amat(3,cc); m(3,2) = amat(5,cc); m(3,3) = amat(6,cc)
    tr = m(1,1) + m(2,2) + m(3,3)
    det = m(1,1)*( m(2,2)*m(3,3) - m(2,3)*m(3,2) ) - m(1,2)*( m(2,1)*m(3,3) - m(2,3)*m(3,1) ) &
        + m(1,3)*( m(2,1)*m(3,2) - m(2,2)*m(3,1) )
    if( det <= 1.0e-9_dp*tr**3 ) then
      r = 1.0e-6_dp*tr
      m(1,1) = m(1,1) + r; m(2,2) = m(2,2) + r; m(3,3) = m(3,3) + r
      det = m(1,1)*( m(2,2)*m(3,3) - m(2,3)*m(3,2) ) - m(1,2)*( m(2,1)*m(3,3) - m(2,3)*m(3,1) ) &
          + m(1,3)*( m(2,1)*m(3,2) - m(2,2)*m(3,1) )
    endif
    inv(1,1) = m(2,2)*m(3,3) - m(2,3)*m(3,2)
    inv(1,2) = m(1,3)*m(3,2) - m(1,2)*m(3,3)
    inv(1,3) = m(1,2)*m(2,3) - m(1,3)*m(2,2)
    inv(2,1) = m(2,3)*m(3,1) - m(2,1)*m(3,3)
    inv(2,2) = m(1,1)*m(3,3) - m(1,3)*m(3,1)
    inv(2,3) = m(1,3)*m(2,1) - m(1,1)*m(2,3)
    inv(3,1) = m(2,1)*m(3,2) - m(2,2)*m(3,1)
    inv(3,2) = m(1,2)*m(3,1) - m(1,1)*m(3,2)
    inv(3,3) = m(1,1)*m(2,2) - m(1,2)*m(2,1)
    x = matmul( inv, bvec(:,cc) ) / det
    g(:,cc) = x
  end subroutine

  subroutine limit_cell(cc)
    integer, intent(in) :: cc
    integer :: ff
    ! the limiter is evaluated at the centre of the face f (host variable) for the cell cc
    ff = f
    delta = g(1,cc)*( map%gOld%xf(ff) - map%gOld%xc(cc) ) + g(2,cc)*( map%gOld%yf(ff) - map%gOld%yc(cc) ) &
          + g(3,cc)*( map%gOld%zf(ff) - map%gOld%zc(cc) )
    pmin = phimn(cc) - phiOld(cc)
    pmax = phimx(cc) - phiOld(cc)
    if( delta > 1.0e-300_dp ) then
      al = pmax / delta
    elseif( delta < -1.0e-300_dp ) then
      al = pmin / delta
    else
      return
    endif
    alpha(cc) = min( alpha(cc), max( al, 0.0_dp ), 1.0_dp )
  end subroutine

end subroutine


subroutine amr_reconstruct_flux(pm,g,rho,u,v,w,flmass)
!
! Purpose:
!   Mass fluxes through the faces of the mesh pm, flmass(1:nFaces) = rho u_f . S_f, from the velocity field
!   (cell values and boundary values). The value on an inner face is the linear interpolate of the cell values.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  type(meshgeom_type), intent(in) :: g
  real(dp), intent(in) :: rho
  real(dp), dimension(:), intent(in) :: u,v,w
  real(dp), dimension(:), intent(out) :: flmass

  integer :: f,ijp,ijn,ib
  real(dp) :: fxn,uf,vf,wf

  do f=1,pm%nFaces
    ijp = pm%fown(f)
    ijn = pm%fnbr(f)
    if( ijn > 0 ) then
      fxn = g%facint(f)
      uf = u(ijp)*(1.0_dp-fxn) + u(ijn)*fxn
      vf = v(ijp)*(1.0_dp-fxn) + v(ijn)*fxn
      wf = w(ijp)*(1.0_dp-fxn) + w(ijn)*fxn
    else
      ib = pm%nCells + f - pm%nInner
      uf = u(ib)
      vf = v(ib)
      wf = w(ib)
    endif
    flmass(f) = rho*( uf*g%arx(f) + vf*g%ary(f) + wf*g%arz(f) )
  enddo

end subroutine


subroutine amr_read_records(fileName,nTot,nFace,nBnd,rec,nrec)
!
! Purpose:
!   Reads the records of an unformatted sequential file written by the solver (gfortran record markers). The kind of a
!   record is recognised by its size: nTot reals (numTotal): cell field, nFace reals (numFaces): face field,
!   nBnd reals (the number of faces of the wall patches): wall face field (kind 3).
!
  implicit none
  character(len=*), intent(in) :: fileName
  integer, intent(in) :: nTot,nFace,nBnd
  type(record_type), dimension(:), intent(inout) :: rec
  integer, intent(out) :: nrec

  integer :: iu,ios,nb,nb2
  integer(8) :: pos,fsize

  nrec = 0

  open( newunit=iu, file=fileName, form='unformatted', access='stream', status='old', iostat=ios )
  if( ios /= 0 ) then
    write(*,'(2a)') ' amr_read_records: cannot open ',trim(fileName)
    stop
  endif
  inquire( unit=iu, size=fsize )

  pos = 1
  do while( pos + 7 <= fsize )
    read( iu, pos=pos ) nb
    nrec = nrec + 1
    if( nrec > size(rec) ) then
      write(*,'(a)') ' amr_read_records: too many records in the file.'
      stop
    endif
    allocate( rec(nrec)%raw(nb) )
    if( nb > 0 ) read( iu ) rec(nrec)%raw
    read( iu ) nb2
    if( nb2 /= nb ) then
      write(*,'(a,i0)') ' amr_read_records: damaged record ',nrec
      stop
    endif
    pos = pos + 8_8 + nb
    rec(nrec)%kind = 0
    if( nb == 8*nTot ) then
      rec(nrec)%kind = 1
    elseif( nb == 8*nFace ) then
      rec(nrec)%kind = 2
    elseif( nb == 8*nBnd .and. nb > 0 ) then
      rec(nrec)%kind = 3
    endif
  enddo

  close( iu )

end subroutine


subroutine amr_write_records(fileName,rec,nrec)
  implicit none
  character(len=*), intent(in) :: fileName
  type(record_type), dimension(:), intent(inout) :: rec
  integer, intent(in) :: nrec

  integer :: iu,k,nb

  open( newunit=iu, file=fileName, form='unformatted', access='stream', status='replace' )
  do k=1,nrec
    nb = size( rec(k)%raw )
    write( iu ) nb
    if( nb > 0 ) write( iu ) rec(k)%raw
    write( iu ) nb
    deallocate( rec(k)%raw )
  enddo
  close( iu )

end subroutine


subroutine amr_restart_field(fileName,nTot,nFace,nBnd,offset,phi,ok)
!
! Purpose:
!   Reads a cell field from the restart file of the solver: the record number 'offset' after the mass flux record
!   (the order of write_restart_files: flmass, u, v, w, p, te, ed, t, ...). ok = .false. if there is none.
!
  implicit none
  character(len=*), intent(in) :: fileName
  integer, intent(in) :: nTot,nFace,nBnd,offset
  real(dp), dimension(:), intent(out) :: phi
  logical, intent(out) :: ok

  integer :: k,nrec,kf
  type(record_type), dimension(:), allocatable :: rec

  allocate( rec(512) )
  call amr_read_records( fileName, nTot, nFace, nBnd, rec, nrec )

  ok = .false.
  kf = 0
  do k=1,nrec
    if( rec(k)%kind == 2 ) then
      kf = k
      exit
    endif
  enddo

  if( kf > 0 .and. kf + offset <= nrec ) then
    if( rec(kf+offset)%kind == 1 ) then
      phi(1:nTot) = transfer( rec(kf+offset)%raw, phi(1:nTot) )
      ok = .true.
    endif
  endif

  do k=1,nrec
    if( allocated(rec(k)%raw) ) deallocate( rec(k)%raw )
  enddo
  deallocate( rec )

end subroutine


subroutine amr_map_flux(map,pmNew,rho,fluxOld,u,v,w,fluxNew,nFallback)
!
! Purpose:
!   Maps the mass flux through the faces from the old to the new mesh so that the continuity of the cells is kept.
!   fluxOld(1:nFaces of the old mesh) is the flux of the solver, fluxNew the result for the new mesh. u,v,w is the mapped
!   velocity of the new mesh (numTotal values), used only for the faces that cannot be treated otherwise.
!
! Description:
!   For a new face between the cells A and B, with the old cells they come from:
!     - A and B are the same cells as before, or are made of old cells: the sum of the old fluxes through all the old
!       faces between the old cells of A and the old cells of B (exact conservation).
!     - a part of an old cell is next to another cell: the new face is a part of an old face, it takes the flux
!       density (flux / area) of the closest old face between the two old cells, times its own area vector.
!     - the new face is inside an old cell (the face made by a cut): the flux that makes the cell conservative. This is
!       solved cell by cell: a cell with one unknown face gives it from its other faces.
!   A boundary face takes the flux density of the old boundary face it comes from (the closest face of the same face
!   of the initial mesh). The faces left (nFallback) take rho u_f . S_f.
!
  implicit none
  type(amr_map_type), intent(in) :: map
  type(polymesh_type), intent(in) :: pmNew
  real(dp), intent(in) :: rho
  real(dp), dimension(:), intent(in) :: fluxOld
  real(dp), dimension(:), intent(in) :: u,v,w
  real(dp), dimension(:), intent(out) :: fluxNew
  integer, intent(out) :: nFallback

  integer :: f,i,j,g,ca,cb,ka,kb,nInnerOld,nInnerNew,iter,nsolved,c,o,nb,k,ib
  real(dp) :: dmin,dd,sg2,sdot,sumf,fxn,uf,vf,wf
  logical :: found
  logical, dimension(:), allocatable :: known
  integer, dimension(:), allocatable :: nunkCell
  integer, dimension(2) :: cells
  integer :: nO,m
  integer, dimension(:), allocatable :: listA,listB

  nInnerOld = map%pmOld%nInner
  nInnerNew = pmNew%nInner

  allocate( known(pmNew%nFaces) )
  known = .false.
  fluxNew = 0.0_dp
  allocate( listA(map%nOld), listB(map%nOld) )

  ! Boundary faces
  do i=1,map%nNewB
    f = nInnerNew + i
    g = nInnerOld + map%bsrc(i)
    sg2 = map%gOld%arx(g)**2 + map%gOld%ary(g)**2 + map%gOld%arz(g)**2
    sdot = map%gNew%arx(f)*map%gOld%arx(g) + map%gNew%ary(f)*map%gOld%ary(g) + map%gNew%arz(f)*map%gOld%arz(g)
    fluxNew(f) = fluxOld(g) * sdot / sg2
    known(f) = .true.
  enddo

  ! Inner faces
  do f=1,nInnerNew

    cells(1) = pmNew%fown(f)
    cells(2) = pmNew%fnbr(f)
    ca = cells(1)
    cb = cells(2)
    ka = map%kind(ca)
    kb = map%kind(cb)

    call old_cells( ca, listA, nO )
    call old_cells( cb, listB, m )

    if( ka /= 1 .and. kb /= 1 ) then
      ! sum of the fluxes between the sets of old cells
      sumf = 0.0_dp
      found = .false.
      do i=1,nO
        o = listA(i)
        do k=1,map%pmOld%cface(o)%n
          g = map%pmOld%cface(o)%v(k)
          if( map%pmOld%fnbr(g) == 0 ) cycle
          if( map%pmOld%fown(g) == o ) then
            nb = map%pmOld%fnbr(g)
            if( in_list( nb, listB, m ) ) then
              sumf = sumf + fluxOld(g)
              found = .true.
            endif
          else
            nb = map%pmOld%fown(g)
            if( in_list( nb, listB, m ) ) then
              sumf = sumf - fluxOld(g)
              found = .true.
            endif
          endif
        enddo
      enddo
      if( found ) then
        fluxNew(f) = sumf
        known(f) = .true.
      endif

    elseif( .not. ( nO == 1 .and. m == 1 .and. listA(1) == listB(1) ) ) then
      ! a part of an old face: the closest old face between the old cells
      dmin = huge(1.0_dp)
      g = 0
      do i=1,nO
        o = listA(i)
        do k=1,map%pmOld%cface(o)%n
          j = map%pmOld%cface(o)%v(k)
          if( map%pmOld%fnbr(j) == 0 ) cycle
          nb = map%pmOld%fown(j)
          if( nb == o ) nb = map%pmOld%fnbr(j)
          if( .not. in_list( nb, listB, m ) ) cycle
          dd = ( map%gOld%xf(j) - map%gNew%xf(f) )**2 + ( map%gOld%yf(j) - map%gNew%yf(f) )**2 &
             + ( map%gOld%zf(j) - map%gNew%zf(f) )**2
          if( dd < dmin ) then
            dmin = dd
            g = j
          endif
        enddo
      enddo
      if( g > 0 ) then
        sg2 = map%gOld%arx(g)**2 + map%gOld%ary(g)**2 + map%gOld%arz(g)**2
        sdot = map%gNew%arx(f)*map%gOld%arx(g) + map%gNew%ary(f)*map%gOld%ary(g) + map%gNew%arz(f)*map%gOld%arz(g)
        fluxNew(f) = fluxOld(g) * sdot / sg2
        known(f) = .true.
      endif
    endif

  enddo

  ! Faces inside old cells: continuity of the cells that have one such face
  allocate( nunkCell(pmNew%nCells) )
  nunkCell = 0
  do f=1,pmNew%nFaces
    if( known(f) ) cycle
    nunkCell( pmNew%fown(f) ) = nunkCell( pmNew%fown(f) ) + 1
    if( pmNew%fnbr(f) > 0 ) nunkCell( pmNew%fnbr(f) ) = nunkCell( pmNew%fnbr(f) ) + 1
  enddo

  do iter=1,20
    nsolved = 0
    do c=1,pmNew%nCells
      if( nunkCell(c) /= 1 ) cycle
      sumf = 0.0_dp
      g = 0
      do k=1,pmNew%cface(c)%n
        f = pmNew%cface(c)%v(k)
        if( .not. known(f) ) then
          g = f
          cycle
        endif
        if( pmNew%fown(f) == c ) then
          sumf = sumf + fluxNew(f)
        else
          sumf = sumf - fluxNew(f)
        endif
      enddo
      if( g == 0 ) cycle
      if( pmNew%fown(g) == c ) then
        fluxNew(g) = -sumf
      else
        fluxNew(g) = sumf
      endif
      known(g) = .true.
      nunkCell(c) = 0
      if( pmNew%fown(g) == c ) then
        if( pmNew%fnbr(g) > 0 ) nunkCell( pmNew%fnbr(g) ) = nunkCell( pmNew%fnbr(g) ) - 1
      else
        nunkCell( pmNew%fown(g) ) = nunkCell( pmNew%fown(g) ) - 1
      endif
      nsolved = nsolved + 1
    enddo
    if( nsolved == 0 ) exit
  enddo

  ! What is left
  nFallback = 0
  do f=1,pmNew%nFaces
    if( known(f) ) cycle
    nFallback = nFallback + 1
    ca = pmNew%fown(f)
    cb = pmNew%fnbr(f)
    if( cb > 0 ) then
      fxn = map%gNew%facint(f)
      uf = u(ca)*(1.0_dp-fxn) + u(cb)*fxn
      vf = v(ca)*(1.0_dp-fxn) + v(cb)*fxn
      wf = w(ca)*(1.0_dp-fxn) + w(cb)*fxn
    else
      ib = pmNew%nCells + f - pmNew%nInner
      uf = u(ib)
      vf = v(ib)
      wf = w(ib)
    endif
    fluxNew(f) = rho*( uf*map%gNew%arx(f) + vf*map%gNew%ary(f) + wf*map%gNew%arz(f) )
  enddo

  deallocate( known, nunkCell, listA, listB )

contains

  subroutine old_cells(cn,list,n)
    ! old cells a new cell comes from
    integer, intent(in) :: cn
    integer, dimension(:), intent(out) :: list
    integer, intent(out) :: n
    if( map%kind(cn) == 2 ) then
      n = map%rptr(cn+1) - map%rptr(cn)
      list(1:n) = map%rlist( map%rptr(cn):map%rptr(cn+1)-1 )
    else
      n = 1
      list(1) = map%src(cn)
    endif
  end subroutine

  logical function in_list(val,list,n)
    integer, intent(in) :: val,n
    integer, dimension(:), intent(in) :: list
    integer :: q
    in_list = .false.
    do q=1,n
      if( list(q) == val ) then
        in_list = .true.
        return
      endif
    enddo
  end function

end subroutine


subroutine amr_map_restart(map,pmNew,fileOld,fileNew,rho,nCell,nFlux,nOther,nBnd,nFluxFallback)
!
! Purpose:
!   Maps the restart file of the solver (unformatted sequential file, records written by write_restart_files) from
!   the old to the new mesh. The records are recognised by their size: a record of numTotal reals (cells and
!   boundary faces) is a field and is mapped with amr_map_field, a record of numFaces reals is the mass flux, which
!   is mapped by amr_map_flux (the three records that follow the flux are u, v, w), a record of
!   numWallFaces reals is a wall face field (wall viscosity) and takes the value of the old wall face the new one comes
!   from, any other record (time, constants) is copied.
!
  implicit none
  type(amr_map_type), intent(in) :: map
  type(polymesh_type), intent(in) :: pmNew
  character(len=*), intent(in) :: fileOld,fileNew
  real(dp), intent(in) :: rho
  integer, intent(out) :: nCell,nFlux,nOther,nBnd,nFluxFallback

  type(record_type), dimension(:), allocatable :: rec
  integer :: nrec,k,i,nTotOld,nTotNew,nFaceOld
  real(dp), dimension(:), allocatable :: phiOld,phiNew,u,v,w,fl,bOld,bNew,fOld
  integer :: nFallback,nWallOld,nWallNew
  integer, dimension(:), allocatable :: oldWallIdx,newWallIdx

  nCell = 0
  nFlux = 0
  nBnd = 0
  nFluxFallback = 0

  nTotOld = map%nOld + map%nOldB
  nTotNew = map%nNew + map%nNewB
  nFaceOld = map%pmOld%nFaces

  if( nTotOld == nFaceOld ) then
    write(*,'(a)') ' amr_map_restart: numTotal equals numFaces, the records cannot be recognised by their size.'
    stop
  endif

  ! Numbering of the wall faces (the faces of the patches of type 'wall', in the order of the patches)
  allocate( oldWallIdx(map%nOldB), newWallIdx(map%nNewB) )
  call wall_numbering( map%pmOld, oldWallIdx, nWallOld )
  call wall_numbering( pmNew, newWallIdx, nWallNew )

  allocate( rec(512) )
  call amr_read_records( fileOld, nTotOld, nFaceOld, nWallOld, rec, nrec )

  ! Fields
  allocate( phiOld(nTotOld), phiNew(nTotNew) )
  do k=1,nrec
    if( rec(k)%kind /= 1 ) cycle
    phiOld = transfer( rec(k)%raw, phiOld )
    call amr_map_field( map, phiOld, phiNew )
    deallocate( rec(k)%raw )
    allocate( rec(k)%raw(8*nTotNew) )
    rec(k)%raw = transfer( phiNew, rec(k)%raw )
    nCell = nCell + 1
  enddo

  ! Wall face fields (wall viscosity, ...): value of the old wall face the new one comes from
  allocate( bOld(nWallOld), bNew(nWallNew) )
  do k=1,nrec
    if( rec(k)%kind /= 3 ) cycle
    bOld = transfer( rec(k)%raw, bOld )
    do i=1,map%nNewB
      if( newWallIdx(i) > 0 ) bNew( newWallIdx(i) ) = bOld( oldWallIdx( map%bsrc(i) ) )
    enddo
    deallocate( rec(k)%raw )
    allocate( rec(k)%raw(8*nWallNew) )
    rec(k)%raw = transfer( bNew, rec(k)%raw )
    nBnd = nBnd + 1
  enddo
  deallocate( bOld, bNew )

  ! Fluxes from the mapped velocity
  allocate( u(nTotNew), v(nTotNew), w(nTotNew), fl(pmNew%nFaces), fOld(nFaceOld) )
  do k=1,nrec
    if( rec(k)%kind /= 2 ) cycle
    if( k+3 > nrec ) cycle
    if( rec(k+1)%kind /= 1 .or. rec(k+2)%kind /= 1 .or. rec(k+3)%kind /= 1 ) cycle
    u = transfer( rec(k+1)%raw, u )
    v = transfer( rec(k+2)%raw, v )
    w = transfer( rec(k+3)%raw, w )
    fOld = transfer( rec(k)%raw, fOld )
    call amr_map_flux( map, pmNew, rho, fOld, u, v, w, fl, nFallback )
    deallocate( rec(k)%raw )
    allocate( rec(k)%raw(8*pmNew%nFaces) )
    rec(k)%raw = transfer( fl, rec(k)%raw )
    nFlux = nFlux + 1
    nFluxFallback = nFluxFallback + nFallback
  enddo

  nOther = nrec - nCell - nFlux - nBnd

  call amr_write_records( fileNew, rec, nrec )

  deallocate( rec, phiOld, phiNew, u, v, w, fl, fOld, oldWallIdx, newWallIdx )

end subroutine


subroutine wall_numbering(pm,idx,nWall)
!
! Purpose:
!   Number of the wall faces: idx(j) is the number of the boundary face j among the faces of the wall patches
!   (patches of the type 'wall', in the order of the patches), 0 if it is not a wall face.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  integer, dimension(:), intent(out) :: idx
  integer, intent(out) :: nWall

  integer :: ip,i,j

  idx = 0
  nWall = 0
  do ip=1,pm%nPatches
    if( trim(pm%ptype(ip)) /= 'wall' ) cycle
    do i=1,pm%pcount(ip)
      j = pm%pstart(ip) + i - pm%nInner
      nWall = nWall + 1
      idx(j) = nWall
    enddo
  enddo

end subroutine


subroutine amr_partition(a,nparts,part,imbalance,cellweight)
!
! Purpose:
!   Refinement tree partitioning: part(c) = 0..nparts-1 is the process of the cell c. The leaves of the tree in the
!   depth-first order, with the roots in the Morton order, are cut into pieces of equal weight (the cell weight
!   cellweight(c), default 1). The pieces are compact because the order follows the tree, and a refinement or a
!   coarsening only moves the cuts a little.
!
  implicit none
  type(amr_type), intent(in) :: a
  integer, intent(in) :: nparts
  integer, dimension(:), intent(out) :: part
  real(dp), intent(out), optional :: imbalance
  real(dp), dimension(:), intent(in), optional :: cellweight

  integer :: i,nleaf
  integer, dimension(:), allocatable :: leaf,cellOfNode,lpart
  real(dp), dimension(:), allocatable :: w

  call reftree_leaves( a%tree, leaf, nleaf )

  allocate( cellOfNode(a%tree%nNodes) )
  cellOfNode = 0
  do i=1,a%cur%nCells
    cellOfNode( a%cellnode(i) ) = i
  enddo

  allocate( w(nleaf), lpart(nleaf) )
  do i=1,nleaf
    w(i) = 1.0_dp
    if( present(cellweight) ) w(i) = cellweight( cellOfNode(leaf(i)) )
  enddo

  if( present(imbalance) ) then
    call reftree_partition( w, nparts, lpart, imbalance )
  else
    call reftree_partition( w, nparts, lpart )
  endif

  do i=1,nleaf
    part( cellOfNode(leaf(i)) ) = lpart(i)
  enddo

  deallocate( leaf, cellOfNode, w, lpart )

end subroutine


function amr_memory(a) result(bytes)
!
! Purpose:
!   Memory used by the adaptation state, in bytes (the tree, the initial mesh, the current mesh).
!
  implicit none
  type(amr_type), intent(in) :: a
  integer(8) :: bytes

  bytes = polymesh_memory( a%base ) + polymesh_memory( a%cur ) + reftree_memory( a%tree )
  if( allocated(a%cellnode) ) bytes = bytes + 4_8*size(a%cellnode)

end function

end module
