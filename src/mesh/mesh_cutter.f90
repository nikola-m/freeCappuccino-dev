module mesh_cutter
!
! Purpose:
!   Mesh cutter: splits cells of an arbitrary polyhedral mesh by a plane (bisection), the building block
!   of adaptive mesh refinement in freeCappuccino.
!
! Description:
!   The mesh is described by four basic entities: points, faces (ordered lists of point labels), cells
!   (lists of faces) and edges (pairs of points, implicit in the faces). Here the face based description of
!   freeCappuccino is used: every face has an owner cell and, if it is an inner face, a neighbour cell,
!   and the node order of a face gives the normal pointing from the owner to the neighbour (outward from the owner).
!
!   Cutting a cell C by the plane  n.x = d  works as follows:
!   1. The points of every face of C are classified as lying on the negative side, on the positive side or on the
!      plane. Faces crossing the plane are clipped into two faces, intersection points are created on the cut edges
!      (one point per cut edge, shared by the faces that have that edge).
!   2. The segments of the clipped faces that lie in the plane are chained into the loop that bounds the new
!      internal face. The cutter refuses to cut (ok = .false.) if the segments do not make one single closed loop
!      (a non-convex cell cut in several places), if a new face would have more than nomax nodes (the size of the
!      face arrays of the 'geometry' module), if a piece has a non positive volume or is too small. In that case
!      the mesh is not changed.
!   3. The cell keeps its number for the negative part, the positive part is a new cell. The new internal face has the
!      negative part as the owner. A face that was clipped is replaced by two faces which both keep the owner and
!      the neighbour, so the cell on the other side of the face becomes a polyhedron with an additional face.
!      That is the reason why no hanging node treatment, and no constraint on the refinement level of neighbouring
!      cells, is needed in a face based finite volume code: a mesh with a face between a coarse cell and
!      several fine cells is a valid mesh, the faces are simply the small ones.
!
!   Since every cut is a bisection by a plane of any orientation, the refinement can be anisotropic and the cell
!   can be any polyhedron (hexahedron, tetrahedron, prism, pyramid, polyhedron).
!
!   The routines work on a copy of the mesh data held in a derived type, polymesh_type, so that the arrays
!   of the 'geometry' module of a running solver are not touched. polymesh_from_geometry fills it from
!   the 'geometry' module, polymesh_write_native writes a mesh that the solver can read with read_mesh
!   (the native format of freeCappuccino), together with the templates for the VTK output.
!
! Licensing:
!   This code is distributed under the GNU GPL license.
!
  use types
  use geometry, only: nomax
  use refinement_tree, only: sort_keys

  implicit none

  private

  ! List of integers with its own length, used for faces of a cell.
  type, public :: ilist_type
    integer :: n = 0
    integer, dimension(:), allocatable :: v
  end type

  ! Polyhedral mesh description. Faces: arrays of size >= nFaces, cells: size >= nCells.
  type, public :: polymesh_type
    integer :: nPoints = 0
    integer :: nFaces = 0
    integer :: nCells = 0
    integer :: nInner = 0                                  ! number of inner faces (finalized mesh only)
    integer :: nBoundary = 0                               ! number of boundary faces (finalized mesh only)
    integer :: nPatches = 0
    real(dp), dimension(:), allocatable :: px,py,pz       ! coordinates of points
    integer, dimension(:,:), allocatable :: fnode          ! (nomax,face) point labels, outward from the owner
    integer, dimension(:), allocatable :: fnn              ! number of points of a face
    integer, dimension(:), allocatable :: fown             ! owner cell
    integer, dimension(:), allocatable :: fnbr             ! neighbour cell, 0 for a boundary face
    integer, dimension(:), allocatable :: fpatch           ! boundary patch of a boundary face, 0 for inner faces
    integer, dimension(:), allocatable :: fbase            ! face of the initial mesh this face is a part of (0: new face)
    type(ilist_type), dimension(:), allocatable :: cface   ! faces of every cell
    character(len=30), dimension(:), allocatable :: pname  ! patch names
    character(len=15), dimension(:), allocatable :: ptype  ! patch types
    integer, dimension(:), allocatable :: pstart           ! first face of the patch, 0-based (finalized mesh only)
    integer, dimension(:), allocatable :: pcount           ! number of faces of the patch
    integer(8), dimension(:), allocatable :: ekey          ! registry of edges that have been split by a cut: key of the
    integer, dimension(:), allocatable :: eval             ! edge (smaller and larger point label) and the point on it
    integer :: nEdgeSplit = 0
  end type

  ! Geometry of a finalized mesh (inner faces first), computed in the same way as in the 'geometry' module.
  type, public :: meshgeom_type
    real(dp), dimension(:), allocatable :: xc,yc,zc        ! cell centres
    real(dp), dimension(:), allocatable :: vol             ! cell volumes
    real(dp), dimension(:), allocatable :: arx,ary,arz     ! face area vectors
    real(dp), dimension(:), allocatable :: xf,yf,zf        ! face centres
    real(dp), dimension(:), allocatable :: facint          ! interpolation factor of inner faces
  end type

  ! Result of the mesh check.
  type, public :: meshcheck_type
    real(dp) :: maxClosure = 0.0_dp                        ! max over cells of |sum of area vectors| / sum of |area vectors|
    real(dp) :: minVol = 0.0_dp
    real(dp) :: totalVol = 0.0_dp
    integer :: nNegVol = 0                                 ! cells with a volume <= 0
    integer :: nBadOrient = 0                              ! faces whose normal does not point from the owner to the neighbour
    integer :: nBadOrder = 0                               ! inner faces with owner >= neighbour or not sorted
    integer :: nMaxFacePts = 0                             ! largest number of points of a face
  end type

  ! fnmax (the face size limit) was nomax, a compile-time constant; nomax is now set when the mesh is read.

  ! Reason of the last refused cut of polymesh_cut_cell (for diagnostics), 0 after a successful cut.
  integer, public :: cut_reason = 0

  public :: polymesh_destroy, polymesh_copy, polymesh_build_cellfaces
  public :: polymesh_from_geometry
  public :: polymesh_cut_cell
  public :: polymesh_finalize
  public :: polymesh_geometry, polymesh_check
  public :: polymesh_cell_extent
  public :: polymesh_read_native, polymesh_write_native, polymesh_write_vtk_templates
  public :: polymesh_memory

contains


subroutine polymesh_destroy(pm)
  implicit none
  type(polymesh_type), intent(inout) :: pm

  if( allocated(pm%px) ) deallocate( pm%px, pm%py, pm%pz )
  if( allocated(pm%fnode) ) deallocate( pm%fnode )
  if( allocated(pm%fnn) ) deallocate( pm%fnn )
  if( allocated(pm%fown) ) deallocate( pm%fown )
  if( allocated(pm%fnbr) ) deallocate( pm%fnbr )
  if( allocated(pm%fpatch) ) deallocate( pm%fpatch )
  if( allocated(pm%fbase) ) deallocate( pm%fbase )
  if( allocated(pm%cface) ) deallocate( pm%cface )
  if( allocated(pm%pname) ) deallocate( pm%pname )
  if( allocated(pm%ptype) ) deallocate( pm%ptype )
  if( allocated(pm%pstart) ) deallocate( pm%pstart )
  if( allocated(pm%pcount) ) deallocate( pm%pcount )
  if( allocated(pm%ekey) ) deallocate( pm%ekey, pm%eval )

  pm%nEdgeSplit = 0
  pm%nPoints = 0
  pm%nFaces = 0
  pm%nCells = 0
  pm%nInner = 0
  pm%nBoundary = 0
  pm%nPatches = 0

end subroutine


subroutine ilist_append(l,val)
  implicit none
  type(ilist_type), intent(inout) :: l
  integer, intent(in) :: val

  integer, dimension(:), allocatable :: tmp

  if( .not. allocated(l%v) ) then
    allocate( l%v(8) )
    l%n = 0
  elseif( l%n >= size(l%v) ) then
    allocate( tmp(2*size(l%v)) )
    tmp(1:l%n) = l%v(1:l%n)
    call move_alloc( tmp, l%v )
  endif

  l%n = l%n + 1
  l%v(l%n) = val

end subroutine


function edgesplit_get(pm,a,b) result(m)
!
! Purpose:
!   Returns the point that splits the edge a-b (a cut created it), or 0 if the edge has not been split.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  integer, intent(in) :: a,b
  integer :: m

  integer(8) :: key
  integer :: h,cap

  m = 0
  if( pm%nEdgeSplit == 0 ) return

  key = int(min(a,b),8)*4294967296_8 + int(max(a,b),8)
  cap = size(pm%ekey)
  h = int( iand( key*2654435761_8, int(cap-1,8) ) )

  do while( pm%ekey(h+1) /= -1_8 )
    if( pm%ekey(h+1) == key ) then
      m = pm%eval(h+1)
      return
    endif
    h = iand( h+1, cap-1 )
  enddo

end function


subroutine edgesplit_put(pm,a,b,m)
!
! Purpose:
!   Registers that the edge a-b has been split by the point m.
!
  implicit none
  type(polymesh_type), intent(inout) :: pm
  integer, intent(in) :: a,b,m

  integer(8) :: key
  integer :: h,cap,i
  integer(8), dimension(:), allocatable :: okey
  integer, dimension(:), allocatable :: oval

  if( .not. allocated(pm%ekey) ) then
    allocate( pm%ekey(1024), pm%eval(1024) )
    pm%ekey = -1_8
    pm%eval = 0
    pm%nEdgeSplit = 0
  endif

  if( 2*(pm%nEdgeSplit+1) > size(pm%ekey) ) then   ! rehash, load factor stays below 1/2
    cap = size(pm%ekey)
    call move_alloc( pm%ekey, okey )
    call move_alloc( pm%eval, oval )
    allocate( pm%ekey(2*cap), pm%eval(2*cap) )
    pm%ekey = -1_8
    pm%eval = 0
    do i=1,cap
      if( okey(i) /= -1_8 ) then
        h = int( iand( okey(i)*2654435761_8, int(2*cap-1,8) ) )
        do while( pm%ekey(h+1) /= -1_8 )
          h = iand( h+1, 2*cap-1 )
        enddo
        pm%ekey(h+1) = okey(i)
        pm%eval(h+1) = oval(i)
      endif
    enddo
    deallocate( okey, oval )
  endif

  key = int(min(a,b),8)*4294967296_8 + int(max(a,b),8)
  cap = size(pm%ekey)
  h = int( iand( key*2654435761_8, int(cap-1,8) ) )
  do while( pm%ekey(h+1) /= -1_8 )
    h = iand( h+1, cap-1 )
  enddo
  pm%ekey(h+1) = key
  pm%eval(h+1) = m
  pm%nEdgeSplit = pm%nEdgeSplit + 1

end subroutine


subroutine polymesh_reserve(pm,nP,nF,nC)
!
! Purpose:
!   Makes sure that the arrays can hold nP points, nF faces and nC cells. Only grows the arrays.
!
  implicit none
  type(polymesh_type), intent(inout) :: pm
  integer, intent(in) :: nP,nF,nC

  integer :: cap,newcap
  real(dp), dimension(:), allocatable :: rtmp
  integer, dimension(:), allocatable :: itmp
  integer, dimension(:,:), allocatable :: i2tmp
  type(ilist_type), dimension(:), allocatable :: ltmp
  integer :: i

  if( .not. allocated(pm%px) ) then
    allocate( pm%px(max(nP,1)), pm%py(max(nP,1)), pm%pz(max(nP,1)) )
  endif
  cap = size(pm%px)
  if( nP > cap ) then
    newcap = max( nP, 2*cap )
    allocate( rtmp(newcap) ); rtmp(1:pm%nPoints) = pm%px(1:pm%nPoints); call move_alloc( rtmp, pm%px )
    allocate( rtmp(newcap) ); rtmp(1:pm%nPoints) = pm%py(1:pm%nPoints); call move_alloc( rtmp, pm%py )
    allocate( rtmp(newcap) ); rtmp(1:pm%nPoints) = pm%pz(1:pm%nPoints); call move_alloc( rtmp, pm%pz )
  endif

  if( .not. allocated(pm%fnn) ) then
    allocate( pm%fnode(nomax,max(nF,1)), pm%fnn(max(nF,1)), pm%fown(max(nF,1)) )
    allocate( pm%fnbr(max(nF,1)), pm%fpatch(max(nF,1)), pm%fbase(max(nF,1)) )
  endif
  cap = size(pm%fnn)
  if( nF > cap ) then
    newcap = max( nF, 2*cap )
    allocate( i2tmp(nomax,newcap) ); i2tmp(:,1:pm%nFaces) = pm%fnode(:,1:pm%nFaces); call move_alloc( i2tmp, pm%fnode )
    allocate( itmp(newcap) ); itmp(1:pm%nFaces) = pm%fnn(1:pm%nFaces); call move_alloc( itmp, pm%fnn )
    allocate( itmp(newcap) ); itmp(1:pm%nFaces) = pm%fown(1:pm%nFaces); call move_alloc( itmp, pm%fown )
    allocate( itmp(newcap) ); itmp(1:pm%nFaces) = pm%fnbr(1:pm%nFaces); call move_alloc( itmp, pm%fnbr )
    allocate( itmp(newcap) ); itmp(1:pm%nFaces) = pm%fpatch(1:pm%nFaces); call move_alloc( itmp, pm%fpatch )
    allocate( itmp(newcap) ); itmp(1:pm%nFaces) = pm%fbase(1:pm%nFaces); call move_alloc( itmp, pm%fbase )
  endif

  if( allocated(pm%cface) ) then
    cap = size(pm%cface)
    if( nC > cap ) then
      newcap = max( nC, 2*cap )
      allocate( ltmp(newcap) )
      do i=1,pm%nCells
        call move_alloc( pm%cface(i)%v, ltmp(i)%v )
        ltmp(i)%n = pm%cface(i)%n
      enddo
      call move_alloc( ltmp, pm%cface )
    endif
  endif

end subroutine


subroutine polymesh_copy(src,dst,extraPoints,extraFaces,extraCells)
!
! Purpose:
!   Copies a mesh, optionally with room for extra points, faces and cells. The lists of faces of the cells
!   are copied if they exist in src.
!
  implicit none
  type(polymesh_type), intent(in) :: src
  type(polymesh_type), intent(inout) :: dst
  integer, intent(in), optional :: extraPoints,extraFaces,extraCells

  integer :: ep,ef,ec,i

  ep = 0; ef = 0; ec = 0
  if( present(extraPoints) ) ep = extraPoints
  if( present(extraFaces) ) ef = extraFaces
  if( present(extraCells) ) ec = extraCells

  call polymesh_destroy( dst )

  dst%nPoints = src%nPoints
  dst%nFaces = src%nFaces
  dst%nCells = src%nCells
  dst%nInner = src%nInner
  dst%nBoundary = src%nBoundary
  dst%nPatches = src%nPatches

  if( allocated(src%cface) ) allocate( dst%cface(src%nCells+ec) )

  call polymesh_reserve( dst, src%nPoints+ep, src%nFaces+ef, src%nCells+ec )

  dst%px(1:src%nPoints) = src%px(1:src%nPoints)
  dst%py(1:src%nPoints) = src%py(1:src%nPoints)
  dst%pz(1:src%nPoints) = src%pz(1:src%nPoints)

  dst%fnode(:,1:src%nFaces) = src%fnode(:,1:src%nFaces)
  dst%fnn(1:src%nFaces) = src%fnn(1:src%nFaces)
  dst%fown(1:src%nFaces) = src%fown(1:src%nFaces)
  dst%fnbr(1:src%nFaces) = src%fnbr(1:src%nFaces)
  dst%fpatch(1:src%nFaces) = src%fpatch(1:src%nFaces)
  dst%fbase(1:src%nFaces) = src%fbase(1:src%nFaces)

  if( allocated(src%pname) ) then
    allocate( dst%pname(src%nPatches), dst%ptype(src%nPatches) )
    dst%pname = src%pname(1:src%nPatches)
    dst%ptype = src%ptype(1:src%nPatches)
  endif
  if( allocated(src%pstart) ) then
    allocate( dst%pstart(src%nPatches), dst%pcount(src%nPatches) )
    dst%pstart = src%pstart(1:src%nPatches)
    dst%pcount = src%pcount(1:src%nPatches)
  endif

  if( allocated(src%cface) ) then
    do i=1,src%nCells
      dst%cface(i)%n = src%cface(i)%n
      allocate( dst%cface(i)%v( max(8,src%cface(i)%n+4) ) )
      dst%cface(i)%v(1:src%cface(i)%n) = src%cface(i)%v(1:src%cface(i)%n)
    enddo
  endif

end subroutine


subroutine polymesh_build_cellfaces(pm)
!
! Purpose:
!   Builds the list of faces of every cell from owner and neighbour.
!
  implicit none
  type(polymesh_type), intent(inout) :: pm

  integer :: f,i
  integer, dimension(:), allocatable :: cnt

  if( allocated(pm%cface) ) deallocate( pm%cface )
  allocate( pm%cface(pm%nCells) )

  allocate( cnt(pm%nCells) )
  cnt = 0
  do f=1,pm%nFaces
    cnt( pm%fown(f) ) = cnt( pm%fown(f) ) + 1
    if( pm%fnbr(f) > 0 ) cnt( pm%fnbr(f) ) = cnt( pm%fnbr(f) ) + 1
  enddo

  do i=1,pm%nCells
    allocate( pm%cface(i)%v( cnt(i)+4 ) )
    pm%cface(i)%n = 0
  enddo

  do f=1,pm%nFaces
    call ilist_append( pm%cface( pm%fown(f) ), f )
    if( pm%fnbr(f) > 0 ) call ilist_append( pm%cface( pm%fnbr(f) ), f )
  enddo

  deallocate( cnt )

end subroutine


subroutine polymesh_from_geometry(pm)
!
! Purpose:
!   Creates the polymesh from the arrays of the 'geometry' module (after read_mesh has been called).
!
  use geometry, only: numNodes,numCells,numFaces,numInnerFaces,numBoundaries,x,y,z,node,nnodes,owner,neighbour, &
                      bcname,bctype,nfaces,startFace
  implicit none
  type(polymesh_type), intent(inout) :: pm

  integer :: f,ib,i,k

  call polymesh_destroy( pm )

  pm%nPoints = numNodes
  pm%nFaces = numFaces
  pm%nCells = numCells
  pm%nInner = numInnerFaces
  pm%nBoundary = numFaces - numInnerFaces
  pm%nPatches = numBoundaries

  call polymesh_reserve( pm, numNodes, numFaces, numCells )

  pm%px(1:numNodes) = x(1:numNodes)
  pm%py(1:numNodes) = y(1:numNodes)
  pm%pz(1:numNodes) = z(1:numNodes)

  do f=1,numFaces
    pm%fnn(f) = nnodes(f)
    pm%fnode(:,f) = 0
    do k=1,nnodes(f)
      pm%fnode(k,f) = node(k,f)
    enddo
    pm%fown(f) = owner(f)
    pm%fnbr(f) = 0
    if( f <= numInnerFaces ) pm%fnbr(f) = neighbour(f)
    pm%fpatch(f) = 0
    pm%fbase(f) = f
  enddo

  allocate( pm%pname(numBoundaries), pm%ptype(numBoundaries), pm%pstart(numBoundaries), pm%pcount(numBoundaries) )

  do ib=1,numBoundaries
    pm%pname(ib) = bcname(ib)
    pm%ptype(ib) = bctype(ib)
    pm%pstart(ib) = startFace(ib)
    pm%pcount(ib) = nfaces(ib)
    do i=1,nfaces(ib)
      pm%fpatch( startFace(ib)+i ) = ib
    enddo
  enddo

  call polymesh_build_cellfaces( pm )

end subroutine


subroutine polymesh_cut_cell(pm,c,nxx,nyy,nzz,d,ok,newCell,minFrac,vneg,vpos)
!
! Purpose:
!   Cuts cell c by the plane n.x = d. The part on the negative side keeps the number c, the part on the
!   positive side becomes the cell newCell = pm%nCells (after the call). If ok = .false. nothing is changed.
!   The cell face lists pm%cface must exist.
!
  implicit none
  type(polymesh_type), intent(inout) :: pm
  integer, intent(in) :: c
  real(dp), intent(in) :: nxx,nyy,nzz,d
  logical, intent(out) :: ok
  integer, intent(out) :: newCell
  real(dp), intent(in), optional :: minFrac       ! smallest allowed volume fraction of a part, default 1e-4
  real(dp), intent(out), optional :: vneg,vpos   ! volumes of the two parts

  ! Work space: a cell can have up to mf faces, polygons up to mv points
  integer, parameter :: mf = 64
  integer, parameter :: mv = 16
  integer, parameter :: mt = 256     ! new points on cut edges
  integer, parameter :: mc = 128     ! points of the loop of the cut face
  integer, parameter :: mo = 512     ! points that lie on the plane

  real(dp) :: n(3),dn,tol,smin,smax,s1,s2,tt,fr,vn,vp,vc,vtot,vorig,xr(3)
  real(dp) :: tpx(mt),tpy(mt),tpz(mt)
  real(dp) :: sv(mv)
  integer :: ea(mt),eb(mt),eid(mt)
  integer :: nSeg,w
  real(dp) :: bbmin(3),bbmax(3),tolw,xq,yq,zq
  integer :: nf,i,j,k,f,a,b,nNew,ne,nl,e2,cur,iside(mv),iloc,fcut,nfnew,o,nc,no,nt,ov(nomax),pl(mv)
  logical :: overflow
  integer :: fid(mf),ckind(mf),nvo(mf),vo(mv,mf)
  integer :: nneg(mf),negv(mv,mf),npos(mf),posv(mv,mf)
  integer :: onp(mo),nonp
  integer :: cs(mc),ce(mc),loop(mc)
  logical :: flip(mf),used(mc),found,hasNeg,hasPos
  integer :: nposEdges
  type(ilist_type) :: lneg,lpos

  ok = .false.
  newCell = 0
  cut_reason = 0

  fr = 1.0e-4_dp
  if( present(minFrac) ) fr = minFrac

  dn = sqrt( nxx**2 + nyy**2 + nzz**2 )
  if( dn < 1.0e-30_dp ) then
    cut_reason = 1
    return
  endif
  n = [ nxx, nyy, nzz ] / dn

  nf = pm%cface(c)%n
  if( nf > mf .or. nf < 4 ) then
    cut_reason = 2
    return
  endif
  ! Oriented (outward from c) polygons of the faces of c; signed distance range of the points
  smin = huge(1.0_dp)
  smax = -huge(1.0_dp)
  bbmin = huge(1.0_dp)
  bbmax = -huge(1.0_dp)
  do i=1,nf
    f = pm%cface(c)%v(i)
    fid(i) = f
    flip(i) = ( pm%fnbr(f) == c )
    no = pm%fnn(f)
    do k=1,no
      if( flip(i) ) then
        ov(k) = pm%fnode( no+1-k, f )
      else
        ov(k) = pm%fnode( k, f )
      endif
    enddo
    ! the polygon with the points that earlier cuts have created on its edges (they may be missing in the
    ! stored face, because the face does not take part in the cut that created them)
    nt = 0
    overflow = .false.
    do k=1,no
      j = k + 1
      if( j > no ) j = 1
      call add_pt( ov(k) )
      call expand_edge( ov(k), ov(j) )
    enddo
    if( overflow ) then
      cut_reason = 3
      return
    endif
    nvo(i) = nt
    vo(1:nt,i) = pl(1:nt)
    do k=1,nvo(i)
      s1 = dist( vo(k,i) )
      smin = min( smin, s1 )
      smax = max( smax, s1 )
      bbmin = min( bbmin, [ px_of(vo(k,i)), py_of(vo(k,i)), pz_of(vo(k,i)) ] )
      bbmax = max( bbmax, [ px_of(vo(k,i)), py_of(vo(k,i)), pz_of(vo(k,i)) ] )
    enddo
  enddo

  ! The plane has to go through the inside of the cell
  tol = 1.0e-7_dp * ( smax - smin )
  if( smin >= -tol .or. smax <= tol ) then
    cut_reason = 4
    return
  endif
  nNew = 0
  nSeg = 0
  nonp = 0
  nposEdges = 0

  ! points that an intersection point may coincide with: the points of the cell lying on the plane
  tolw = 1.0e-6_dp * sqrt( sum( ( bbmax - bbmin )**2 ) )
  do i=1,nf
    do k=1,nvo(i)
      if( abs( dist( vo(k,i) ) ) <= tol ) call add_onp( vo(k,i) )
    enddo
  enddo

  ! 1. classify faces and clip the ones that are crossed by the plane
  do i=1,nf

    hasNeg = .false.
    hasPos = .false.
    do k=1,nvo(i)
      s1 = dist( vo(k,i) )
      sv(k) = s1
      if( s1 > tol ) then
        iside(k) = 1
        hasPos = .true.
      elseif( s1 < -tol ) then
        iside(k) = -1
        hasNeg = .true.
      else
        iside(k) = 0
        call add_onp( vo(k,i) )
      endif
    enddo

    nneg(i) = 0
    npos(i) = 0

    if( .not. hasNeg .and. .not. hasPos ) then
      cut_reason = 99
      return
    endif

    if( hasNeg .and. .not. hasPos ) then

      ckind(i) = -1
      nneg(i) = nvo(i)
      negv(1:nvo(i),i) = vo(1:nvo(i),i)

    elseif( hasPos .and. .not. hasNeg ) then

      ckind(i) = 1
      npos(i) = nvo(i)
      posv(1:nvo(i),i) = vo(1:nvo(i),i)

    else

      ckind(i) = 0

      do k=1,nvo(i)
        j = k + 1
        if( j > nvo(i) ) j = 1

        if( iside(k) <= 0 ) then
          nneg(i) = nneg(i) + 1
          if( nneg(i) > mv ) then
            cut_reason = 5
            return
          endif
          negv(nneg(i),i) = vo(k,i)
        endif
        if( iside(k) >= 0 ) then
          npos(i) = npos(i) + 1
          if( npos(i) > mv ) then
            cut_reason = 6
            return
          endif
          posv(npos(i),i) = vo(k,i)
        endif

        if( iside(k)*iside(j) < 0 ) then
          ! the edge k-j crosses the plane; create the point (or find it if the other face of this cell
          ! sharing the edge has already created it)
          a = min( vo(k,i), vo(j,i) )
          b = max( vo(k,i), vo(j,i) )
          iloc = 0
          do e2=1,nSeg
            if( ea(e2) == a .and. eb(e2) == b ) then
              iloc = e2
              exit
            endif
          enddo
          if( iloc == 0 ) then
            if( nSeg >= mt ) then
              cut_reason = 7
              return
            endif
            s1 = sv(k)
            s2 = sv(j)
            tt = s1 / ( s1 - s2 )
            xq = px_of( vo(k,i) ) + tt * ( px_of( vo(j,i) ) - px_of( vo(k,i) ) )
            yq = py_of( vo(k,i) ) + tt * ( py_of( vo(j,i) ) - py_of( vo(k,i) ) )
            zq = pz_of( vo(k,i) ) + tt * ( pz_of( vo(j,i) ) - pz_of( vo(k,i) ) )
            nSeg = nSeg + 1
            ea(nSeg) = a
            eb(nSeg) = b
            ! an earlier cut may have created a point where this edge crosses the plane without
            ! registering it on this edge (crossing lines of two cuts): use that point
            w = find_weld( xq, yq, zq )
            if( w > 0 ) then
              eid(nSeg) = w
            else
              nNew = nNew + 1
              tpx(nNew) = xq
              tpy(nNew) = yq
              tpz(nNew) = zq
              eid(nSeg) = pm%nPoints + nNew
              call add_onp( eid(nSeg) )
            endif
            iloc = nSeg
          endif
          nneg(i) = nneg(i) + 1
          npos(i) = npos(i) + 1
          if( nneg(i) > mv .or. npos(i) > mv ) then
            cut_reason = 8
            return
          endif
          negv(nneg(i),i) = eid(iloc)
          posv(npos(i),i) = eid(iloc)
        endif
      enddo

    endif

    ! points in a straight line are not needed, and the count of points of a face is limited
    if( nneg(i) > 0 ) then
      call clean_polygon( nneg(i), negv(:,i) )
      if( nneg(i) < 3 .or. nneg(i) > nomax ) then
        cut_reason = 9
        return
      endif
    endif
    if( npos(i) > 0 ) then
      call clean_polygon( npos(i), posv(:,i) )
      if( npos(i) < 3 .or. npos(i) > nomax ) then
        cut_reason = 10
        return
      endif
    endif

  enddo

  ! 2. the loop of the cut face. Edges of the polygons of the negative part that lie in the plane (both
  !    points on the plane), taken in the direction opposite to the one in the negative part. Edges are
  !    taken before the removal of the points in a straight line, so use the unclean polygons for the edges:
  !    they are rebuilt here from vo and the intersection points.
  ne = 0
  do i=1,nf
    if( ckind(i) == 1 ) cycle
    call edges_in_plane( i, .true., ne, cs, ce, mc, found )
    if( .not. found ) then
      cut_reason = 11
      return
    endif
  enddo

  do i=1,nf
    if( ckind(i) == -1 ) cycle
    call edges_in_plane( i, .false., nposEdges, cs, ce, mc, found )  ! only counts
  enddo

  if( ne < 3 .or. nposEdges /= ne ) then
    cut_reason = 12
    return
  endif
  used = .false.
  nl = 1
  loop(1) = cs(1)
  used(1) = .true.
  cur = ce(1)
  do while( cur /= loop(1) )
    found = .false.
    do e2=1,ne
      if( .not. used(e2) .and. cs(e2) == cur ) then
        nl = nl + 1
        if( nl > mc ) then
          cut_reason = 13
          return
        endif
        loop(nl) = cs(e2)
        used(e2) = .true.
        cur = ce(e2)
        found = .true.
        exit
      endif
    enddo
    if( .not. found ) then
      cut_reason = 14
      return
    endif
  enddo
  if( nl /= ne ) then
    cut_reason = 15
    return
  endif
  call clean_polygon( nl, loop )
  if( nl < 3 .or. nl > nomax ) then
    cut_reason = 16
    return
  endif
  ! 3. volumes of the two parts (reference point: the first point of the cell)
  xr = [ px_of( vo(1,1) ), py_of( vo(1,1) ), pz_of( vo(1,1) ) ]
  vn = 0.0_dp
  vp = 0.0_dp
  vorig = 0.0_dp
  do i=1,nf
    vorig = vorig + volume_contrib( nvo(i), vo(:,i), xr )
    if( nneg(i) > 0 ) vn = vn + volume_contrib( nneg(i), negv(:,i), xr )
    if( npos(i) > 0 ) vp = vp + volume_contrib( npos(i), posv(:,i), xr )
  enddo
  vc = volume_contrib( nl, loop, xr )
  vn = vn + vc
  vp = vp - vc
  vtot = vn + vp

  if( vn <= 0.0_dp .or. vp <= 0.0_dp ) then
    cut_reason = 17
    return
  endif
  if( abs( vtot - vorig ) > 1.0e-8_dp * abs(vorig) ) then
    cut_reason = 18
    return
  endif
  if( min(vn,vp) < fr * vtot ) then
    cut_reason = 19
    return
  endif
  if( present(vneg) ) vneg = vn
  if( present(vpos) ) vpos = vp

  !
  ! 4. All checks are passed, now change the mesh.
  !
  nfnew = 1
  do i=1,nf
    if( ckind(i) == 0 ) nfnew = nfnew + 1
  enddo
  call polymesh_reserve( pm, pm%nPoints+nNew, pm%nFaces+nfnew, pm%nCells+1 )

  do k=1,nNew
    pm%px(pm%nPoints+k) = tpx(k)
    pm%py(pm%nPoints+k) = tpy(k)
    pm%pz(pm%nPoints+k) = tpz(k)
  enddo
  pm%nPoints = pm%nPoints + nNew

  ! remember which edges the cut has split and by which point
  do k=1,nSeg
    call edgesplit_put( pm, ea(k), eb(k), eid(k) )
  enddo

  nc = pm%nCells + 1
  pm%nCells = nc
  newCell = nc

  lneg%n = 0
  lpos%n = 0

  do i=1,nf
    f = fid(i)

    if( ckind(i) == -1 ) then

      call ilist_append( lneg, f )

    elseif( ckind(i) == 1 ) then

      if( pm%fown(f) == c ) then
        pm%fown(f) = nc
      else
        pm%fnbr(f) = nc
      endif
      call ilist_append( lpos, f )

    else

      pm%nFaces = pm%nFaces + 1
      j = pm%nFaces

      pm%fown(j) = pm%fown(f)
      pm%fnbr(j) = pm%fnbr(f)
      pm%fpatch(j) = pm%fpatch(f)
      pm%fbase(j) = pm%fbase(f)

      if( flip(i) ) then
        o = pm%fown(f)       ! c is the neighbour of f
        pm%fnbr(j) = nc
      else
        o = pm%fnbr(f)       ! c is the owner of f
        pm%fown(j) = nc
      endif

      call store_polygon( f, nneg(i), negv(:,i), flip(i) )
      call store_polygon( j, npos(i), posv(:,i), flip(i) )

      if( o > 0 ) call ilist_append( pm%cface(o), j )

      call ilist_append( lneg, f )
      call ilist_append( lpos, j )

    endif
  enddo

  ! the new face, owned by the negative part
  pm%nFaces = pm%nFaces + 1
  fcut = pm%nFaces
  pm%fown(fcut) = c
  pm%fnbr(fcut) = nc
  pm%fpatch(fcut) = 0
  pm%fbase(fcut) = 0
  call store_polygon( fcut, nl, loop, .false. )
  call ilist_append( lneg, fcut )
  call ilist_append( lpos, fcut )

  ! cell face lists
  call move_alloc( lneg%v, pm%cface(c)%v )
  pm%cface(c)%n = lneg%n
  call move_alloc( lpos%v, pm%cface(nc)%v )
  pm%cface(nc)%n = lpos%n

  ok = .true.

contains

  integer function find_weld(xx,yy,zz)
    ! an original point of the cell on the plane at the location (xx,yy,zz), 0 if there is none
    real(dp), intent(in) :: xx,yy,zz
    integer :: q
    find_weld = 0
    do q=1,nonp
      if( onp(q) > pm%nPoints ) cycle
      if( sqrt( (px_of(onp(q))-xx)**2 + (py_of(onp(q))-yy)**2 + (pz_of(onp(q))-zz)**2 ) <= tolw ) then
        find_weld = onp(q)
        return
      endif
    enddo
  end function

  subroutine add_pt(id)
    integer, intent(in) :: id
    if( nt >= mv ) then
      overflow = .true.
    else
      nt = nt + 1
      pl(nt) = id
    endif
  end subroutine

  recursive subroutine expand_edge(u,v)
    ! adds the points registered on the edge u-v, in the order from u to v (u and v themselves are not added)
    integer, intent(in) :: u,v
    integer :: m
    m = edgesplit_get( pm, u, v )
    if( m > 0 ) then
      call expand_edge( u, m )
      call add_pt( m )
      call expand_edge( m, v )
    endif
  end subroutine

  real(dp) function px_of(id)
    integer, intent(in) :: id
    if( id <= pm%nPoints ) then
      px_of = pm%px(id)
    else
      px_of = tpx(id-pm%nPoints)
    endif
  end function

  real(dp) function py_of(id)
    integer, intent(in) :: id
    if( id <= pm%nPoints ) then
      py_of = pm%py(id)
    else
      py_of = tpy(id-pm%nPoints)
    endif
  end function

  real(dp) function pz_of(id)
    integer, intent(in) :: id
    if( id <= pm%nPoints ) then
      pz_of = pm%pz(id)
    else
      pz_of = tpz(id-pm%nPoints)
    endif
  end function

  real(dp) function dist(id)
    integer, intent(in) :: id
    dist = n(1)*px_of(id) + n(2)*py_of(id) + n(3)*pz_of(id) - d
  end function

  subroutine add_onp(id)
    integer, intent(in) :: id
    integer :: q
    do q=1,nonp
      if( onp(q) == id ) return
    enddo
    if( nonp < mo ) then
      nonp = nonp + 1
      onp(nonp) = id
    endif
  end subroutine

  logical function is_onp(id)
    integer, intent(in) :: id
    integer :: q
    is_onp = .false.
    do q=1,nonp
      if( onp(q) == id ) then
        is_onp = .true.
        return
      endif
    enddo
  end function

  subroutine clean_polygon(np,v)
    ! removes points that are in a straight line with their neighbours (and spikes)
    integer, intent(inout) :: np
    integer, dimension(:), intent(inout) :: v
    integer :: q,ip,in,r
    real(dp) :: ax,ay,az,bx,by,bz,cx,cy,cz,la,lb
    logical :: removed
    do
      removed = .false.
      do q=1,np
        if( np < 3 ) return
        ip = q - 1
        if( ip < 1 ) ip = np
        in = q + 1
        if( in > np ) in = 1
        ax = px_of(v(q)) - px_of(v(ip))
        ay = py_of(v(q)) - py_of(v(ip))
        az = pz_of(v(q)) - pz_of(v(ip))
        bx = px_of(v(in)) - px_of(v(q))
        by = py_of(v(in)) - py_of(v(q))
        bz = pz_of(v(in)) - pz_of(v(q))
        cx = ay*bz - az*by
        cy = az*bx - ax*bz
        cz = ax*by - ay*bx
        la = sqrt( ax*ax + ay*ay + az*az )
        lb = sqrt( bx*bx + by*by + bz*bz )
        if( sqrt( cx*cx + cy*cy + cz*cz ) <= 1.0e-9_dp * la * lb .or. la*lb == 0.0_dp ) then
          do r=q,np-1
            v(r) = v(r+1)
          enddo
          np = np - 1
          removed = .true.
          exit
        endif
      enddo
      if( .not. removed ) exit
    enddo
  end subroutine

  subroutine edges_in_plane(i,takeNeg,cnt,s,e,cap,okk)
    ! Edges of the clipped polygons of face i with both ends on the plane.
    ! The polygon of the part is rebuilt without the removal of straight line points.
    integer, intent(in) :: i
    logical, intent(in) :: takeNeg
    integer, intent(inout) :: cnt
    integer, dimension(:), intent(inout) :: s,e
    integer, intent(in) :: cap
    logical, intent(out) :: okk
    integer :: q,r,np,ia,ib,aa,bb,idc,ie
    integer :: pv(2*mv)
    okk = .true.
    ! rebuild the part of the polygon (negative or positive) in full
    np = 0
    do q=1,nvo(i)
      r = q + 1
      if( r > nvo(i) ) r = 1
      ia = side_of( vo(q,i) )
      ib = side_of( vo(r,i) )
      if( ( takeNeg .and. ia <= 0 ) .or. ( .not. takeNeg .and. ia >= 0 ) ) then
        np = np + 1
        pv(np) = vo(q,i)
      endif
      if( ia*ib < 0 ) then
        aa = min( vo(q,i), vo(r,i) )
        bb = max( vo(q,i), vo(r,i) )
        idc = 0
        do ie=1,nSeg
          if( ea(ie) == aa .and. eb(ie) == bb ) idc = eid(ie)
        enddo
        np = np + 1
        pv(np) = idc
      endif
    enddo
    do q=1,np
      r = q + 1
      if( r > np ) r = 1
      if( is_onp( pv(q) ) .and. is_onp( pv(r) ) ) then
        if( takeNeg ) then
          if( cnt >= cap ) then
            okk = .false.
            return
          endif
          cnt = cnt + 1
          s(cnt) = pv(r)     ! reversed direction for the cut face
          e(cnt) = pv(q)
        else
          cnt = cnt + 1
        endif
      endif
    enddo
  end subroutine

  integer function side_of(id)
    integer, intent(in) :: id
    real(dp) :: sd
    if( id > pm%nPoints ) then
      side_of = 0
      return
    endif
    sd = dist(id)
    if( sd > tol ) then
      side_of = 1
    elseif( sd < -tol ) then
      side_of = -1
    else
      side_of = 0
    endif
  end function

  real(dp) function volume_contrib(np,v,r)
    ! (1/3) (p1 - r) . S  of a polygon with the area vector S
    integer, intent(in) :: np
    integer, dimension(:), intent(in) :: v
    real(dp), dimension(3), intent(in) :: r
    integer :: q
    real(dp) :: ux,uy,uz,wx,wy,wz,sx,sy,sz
    sx = 0.0_dp; sy = 0.0_dp; sz = 0.0_dp
    do q=2,np-1
      ux = px_of(v(q)) - px_of(v(1))
      uy = py_of(v(q)) - py_of(v(1))
      uz = pz_of(v(q)) - pz_of(v(1))
      wx = px_of(v(q+1)) - px_of(v(1))
      wy = py_of(v(q+1)) - py_of(v(1))
      wz = pz_of(v(q+1)) - pz_of(v(1))
      sx = sx + 0.5_dp*( uy*wz - uz*wy )
      sy = sy + 0.5_dp*( uz*wx - ux*wz )
      sz = sz + 0.5_dp*( ux*wy - uy*wx )
    enddo
    volume_contrib = ( (px_of(v(1))-r(1))*sx + (py_of(v(1))-r(2))*sy + (pz_of(v(1))-r(3))*sz ) / 3.0_dp
  end function

  subroutine store_polygon(face,np,v,rev)
    ! stores the polygon given outward from the cut cell in the orientation of the face (outward from its owner)
    integer, intent(in) :: face,np
    integer, dimension(:), intent(in) :: v
    logical, intent(in) :: rev
    integer :: q
    pm%fnn(face) = np
    pm%fnode(:,face) = 0
    do q=1,np
      if( rev ) then
        pm%fnode(q,face) = v(np+1-q)
      else
        pm%fnode(q,face) = v(q)
      endif
    enddo
  end subroutine

end subroutine


subroutine polymesh_finalize(pm,cur,cellperm)
!
! Purpose:
!   Creates the mesh in the form required by the native mesh files and by the 'geometry' module:
!   owner < neighbour for every inner face, inner faces first and sorted by owner and then by neighbour,
!   boundary faces after them, grouped by patch. cellperm(old) is the new number of every cell (a
!   permutation; default is the identity). The face lists of the cells of 'cur' are built.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  type(polymesh_type), intent(inout) :: cur
  integer, dimension(:), intent(in), optional :: cellperm

  integer :: f,i,k,o,nb,nI,nB1,np,ip,jI,jB
  integer(8) :: nc1
  integer(8), dimension(:), allocatable :: keyI,keyB
  integer, dimension(:), allocatable :: idxI,idxB,lo,ln,ord

  call polymesh_destroy( cur )

  cur%nPoints = pm%nPoints
  cur%nFaces = pm%nFaces
  cur%nCells = pm%nCells
  cur%nPatches = pm%nPatches

  call polymesh_reserve( cur, pm%nPoints, pm%nFaces, pm%nCells )

  cur%px(1:pm%nPoints) = pm%px(1:pm%nPoints)
  cur%py(1:pm%nPoints) = pm%py(1:pm%nPoints)
  cur%pz(1:pm%nPoints) = pm%pz(1:pm%nPoints)

  nc1 = int(pm%nCells,8) + 1_8

  allocate( lo(pm%nFaces), ln(pm%nFaces) )

  ! new owner and neighbour (renumbered cells), owner < neighbour
  nI = 0
  do f=1,pm%nFaces
    o = pm%fown(f)
    nb = pm%fnbr(f)
    if( present(cellperm) ) then
      o = cellperm(o)
      if( nb > 0 ) nb = cellperm(nb)
    endif
    lo(f) = o
    ln(f) = nb
    if( nb > 0 ) nI = nI + 1
  enddo
  nB1 = pm%nFaces - nI

  allocate( keyI(nI), idxI(nI), keyB(nB1), idxB(nB1) )

  jI = 0
  jB = 0
  do f=1,pm%nFaces
    if( ln(f) > 0 ) then
      if( lo(f) > ln(f) ) then
        o = lo(f); lo(f) = ln(f); ln(f) = o
      endif
      jI = jI + 1
      keyI(jI) = int(lo(f),8)*nc1 + int(ln(f),8)
      idxI(jI) = f
    else
      jB = jB + 1
      keyB(jB) = int(pm%fpatch(f),8)*nc1 + int(lo(f),8)
      idxB(jB) = f
    endif
  enddo

  call sort_keys( keyI, idxI )
  call sort_keys( keyB, idxB )

  allocate( ord(pm%nFaces) )
  ord(1:nI) = idxI
  ord(nI+1:pm%nFaces) = idxB

  do i=1,pm%nFaces
    f = ord(i)
    np = pm%fnn(f)
    cur%fnn(i) = np
    cur%fnode(:,i) = 0
    o = pm%fown(f)
    nb = pm%fnbr(f)
    if( present(cellperm) ) then
      o = cellperm(o)
      if( nb > 0 ) nb = cellperm(nb)
    endif
    if( nb > 0 .and. o > nb ) then   ! owner and neighbour were exchanged: reverse the polygon
      do k=1,np
        cur%fnode(k,i) = pm%fnode(np+1-k,f)
      enddo
    else
      do k=1,np
        cur%fnode(k,i) = pm%fnode(k,f)
      enddo
    endif
    cur%fown(i) = lo(f)
    cur%fnbr(i) = ln(f)
    cur%fpatch(i) = pm%fpatch(f)
    cur%fbase(i) = pm%fbase(f)
  enddo

  cur%nInner = nI
  cur%nBoundary = nB1

  if( allocated(pm%pname) ) then
    allocate( cur%pname(pm%nPatches), cur%ptype(pm%nPatches), cur%pstart(pm%nPatches), cur%pcount(pm%nPatches) )
    cur%pname = pm%pname(1:pm%nPatches)
    cur%ptype = pm%ptype(1:pm%nPatches)
    cur%pcount = 0
    do i=nI+1,pm%nFaces
      ip = cur%fpatch(i)
      cur%pcount(ip) = cur%pcount(ip) + 1
    enddo
    k = nI
    do ip=1,pm%nPatches
      cur%pstart(ip) = k
      k = k + cur%pcount(ip)
    enddo
  endif

  call polymesh_build_cellfaces( cur )

  deallocate( lo, ln, keyI, idxI, keyB, idxB, ord )

end subroutine


subroutine polymesh_geometry(pm,g)
!
! Purpose:
!   Computes the geometry of a finalized mesh with the same formulas as read_mesh_native of the 'geometry' module:
!   face area vectors and centres (fan of triangles from the first point), cell volumes and centres (Z.J. Wang,
!   AIAA J. 37 (1999)), and the interpolation factor of inner faces |jP|/(|jP|+|jN|).
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  type(meshgeom_type), intent(inout) :: g

  integer :: f,i,inp,inn,n1
  real(dp) :: px_,py_,pz_,qx,qy,qz,nx,ny,nz,cx,cy,cz,are,areasum,riSi,djp,djn
  real(dp), dimension(:), allocatable :: den

  if( allocated(g%xc) ) deallocate( g%xc,g%yc,g%zc,g%vol,g%arx,g%ary,g%arz,g%xf,g%yf,g%zf )
  if( allocated(g%facint) ) deallocate( g%facint )

  allocate( g%xc(pm%nCells), g%yc(pm%nCells), g%zc(pm%nCells), g%vol(pm%nCells) )
  allocate( g%arx(pm%nFaces), g%ary(pm%nFaces), g%arz(pm%nFaces) )
  allocate( g%xf(pm%nFaces), g%yf(pm%nFaces), g%zf(pm%nFaces) )
  allocate( g%facint(pm%nInner) )
  allocate( den(pm%nCells) )

  g%xc = 0.0_dp; g%yc = 0.0_dp; g%zc = 0.0_dp; g%vol = 0.0_dp
  g%arx = 0.0_dp; g%ary = 0.0_dp; g%arz = 0.0_dp
  g%xf = 0.0_dp; g%yf = 0.0_dp; g%zf = 0.0_dp
  den = 0.0_dp

  do f=1,pm%nFaces

    inp = pm%fown(f)
    n1 = pm%fnode(1,f)
    areasum = 0.0_dp

    do i=1,pm%fnn(f)-2

      px_ = pm%px( pm%fnode(i+1,f) ) - pm%px(n1)
      py_ = pm%py( pm%fnode(i+1,f) ) - pm%py(n1)
      pz_ = pm%pz( pm%fnode(i+1,f) ) - pm%pz(n1)
      qx = pm%px( pm%fnode(i+2,f) ) - pm%px(n1)
      qy = pm%py( pm%fnode(i+2,f) ) - pm%py(n1)
      qz = pm%pz( pm%fnode(i+2,f) ) - pm%pz(n1)

      nx = 0.5_dp * ( py_*qz - pz_*qy )
      ny = 0.5_dp * ( pz_*qx - px_*qz )
      nz = 0.5_dp * ( px_*qy - py_*qx )

      g%arx(f) = g%arx(f) + nx
      g%ary(f) = g%ary(f) + ny
      g%arz(f) = g%arz(f) + nz

      cx = ( pm%px(n1) + pm%px(pm%fnode(i+1,f)) + pm%px(pm%fnode(i+2,f)) ) / 3.0_dp
      cy = ( pm%py(n1) + pm%py(pm%fnode(i+1,f)) + pm%py(pm%fnode(i+2,f)) ) / 3.0_dp
      cz = ( pm%pz(n1) + pm%pz(pm%fnode(i+1,f)) + pm%pz(pm%fnode(i+2,f)) ) / 3.0_dp

      are = sqrt( nx**2 + ny**2 + nz**2 )

      g%xf(f) = g%xf(f) + are*cx
      g%yf(f) = g%yf(f) + are*cy
      g%zf(f) = g%zf(f) + are*cz
      areasum = areasum + are

      riSi = cx*nx + cy*ny + cz*nz

      g%vol(inp) = g%vol(inp) + riSi / 3.0_dp
      g%xc(inp) = g%xc(inp) + 0.75_dp*riSi*cx
      g%yc(inp) = g%yc(inp) + 0.75_dp*riSi*cy
      g%zc(inp) = g%zc(inp) + 0.75_dp*riSi*cz
      den(inp) = den(inp) + riSi

      if( pm%fnbr(f) > 0 ) then
        inn = pm%fnbr(f)
        riSi = -riSi
        g%vol(inn) = g%vol(inn) + riSi / 3.0_dp
        g%xc(inn) = g%xc(inn) + 0.75_dp*riSi*cx
        g%yc(inn) = g%yc(inn) + 0.75_dp*riSi*cy
        g%zc(inn) = g%zc(inn) + 0.75_dp*riSi*cz
        den(inn) = den(inn) + riSi
      endif

    enddo

    g%xf(f) = g%xf(f) / areasum
    g%yf(f) = g%yf(f) / areasum
    g%zf(f) = g%zf(f) / areasum

  enddo

  do i=1,pm%nCells
    g%xc(i) = g%xc(i) / den(i)
    g%yc(i) = g%yc(i) / den(i)
    g%zc(i) = g%zc(i) / den(i)
  enddo

  do f=1,pm%nInner
    inp = pm%fown(f)
    inn = pm%fnbr(f)
    djp = sqrt( (g%xf(f)-g%xc(inp))**2 + (g%yf(f)-g%yc(inp))**2 + (g%zf(f)-g%zc(inp))**2 )
    djn = sqrt( (g%xf(f)-g%xc(inn))**2 + (g%yf(f)-g%yc(inn))**2 + (g%zf(f)-g%zc(inn))**2 )
    g%facint(f) = djp / ( djp + djn )
  enddo

  deallocate( den )

end subroutine


subroutine polymesh_check(pm,g,chk)
!
! Purpose:
!   Checks a finalized mesh: closure of every cell (sum of the area vectors must vanish), positive volumes,
!   orientation of the faces (the normal points from the owner to the neighbour), order of inner faces,
!   and the largest number of points of a face.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  type(meshgeom_type), intent(in) :: g
  type(meshcheck_type), intent(out) :: chk

  integer :: f,i,o,nb
  real(dp) :: dp1,r
  real(dp), dimension(:), allocatable :: sx,sy,sz,sa
  integer(8) :: key,keyold

  allocate( sx(pm%nCells), sy(pm%nCells), sz(pm%nCells), sa(pm%nCells) )
  sx = 0.0_dp; sy = 0.0_dp; sz = 0.0_dp; sa = 0.0_dp

  chk%nBadOrient = 0
  chk%nBadOrder = 0
  chk%nMaxFacePts = 0
  keyold = -1_8

  do f=1,pm%nFaces
    o = pm%fown(f)
    nb = pm%fnbr(f)
    r = sqrt( g%arx(f)**2 + g%ary(f)**2 + g%arz(f)**2 )
    sx(o) = sx(o) + g%arx(f)
    sy(o) = sy(o) + g%ary(f)
    sz(o) = sz(o) + g%arz(f)
    sa(o) = sa(o) + r
    chk%nMaxFacePts = max( chk%nMaxFacePts, pm%fnn(f) )

    dp1 = g%arx(f)*( g%xf(f) - g%xc(o) ) + g%ary(f)*( g%yf(f) - g%yc(o) ) + g%arz(f)*( g%zf(f) - g%zc(o) )
    if( dp1 <= 0.0_dp ) chk%nBadOrient = chk%nBadOrient + 1

    if( nb > 0 ) then
      sx(nb) = sx(nb) - g%arx(f)
      sy(nb) = sy(nb) - g%ary(f)
      sz(nb) = sz(nb) - g%arz(f)
      sa(nb) = sa(nb) + r
      dp1 = g%arx(f)*( g%xc(nb) - g%xf(f) ) + g%ary(f)*( g%yc(nb) - g%yf(f) ) + g%arz(f)*( g%zc(nb) - g%zf(f) )
      if( dp1 <= 0.0_dp ) chk%nBadOrient = chk%nBadOrient + 1
      key = int(o,8)*( int(pm%nCells,8)+1_8 ) + int(nb,8)
      if( o >= nb .or. key < keyold ) chk%nBadOrder = chk%nBadOrder + 1
      keyold = key
    endif
  enddo

  chk%maxClosure = 0.0_dp
  do i=1,pm%nCells
    chk%maxClosure = max( chk%maxClosure, sqrt( sx(i)**2 + sy(i)**2 + sz(i)**2 ) / max( sa(i), tiny(1.0_dp) ) )
  enddo

  chk%minVol = minval( g%vol(1:pm%nCells) )
  chk%totalVol = sum( g%vol(1:pm%nCells) )
  chk%nNegVol = count( g%vol(1:pm%nCells) <= 0.0_dp )

  deallocate( sx, sy, sz, sa )

end subroutine


subroutine polymesh_cell_extent(pm,c,nx,ny,nz,smin,smax)
!
! Purpose:
!   Range [smin,smax] of the projections n.x of the points of cell c on the direction n (unit vector).
!   The extent of the cell in the direction n is smax-smin. Needs the face lists of the cells.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  integer, intent(in) :: c
  real(dp), intent(in) :: nx,ny,nz
  real(dp), intent(out) :: smin,smax

  integer :: i,k,f,p
  real(dp) :: s

  smin = huge(1.0_dp)
  smax = -huge(1.0_dp)

  do i=1,pm%cface(c)%n
    f = pm%cface(c)%v(i)
    do k=1,pm%fnn(f)
      p = pm%fnode(k,f)
      s = nx*pm%px(p) + ny*pm%py(p) + nz*pm%pz(p)
      smin = min( smin, s )
      smax = max( smax, s )
    enddo
  enddo

end subroutine


function polymesh_memory(pm) result(bytes)
!
! Purpose:
!   Approximate memory used by the arrays of the mesh, in bytes (lists of faces of cells included).
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  integer(8) :: bytes

  integer :: i

  bytes = 0_8
  if( allocated(pm%px) ) bytes = bytes + 3_8*8_8*size(pm%px)
  if( allocated(pm%fnn) ) bytes = bytes + int(size(pm%fnn),8) * ( int(nomax+5,8)*4_8 )
  if( allocated(pm%cface) ) then
    do i=1,pm%nCells
      if( allocated(pm%cface(i)%v) ) bytes = bytes + 4_8*size(pm%cface(i)%v) + 80_8
    enddo
  endif

end function


subroutine polymesh_node_map(pm,map,nUsed)
!
! Purpose:
!   Points that are not used by any face are not written. map(old) = new label (0 for unused points).
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  integer, dimension(:), allocatable, intent(out) :: map
  integer, intent(out) :: nUsed

  integer :: f,k,i

  allocate( map(pm%nPoints) )
  map = 0

  do f=1,pm%nFaces
    do k=1,pm%fnn(f)
      map( pm%fnode(k,f) ) = 1
    enddo
  enddo

  nUsed = 0
  do i=1,pm%nPoints
    if( map(i) > 0 ) then
      nUsed = nUsed + 1
      map(i) = nUsed
    endif
  enddo

end subroutine


subroutine polymesh_read_native(pm,dir)
!
! Purpose:
!   Reads a mesh in native freeCappuccino format from the directory dir (files size, points, faces, owner,
!   neighbour, boundary), without using the global arrays of the 'geometry' module.
!
  implicit none
  type(polymesh_type), intent(inout) :: pm
  character(len=*), intent(in) :: dir

  integer :: u,i,k,ib,nn,nc,nI,nBf,nF,np,stat,f
  character(len=256) :: line
  character(len=30) :: nm
  character(len=15) :: tp
  integer :: ns,st

  call polymesh_destroy( pm )

  open( newunit=u, file=trim(dir)//'/size', status='old' )
  read(u,*) nn
  read(u,*) nc
  read(u,*) nI
  read(u,*) nBf
  read(u,*) nF
  close(u)

  pm%nPoints = nn
  pm%nCells = nc
  pm%nFaces = nF
  pm%nInner = nI
  pm%nBoundary = nBf

  call polymesh_reserve( pm, nn, nF, nc )

  open( newunit=u, file=trim(dir)//'/points', status='old' )
  do i=1,nn
    read(u,*) pm%px(i),pm%py(i),pm%pz(i)
  enddo
  close(u)

  open( newunit=u, file=trim(dir)//'/faces', status='old' )
  do f=1,nF
    read(u,*) np
    if( np > nomax ) then
      write(*,'(a,i0,a,i0,a)') ' polymesh_read_native: face ',f,' has ',np,' points, more than nomax of the geometry module.'
      stop
    endif
    backspace(u)
    pm%fnode(:,f) = 0
    read(u,*) pm%fnn(f), ( pm%fnode(k,f), k=1,np )
  enddo
  close(u)

  open( newunit=u, file=trim(dir)//'/owner', status='old' )
  do f=1,nF
    read(u,*) pm%fown(f)
  enddo
  close(u)

  pm%fnbr = 0
  open( newunit=u, file=trim(dir)//'/neighbour', status='old' )
  do f=1,nI
    read(u,*) pm%fnbr(f)
  enddo
  close(u)

  pm%fpatch = 0
  do f=1,nF
    pm%fbase(f) = f
  enddo

  ! boundary: count the data lines first
  ib = 0
  open( newunit=u, file=trim(dir)//'/boundary', status='old' )
  do
    read(u,'(a)',iostat=stat) line
    if( stat /= 0 ) exit
    if( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
    ib = ib + 1
  enddo
  rewind(u)

  pm%nPatches = ib
  allocate( pm%pname(ib), pm%ptype(ib), pm%pstart(ib), pm%pcount(ib) )

  ib = 0
  do
    read(u,'(a)',iostat=stat) line
    if( stat /= 0 ) exit
    if( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
    ib = ib + 1
    read(line,*) nm,tp,ns,st
    pm%pname(ib) = nm
    pm%ptype(ib) = tp
    pm%pcount(ib) = ns
    pm%pstart(ib) = st
    if( trim(tp) == 'periodic' ) then
      write(*,'(a)') ' polymesh_read_native: periodic patches are not supported by the mesh refinement.'
      stop
    endif
    do i=1,ns
      pm%fpatch(st+i) = ib
    enddo
  enddo
  close(u)

  call polymesh_build_cellfaces( pm )

end subroutine


subroutine polymesh_write_native(pm,dir)
!
! Purpose:
!   Writes a finalized mesh in the native format into dir/polyMesh (the directory is created).
!   Points that are not used by faces are left out.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  character(len=*), intent(in) :: dir

  integer :: u,i,k,f,nUsed
  integer, dimension(:), allocatable :: map

  call execute_command_line( 'mkdir -p '//trim(dir)//'/polyMesh' )

  call polymesh_node_map( pm, map, nUsed )

  open( newunit=u, file=trim(dir)//'/polyMesh/size' )
  write(u,'(i0)') nUsed
  write(u,'(i0)') pm%nCells
  write(u,'(i0)') pm%nInner
  write(u,'(i0)') pm%nBoundary
  write(u,'(i0)') pm%nFaces
  close(u)

  open( newunit=u, file=trim(dir)//'/polyMesh/points' )
  do i=1,pm%nPoints
    if( map(i) > 0 ) write(u,'(3(es24.16e3,1x))') pm%px(i),pm%py(i),pm%pz(i)
  enddo
  close(u)

  open( newunit=u, file=trim(dir)//'/polyMesh/faces' )
  do f=1,pm%nFaces
    write(u,'(i0,6(1x,i0))') pm%fnn(f), ( map( pm%fnode(k,f) ), k=1,pm%fnn(f) )
  enddo
  close(u)

  open( newunit=u, file=trim(dir)//'/polyMesh/owner' )
  do f=1,pm%nFaces
    write(u,'(i0)') pm%fown(f)
  enddo
  close(u)

  open( newunit=u, file=trim(dir)//'/polyMesh/neighbour' )
  do f=1,pm%nInner
    write(u,'(i0)') pm%fnbr(f)
  enddo
  close(u)

  open( newunit=u, file=trim(dir)//'/polyMesh/boundary' )
  write(u,'(a)') '# bcName bcType nFaces startFace'
  do i=1,pm%nPatches
    write(u,'(a,1x,a,1x,i0,1x,i0)') trim(pm%pname(i)), trim(pm%ptype(i)), pm%pcount(i), pm%pstart(i)
  enddo
  close(u)

  deallocate( map )

end subroutine


subroutine polymesh_write_vtk_templates(pm,dir)
!
! Purpose:
!   Writes the templates needed by the VTK writer of the solver (writefiles) into dir/vtk/mesh:
!   mesh_0_0.vtu (the cells, as VTK polyhedra) and mesh_<ib>_0.vtp (faces of the boundary patch ib).
!   The layout is the one the writer expects (see examples/coupledPU/vtkmesh.py): 4 header lines
!   of the .vtu and 6 of the .vtp are copied by the writer before the fields, the rest after them.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  character(len=*), intent(in) :: dir

  integer :: u,ib,i,j,k,f,c,nUsed,np,cnt,nfc,tot
  integer, dimension(:), allocatable :: map,cstart,cfaces,loc,cnp,cptr
  character(len=16) :: ch
  character(len=300) :: fname
  logical, dimension(:), allocatable :: seen
  integer, dimension(:), allocatable :: pts,ploc,poff

  call execute_command_line( 'mkdir -p '//trim(dir)//'/vtk/mesh' )

  call polymesh_node_map( pm, map, nUsed )

  ! cells -> faces (CSR); orientation outward from the cell is applied when writing
  allocate( cstart(pm%nCells+1), cnp(pm%nCells) )
  cnp = 0
  do f=1,pm%nFaces
    cnp( pm%fown(f) ) = cnp( pm%fown(f) ) + 1
    if( pm%fnbr(f) > 0 ) cnp( pm%fnbr(f) ) = cnp( pm%fnbr(f) ) + 1
  enddo
  cstart(1) = 1
  do c=1,pm%nCells
    cstart(c+1) = cstart(c) + cnp(c)
  enddo
  allocate( cfaces(cstart(pm%nCells+1)-1), cptr(pm%nCells) )
  cptr = cstart(1:pm%nCells)
  do f=1,pm%nFaces
    cfaces( cptr(pm%fown(f)) ) = f
    cptr(pm%fown(f)) = cptr(pm%fown(f)) + 1
    if( pm%fnbr(f) > 0 ) then
      cfaces( cptr(pm%fnbr(f)) ) = f
      cptr(pm%fnbr(f)) = cptr(pm%fnbr(f)) + 1
    endif
  enddo

  fname = trim(dir)//'/vtk/mesh/mesh_0_0.vtu'
  open( newunit=u, file=trim(fname) )

  write(u,'(a)') '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">'
  write(u,'(a)') '  <UnstructuredGrid>'
  write(u,'(a,i0,a,i0,a)') '    <Piece NumberOfPoints="',nUsed,'" NumberOfCells="',pm%nCells,'">'
  write(u,'(a)') '      <PointData>'
  write(u,'(a)') '      </PointData>'
  write(u,'(a)') '      <CellData>'
  write(u,'(a)') '      </CellData>'
  write(u,'(a)') '      <Points>'
  write(u,'(a)') '        <DataArray type="Float32" Name="Points" NumberOfComponents="3" format="ascii">'
  do i=1,pm%nPoints
    if( map(i) > 0 ) write(u,'(10x,3(es15.7e3,1x))') pm%px(i),pm%py(i),pm%pz(i)
  enddo
  write(u,'(a)') '        </DataArray>'
  write(u,'(a)') '      </Points>'
  write(u,'(a)') '      <Cells>'

  ! connectivity: the points of every cell (each once)
  write(u,'(a)') '        <DataArray type="Int64" IdType="1" Name="connectivity" format="ascii">'
  allocate( seen(pm%nPoints) )
  seen = .false.
  allocate( pts(maxval(cnp)*nomax) )
  do c=1,pm%nCells
    np = 0
    do i=cstart(c),cstart(c+1)-1
      f = cfaces(i)
      do k=1,pm%fnn(f)
        if( .not. seen( pm%fnode(k,f) ) ) then
          seen( pm%fnode(k,f) ) = .true.
          np = np + 1
          pts(np) = pm%fnode(k,f)
        endif
      enddo
    enddo
    call write_int_lines( u, [ ( map(pts(k))-1, k=1,np ) ], 10 )
    do k=1,np
      seen(pts(k)) = .false.
    enddo
  enddo
  write(u,'(a)') '        </DataArray>'

  ! offsets
  write(u,'(a)') '        <DataArray type="Int64" IdType="1" Name="offsets" format="ascii">'
  allocate( loc(pm%nCells) )
  tot = 0
  do c=1,pm%nCells
    np = 0
    do i=cstart(c),cstart(c+1)-1
      f = cfaces(i)
      do k=1,pm%fnn(f)
        if( .not. seen( pm%fnode(k,f) ) ) then
          seen( pm%fnode(k,f) ) = .true.
          np = np + 1
          pts(np) = pm%fnode(k,f)
        endif
      enddo
    enddo
    do k=1,np
      seen(pts(k)) = .false.
    enddo
    tot = tot + np
    loc(c) = tot
  enddo
  call write_int_lines( u, loc, 10 )
  write(u,'(a)') '        </DataArray>'

  write(u,'(a)') '        <DataArray type="UInt8" Name="types" format="ascii">'
  loc = 42
  call write_int_lines( u, loc, 16 )
  write(u,'(a)') '        </DataArray>'

  ! faces of the polyhedra: number of faces, then for each face the number of points and the points
  write(u,'(a)') '        <DataArray type="Int64" IdType="1" Name="faces" format="ascii">'
  tot = 0
  do c=1,pm%nCells
    nfc = cnp(c)
    call write_int_lines( u, [nfc], 10 )
    tot = tot + 1
    do i=cstart(c),cstart(c+1)-1
      f = cfaces(i)
      np = pm%fnn(f)
      if( pm%fown(f) == c ) then
        call write_int_lines( u, [ np, ( map(pm%fnode(k,f))-1, k=1,np ) ], 10 )
      else
        call write_int_lines( u, [ np, ( map(pm%fnode(np+1-k,f))-1, k=1,np ) ], 10 )
      endif
      tot = tot + 1 + np
    enddo
    loc(c) = tot
  enddo
  write(u,'(a)') '        </DataArray>'

  write(u,'(a)') '        <DataArray type="Int64" IdType="1" Name="faceoffsets" format="ascii">'
  call write_int_lines( u, loc, 10 )
  write(u,'(a)') '        </DataArray>'

  write(u,'(a)') '      </Cells>'
  write(u,'(a)') '    </Piece>'
  write(u,'(a)') '  </UnstructuredGrid>'
  write(u,'(a)') '</VTKFile>'
  close(u)

  ! boundary patches
  do ib=1,pm%nPatches

    write(ch,'(i0)') ib
    fname = trim(dir)//'/vtk/mesh/mesh_'//trim(ch)//'_0.vtp'
    open( newunit=u, file=trim(fname) )

    ! local numbering of the points of the patch
    seen = .false.
    allocate( ploc(pm%nPoints) )
    ploc = 0
    cnt = 0
    do i=1,pm%pcount(ib)
      f = pm%pstart(ib) + i
      do k=1,pm%fnn(f)
        if( .not. seen( pm%fnode(k,f) ) ) then
          seen( pm%fnode(k,f) ) = .true.
          cnt = cnt + 1
          ploc( pm%fnode(k,f) ) = cnt
        endif
      enddo
    enddo

    write(u,'(a)') '<VTKFile type="PolyData" version="1.0" byte_order="LittleEndian" header_type="UInt64">'
    write(u,'(a)') '  <PolyData>'
    write(u,'(a,i0,a,i0,a)') '    <Piece NumberOfPoints="',cnt,'" NumberOfVerts="0" NumberOfLines="0" NumberOfStrips="0" &
                              &NumberOfPolys="',pm%pcount(ib),'">'
    write(u,'(a)') '      <PointData>'
    write(u,'(a)') '      </PointData>'
    write(u,'(a)') '      <CellData>'
    write(u,'(a)') '      </CellData>'
    write(u,'(a)') '      <Points>'
    write(u,'(a)') '        <DataArray type="Float32" Name="Points" NumberOfComponents="3" format="ascii">'
    do i=1,pm%nPoints
      if( seen(i) ) write(u,'(10x,3(es15.7e3,1x))') pm%px(i),pm%py(i),pm%pz(i)
    enddo
    write(u,'(a)') '        </DataArray>'
    write(u,'(a)') '      </Points>'
    do j=1,3
      select case(j)
      case(1); write(u,'(a)') '      <Verts>'
      case(2); write(u,'(a)') '      <Lines>'
      case(3); write(u,'(a)') '      <Strips>'
      end select
      write(u,'(a)') '        <DataArray type="Int64" IdType="1" Name="connectivity" format="ascii">'
      write(u,'(a)') '        </DataArray>'
      write(u,'(a)') '        <DataArray type="Int64" IdType="1" Name="offsets" format="ascii">'
      write(u,'(a)') '        </DataArray>'
      select case(j)
      case(1); write(u,'(a)') '      </Verts>'
      case(2); write(u,'(a)') '      </Lines>'
      case(3); write(u,'(a)') '      </Strips>'
      end select
    enddo
    write(u,'(a)') '      <Polys>'
    write(u,'(a)') '        <DataArray type="Int64" IdType="1" Name="connectivity" format="ascii">'
    do i=1,pm%pcount(ib)
      f = pm%pstart(ib) + i
      call write_int_lines( u, [ ( ploc(pm%fnode(k,f))-1, k=1,pm%fnn(f) ) ], 10 )
    enddo
    write(u,'(a)') '        </DataArray>'
    write(u,'(a)') '        <DataArray type="Int64" IdType="1" Name="offsets" format="ascii">'
    allocate( poff(max(pm%pcount(ib),1)) )
    tot = 0
    do i=1,pm%pcount(ib)
      tot = tot + pm%fnn( pm%pstart(ib)+i )
      poff(i) = tot
    enddo
    if( pm%pcount(ib) > 0 ) call write_int_lines( u, poff(1:pm%pcount(ib)), 10 )
    deallocate( poff )
    write(u,'(a)') '        </DataArray>'
    write(u,'(a)') '      </Polys>'
    write(u,'(a)') '    </Piece>'
    write(u,'(a)') '  </PolyData>'
    write(u,'(a)') '</VTKFile>'
    close(u)

    seen = .false.
    deallocate( ploc )

  enddo

  deallocate( map, cstart, cfaces, loc, seen, pts )

contains

  subroutine write_int_lines(unit,a,perline)
    ! writes integers, at most perline per line (lines must stay shorter than 200 characters)
    integer, intent(in) :: unit,perline
    integer, dimension(:), intent(in) :: a
    integer :: q,q2
    character(len=200) :: ln
    q = 1
    do while( q <= size(a) )
      q2 = min( q+perline-1, size(a) )
      write(ln,'(10x,16(i0,1x))') a(q:q2)
      write(unit,'(a)') trim(ln)
      q = q2 + 1
    enddo
  end subroutine

end subroutine


end module
