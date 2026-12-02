module ami_supermesh
!
!********************************************************************************************************************************132
!
!  Purpose:
!
!    Supermesh of two non-conformal boundary patches A and B of the Arbitrary Mesh Interface (AMI): the list of all pairs of
!    faces (one of the patch A, one of the patch B) that overlap, together with the area and the centroid of every overlap.
!
!  Discussion:
!
!    The supermesh is built intersection by intersection (Farrell and Maddison 2011). The pairs of overlapping faces are found
!    with an advancing front algorithm, which avoids the search of all pairs (the cost of which is nA*nB):
!
!      1. A seed face of the patch A is taken and the face of the patch B that overlaps it is found by brute force search.
!      2. Starting from that face, all faces of the patch B that overlap the current face of A are collected by a breadth first
!         search over the face neighbours of the patch B: a neighbour is visited only if the face it was reached from overlaps.
!         The faces of B that overlap a face of A are connected, because the face of A is covered by them.
!      3. The front advances over the face neighbours of the patch A (faces that share a node). The overlapping faces found
!         for a processed face of A are the candidates for the seed in the B patch of its neighbours, so the search from a
!         neighbour starts right where the processed face ended, and no search over the patch B is needed.
!      4. If the seed from the neighbours is not found (rare, a face covered by faces that are not neighbours of any face
!         that is overlapped by the processed neighbours) the search over the whole patch B is done and counted
!         (ss_nfallback). The same is done for the first face of every connected part of the patch A.
!
!    A search by brute force over all pairs, with the same overlap test, is available for verification.
!
!    A pair is an overlap if the faces face each other (the angle between the normals is within the limit) and the area of
!    the overlap is larger than a small fraction of the smaller face (epsRel). Faces are connected over the shared nodes, i.e.
!    face neighbours include faces that touch at a corner.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license.
!
!  Author:
!
!    Nikola Mirkov/Email: largeddysimulation@gmail.com
!
!  Reference:
!
!    Farrell P.E., Maddison J.R., Conservative interpolation between volume meshes by local Galerkin projection,
!      Comput. Methods Appl. Mech. Engrg. 200 (2011) 89-100.
!    Farrell P.E., Piggott M.D., Pain C.C., Gorman G.J., Wilson C.R., Conservative interpolation between unstructured meshes
!      via supermesh construction, Comput. Methods Appl. Mech. Engrg. 198 (2009) 2632-2642.
!
  use types
  use geometry, only: numNodes, x, y, z, nomax
  use ami_geometry

  implicit none

  ! The list of overlaps: face ia of the patch A with face ib of the patch B (local numbers in the patches), area of the
  ! overlap (measured in the plane of the face of A), and the centroid of the overlap.
  type overlap_list
    integer :: n = 0
    integer, dimension(:), allocatable :: ia, ib
    real(dp), dimension(:), allocatable :: area, cx, cy, cz
  end type

  ! A set of faces (a boundary patch) described independently of the face arrays of the mesh: the AMI patches do not exist in
  ! the mesh after the supermesh faces are inserted, but their vertices (the nodes that move with the mesh) are still needed.
  type face_set
    integer :: n = 0                                      ! No. of faces
    integer, dimension(:), allocatable :: nn              ! No. of vertices of a face, [n]
    integer, dimension(:,:), allocatable :: nd            ! Node numbers of the vertices, [nomax,n]
    integer, dimension(:), allocatable :: cell            ! Cell that owns the face, [n]
    real(dp), dimension(:,:), allocatable :: S            ! Area vector, [3,n]
    real(dp), dimension(:,:), allocatable :: C            ! Centroid, [3,n]
  end type

  integer :: ss_nfallback = 0 ! No. of faces of A for which the seed had to be searched over the whole patch B.
  integer :: ss_ntest = 0     ! No. of face pairs tested for the overlap (cost of the search: nA*nB for all pairs).
  integer :: ss_nclip = 0     ! No. of face pairs for which the polygon clipping was done.

  private

  public :: overlap_list, face_set, supermesh_search, face_set_geometry, ss_nfallback, ss_ntest, ss_nclip

contains


subroutine supermesh_search(sA,sB,cosMin,gap,epsRel,brute,ov)
!
! Finds all overlaps between the faces of the set sA (patch A) and the faces of the set sB (patch B). The geometry of the
! faces (area vectors, centroids) has to be up to date for the current coordinates of the nodes, see face_set_geometry.
!
  implicit none

  type(face_set), intent(in) :: sA, sB
  real(dp), intent(in) :: cosMin ! Faces face each other if the cosine between the normals is < -cosMin.
  real(dp), intent(in) :: gap    ! Bounding boxes of the faces are expanded by gap*sqrt(area of the face of A).
  real(dp), intent(in) :: epsRel ! Overlaps smaller than epsRel*(smaller face) are ignored.
  logical, intent(in) :: brute   ! Search all pairs, instead of the advancing front.
  type(overlap_list), intent(out) :: ov

  integer :: nA, nB
  integer :: i, j, k, m, jseed, iseed, kk, jn
  integer :: qh, qt, bh, bt
  real(dp) :: a, c(3)
  logical :: ok

  real(dp), dimension(:,:), allocatable :: nrmA, nrmB, loA, hiA, loB, hiB
  real(dp), dimension(:), allocatable :: areaA, areaB
  integer, dimension(:), allocatable :: ptrA, idxA, ptrB, idxB
  integer, dimension(:), allocatable :: queue, bq, stampB, ovStart, ovEnd
  logical, dimension(:), allocatable :: queued, done

  nA = sA%n
  nB = sB%n

  ss_nfallback = 0
  ss_ntest = 0
  ss_nclip = 0

  allocate( nrmA(3,nA), loA(3,nA), hiA(3,nA), areaA(nA) )
  allocate( nrmB(3,nB), loB(3,nB), hiB(3,nB), areaB(nB) )

  call face_data( sA, nrmA, areaA, loA, hiA )
  call face_data( sB, nrmB, areaB, loB, hiB )

  call alloc_overlaps( ov, 4*nA )

  if ( brute ) then

    do i=1,nA
      do j=1,nB
        call overlap_of( i, j, a, c, ok )
        if ( ok ) call push_overlap( ov, i, j, a, c )
      enddo
    enddo

    return

  endif

  !
  ! > Advancing front
  !

  call build_adjacency( sA, ptrA, idxA )
  call build_adjacency( sB, ptrB, idxB )

  allocate( queue(nA), queued(nA), done(nA), ovStart(nA), ovEnd(nA) )
  allocate( bq(nB), stampB(nB) )

  queued = .false.
  done = .false.
  ovStart = 1
  ovEnd = 0
  stampB = 0

  qh = 1
  qt = 0

  do iseed=1,nA

    if ( queued(iseed) ) cycle ! Reached by the front from an earlier face.

    ! First face of a connected part of the patch A: the front starts here.
    queued(iseed) = .true.
    qt = qt + 1
    queue(qt) = iseed

    do while ( qh <= qt )

      i = queue(qh)
      qh = qh + 1

      !
      ! > Seed face of the patch B: from the overlaps of the processed neighbours of the face i.
      !
      jseed = 0

      neighbours: do kk=ptrA(i),ptrA(i+1)-1

        k = idxA(kk)

        if ( .not. done(k) ) cycle

        do m=ovStart(k),ovEnd(k)

          call overlap_of( i, ov%ib(m), a, c, ok )

          if ( ok ) then
            jseed = ov%ib(m)
            exit neighbours
          endif

        enddo

      enddo neighbours

      ! Not found: search the whole patch B.
      if ( jseed == 0 ) then

        ss_nfallback = ss_nfallback + 1

        do j=1,nB
          call overlap_of( i, j, a, c, ok )
          if ( ok ) then
            jseed = j
            exit
          endif
        enddo

      endif

      ovStart(i) = ov%n + 1

      !
      ! > Breadth first search over the faces of B that overlap the face i.
      !
      if ( jseed > 0 ) then

        stampB(jseed) = i
        bq(1) = jseed
        bh = 1
        bt = 1

        do while ( bh <= bt )

          j = bq(bh)
          bh = bh + 1

          call overlap_of( i, j, a, c, ok )

          if ( .not. ok ) cycle

          call push_overlap( ov, i, j, a, c )

          do m=ptrB(j),ptrB(j+1)-1

            jn = idxB(m)

            if ( stampB(jn) /= i ) then
              stampB(jn) = i
              bt = bt + 1
              bq(bt) = jn
            endif

          enddo

        enddo

      endif

      ovEnd(i) = ov%n
      done(i) = .true.

      !
      ! > Advance the front: neighbours of the face i that are not yet in the queue.
      !
      do kk=ptrA(i),ptrA(i+1)-1

        k = idxA(kk)

        if ( .not. queued(k) ) then
          queued(k) = .true.
          qt = qt + 1
          queue(qt) = k
        endif

      enddo

    enddo ! front

  enddo ! parts of the patch A

contains

  subroutine overlap_of(i,j,area,cen,ok)
  !
  ! Overlap of the face i of the patch A and the face j of the patch B. ok is true if it is not negligible.
  !
    integer, intent(in) :: i, j
    real(dp), intent(out) :: area
    real(dp), dimension(3), intent(out) :: cen
    logical, intent(out) :: ok

    integer :: l, n
    real(dp) :: margin
    real(dp), dimension(3,nomax) :: XA, XB
    real(dp), dimension(3) :: org

    ok = .false.
    area = 0.0_dp
    cen = 0.0_dp

    ss_ntest = ss_ntest + 1

    ! Faces that face each other have opposite outward normals.
    if ( nrmA(1,i)*nrmB(1,j) + nrmA(2,i)*nrmB(2,j) + nrmA(3,i)*nrmB(3,j) > -cosMin ) return

    ! Bounding boxes.
    margin = gap * sqrt( areaA(i) )

    if ( any( loA(:,i) - margin > hiB(:,j) ) .or. any( hiA(:,i) + margin < loB(:,j) ) ) return

    do l=1,sA%nn(i)
      n = sA%nd(l,i)
      XA(1,l) = x(n)
      XA(2,l) = y(n)
      XA(3,l) = z(n)
    enddo

    do l=1,sB%nn(j)
      n = sB%nd(l,j)
      XB(1,l) = x(n)
      XB(2,l) = y(n)
      XB(3,l) = z(n)
    enddo

    org = sA%C(:,i)

    call ami_face_overlap( sA%nn(i), XA, sB%nn(j), XB, nrmA(:,i), org, area, cen )

    ss_nclip = ss_nclip + 1

    ok = area > epsRel * min( areaA(i), areaB(j) )

  end subroutine

end subroutine


subroutine face_set_geometry(s)
!
! Area vectors and centroids of the faces of the set s from the current coordinates of their nodes. Faces are split in the
! triangles (1,l+1,l+2), as in the calculation of the geometry in module geometry; the centroid is the area weighted average of
! the centroids of the triangles.
!
  implicit none

  type(face_set), intent(inout) :: s

  integer :: i, l, n1, n2, n3
  real(dp) :: px, py, pz, qx, qy, qz, nx, ny, nz, are, asum
  real(dp), dimension(3) :: cs, cc

  do i=1,s%n

    s%S(:,i) = 0.0_dp
    cs = 0.0_dp
    asum = 0.0_dp

    n1 = s%nd(1,i)

    do l=1,s%nn(i)-2

      n2 = s%nd(l+1,i)
      n3 = s%nd(l+2,i)

      px = x(n2) - x(n1);  py = y(n2) - y(n1);  pz = z(n2) - z(n1)
      qx = x(n3) - x(n1);  qy = y(n3) - y(n1);  qz = z(n3) - z(n1)

      nx = 0.5_dp*( py*qz - pz*qy )
      ny = 0.5_dp*( pz*qx - px*qz )
      nz = 0.5_dp*( px*qy - py*qx )

      s%S(:,i) = s%S(:,i) + (/ nx, ny, nz /)

      cc = (/ x(n1)+x(n2)+x(n3), y(n1)+y(n2)+y(n3), z(n1)+z(n2)+z(n3) /) / 3.0_dp
      are = sqrt( nx**2 + ny**2 + nz**2 )

      cs = cs + are*cc
      asum = asum + are

    enddo

    s%C(:,i) = cs / asum

  enddo

end subroutine


subroutine face_data(s,nrm,area,lo,hi)
!
! Unit normals, areas and bounding boxes of the faces of the set s.
!
  implicit none

  type(face_set), intent(in) :: s
  real(dp), dimension(3,s%n), intent(out) :: nrm, lo, hi
  real(dp), dimension(s%n), intent(out) :: area

  integer :: i, l, n

  do i=1,s%n

    area(i) = sqrt( s%S(1,i)**2 + s%S(2,i)**2 + s%S(3,i)**2 )

    nrm(:,i) = s%S(:,i) / area(i)

    lo(:,i) =  huge(1.0_dp)
    hi(:,i) = -huge(1.0_dp)

    do l=1,s%nn(i)

      n = s%nd(l,i)

      lo(1,i) = min( lo(1,i), x(n) )
      lo(2,i) = min( lo(2,i), y(n) )
      lo(3,i) = min( lo(3,i), z(n) )

      hi(1,i) = max( hi(1,i), x(n) )
      hi(2,i) = max( hi(2,i), y(n) )
      hi(3,i) = max( hi(3,i), z(n) )

    enddo

  enddo

end subroutine


subroutine build_adjacency(s,ptr,idx)
!
! Face neighbours within a patch in CSR form: faces that share at least one node. The neighbours of the face i are
! idx(ptr(i):ptr(i+1)-1).
!
  implicit none

  type(face_set), intent(in) :: s
  integer, dimension(:), allocatable, intent(out) :: ptr, idx

  integer :: nf, i, l, n, m, ne, e, cnt
  integer, dimension(:), allocatable :: head, entFace, entNext, stamp

  nf = s%n

  allocate( head(numNodes) )
  head = 0

  ne = 0
  do i=1,nf
    ne = ne + s%nn(i)
  enddo

  allocate( entFace(ne), entNext(ne) )

  ! Linked list of the faces of the patch for every node.
  m = 0
  do i=1,nf
    do l=1,s%nn(i)
      n = s%nd(l,i)
      m = m + 1
      entFace(m) = i
      entNext(m) = head(n)
      head(n) = m
    enddo
  enddo

  allocate( ptr(nf+1), stamp(nf) )

  ! Two passes: count the unique neighbours, then fill.
  do m=1,2

    stamp = 0
    cnt = 0

    do i=1,nf

      if ( m == 1 ) ptr(i) = cnt + 1

      do l=1,s%nn(i)

        e = head( s%nd(l,i) )

        do while ( e > 0 )

          n = entFace(e)

          if ( n /= i .and. stamp(n) /= i ) then
            stamp(n) = i
            cnt = cnt + 1
            if ( m == 2 ) idx(cnt) = n
          endif

          e = entNext(e)

        enddo

      enddo

    enddo

    if ( m == 1 ) then
      ptr(nf+1) = cnt + 1
      allocate( idx( max(cnt,1) ) )
    endif

  enddo

  deallocate( head, entFace, entNext, stamp )

end subroutine


subroutine alloc_overlaps(ov,n)
!
! Allocate storage for n overlaps.
!
  implicit none

  type(overlap_list), intent(inout) :: ov
  integer, intent(in) :: n

  ov%n = 0
  allocate( ov%ia(n), ov%ib(n), ov%area(n), ov%cx(n), ov%cy(n), ov%cz(n) )

end subroutine


subroutine push_overlap(ov,ia,ib,area,c)
!
! Append an overlap to the list, the storage is doubled when it is full.
!
  implicit none

  type(overlap_list), intent(inout) :: ov
  integer, intent(in) :: ia, ib
  real(dp), intent(in) :: area
  real(dp), dimension(3), intent(in) :: c

  integer, dimension(:), allocatable :: itmp
  real(dp), dimension(:), allocatable :: rtmp
  integer :: n

  n = size(ov%ia)

  if ( ov%n == n ) then

    allocate( itmp(2*n) )
    itmp(1:n) = ov%ia
    call move_alloc( itmp, ov%ia )

    allocate( itmp(2*n) )
    itmp(1:n) = ov%ib
    call move_alloc( itmp, ov%ib )

    allocate( rtmp(2*n) )
    rtmp(1:n) = ov%area
    call move_alloc( rtmp, ov%area )

    allocate( rtmp(2*n) )
    rtmp(1:n) = ov%cx
    call move_alloc( rtmp, ov%cx )

    allocate( rtmp(2*n) )
    rtmp(1:n) = ov%cy
    call move_alloc( rtmp, ov%cy )

    allocate( rtmp(2*n) )
    rtmp(1:n) = ov%cz
    call move_alloc( rtmp, ov%cz )

  endif

  ov%n = ov%n + 1

  ov%ia(ov%n) = ia
  ov%ib(ov%n) = ib
  ov%area(ov%n) = area
  ov%cx(ov%n) = c(1)
  ov%cy(ov%n) = c(2)
  ov%cz(ov%n) = c(3)

end subroutine


end module ami_supermesh
