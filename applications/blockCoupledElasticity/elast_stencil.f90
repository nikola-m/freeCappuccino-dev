module elast_stencil
!
! Purpose:
!   Extended implicit stencil of the block-coupled elasticity solver and least squares interpolation of the
!   displacement from cell centres and boundary-face centres to the mesh nodes.
!
! Description:
!   Unknowns. The system has N = numTotal = numCells + numBoundaryFaces block rows (Eq. 24 of the paper): one displacement
!   vector per cell centre and one per boundary-face centre. This is the standard freeCappuccino layout, boundary face
!   iface > numInnerFaces owns unknown  numCells + (iface - numInnerFaces).
!   In what follows an 'entity' is such an unknown, a cell or a boundary face.
!
!   Stencil. The tangential derivatives are discretised with the Finite Area method on the faces, using nodal values
!   interpolated from all entities sharing the node ('point-cell neighbours', Sec. 3.2.2). Row i of the matrix therefore
!   couples entity i to every entity which shares at least one node with it (Fig. 4 of the paper). The sparsity pattern is a
!   block CSR structure, ia(N+1), ja(nnz), columns sorted in every row, one 3x3 tensor per entry.
!
!   Nodal interpolation. For node p with point-cell neighbours j = 1..n, positions r_j and weights omega_j, Eqs. (13),(14):
!
!     r_0 = sum omega_j r_j / sum omega_j,   u_0 = sum omega_j u_j / sum omega_j
!     C   = (X^T W X)^-1 X^T W du,   X_j = r_j - r_0,   du_j = u_j - u_0,   u_p = u_0 + C . (r_p - r_0).
!
!   The result is linear in the u_j, so it is stored once as weights w_j (nodew) aligned with the point-cell list:
!
!     u_p = sum_j w_j u_j,   w_j = omega_j / sum omega + omega_j (r_p - r_0)^T (X^T W X)^-1 X_j,   sum_j w_j = 1.
!
!   A linear field is interpolated exactly. A pseudo-inverse of the 3x3 matrix X^T W X is used (flat or degenerate
!   neighbourhoods give the minimum norm fit, no singularity).
!
! Reference:
!   P. Cardiff et al., Computers and Structures 175 (2016) 100-122, Secs. 3.2.2 and 3.4.
!
use types
use geometry

implicit none

private

integer, public :: nnz = 0                    ! Number of 3x3 blocks in the stencil, diagonal included
integer, public :: maxpc = 0                  ! Max number of point-cell neighbours of a node

integer,  dimension(:), allocatable, public :: ia, ja, idiag      ! Block CSR: row pointers, columns, position of diagonal
integer,  dimension(:), allocatable, public :: nodeptr, nodecell  ! Node -> entities: nodecell(nodeptr(p):nodeptr(p+1)-1)
real(dp), dimension(:), allocatable, public :: nodew              ! Interpolation weights aligned with nodecell

public :: create_extended_stencil
public :: compute_point_weights
public :: find_entry
public :: entity_position
public :: interpolate_to_nodes
public :: sym3_pinv

contains


subroutine create_extended_stencil
!
! Purpose:
!   Builds node -> entity lists (nodeptr, nodecell) and the block CSR pattern (ia, ja, idiag, nnz).
!
! Discussion:
!   Entity -> node lists are first collected from the faces (a cell owns the nodes of all of its faces, a boundary-face
!   entity owns the nodes of its face), then inverted to node -> entity lists, and finally the row of entity i is the sorted
!   union of the node -> entity lists of all nodes of i. Duplicates are removed with a marker array.
!
  implicit none

  integer :: iface, i, k, kk, n, nd, ient, ip, c
  integer :: ndup
  integer, dimension(:), allocatable :: cnt, rawptr, raw, entptr, entnode, mark, pos

  allocate( cnt(numTotal), source=0 )

  do iface = 1, numFaces
    cnt(owner(iface)) = cnt(owner(iface)) + nnodes(iface)
    if ( iface <= numInnerFaces ) then
      cnt(neighbour(iface)) = cnt(neighbour(iface)) + nnodes(iface)
    else
      cnt(numCells + iface - numInnerFaces) = nnodes(iface)
    endif
  enddo

  allocate( rawptr(numTotal+1) )
  rawptr(1) = 1
  do i = 1, numTotal
    rawptr(i+1) = rawptr(i) + cnt(i)
  enddo
  ndup = rawptr(numTotal+1) - 1

  allocate( raw(ndup) )
  allocate( pos(numTotal) )
  pos = rawptr(1:numTotal)

  do iface = 1, numFaces
    ient = owner(iface)
    do k = 1, nnodes(iface)
      raw(pos(ient)) = node(k,iface); pos(ient) = pos(ient) + 1
    enddo
    if ( iface <= numInnerFaces ) then
      ient = neighbour(iface)
    else
      ient = numCells + iface - numInnerFaces
    endif
    do k = 1, nnodes(iface)
      raw(pos(ient)) = node(k,iface); pos(ient) = pos(ient) + 1
    enddo
  enddo

  ! Remove duplicate nodes of every entity
  allocate( entptr(numTotal+1), entnode(ndup) )
  allocate( mark(max(numNodes,numTotal)), source=0 )

  entptr(1) = 1
  n = 1
  do i = 1, numTotal
    do kk = rawptr(i), rawptr(i+1)-1
      nd = raw(kk)
      if ( mark(nd) /= i ) then
        mark(nd) = i
        entnode(n) = nd
        n = n + 1
      endif
    enddo
    entptr(i+1) = n
  enddo

  deallocate( raw, rawptr, pos, cnt )

  ! Invert: node -> entities (ascending, without duplicates)
  allocate( nodeptr(numNodes+1) )
  allocate( cnt(numNodes), source=0 )
  do i = 1, numTotal
    do kk = entptr(i), entptr(i+1)-1
      cnt(entnode(kk)) = cnt(entnode(kk)) + 1
    enddo
  enddo

  nodeptr(1) = 1
  do ip = 1, numNodes
    nodeptr(ip+1) = nodeptr(ip) + cnt(ip)
  enddo
  maxpc = maxval(cnt)

  allocate( nodecell(nodeptr(numNodes+1)-1) )
  allocate( pos(numNodes) )
  pos = nodeptr(1:numNodes)
  do i = 1, numTotal
    do kk = entptr(i), entptr(i+1)-1
      nd = entnode(kk)
      nodecell(pos(nd)) = i
      pos(nd) = pos(nd) + 1
    enddo
  enddo
  deallocate( pos, cnt )

  ! Row of entity i: sorted union of the node -> entity lists of its nodes (pass 1 counts, pass 2 fills)
  allocate( ia(numTotal+1) )
  mark = 0
  ia(1) = 1
  do i = 1, numTotal
    n = 0
    do kk = entptr(i), entptr(i+1)-1
      do k = nodeptr(entnode(kk)), nodeptr(entnode(kk)+1)-1
        c = nodecell(k)
        if ( mark(c) /= i ) then
          mark(c) = i
          n = n + 1
        endif
      enddo
    enddo
    ia(i+1) = ia(i) + n
  enddo
  nnz = ia(numTotal+1) - 1

  allocate( ja(nnz), idiag(numTotal) )
  mark = 0
  do i = 1, numTotal
    n = ia(i)
    do kk = entptr(i), entptr(i+1)-1
      do k = nodeptr(entnode(kk)), nodeptr(entnode(kk)+1)-1
        c = nodecell(k)
        if ( mark(c) /= i ) then
          mark(c) = i
          ja(n) = c
          n = n + 1
        endif
      enddo
    enddo
    call sort_int( ja(ia(i):ia(i+1)-1) )
    idiag(i) = find_entry( i, i )
  enddo

  deallocate( entptr, entnode, mark )

  write(*,'(a)') ' '
  write(*,'(a,i0)') '  Extended stencil: unknowns (cells + boundary faces)  = ', numTotal
  write(*,'(a,i0)') '                    3x3 blocks in the matrix          = ', nnz
  write(*,'(a,f6.1)') '                    average blocks per row            = ', real(nnz,dp)/real(numTotal,dp)
  write(*,'(a,i0)') '                    max point-cell neighbours of node = ', maxpc
  write(*,'(a)') ' '

end subroutine


subroutine sort_int( a )
!
! Insertion sort of a short integer array (rows of the stencil have tens of entries).
!
  implicit none
  integer, dimension(:), intent(inout) :: a
  integer :: i, j, t

  do i = 2, size(a)
    t = a(i)
    j = i - 1
    do while ( j >= 1 )
      if ( a(j) <= t ) exit
      a(j+1) = a(j)
      j = j - 1
    enddo
    a(j+1) = t
  enddo

end subroutine


function find_entry( irow, jcol ) result( k )
!
! Purpose:
!   Position of block (irow, jcol) in ja (binary search in the sorted row), 0 if not in the stencil.
!
  implicit none
  integer, intent(in) :: irow, jcol
  integer :: k
  integer :: lo, hi, mid

  k = 0
  lo = ia(irow)
  hi = ia(irow+1) - 1
  do while ( lo <= hi )
    mid = (lo + hi)/2
    if ( ja(mid) == jcol ) then
      k = mid
      return
    elseif ( ja(mid) < jcol ) then
      lo = mid + 1
    else
      hi = mid - 1
    endif
  enddo

end function


function entity_position( ient ) result( r )
!
! Purpose:
!   Position of an unknown: cell centre or boundary-face centre.
!
  implicit none
  integer, intent(in) :: ient
  real(dp) :: r(3)
  integer :: iface

  if ( ient <= numCells ) then
    r = (/ xc(ient), yc(ient), zc(ient) /)
  else
    iface = numInnerFaces + ient - numCells
    r = (/ xf(iface), yf(iface), zf(iface) /)
  endif

end function


subroutine compute_point_weights( weighting )
!
! Purpose:
!   Least squares interpolation weights (nodew) of Eqs. (13) and (14), see the module description.
!
! Parameters:
!   Input, character, weighting - 'arithmetic' (omega = 1, as in the paper), 'inverse_distance', 'inverse_distance_sq'.
!
  implicit none
  character(len=*), intent(in) :: weighting

  integer :: ip, k, n, i, j, k1
  real(dp) :: rp(3), r0(3), rj(3), xj(3), M(3,3), Mp(3,3), a(3), wsum, omega, dist
  real(dp), dimension(:), allocatable :: om

  allocate( nodew(size(nodecell)) )
  allocate( om(maxpc) )

  do ip = 1, numNodes

    k1 = nodeptr(ip)
    n  = nodeptr(ip+1) - k1
    rp = (/ x(ip), y(ip), z(ip) /)

    ! Weights omega_j and reference position r_0
    wsum = 0.0_dp
    r0 = 0.0_dp
    do j = 1, n
      rj = entity_position( nodecell(k1+j-1) )
      dist = max( sqrt(sum((rj-rp)**2)), 1.0e-300_dp )
      select case ( trim(weighting) )
        case ( 'inverse_distance' )
          omega = 1.0_dp/dist
        case ( 'inverse_distance_sq' )
          omega = 1.0_dp/dist**2
        case default
          omega = 1.0_dp
      end select
      om(j) = omega
      wsum = wsum + omega
      r0 = r0 + omega*rj
    enddo
    r0 = r0/wsum

    ! M = X^T W X
    M = 0.0_dp
    do j = 1, n
      xj = entity_position( nodecell(k1+j-1) ) - r0
      do i = 1, 3
        do k = 1, 3
          M(i,k) = M(i,k) + om(j)*xj(i)*xj(k)
        enddo
      enddo
    enddo

    call sym3_pinv( M, Mp )

    a = matmul( Mp, rp - r0 )

    do j = 1, n
      xj = entity_position( nodecell(k1+j-1) ) - r0
      nodew(k1+j-1) = om(j)/wsum + om(j)*dot_product( a, xj )
    enddo

  enddo

  deallocate( om )

end subroutine


subroutine sym3_pinv( M, Mp )
!
! Purpose:
!   Pseudo-inverse of a symmetric positive semi-definite 3x3 matrix: Jacobi eigenvalue iteration, eigenvalues below
!   1e-12 of the largest one are treated as zero.
!
  implicit none
  real(dp), intent(in)  :: M(3,3)
  real(dp), intent(out) :: Mp(3,3)

  integer :: sweep, p, q, i, k
  real(dp) :: A(3,3), V(3,3), theta, t, c, s, tau, app, aqq, apq, vip, viq, aip, aiq, lmax

  A = M
  V = 0.0_dp
  do i = 1, 3
    V(i,i) = 1.0_dp
  enddo

  do sweep = 1, 60
    if ( abs(A(1,2)) + abs(A(1,3)) + abs(A(2,3)) <= 1.0e-300_dp ) exit
    do p = 1, 2
      do q = p+1, 3
        if ( abs(A(p,q)) <= 1.0e-300_dp ) cycle
        theta = ( A(q,q) - A(p,p) ) / ( 2.0_dp*A(p,q) )
        t = sign( 1.0_dp, theta ) / ( abs(theta) + sqrt(theta**2 + 1.0_dp) )
        c = 1.0_dp / sqrt( t**2 + 1.0_dp )
        s = t*c
        tau = s/(1.0_dp + c)
        app = A(p,p); aqq = A(q,q); apq = A(p,q)
        A(p,p) = app - t*apq
        A(q,q) = aqq + t*apq
        A(p,q) = 0.0_dp
        A(q,p) = 0.0_dp
        do i = 1, 3
          if ( i == p .or. i == q ) cycle
          aip = A(i,p); aiq = A(i,q)
          A(i,p) = aip - s*( aiq + tau*aip )
          A(p,i) = A(i,p)
          A(i,q) = aiq + s*( aip - tau*aiq )
          A(q,i) = A(i,q)
        enddo
        do i = 1, 3
          vip = V(i,p); viq = V(i,q)
          V(i,p) = vip - s*( viq + tau*vip )
          V(i,q) = viq + s*( vip - tau*viq )
        enddo
      enddo
    enddo
  enddo

  lmax = max( A(1,1), A(2,2), A(3,3) )
  Mp = 0.0_dp
  do k = 1, 3
    if ( A(k,k) > 1.0e-12_dp*lmax .and. lmax > 0.0_dp ) then
      do i = 1, 3
        do p = 1, 3
          Mp(i,p) = Mp(i,p) + V(i,k)*V(p,k)/A(k,k)
        enddo
      enddo
    endif
  enddo

end subroutine


subroutine interpolate_to_nodes( ue, un )
!
! Purpose:
!   Displacement at the mesh nodes from the unknowns (cell and boundary-face centres), un(:,p) = sum_j w_j u_j.
!
  implicit none
  real(dp), intent(in)  :: ue(3,numTotal)
  real(dp), intent(out) :: un(3,numNodes)

  integer :: ip, k

  do ip = 1, numNodes
    un(:,ip) = 0.0_dp
    do k = nodeptr(ip), nodeptr(ip+1)-1
      un(:,ip) = un(:,ip) + nodew(k)*ue(:,nodecell(k))
    enddo
  enddo

end subroutine

end module elast_stencil
