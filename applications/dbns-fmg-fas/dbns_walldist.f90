module dbns_walldist
!
! Purpose:
!   Exact distance of every cell centre to the nearest 'wall' face (fills geometry:wallDistance).
!
! Description:
!   The wall faces are split into triangles (fan about the first node) and stored in a k-d tree whose nodes
!   carry the bounding box of their triangles. Branch-and-bound search with the exact point-triangle
!   distance (Ericson, Real-Time Collision Detection, sec. 5.1.5). Distances to face CENTRES are not good
!   enough here: next to a wall the face is two orders of magnitude wider than the cell is high.
!   Parallel run: the wall triangles of all subdomains are gathered on every process (the nearest wall may lie
!   in another subdomain).
!
use types
use geometry, only: numCells, numBoundaries, nfaces, startFace, bctype, node, nnodes, x, y, z, xc, yc, zc, &
                    wallDistance
use mpi_module, only: allgather_real

implicit none

private

public :: compute_wall_distance

integer, parameter :: leaf_size = 8

integer :: ntri = 0, nnod = 0
real(dp), allocatable :: tri(:,:,:)             ! (3 coords, 3 corners, ntri)
integer,  allocatable :: perm(:)
real(dp), allocatable :: bmin(:,:), bmax(:,:)   ! bounding box of tree node
integer,  allocatable :: lo(:), hi(:), child(:) ! triangle range; first child (0: leaf), second = child+1

contains


subroutine compute_wall_distance
  implicit none
  integer :: ib, i, k, iface, inp, n, nloc, nglob
  real(dp) :: p(3), best
  real(dp), allocatable :: tloc(:), tglob(:)

  nloc = 0
  do ib = 1, numBoundaries
    if ( bctype(ib) /= 'wall' ) cycle
    do i = 1, nfaces(ib)
      nloc = nloc + nnodes(startFace(ib)+i) - 2
    enddo
  enddo

  allocate( tloc(max(9*nloc,1)) )
  n = 0
  do ib = 1, numBoundaries
    if ( bctype(ib) /= 'wall' ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      do k = 2, nnodes(iface)-1
        tloc(9*n+1:9*n+3) = [ x(node(1,iface)),   y(node(1,iface)),   z(node(1,iface))   ]
        tloc(9*n+4:9*n+6) = [ x(node(k,iface)),   y(node(k,iface)),   z(node(k,iface))   ]
        tloc(9*n+7:9*n+9) = [ x(node(k+1,iface)), y(node(k+1,iface)), z(node(k+1,iface)) ]
        n = n + 1
      enddo
    enddo
  enddo

  ! wall triangles of all processes
  call allgather_real( 9*nloc, tloc, nglob, tglob )
  ntri = nglob/9
  if ( ntri == 0 ) then
    write(*,'(a)') '  dbns: the turbulence model needs at least one wall patch'
    stop
  endif

  allocate( tri(3,3,ntri), perm(ntri) )
  tri = reshape( tglob(1:9*ntri), [3,3,ntri] )
  deallocate( tloc, tglob )
  do i = 1, ntri
    perm(i) = i
  enddo

  allocate( bmin(3,2*ntri+1), bmax(3,2*ntri+1), lo(2*ntri+1), hi(2*ntri+1), child(2*ntri+1) )
  nnod = 1
  lo(1) = 1; hi(1) = ntri
  call split( 1 )

  if ( .not. allocated(wallDistance) ) allocate( wallDistance(numCells) )
  do inp = 1, numCells
    p = [ xc(inp), yc(inp), zc(inp) ]
    best = huge(1.0_dp)
    call search( 1, p, best )
    wallDistance(inp) = sqrt( best )
  enddo

  deallocate( tri, perm, bmin, bmax, lo, hi, child )

end subroutine


recursive subroutine split(m)
  implicit none
  integer, intent(in) :: m
  integer :: i, d, l, r, mid, t, c
  real(dp) :: piv

  bmin(:,m) = huge(1.0_dp); bmax(:,m) = -huge(1.0_dp)
  do i = lo(m), hi(m)
    bmin(:,m) = min( bmin(:,m), minval(tri(:,:,perm(i)),dim=2) )
    bmax(:,m) = max( bmax(:,m), maxval(tri(:,:,perm(i)),dim=2) )
  enddo
  child(m) = 0
  if ( hi(m)-lo(m)+1 <= leaf_size ) return

  d = maxloc( bmax(:,m)-bmin(:,m), dim=1 )
  mid = (lo(m)+hi(m))/2
  ! quickselect of the median centroid along d
  l = lo(m); r = hi(m)
  do while ( l < r )
    piv = centroid( perm((l+r)/2), d )
    i = l; c = r
    do
      do while ( centroid(perm(i),d) < piv )
        i = i + 1
      enddo
      do while ( centroid(perm(c),d) > piv )
        c = c - 1
      enddo
      if ( i <= c ) then
        t = perm(i); perm(i) = perm(c); perm(c) = t
        i = i + 1; c = c - 1
      endif
      if ( i > c ) exit
    enddo
    if ( mid <= c ) then
      r = c
    elseif ( mid >= i ) then
      l = i
    else
      exit
    endif
  enddo

  child(m) = nnod + 1
  nnod = nnod + 2
  c = child(m)
  lo(c) = lo(m);   hi(c) = mid
  lo(c+1) = mid+1; hi(c+1) = hi(m)
  call split( c )
  call split( c+1 )

end subroutine


pure real(dp) function centroid(i, d)
  implicit none
  integer, intent(in) :: i, d
  centroid = ( tri(d,1,i) + tri(d,2,i) + tri(d,3,i) )/3.0_dp
end function


pure real(dp) function box_dist2(m, p)
  implicit none
  integer, intent(in) :: m
  real(dp), intent(in) :: p(3)
  box_dist2 = sum( max( bmin(:,m)-p, 0.0_dp, p-bmax(:,m) )**2 )
end function


recursive subroutine search(m, p, best)
  implicit none
  integer, intent(in) :: m
  real(dp), intent(in) :: p(3)
  real(dp), intent(inout) :: best
  integer :: i, c, first, second
  real(dp) :: d1, d2

  if ( child(m) == 0 ) then
    do i = lo(m), hi(m)
      best = min( best, tri_dist2( p, tri(:,1,perm(i)), tri(:,2,perm(i)), tri(:,3,perm(i)) ) )
    enddo
    return
  endif
  c = child(m)
  d1 = box_dist2( c, p ); d2 = box_dist2( c+1, p )
  first = c; second = c+1
  if ( d2 < d1 ) then
    first = c+1; second = c
  endif
  if ( min(d1,d2) < best ) call search( first, p, best )
  if ( max(d1,d2) < best ) call search( second, p, best )

end subroutine


pure real(dp) function tri_dist2(p, a, b, c)
! Squared distance from p to the triangle abc.
  implicit none
  real(dp), intent(in) :: p(3), a(3), b(3), c(3)
  real(dp) :: ab(3), ac(3), ap(3), bp(3), cp(3), d1, d2, d3, d4, d5, d6, va, vb, vc, v, w, q(3), denom

  ab = b - a; ac = c - a; ap = p - a
  d1 = dot_product(ab,ap); d2 = dot_product(ac,ap)
  if ( d1 <= 0.0_dp .and. d2 <= 0.0_dp ) then
    q = a
  else
    bp = p - b
    d3 = dot_product(ab,bp); d4 = dot_product(ac,bp)
    cp = p - c
    d5 = dot_product(ab,cp); d6 = dot_product(ac,cp)
    vc = d1*d4 - d3*d2
    vb = d5*d2 - d1*d6
    va = d3*d6 - d5*d4
    if ( d3 >= 0.0_dp .and. d4 <= d3 ) then
      q = b
    elseif ( d6 >= 0.0_dp .and. d5 <= d6 ) then
      q = c
    elseif ( vc <= 0.0_dp .and. d1 >= 0.0_dp .and. d3 <= 0.0_dp ) then
      q = a + d1/(d1-d3)*ab
    elseif ( vb <= 0.0_dp .and. d2 >= 0.0_dp .and. d6 <= 0.0_dp ) then
      q = a + d2/(d2-d6)*ac
    elseif ( va <= 0.0_dp .and. (d4-d3) >= 0.0_dp .and. (d5-d6) >= 0.0_dp ) then
      q = b + (d4-d3)/((d4-d3)+(d5-d6))*(c-b)
    else
      denom = 1.0_dp/(va+vb+vc)
      v = vb*denom; w = vc*denom
      q = a + v*ab + w*ac
    endif
  endif
  tri_dist2 = sum( (p-q)**2 )

end function

end module dbns_walldist
