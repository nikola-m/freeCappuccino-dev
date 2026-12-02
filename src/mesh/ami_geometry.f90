module ami_geometry
!
!********************************************************************************************************************************132
!
!  Purpose:
!
!    Geometric kernels of the Arbitrary Mesh Interface (AMI): overlap of two mesh faces that belong to two non-conformal
!    boundary patches. Used by the supermesh construction in module ami_supermesh.
!
!  Discussion:
!
!    The overlap of two (polygonal) faces is computed in a plane. Both faces are projected orthogonally on the plane that goes
!    through the centroid of the first face and is normal to its area vector. Every face is split in triangles (1,k+1,k+2), as
!    in the calculation of the face area vector in module geometry, and the overlap is the sum of the overlaps of all triangle
!    pairs. The overlap of two triangles is computed by clipping the second one against the first one with the
!    Sutherland-Hodgman algorithm. Triangles are convex, so the clipping is exact, and the faces themselves are not required to
!    be convex or planar.
!
!    The result is the area of the overlap (as seen from the plane) and its centroid, which is a point in the plane.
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
!    Sutherland I.E., Hodgman G.W., Reentrant polygon clipping, Commun. ACM 17 (1974) 32-42.
!    Farrell P.E., Maddison J.R., Conservative interpolation between volume meshes by local Galerkin projection,
!      Comput. Methods Appl. Mech. Engrg. 200 (2011) 89-100.
!
  use types

  implicit none

  integer, parameter :: nvmax = 16     ! Max no. of vertices of the clipped polygon (triangle against triangle gives at most 6).

  private

  public :: ami_plane_basis
  public :: ami_clip_convex
  public :: ami_polygon_area_centroid
  public :: ami_face_overlap

contains


subroutine ami_plane_basis(n,e1,e2)
!
! Orthonormal basis (e1,e2,n) of a plane with the unit normal n. The basis is right-handed: e1 x e2 = n.
!
  implicit none

  real(dp), dimension(3), intent(in) :: n
  real(dp), dimension(3), intent(out) :: e1,e2

  real(dp), dimension(3) :: t
  real(dp) :: s

  ! Take the coordinate axis that is the least aligned with the normal.
  if ( abs(n(1)) <= abs(n(2)) .and. abs(n(1)) <= abs(n(3)) ) then
    t = (/ 1.0_dp, 0.0_dp, 0.0_dp /)
  elseif ( abs(n(2)) <= abs(n(3)) ) then
    t = (/ 0.0_dp, 1.0_dp, 0.0_dp /)
  else
    t = (/ 0.0_dp, 0.0_dp, 1.0_dp /)
  endif

  ! e1 = t - (t.n)n, normalized.
  e1 = t - ( t(1)*n(1) + t(2)*n(2) + t(3)*n(3) ) * n
  s = sqrt( e1(1)**2 + e1(2)**2 + e1(3)**2 )
  e1 = e1 / s

  ! e2 = n x e1
  e2(1) = n(2)*e1(3) - n(3)*e1(2)
  e2(2) = n(3)*e1(1) - n(1)*e1(3)
  e2(3) = n(1)*e1(2) - n(2)*e1(1)

end subroutine


subroutine ami_clip_convex(sp,ns,cp,nc,op,no)
!
! Sutherland-Hodgman clipping of the polygon sp(2,ns) (any shape) against the convex polygon cp(2,nc), which is given
! counterclockwise. The clipped polygon op(2,no) keeps the orientation of sp. No vertices (no = 0) means no overlap.
!
  implicit none

  integer, intent(in) :: ns, nc
  real(dp), dimension(2,*), intent(in) :: sp, cp
  real(dp), dimension(2,nvmax), intent(out) :: op
  integer, intent(out) :: no

  integer :: ie, je, iv, jv, na, nb
  real(dp), dimension(2,nvmax) :: wa, wb
  real(dp) :: ex, ey, dp1, dp2, t

  na = ns
  wa(:,1:ns) = sp(:,1:ns)

  do ie=1,nc

    je = mod(ie,nc) + 1

    ex = cp(1,je) - cp(1,ie)
    ey = cp(2,je) - cp(2,ie)

    nb = 0

    do iv=1,na

      jv = mod(iv,na) + 1

      ! Signed distances (scaled by edge length) of the polygon edge end points; positive on the inner side of the clip edge.
      dp1 = ex*( wa(2,iv) - cp(2,ie) ) - ey*( wa(1,iv) - cp(1,ie) )
      dp2 = ex*( wa(2,jv) - cp(2,ie) ) - ey*( wa(1,jv) - cp(1,ie) )

      if ( dp1 >= 0.0_dp ) then

        nb = nb + 1
        wb(:,nb) = wa(:,iv)

        if ( dp2 < 0.0_dp ) then ! Leaving the inner side: add the intersection point.
          t = dp1 / ( dp1 - dp2 )
          nb = nb + 1
          wb(:,nb) = wa(:,iv) + t * ( wa(:,jv) - wa(:,iv) )
        endif

      elseif ( dp2 >= 0.0_dp ) then ! Entering the inner side: add the intersection point (the end point comes in the next pass).

        t = dp1 / ( dp1 - dp2 )
        nb = nb + 1
        wb(:,nb) = wa(:,iv) + t * ( wa(:,jv) - wa(:,iv) )

      endif

    enddo

    na = nb
    wa(:,1:na) = wb(:,1:na)

    if ( na == 0 ) exit

  enddo

  no = na
  op(:,1:no) = wa(:,1:no)

end subroutine


subroutine ami_polygon_area_centroid(p,n,area,cx,cy)
!
! Signed area (positive for counterclockwise vertices) and centroid of a polygon p(2,n).
!
  implicit none

  integer, intent(in) :: n
  real(dp), dimension(2,*), intent(in) :: p
  real(dp), intent(out) :: area, cx, cy

  integer :: i, j
  real(dp) :: cr

  area = 0.0_dp
  cx = 0.0_dp
  cy = 0.0_dp

  do i=1,n

    j = mod(i,n) + 1

    cr = p(1,i)*p(2,j) - p(1,j)*p(2,i)

    area = area + cr
    cx = cx + ( p(1,i) + p(1,j) ) * cr
    cy = cy + ( p(2,i) + p(2,j) ) * cr

  enddo

  area = 0.5_dp * area

  if ( abs(area) > 1e-300_dp ) then
    cx = cx / ( 6.0_dp * area )
    cy = cy / ( 6.0_dp * area )
  else ! Degenerate polygon: average of the vertices.
    cx = sum( p(1,1:n) ) / real(max(n,1),dp)
    cy = sum( p(2,1:n) ) / real(max(n,1),dp)
  endif

end subroutine


subroutine ami_face_overlap(nvA,XA,nvB,XB,nrm,org,area,cen)
!
! Overlap of the faces A (nvA vertices XA(3,:)) and B (nvB vertices XB(3,:)), measured in the plane through the point org
! with the unit normal nrm. Returns the area of the overlap and its centroid cen (a point in the plane).
!
  implicit none

  integer, intent(in) :: nvA, nvB
  real(dp), dimension(3,*), intent(in) :: XA, XB
  real(dp), dimension(3), intent(in) :: nrm, org
  real(dp), intent(out) :: area
  real(dp), dimension(3), intent(out) :: cen

  integer :: i, k, no
  real(dp), dimension(3) :: e1, e2, d
  real(dp), dimension(2,nvmax) :: uA, uB, tA, tB, op
  real(dp) :: ca, cx, cy, sx, sy

  call ami_plane_basis(nrm,e1,e2)

  ! Orthogonal projection of the face vertices on the plane: coordinates in the basis (e1,e2).
  do i=1,nvA
    d = XA(:,i) - org
    uA(1,i) = d(1)*e1(1) + d(2)*e1(2) + d(3)*e1(3)
    uA(2,i) = d(1)*e2(1) + d(2)*e2(2) + d(3)*e2(3)
  enddo

  do i=1,nvB
    d = XB(:,i) - org
    uB(1,i) = d(1)*e1(1) + d(2)*e1(2) + d(3)*e1(3)
    uB(2,i) = d(1)*e2(1) + d(2)*e2(2) + d(3)*e2(3)
  enddo

  area = 0.0_dp
  sx = 0.0_dp
  sy = 0.0_dp

  ! All pairs of the triangles (1,k+1,k+2) of the face A and the triangles (1,l+1,l+2) of the face B.
  do k=1,nvA-2

    tA(:,1) = uA(:,1)
    tA(:,2) = uA(:,k+1)
    tA(:,3) = uA(:,k+2)

    if ( .not. make_ccw(tA) ) cycle

    do i=1,nvB-2

      tB(:,1) = uB(:,1)
      tB(:,2) = uB(:,i+1)
      tB(:,3) = uB(:,i+2)

      if ( .not. make_ccw(tB) ) cycle

      call ami_clip_convex(tB,3,tA,3,op,no)

      if ( no < 3 ) cycle

      call ami_polygon_area_centroid(op,no,ca,cx,cy)

      area = area + ca
      sx = sx + ca*cx
      sy = sy + ca*cy

    enddo

  enddo

  if ( area > 1e-300_dp ) then
    sx = sx / area
    sy = sy / area
  else
    area = 0.0_dp
    sx = 0.0_dp
    sy = 0.0_dp
  endif

  cen = org + sx*e1 + sy*e2

contains

  logical function make_ccw(t)
  ! Orders the triangle t(2,3) counterclockwise. False for a degenerate triangle.
    real(dp), dimension(2,3), intent(inout) :: t
    real(dp) :: a2, tmp(2)

    a2 = ( t(1,2)-t(1,1) )*( t(2,3)-t(2,1) ) - ( t(1,3)-t(1,1) )*( t(2,2)-t(2,1) )

    make_ccw = abs(a2) > 1e-300_dp

    if ( a2 < 0.0_dp ) then
      tmp = t(:,2)
      t(:,2) = t(:,3)
      t(:,3) = tmp
    endif

  end function

end subroutine


end module ami_geometry
