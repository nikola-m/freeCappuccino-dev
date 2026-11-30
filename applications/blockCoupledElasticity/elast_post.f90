module elast_post
!
! Purpose:
!   Post-processing of the displacement field: displacement gradient, Cauchy stress, von Mises equivalent stress,
!   forces on the boundary patches, global equilibrium check and comparison with an exact linear field (patch test).
!
! Description:
!   Gradient. Gauss theorem on the cell, (grad u)_P = 1/V sum_f u_f (x) S_f, with the face value
!     inner face:    u_f = area-weighted average of the values at the centroids of the triangles of the face fan
!                    (the same decomposition geometry.f90 uses for the face centroid x_f, so a linear field gives u(x_f)),
!                    triangle value = mean of its three nodal values, nodal values from the least squares interpolation,
!     boundary face: the boundary-face unknown u_b.
!   For a linear displacement field the gradient is exact on any mesh.
!
!   Stress.  sigma = mu (grad u + grad u^T) + lambda tr(grad u) I at cell centres, stored in VTK order [xx, yy, zz, xy, yz, xz];
!   von Mises: sqrt( 3/2 s:s ), s the deviatoric stress.
!
!   Patch forces. The force exerted on the body through a patch is the sum of the face operators F_b(u) of its faces
!   (elast_assembly), for a displacement patch it is the reaction force, for a traction patch it equals T_b |S_b|.
!   Global equilibrium: sum over all boundary faces of F_b + f V_total = 0 (f body force).
!
use types
use geometry
use elast_parameters
use elast_stencil
use elast_fields
use elast_assembly, only: face_flux_operator, maxflux, linear_field_stress

implicit none

private

public :: compute_stress_fields
public :: compute_patch_forces
public :: compare_with_linear_field

contains


subroutine face_value_from_nodes( iface, un, uf )
!
! Purpose:
!   Face value from nodal values with the triangle-fan weights of geometry.f90 (exact for linear fields).
!
  implicit none
  integer,  intent(in)  :: iface
  real(dp), intent(in)  :: un(3,numNodes)
  real(dp), intent(out) :: uf(3)

  integer :: i, n1, n2, n3
  real(dp) :: p(3), q(3), cr(3), a, asum

  n1 = node(1,iface)
  uf = 0.0_dp
  asum = 0.0_dp

  do i = 1, nnodes(iface)-2
    n2 = node(i+1,iface)
    n3 = node(i+2,iface)
    p = (/ x(n2)-x(n1), y(n2)-y(n1), z(n2)-z(n1) /)
    q = (/ x(n3)-x(n1), y(n3)-y(n1), z(n3)-z(n1) /)
    cr = (/ p(2)*q(3)-p(3)*q(2), p(3)*q(1)-p(1)*q(3), p(1)*q(2)-p(2)*q(1) /)
    a = 0.5_dp*sqrt( sum(cr**2) )
    uf = uf + a*( un(:,n1) + un(:,n2) + un(:,n3) )/3.0_dp
    asum = asum + a
  enddo

  uf = uf/asum

end subroutine


subroutine compute_stress_fields
!
! Purpose:
!   Fills grad_u, sigma and vonMises from the current displacement u.
!
  implicit none

  integer :: iface, ijp, ijn, ic, i, j
  real(dp) :: S(3), uf(3), trg, dev(3), p
  real(dp), dimension(:,:), allocatable :: un

  allocate( un(3,numNodes) )
  call interpolate_to_nodes( u, un )

  grad_u = 0.0_dp

  do iface = 1, numFaces

    S = (/ arx(iface), ary(iface), arz(iface) /)
    ijp = owner(iface)

    if ( iface <= numInnerFaces ) then
      call face_value_from_nodes( iface, un, uf )
    else
      uf = u(:,numCells + iface - numInnerFaces)
    endif

    do j = 1, 3
      do i = 1, 3
        grad_u(i,j,ijp) = grad_u(i,j,ijp) + uf(i)*S(j)
      enddo
    enddo

    if ( iface <= numInnerFaces ) then
      ijn = neighbour(iface)
      do j = 1, 3
        do i = 1, 3
          grad_u(i,j,ijn) = grad_u(i,j,ijn) - uf(i)*S(j)
        enddo
      enddo
    endif

  enddo

  do ic = 1, numCells

    grad_u(:,:,ic) = grad_u(:,:,ic)/vol(ic)

    trg = grad_u(1,1,ic) + grad_u(2,2,ic) + grad_u(3,3,ic)

    sigma(1,ic) = 2.0_dp*mu_c(ic)*grad_u(1,1,ic) + lam_c(ic)*trg
    sigma(2,ic) = 2.0_dp*mu_c(ic)*grad_u(2,2,ic) + lam_c(ic)*trg
    sigma(3,ic) = 2.0_dp*mu_c(ic)*grad_u(3,3,ic) + lam_c(ic)*trg
    sigma(4,ic) = mu_c(ic)*( grad_u(1,2,ic) + grad_u(2,1,ic) )
    sigma(5,ic) = mu_c(ic)*( grad_u(2,3,ic) + grad_u(3,2,ic) )
    sigma(6,ic) = mu_c(ic)*( grad_u(1,3,ic) + grad_u(3,1,ic) )

    p = ( sigma(1,ic) + sigma(2,ic) + sigma(3,ic) )/3.0_dp
    dev = sigma(1:3,ic) - p
    vonMises(ic) = sqrt( 1.5_dp*( sum(dev**2) + 2.0_dp*( sigma(4,ic)**2 + sigma(5,ic)**2 + sigma(6,ic)**2 ) ) )

  enddo

  deallocate( un )

end subroutine


subroutine compute_patch_forces
!
! Purpose:
!   Prints the force and the area of every boundary patch and the global equilibrium error, and writes patch_forces.dat.
!
  implicit none

  integer :: ib, i, k, iface, nent, ounit, ios
  integer,  dimension(:), allocatable :: fcol
  real(dp), dimension(:,:,:), allocatable :: fblk
  real(dp) :: F(3), Fp(3), Ftot(3), area, S(3), fmag, bodyF(3), vtot

  allocate( fcol(maxflux), fblk(3,3,maxflux) )

  write(*,'(a)') ' '
  write(*,'(a)') '  Forces on the body through the patches [N]  (patch, kind, area, Fx, Fy, Fz):'

  open( newunit=ounit, file='patch_forces.dat', iostat=ios )
  if ( ios == 0 ) write( ounit, '(a)' ) '# patch  area  Fx  Fy  Fz'

  Ftot = 0.0_dp
  fmag = 0.0_dp

  do ib = 1, numBoundaries

    Fp = 0.0_dp
    area = 0.0_dp

    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      call face_flux_operator( iface, nent, fcol, fblk )
      F = 0.0_dp
      do k = 1, nent
        F = F + matmul( fblk(:,:,k), u(:,fcol(k)) )
      enddo
      Fp = Fp + F
      S = (/ arx(iface), ary(iface), arz(iface) /)
      area = area + sqrt( sum(S**2) )
      fmag = fmag + sqrt( sum(F**2) )
    enddo

    Ftot = Ftot + Fp
    write(*,'(4x,a30,1x,i2,es13.5,3es14.6)') bcname(ib), bckind(ib), area, Fp
    if ( ios == 0 ) write( ounit, '(a30,4es18.9)' ) bcname(ib), area, Fp

  enddo

  vtot = sum( vol )
  bodyF = body_force*vtot

  write(*,'(a,3es13.5)') '    sum of patch forces                  :', Ftot
  write(*,'(a,3es13.5)') '    body force times volume              :', bodyF
  write(*,'(a,es12.4)')  '    equilibrium error |sum F + f V| / sum |F| =', sqrt( sum((Ftot+bodyF)**2) )/max(fmag,tiny)
  write(*,'(a)') ' '

  if ( ios == 0 ) close( ounit )

  deallocate( fcol, fblk )

end subroutine


subroutine compare_with_linear_field
!
! Purpose:
!   Patch test: compares the solution with the exact linear field u = u0 + G x (cells, boundary faces) and the stress
!   with the constant stress of the field. Errors are scaled with the largest exact displacement / stress.
!
  implicit none

  integer :: inp, ic, i, j
  real(dp) :: ue(3), xx(3), r(3), emax, e2, umax, smax, semax, sig(3,3), sv(6), se
  real(dp) :: nrm

  umax = 0.0_dp
  emax = 0.0_dp
  e2 = 0.0_dp

  do inp = 1, numTotal
    r = entity_position( inp )
    xx = r
    do i = 1, 3
      ue(i) = linear_u0(i)
      do j = 1, 3
        ue(i) = ue(i) + linear_G(3*(i-1)+j)*xx(j)
      enddo
    enddo
    umax = max( umax, sqrt(sum(ue**2)) )
    nrm = sqrt( sum( (u(:,inp)-ue)**2 ) )
    emax = max( emax, nrm )
    e2 = e2 + nrm**2
  enddo

  if ( umax == 0.0_dp ) umax = 1.0_dp

  call linear_field_stress( mu_c(1), lam_c(1), sig )
  sv = (/ sig(1,1), sig(2,2), sig(3,3), sig(1,2), sig(2,3), sig(1,3) /)
  smax = maxval( abs(sv) )
  if ( smax == 0.0_dp ) smax = 1.0_dp

  semax = 0.0_dp
  do ic = 1, numCells
    se = maxval( abs( sigma(:,ic) - sv ) )
    semax = max( semax, se )
  enddo

  write(*,'(a)') ' '
  write(*,'(a)') '  Comparison with the exact linear field (patch test):'
  write(*,'(a,es12.4)') '    max |u - u_exact| / max |u_exact|          = ', emax/umax
  write(*,'(a,es12.4)') '    rms |u - u_exact| / max |u_exact|          = ', sqrt(e2/numTotal)/umax
  write(*,'(a,es12.4)') '    max |sigma - sigma_exact| / max |sigma_exact| = ', semax/smax
  write(*,'(a)') ' '

end subroutine

end module elast_post
