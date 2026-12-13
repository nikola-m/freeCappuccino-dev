module dbns_parallel
!
! Purpose:
!   Domain decomposition (SPMD, MPI) support of the density-based solver.
!
! Description:
!   A face on a 'process' boundary is an inner face of the undecomposed mesh. Its boundary slot ijb in the field
!   arrays (numTotal layout) holds the HALO cell, i.e. the cell across the face owned by the neighbouring process:
!   primitive variables and temperature, their (limited and viscous) gradients, mu_t, k, omega, F1. The halo
!   values are received with non-blocking halo exchanges (mpi_module), and every loop over boundary faces
!   treats a process face exactly like an inner face whose neighbour is the halo cell, with the halo cell centre
!   (geometry: xcb, ycb, zcb), the interpolation factor fpro and the diffusion coefficient dfpro of the face.
!   Each process updates only its own cell, so every face flux is evaluated once per side, from the same data,
!   and the parallel residual equals the serial one up to round-off.
!
!   Global quantities (time steps, residual norms, extrema, counts) are reduced over all processes.
!   In a serial run there are no process faces and the routines below do nothing.
!
use types
use geometry
use mpi_module
use dbns_parameters, only: gradient_scheme
use dbns_fields

implicit none

private

logical :: has_process = .false.                 ! this subdomain has process boundaries
real(dp), allocatable :: fpro(:)                 ! [numBoundaryFaces] interpolation factor |r_f-r_P|/(|r_f-r_P|+|r_f-r_N|)
real(dp), allocatable :: dfpro(:)                ! [numBoundaryFaces] Df = S.S/(S.d_PN) of process faces
integer,  allocatable :: zone_rank(:)            ! [numBoundaries] neighbour rank of a process patch, -1 otherwise

public :: has_process, fpro, dfpro, zone_rank
public :: dbns_parallel_init, is_process, exchange_primitives, exchange_scalar, process_face_values
public :: exchange_gradients_start, exchange_gradients_finish

contains


subroutine dbns_parallel_init
!
! After read_mesh: process connectivity, halo cell centres, fpro, dfpro.
!
  implicit none
  integer :: ib, i, k, iface, ijp, kz
  real(dp) :: djp, djn, sx, sy, sz

  call setup_process_connectivity

  allocate( fpro(numBoundaryFaces), dfpro(numBoundaryFaces), zone_rank(numBoundaries) )
  fpro = 0.0_dp
  dfpro = 0.0_dp
  zone_rank = -1
  has_process = .false.

  kz = 0
  do ib = 1, numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    has_process = .true.
    kz = kz + 1
    zone_rank(ib) = neighbProcNo(kz)
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      k = iface - numInnerFaces
      djp = sqrt( (xf(iface)-xc(ijp))**2 + (yf(iface)-yc(ijp))**2 + (zf(iface)-zc(ijp))**2 )
      djn = sqrt( (xf(iface)-xcb(k))**2 + (yf(iface)-ycb(k))**2 + (zf(iface)-zcb(k))**2 )
      fpro(k) = djp/( djp + djn )
      sx = arx(iface); sy = ary(iface); sz = arz(iface)
      dfpro(k) = ( sx*sx + sy*sy + sz*sz )/( sx*(xcb(k)-xc(ijp)) + sy*(ycb(k)-yc(ijp)) + sz*(zcb(k)-zc(ijp)) )
    enddo
  enddo

end subroutine


logical function is_process(ib)
  implicit none
  integer, intent(in) :: ib
  is_process = ( bctype(ib) == 'process' )
end function


subroutine exchange_primitives
! Halo values of den, u, v, w, p, T.
  implicit none
  integer :: i, c, j
  integer, parameter :: nv = 6
  if ( fine_halo%n == 0 ) return
  call halo_reserve( fine_halo, nv )
  do i = 1, fine_halo%n
    c = fine_halo%cell(i)
    j = nv*(i-1)
    fine_halo%sbuf(j+1) = den(c); fine_halo%sbuf(j+2) = u(c); fine_halo%sbuf(j+3) = v(c)
    fine_halo%sbuf(j+4) = w(c);   fine_halo%sbuf(j+5) = p(c); fine_halo%sbuf(j+6) = T(c)
  enddo
  call halo_start( fine_halo, nv )
  call halo_finish( fine_halo )
  do i = 1, fine_halo%n
    c = fine_halo%slot(i)
    j = nv*(i-1)
    den(c) = fine_halo%rbuf(j+1); u(c) = fine_halo%rbuf(j+2); v(c) = fine_halo%rbuf(j+3)
    w(c)   = fine_halo%rbuf(j+4); p(c) = fine_halo%rbuf(j+5); T(c) = fine_halo%rbuf(j+6)
  enddo
end subroutine


subroutine exchange_scalar(phi)
! Halo values of a cell field phi(numTotal).
  implicit none
  real(dp), intent(inout) :: phi(:)
  if ( fine_halo%n == 0 ) return
  call halo_exchange( fine_halo, phi )
end subroutine


subroutine process_face_values(phi, phiw)
!
! Input of the fC gradient routines on process faces: the value at the point across the face that the
! gradient scheme uses for an inner face - the linearly interpolated face value (Gauss) or the halo cell value
! at the halo cell centre (least squares, geometry:xcb).
!
  implicit none
  real(dp), intent(in) :: phi(numTotal)
  real(dp), intent(inout) :: phiw(numTotal)
  integer :: ib, i, iface, ijp, ijb
  logical :: gauss_grad

  if ( .not. has_process ) return
  gauss_grad = ( gradient_scheme /= 'lsq' .and. gradient_scheme /= 'wlsq' )
  do ib = 1, numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      if ( gauss_grad ) then
        phiw(ijb) = phi(ijp) + ( phi(ijb) - phi(ijp) )*fpro(ijb-numCells)
      else
        phiw(ijb) = phi(ijb)
      endif
    enddo
  enddo
end subroutine


subroutine exchange_gradients_start(lim, vis, mut)
!
! Starts the exchange of the halo gradients: limited gradients of den,u,v,w,p (lim), unlimited gradients of
! u,v,w,T (vis) and the eddy viscosity (mut). Completed by exchange_gradients_finish with the same arguments;
! the inner-face loop runs in between.
!
  implicit none
  logical, intent(in) :: lim, vis, mut
  integer :: i, c, j, nv

  if ( fine_halo%n == 0 ) return
  nv = 0
  if ( lim ) nv = nv + 15
  if ( vis ) nv = nv + 12
  if ( mut ) nv = nv + 1
  if ( nv == 0 ) return
  call halo_reserve( fine_halo, nv )
  do i = 1, fine_halo%n
    c = fine_halo%cell(i)
    j = nv*(i-1)
    if ( lim ) then
      fine_halo%sbuf(j+1:j+3)   = dDendxi(:,c)
      fine_halo%sbuf(j+4:j+6)   = dUdxi(:,c)
      fine_halo%sbuf(j+7:j+9)   = dVdxi(:,c)
      fine_halo%sbuf(j+10:j+12) = dWdxi(:,c)
      fine_halo%sbuf(j+13:j+15) = dPdxi(:,c)
      j = j + 15
    endif
    if ( vis ) then
      fine_halo%sbuf(j+1:j+3)   = dUdxiv(:,c)
      fine_halo%sbuf(j+4:j+6)   = dVdxiv(:,c)
      fine_halo%sbuf(j+7:j+9)   = dWdxiv(:,c)
      fine_halo%sbuf(j+10:j+12) = dTdxi(:,c)
      j = j + 12
    endif
    if ( mut ) fine_halo%sbuf(j+1) = mu_t(c)
  enddo
  call halo_start( fine_halo, nv )

end subroutine


subroutine exchange_gradients_finish(lim, vis, mut)
  implicit none
  logical, intent(in) :: lim, vis, mut
  integer :: i, c, j, nv

  if ( fine_halo%n == 0 ) return
  nv = 0
  if ( lim ) nv = nv + 15
  if ( vis ) nv = nv + 12
  if ( mut ) nv = nv + 1
  if ( nv == 0 ) return
  call halo_finish( fine_halo )
  do i = 1, fine_halo%n
    c = fine_halo%slot(i)
    j = nv*(i-1)
    if ( lim ) then
      dDendxi(:,c) = fine_halo%rbuf(j+1:j+3)
      dUdxi(:,c)   = fine_halo%rbuf(j+4:j+6)
      dVdxi(:,c)   = fine_halo%rbuf(j+7:j+9)
      dWdxi(:,c)   = fine_halo%rbuf(j+10:j+12)
      dPdxi(:,c)   = fine_halo%rbuf(j+13:j+15)
      j = j + 15
    endif
    if ( vis ) then
      dUdxiv(:,c) = fine_halo%rbuf(j+1:j+3)
      dVdxiv(:,c) = fine_halo%rbuf(j+4:j+6)
      dWdxiv(:,c) = fine_halo%rbuf(j+7:j+9)
      dTdxi(:,c)  = fine_halo%rbuf(j+10:j+12)
      j = j + 12
    endif
    if ( mut ) mu_t(c) = fine_halo%rbuf(j+1)
  enddo

end subroutine

end module dbns_parallel
