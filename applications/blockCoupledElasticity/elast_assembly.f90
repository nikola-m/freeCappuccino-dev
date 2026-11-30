module elast_assembly
!
! Purpose:
!   Assembly of the block-coupled discretised momentum equations and of the boundary-condition equations,
!   Cardiff et al. (2016) Secs. 3.2 and 3.3, Algorithms 1 and 2.
!
! Description:
!   Face force operator. Let F_f(u) be the force which the surroundings exert on a cell through face f of area vector S_f
!   (outward from the cell, n_f = S_f/|S_f|), F_f = n_f . sigma |S_f|. Splitting the traction into normal and tangential
!   parts, Eq. (6), and discretising with central differencing for normal and with the Finite Area method for tangential
!   derivatives, Eqs. (7)-(16), F_f is a linear combination of unknowns,
!
!     F_f(u) = sum_k B_k u_{c_k}                                              (* 3x3 blocks B_k, entities c_k *)
!
!   with these contributions, for the face of the cell P with neighbour N (or boundary face b instead of N), with
!   C = (2 mu_f + lambda_f) n n + mu_f (I - n n) = mu_f I + (mu_f + lambda_f) n n:
!
!     normal derivatives, Eqs. (7),(8):      C |D_f|/|d_f| (u_N - u_P),   |D_f|/|d_f| = S.S/(S.d) = geometry 'Df'
!     tangential derivatives, Eqs. (15),(16), edge e of the face, end-point p of the edge, point-cell neighbour pc of p:
!                                     1/2 w_{p,pc} L_e [ mu_f (m_e (x) n_f) + lambda_f (n_f (x) m_e) ] . u_pc
!     non-orthogonal correction, Alg. 2:
!                                     1/2 w_{p,pc} L_e (k_f.m_e)/|S_f| C . u_pc
!
!   where m_e is the unit in-plane edge conormal (pointing out of the face), L_e the edge length, w_{p,pc} the least squares
!   nodal interpolation weights (elast_stencil), D_f = d_f |S_f|^2/(d_f.S_f) the over-relaxed orthogonal part of S_f and
!   k_f = S_f - D_f the non-orthogonal correction vector.
!
!   NOTE on two printed formulas. The non-orthogonal term of Algorithm 2 is printed without the factor 1/|S_f|; it is
!   required by Eqs. (7) and (10) (the tangential gradient (grad_t u)_f of Eq. (10) carries 1/|S_f|, k_f is an area vector) and
!   by dimensional consistency. Algorithm 1 has an extra |S_f| for the same reason (|D_f|/|d_f| is already area/length).
!   Both are implemented here without the extra factors. With the Algorithm 2 term as printed (no 1/|S_f|) the patch test of
!   examples/blockCoupledElasticity gives a 15 % error on the perturbed tetrahedra (2e-12 with the factor); the extra |S_f| of
!   Algorithm 1 is dimensionally inconsistent (area x area/length).
!
!   Sign convention (freeCappuccino: positive diagonal). The conservation equation of a cell is  - sum_f F_f = f V,
!   i.e. the matrix is the negative of the one in the paper (which has negative diagonal). Hence
!     inner face:     row P gets -B_k, row N gets +B_k   (F on N is -F on P: strongly conservative),
!     boundary face:  row P gets -B_k, and the boundary-face row b is an additional equation:
!        displacement   I u_b = U_b                                            Eq. (17)
!        traction       F_b(u) = T_b |S_b|   (row b gets +B_k)                 Eq. (18)
!        symmetry       (n n) u_b + (I-nn) [ (u_b-u_P) + (1/Df) (k.grad_t u)_b ] = 0     Eqs. (20),(21), summed and scaled
!                       by 1/Df on the tangential part so that the diagonal block is I.
!
use types
use geometry
use elast_parameters
use elast_stencil
use elast_fields

implicit none

private

integer, public :: maxflux = 0       ! Max number of blocks in a face operator (2 + 2*nomax*maxpc)

public :: init_assembly
public :: face_flux_operator
public :: assemble_system
public :: linear_field_stress

contains


subroutine init_assembly
  implicit none
  maxflux = 2 + 2*nomax*maxpc
end subroutine


subroutine face_conormal( iface, k, nv, p1, p2, m, Le )
!
! Purpose:
!   Edge k of face iface: end-point nodes p1, p2, length Le and unit in-plane conormal m pointing out of the face.
!
! Discussion:
!   m_e = e x n (Eq. 11) normalised; its sign is fixed by requiring that it points away from the face centre, so the
!   result does not depend on the node ordering of the face.
!
  implicit none
  integer,  intent(in)  :: iface, k
  real(dp), intent(in)  :: nv(3)
  integer,  intent(out) :: p1, p2
  real(dp), intent(out) :: m(3), Le

  real(dp) :: ev(3), mid(3), nrm

  p1 = node(k,iface)
  p2 = node(mod(k,nnodes(iface))+1,iface)

  ev = (/ x(p2)-x(p1), y(p2)-y(p1), z(p2)-z(p1) /)
  Le = sqrt( sum(ev**2) )
  ev = ev/Le

  m = (/ ev(2)*nv(3) - ev(3)*nv(2), ev(3)*nv(1) - ev(1)*nv(3), ev(1)*nv(2) - ev(2)*nv(1) /)
  nrm = sqrt( sum(m**2) )
  m = m/nrm

  mid = 0.5_dp*(/ x(p1)+x(p2), y(p1)+y(p2), z(p1)+z(p2) /)
  if ( dot_product( m, mid - (/ xf(iface), yf(iface), zf(iface) /) ) < 0.0_dp ) m = -m

end subroutine


subroutine face_geometry( iface, nv, magS, dvec, Dfs, kap, jcol, mu_f, lam_f )
!
! Purpose:
!   Face data: unit normal, area, vector d_f (P to N, or P to the boundary-face centre), |D_f|/|d_f|, correction vector
!   k_f = S_f - D_f (zero if nonorth_correction = F), column of the 'other side' unknown and Lame coefficients at the face.
!
  implicit none
  integer,  intent(in)  :: iface
  real(dp), intent(out) :: nv(3), magS, dvec(3), Dfs, kap(3)
  integer,  intent(out) :: jcol
  real(dp), intent(out) :: mu_f, lam_f

  integer :: ijp, ijn
  real(dp) :: S(3), Sd, fw

  S = (/ arx(iface), ary(iface), arz(iface) /)
  magS = sqrt( sum(S**2) )
  nv = S/magS

  ijp = owner(iface)

  if ( iface <= numInnerFaces ) then
    ijn = neighbour(iface)
    dvec = (/ xc(ijn)-xc(ijp), yc(ijn)-yc(ijp), zc(ijn)-zc(ijp) /)
    fw = facint(iface)                                  ! weight of the neighbour, as everywhere in freeCappuccino
    mu_f  = mu_c(ijp)  + fw*( mu_c(ijn)  - mu_c(ijp)  )
    lam_f = lam_c(ijp) + fw*( lam_c(ijn) - lam_c(ijp) )
    jcol = ijn
  else
    dvec = (/ xf(iface)-xc(ijp), yf(iface)-yc(ijp), zf(iface)-zc(ijp) /)
    mu_f  = mu_c(ijp)
    lam_f = lam_c(ijp)
    jcol = numCells + iface - numInnerFaces
  endif

  Sd  = dot_product( S, dvec )
  Dfs = magS**2/Sd

  if ( nonorth_correction ) then
    kap = S - dvec*Dfs                                  ! D_f = d_f |S|^2/(d_f.S) = Dfs d_f
  else
    kap = 0.0_dp
  endif

end subroutine


subroutine face_flux_operator( iface, nent, col, blk )
!
! Purpose:
!   Blocks B_k and entities c_k of the force F_f exerted on the OWNER cell through face iface (outward normal of the owner),
!   F_f(u) = sum_k B_k u(:,c_k). Normal derivative terms Alg. 1, tangential and non-orthogonal terms Alg. 2.
!
! Parameters:
!   Input,  integer, iface - face (inner or boundary).
!   Output, integer, nent - number of entries.
!   Output, integer, col(maxflux), real, blk(3,3,maxflux) - entities and blocks (the same entity may appear several times).
!
  implicit none
  integer,  intent(in)  :: iface
  integer,  intent(out) :: nent
  integer,  intent(out) :: col(:)
  real(dp), intent(out) :: blk(:,:,:)

  integer :: ijp, jcol, k, p1, p2, ip, kk, i, j
  real(dp) :: nv(3), magS, dvec(3), Dfs, kap(3), mu_f, lam_f
  real(dp) :: m(3), Le, kdm, Cmat(3,3), Eblk(3,3)

  ijp = owner(iface)

  call face_geometry( iface, nv, magS, dvec, Dfs, kap, jcol, mu_f, lam_f )

  do j = 1, 3
    do i = 1, 3
      Cmat(i,j) = (mu_f + lam_f)*nv(i)*nv(j)
    enddo
    Cmat(j,j) = Cmat(j,j) + mu_f
  enddo

  ! Normal derivatives: C |D|/|d| (u_N - u_P)
  nent = 2
  col(1) = ijp
  blk(:,:,1) = -Dfs*Cmat
  col(2) = jcol
  blk(:,:,2) = Dfs*Cmat

  ! Tangential derivatives and non-orthogonal correction: edges - end-points - point-cell neighbours
  do k = 1, nnodes(iface)

    call face_conormal( iface, k, nv, p1, p2, m, Le )

    kdm = dot_product( kap, m )/magS

    do j = 1, 3
      do i = 1, 3
        Eblk(i,j) = mu_f*m(i)*nv(j) + lam_f*nv(i)*m(j) + kdm*Cmat(i,j)
      enddo
    enddo

    do ip = 1, 2
      do kk = nodeptr(merge(p1,p2,ip==1)), nodeptr(merge(p1,p2,ip==1)+1)-1
        nent = nent + 1
        col(nent) = nodecell(kk)
        blk(:,:,nent) = 0.5_dp*nodew(kk)*Le*Eblk
      enddo
    enddo

  enddo

end subroutine


subroutine symmetry_row_operator( iface, nent, col, blk )
!
! Purpose:
!   Row of the boundary-face unknown on a symmetry plane, Eqs. (20) and (21) summed, tangential part scaled by 1/Df:
!
!     (n n) u_b + (I - n n) [ (u_b - u_P) + (1/Df) sum_e sum_p sum_pc 1/2 w L_e (k.m_e)/|S| u_pc ] = 0.
!
  implicit none
  integer,  intent(in)  :: iface
  integer,  intent(out) :: nent
  integer,  intent(out) :: col(:)
  real(dp), intent(out) :: blk(:,:,:)

  integer :: ijp, jcol, k, p1, p2, ip, kk, i, j
  real(dp) :: nv(3), magS, dvec(3), Dfs, kap(3), mu_f, lam_f
  real(dp) :: m(3), Le, kdm, Pt(3,3)

  ijp = owner(iface)

  call face_geometry( iface, nv, magS, dvec, Dfs, kap, jcol, mu_f, lam_f )

  do j = 1, 3
    do i = 1, 3
      Pt(i,j) = -nv(i)*nv(j)                            ! I - n n
    enddo
    Pt(j,j) = Pt(j,j) + 1.0_dp
  enddo

  nent = 2
  col(1) = jcol                                         ! the boundary face itself
  blk(:,:,1) = 0.0_dp
  do i = 1, 3
    blk(i,i,1) = 1.0_dp                                 ! (n n) + (I - n n)
  enddo
  col(2) = ijp
  blk(:,:,2) = -Pt

  do k = 1, nnodes(iface)

    call face_conormal( iface, k, nv, p1, p2, m, Le )

    kdm = dot_product( kap, m )/magS/Dfs

    do ip = 1, 2
      do kk = nodeptr(merge(p1,p2,ip==1)), nodeptr(merge(p1,p2,ip==1)+1)-1
        nent = nent + 1
        col(nent) = nodecell(kk)
        blk(:,:,nent) = 0.5_dp*nodew(kk)*Le*kdm*Pt
      enddo
    enddo

  enddo

end subroutine


subroutine linear_field_stress( mu, lam, sig )
!
! Purpose:
!   Stress tensor of the linear test field u = u0 + G x: sigma = mu (G + G^T) + lambda tr(G) I (constant).
!
  implicit none
  real(dp), intent(in)  :: mu, lam
  real(dp), intent(out) :: sig(3,3)

  integer :: i, j
  real(dp) :: G(3,3), trG

  do i = 1, 3
    do j = 1, 3
      G(i,j) = linear_G(3*(i-1)+j)
    enddo
  enddo
  trG = G(1,1) + G(2,2) + G(3,3)

  do i = 1, 3
    do j = 1, 3
      sig(i,j) = mu*( G(i,j) + G(j,i) )
    enddo
    sig(i,i) = sig(i,i) + lam*trG
  enddo

end subroutine


subroutine boundary_displacement( ib, iface, ub )
!
! Purpose:
!   Prescribed displacement U_b at the centre of a boundary face (uniform value or linear test field).
!
  implicit none
  integer,  intent(in)  :: ib, iface
  real(dp), intent(out) :: ub(3)

  integer :: i, j
  real(dp) :: xb(3)

  if ( bclinear(ib) ) then
    xb = (/ xf(iface), yf(iface), zf(iface) /)
    do i = 1, 3
      ub(i) = linear_u0(i)
      do j = 1, 3
        ub(i) = ub(i) + linear_G(3*(i-1)+j)*xb(j)
      enddo
    enddo
  else
    ub = bcvalue(:,ib)
  endif

end subroutine


subroutine boundary_traction( ib, iface, tb )
!
! Purpose:
!   Prescribed traction vector T_b [Pa] on a boundary face of a traction, pressure or free patch.
!
  implicit none
  integer,  intent(in)  :: ib, iface
  real(dp), intent(out) :: tb(3)

  real(dp) :: nv(3), sig(3,3), S(3)

  S = (/ arx(iface), ary(iface), arz(iface) /)
  nv = S/sqrt( sum(S**2) )

  select case ( bckind(ib) )
    case ( bc_traction )
      if ( bclinear(ib) ) then
        call linear_field_stress( mu_c(owner(iface)), lam_c(owner(iface)), sig )
        tb = matmul( sig, nv )
      else
        tb = bcvalue(:,ib)
      endif
    case ( bc_pressure )
      tb = -bcvalue(1,ib)*nv
    case default
      tb = 0.0_dp
  end select

end subroutine


subroutine add_block( irow, jcol, sgn, b )
!
! Adds sgn*b to block (irow,jcol) of Amat.
!
  implicit none
  integer,  intent(in) :: irow, jcol
  real(dp), intent(in) :: sgn, b(3,3)
  integer :: k

  k = find_entry( irow, jcol )
  if ( k == 0 ) then
    write(*,'(a,2i10)') '  elasticity: internal error, block outside the stencil: ', irow, jcol
    stop
  endif
  Amat(:,:,k) = Amat(:,:,k) + sgn*b

end subroutine


subroutine assemble_system
!
! Purpose:
!   Fills Amat and rhs for all cells and boundary faces, see the module description. Algorithm 1 and 2 of the paper are
!   merged in face_flux_operator and run as a loop over faces; the result is the same as looping over the cells.
!
! Discussion:
!   Body force: sum_f F_f + f V = 0  ->  - sum_f F_f = f V.
!
  implicit none

  integer :: iface, ib, i, k, ijp, ijn, ijb, nent
  integer,  dimension(:), allocatable :: fcol
  real(dp), dimension(:,:,:), allocatable :: fblk
  real(dp) :: tb(3), ub(3), S(3), magS, I3(3,3)

  allocate( fcol(maxflux), fblk(3,3,maxflux) )

  I3 = 0.0_dp
  I3(1,1) = 1.0_dp; I3(2,2) = 1.0_dp; I3(3,3) = 1.0_dp

  Amat = 0.0_dp
  rhs  = 0.0_dp

  !
  ! > Inner faces: row P gets -B, row N gets +B
  !
  do iface = 1, numInnerFaces

    ijp = owner(iface)
    ijn = neighbour(iface)

    call face_flux_operator( iface, nent, fcol, fblk )

    do k = 1, nent
      call add_block( ijp, fcol(k), -1.0_dp, fblk(:,:,k) )
      call add_block( ijn, fcol(k),  1.0_dp, fblk(:,:,k) )
    enddo

  enddo

  !
  ! > Boundary faces: owner cell equation and the additional boundary-face equation
  !
  do ib = 1, numBoundaries

    do i = 1, nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = numCells + iface - numInnerFaces

      call face_flux_operator( iface, nent, fcol, fblk )

      do k = 1, nent
        call add_block( ijp, fcol(k), -1.0_dp, fblk(:,:,k) )
      enddo

      select case ( bckind(ib) )

        case ( bc_displacement )                         ! Eq. (17)
          call boundary_displacement( ib, iface, ub )
          call add_block( ijb, ijb, 1.0_dp, I3 )
          rhs(:,ijb) = ub

        case ( bc_traction, bc_pressure, bc_free )       ! Eq. (18)
          call boundary_traction( ib, iface, tb )
          S = (/ arx(iface), ary(iface), arz(iface) /)
          magS = sqrt( sum(S**2) )
          do k = 1, nent
            call add_block( ijb, fcol(k), 1.0_dp, fblk(:,:,k) )
          enddo
          rhs(:,ijb) = tb*magS

        case ( bc_symmetry )                             ! Eqs. (20), (21)
          call symmetry_row_operator( iface, nent, fcol, fblk )
          do k = 1, nent
            call add_block( ijb, fcol(k), 1.0_dp, fblk(:,:,k) )
          enddo

      end select

    enddo

  enddo

  !
  ! > Body force
  !
  do ijp = 1, numCells
    rhs(:,ijp) = rhs(:,ijp) + body_force*vol(ijp)
  enddo

  deallocate( fcol, fblk )

end subroutine

end module elast_assembly
