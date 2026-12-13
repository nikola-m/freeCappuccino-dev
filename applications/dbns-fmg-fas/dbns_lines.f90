module dbns_lines
!
! Purpose:
!   Block line-implicit pseudo-time smoothing for highly stretched cells (boundary layers, wakes), on the fine
!   mesh and on every agglomerated level of the multigrid.
!
! Description:
!   With an explicit smoother the local pseudo time step of a cell of aspect ratio AR is set by its thin
!   direction, so in the long direction the Courant number is only CFL/AR: those error components are neither
!   damped by the smoother nor removed by the coarse grids and the multigrid stalls (Mavriplis, AIAA J. 36 (1998)
!   1-9 and J. Comput. Phys. 145 (1998) 141-165; Mavriplis & Pirzadeh, J. Aircraft 36 (1999) 1-10). The remedy is
!   to treat the stiff direction implicitly along lines of strongly connected cells.
!
!   Lines (Mavriplis 1998): connection strength of an inner face w = |S|/d, anisotropy of a cell = max w / min w
!   over its inner faces (= AR^2 of a rectangular cell). Starting from the most anisotropic cells (anisotropy
!   >= mg_line_aniso) a line is extended in both directions from the seed to the strongest unassigned neighbour
!   as long as that connection is one of the two strongest of both cells and the neighbour is anisotropic as
!   well. Every cell belongs to at most one line; cells on no line keep the point-implicit update of the
!   explicit smoother (identical results when no line exists).
!
!   Stage update on a line (preconditioned Runge-Kutta, Mavriplis; the same 4 stages 
!   alpha = 1/4, 1/3, 1/2, 1 as the explicit smoother):
!
!   W^(k) = W^(0) + alpha_k  M^-1  V G(W^(k-1)),   
!   
!   G = R/V - (a0 W^(0) + a1 W^n + a2 W^(n-1))/dt,
!
!   where the matrix M is block tridiagonal along the line (5 x 5 blocks, frozen at the first stage of the
!   pseudo step, factorised once, stage solves are forward/backward substitutions):
!
!   M = V ( P^-1 / dtau + a0/dt I )  +  J_line,
!
!   P = I + (K-1) r l^T is the low-Mach preconditioner 
!
!   (P^-1 = I + (1/K-1) r l^T; identity without preconditioning), 
!
!   J_line is the Jacobian of the first-order flux of the links along the line and of the boundary faces of the line cells:
!
!    - inviscid: 1/2 A_n(W) |S|  +/-  1/2 lambda |S| P^-1  (central flux Jacobian + dissipation in the
!                                                           preconditioned space, so that P J has the
!                                                           dissipation 1/2 lambda_pc |S|)
!
!    - viscous: nu |S| / d  diag(0,1,1,1,1)  (thin-layer, nu = effective kinematic viscosity)
!
!   lambda = preconditioned signal speed (|u_n|+c without preconditioning). 
!   The pseudo time step of a line cell uses only its faces OFF the line (the explicit, weak directions):
!
!   dtau = CFL V / ( 1/2 sum_offline (lambda + 2 nu/d) |S| ),
!
!   so the CFL number refers to the weak direction; all stiff couplings (and the wall boundary faces) are in M.
!   a0/dt and P^-1/dtau are in M exactly (no K_eff factor as in the point-implicit scheme).
!
use types
use dbns_parameters
use dbns_physics
use mpi_module, only: par_sum

implicit none

type line_set
  integer :: nlines = 0, nlc = 0
  integer,  allocatable :: ptr(:), cell(:)        ! cells of line k: cell(ptr(k):ptr(k+1)-1), in line order
  integer,  allocatable :: lineof(:)              ! line index of a cell, 0 if none
  real(dp), allocatable :: sl(:,:), dl(:)         ! link pos -> pos+1: area vector (oriented along the line), distance
  integer :: nb = 0
  integer,  allocatable :: bcell(:)               ! boundary faces (not 'empty') of the line cells
  real(dp), allocatable :: bsf(:,:), bdn(:)
  logical,  allocatable :: bwall(:)                ! wall patch
  logical,  allocatable :: bon(:)                  ! the face closes the line (implicit); otherwise explicit (off-line)
  integer,  allocatable :: optr(:), onb(:)        ! off-line inner faces of the line cells (in line-cell order):
  real(dp), allocatable :: osf(:,:), od(:)        ! neighbour, area vector, distance
  real(dp), allocatable :: Lm(:,:,:)              ! block coupling of cell(pos) to cell(pos-1)
  real(dp), allocatable :: Dm(:,:,:), Um(:,:,:), pmc(:,:,:)   ! line part of M (diagonal, upper), P^-1 of the cells
  real(dp), allocatable :: Dinv(:,:,:), X(:,:,:)  ! inverse of the pivot block, Dinv*U
  real(dp), allocatable :: yw(:,:)                ! work
end type

type(line_set), save :: fine_lines                ! lines of the fine mesh (used by pseudo_time_step)

real(dp), parameter :: dtau_ratio_max = 1.0e4_dp ! max. ratio of the line pseudo time step to the explicit one

private
public :: line_set, fine_lines, build_lines, line_prepare, line_stage, flux_jacobian

contains


!=======================================================================================================
! Construction of the lines
!=======================================================================================================

subroutine build_lines(ls, nc, nfi, own, nei, sf, dpn, nfb, bown, bempty, bwall, bsf, bdn, label)
!
! Builds the lines of a grid level. bempty(k) / bwall(k): boundary face k belongs to an 'empty' / 'wall' patch.
!
  implicit none
  type(line_set), intent(inout) :: ls
  integer,  intent(in) :: nc, nfi, own(nfi), nei(nfi), nfb, bown(nfb)
  real(dp), intent(in) :: sf(3,nfi), dpn(nfi), bsf(3,nfb), bdn(nfb)
  logical,  intent(in) :: bempty(nfb), bwall(nfb)
  character(len=*), intent(in) :: label

  integer,  allocatable :: ptr(:), adj(:), fadj(:), cnt(:), s1(:), s2(:), order(:), key(:), fw(:), bw(:)
  real(dp), allocatable :: w(:), wmax(:), wmin(:), aniso(:)
  integer :: f, i, j, k, c, m, nfw, nbw, cur, prev, nxt, nl, nlc, pos, a, b
  real(dp) :: wbest

  ls%nlines = 0; ls%nlc = 0; ls%nb = 0

  allocate( ptr(nc+1), cnt(nc), s1(nc), s2(nc), wmax(nc), wmin(nc), aniso(nc) )
  cnt = 0
  do f = 1, nfi
    cnt(own(f)) = cnt(own(f)) + 1
    cnt(nei(f)) = cnt(nei(f)) + 1
  enddo
  ptr(1) = 1
  do i = 1, nc
    ptr(i+1) = ptr(i) + cnt(i)
  enddo
  allocate( adj(ptr(nc+1)-1), fadj(ptr(nc+1)-1), w(ptr(nc+1)-1) )
  cnt = 0
  do f = 1, nfi
    i = own(f); j = nei(f)
    adj(ptr(i)+cnt(i)) = j; fadj(ptr(i)+cnt(i)) = f; cnt(i) = cnt(i) + 1
    adj(ptr(j)+cnt(j)) = i; fadj(ptr(j)+cnt(j)) = f; cnt(j) = cnt(j) + 1
  enddo
  do k = 1, ptr(nc+1)-1
    f = fadj(k)
    w(k) = sqrt( sum(sf(:,f)**2) )/max( dpn(f), tiny(1.0_dp) )
  enddo

  ! The two strongest neighbours and the anisotropy of every cell
  s1 = 0; s2 = 0
  do i = 1, nc
    wmax(i) = 0.0_dp; wmin(i) = huge(1.0_dp)
    do k = ptr(i), ptr(i+1)-1
      wmin(i) = min( wmin(i), w(k) )
      if ( w(k) > wmax(i) ) then
        s2(i) = s1(i); s1(i) = adj(k); wmax(i) = w(k)
      elseif ( s2(i) == 0 ) then
        s2(i) = adj(k)
      elseif ( w(k) > weight(i, s2(i)) ) then
        s2(i) = adj(k)
      endif
    enddo
    if ( ptr(i+1) - ptr(i) >= 2 ) then
      aniso(i) = wmax(i)/max( wmin(i), tiny(1.0_dp) )
    else
      aniso(i) = 1.0_dp
    endif
  enddo

  ! Seeds in the order of decreasing anisotropy
  allocate( order(nc), key(nc), ls%lineof(nc), fw(nc), bw(nc) )
  do i = 1, nc
    key(i) = -int( min( log(aniso(i)), 50.0_dp )*1.0e6_dp )
  enddo
  call sort_index( nc, key, order )
  ls%lineof = 0

  allocate( ls%ptr(nc+1), ls%cell(nc) )
  nl = 0; nlc = 0
  ls%ptr(1) = 1
  do m = 1, nc
    c = order(m)
    if ( aniso(c) < mg_line_aniso ) exit
    if ( ls%lineof(c) /= 0 ) cycle
    ls%lineof(c) = -1
    nfw = 0
    prev = 0; cur = c
    do
      nxt = best_next( cur, prev )
      if ( nxt == 0 ) exit
      nfw = nfw + 1; fw(nfw) = nxt; ls%lineof(nxt) = -1
      prev = cur; cur = nxt
    enddo
    nbw = 0
    prev = 0; cur = c
    if ( nfw > 0 ) prev = fw(1)
    do
      nxt = best_next( cur, prev )
      if ( nxt == 0 ) exit
      nbw = nbw + 1; bw(nbw) = nxt; ls%lineof(nxt) = -1
      prev = cur; cur = nxt
    enddo
    if ( nfw + nbw == 0 ) then
      ls%lineof(c) = 0
      cycle
    endif
    nl = nl + 1
    do k = nbw, 1, -1
      nlc = nlc + 1; ls%cell(nlc) = bw(k); ls%lineof(bw(k)) = nl
    enddo
    nlc = nlc + 1; ls%cell(nlc) = c; ls%lineof(c) = nl
    do k = 1, nfw
      nlc = nlc + 1; ls%cell(nlc) = fw(k); ls%lineof(fw(k)) = nl
    enddo
    ls%ptr(nl+1) = nlc + 1
  enddo
  ls%nlines = nl
  ls%nlc = nlc
  if ( nl == 0 ) return

  ! Links (geometry oriented from cell(pos) to cell(pos+1))
  allocate( ls%sl(3,nlc), ls%dl(nlc) )
  ls%sl = 0.0_dp; ls%dl = 1.0_dp
  do k = 1, nl
    do pos = ls%ptr(k), ls%ptr(k+1)-2
      a = ls%cell(pos); b = ls%cell(pos+1)
      do j = ptr(a), ptr(a+1)-1
        if ( adj(j) == b ) then
          f = fadj(j)
          if ( own(f) == a ) then
            ls%sl(:,pos) = sf(:,f)
          else
            ls%sl(:,pos) = -sf(:,f)
          endif
          ls%dl(pos) = dpn(f)
          exit
        endif
      enddo
    enddo
  enddo

  ! Boundary faces of the line cells
  k = 0
  do f = 1, nfb
    if ( .not. bempty(f) .and. ls%lineof(bown(f)) > 0 ) k = k + 1
  enddo
  ls%nb = k
  allocate( ls%bcell(max(k,1)), ls%bsf(3,max(k,1)), ls%bdn(max(k,1)), ls%bwall(max(k,1)), ls%bon(max(k,1)) )
  k = 0
  do f = 1, nfb
    if ( .not. bempty(f) .and. ls%lineof(bown(f)) > 0 ) then
      k = k + 1
      ls%bcell(k) = bown(f); ls%bsf(:,k) = bsf(:,f); ls%bdn(k) = bdn(f); ls%bwall(k) = bwall(f)
      ls%bon(k) = closes_line( bown(f), bsf(:,f) )
    endif
  enddo

  ! Off-line inner faces of the line cells (in the order of ls%cell)
  allocate( ls%optr(nlc+1) )
  ls%optr(1) = 1
  do pos = 1, nlc
    a = ls%cell(pos)
    k = 0
    do j = ptr(a), ptr(a+1)-1
      if ( .not. on_line_link(pos, adj(j)) ) k = k + 1
    enddo
    ls%optr(pos+1) = ls%optr(pos) + k
  enddo
  k = max( ls%optr(nlc+1)-1, 1 )
  allocate( ls%onb(k), ls%osf(3,k), ls%od(k) )
  do pos = 1, nlc
    a = ls%cell(pos)
    k = ls%optr(pos)
    do j = ptr(a), ptr(a+1)-1
      if ( on_line_link(pos, adj(j)) ) cycle
      f = fadj(j)
      ls%onb(k) = adj(j); ls%osf(:,k) = sf(:,f); ls%od(k) = dpn(f)
      k = k + 1
    enddo
  enddo

  allocate( ls%Dm(nvar,nvar,nlc), ls%Um(nvar,nvar,nlc), ls%pmc(nvar,nvar,nlc), ls%Lm(nvar,nvar,nlc) )
  allocate( ls%Dinv(nvar,nvar,nlc), ls%X(nvar,nvar,nlc), ls%yw(nvar,nlc) )
  ls%Lm = 0.0_dp; ls%Dinv = 0.0_dp; ls%X = 0.0_dp

  if ( len_trim(label) > 0 ) write(*,'(4x,a,a,i7,a,i8,a,f6.1,a)') trim(label), ': ', par_sum(nl), ' lines, ', &
       par_sum(nlc), ' cells (', 100.0_dp*par_sum(nlc)/max(par_sum(nc),1), ' %)'

contains

  logical function closes_line(cell0, sb)
    ! A boundary face closes the line (belongs to the implicit part) if it lies beyond the end of the line:
    ! its outward normal makes an angle of less than 60 degrees with the line direction at that end.
    integer, intent(in) :: cell0
    real(dp), intent(in) :: sb(3)
    integer :: kl, pp
    real(dp) :: dir(3), an, ad
    closes_line = .false.
    kl = ls%lineof(cell0)
    dir = 0.0_dp
    do pp = ls%ptr(kl), ls%ptr(kl+1)-1
      if ( ls%cell(pp) /= cell0 ) cycle
      if ( pp == ls%ptr(kl) ) then
        dir = -ls%sl(:,pp)
      elseif ( pp == ls%ptr(kl+1)-1 ) then
        dir = ls%sl(:,pp-1)
      endif
    enddo
    ad = sqrt( sum(dir**2) ); an = sqrt( sum(sb**2) )
    if ( ad > 0.0_dp .and. an > 0.0_dp ) closes_line = ( dot_product( dir, sb ) > 0.5_dp*ad*an )
  end function

  logical function on_line_link(pos0, nb0)
    ! nb0 is the predecessor or successor of position pos0 on its line
    integer, intent(in) :: pos0, nb0
    integer :: kl
    on_line_link = .false.
    kl = ls%lineof(ls%cell(pos0))
    if ( pos0 > ls%ptr(kl) ) then
      if ( ls%cell(pos0-1) == nb0 ) on_line_link = .true.
    endif
    if ( pos0 < ls%ptr(kl+1)-1 ) then
      if ( ls%cell(pos0+1) == nb0 ) on_line_link = .true.
    endif
  end function

  real(dp) function weight(i0, j0)
    integer, intent(in) :: i0, j0
    integer :: kk
    weight = 0.0_dp
    do kk = ptr(i0), ptr(i0+1)-1
      if ( adj(kk) == j0 ) weight = max( weight, w(kk) )
    enddo
  end function

  integer function best_next(cur0, prev0)
    ! strongest unassigned neighbour n of cur0 (not prev0), with cur0 among the two strongest of n
    integer, intent(in) :: cur0, prev0
    integer :: kk, n
    best_next = 0
    wbest = 0.0_dp
    do kk = ptr(cur0), ptr(cur0+1)-1
      n = adj(kk)
      if ( n == prev0 .or. ls%lineof(n) /= 0 ) cycle
      if ( w(kk) > wbest ) then
        wbest = w(kk); best_next = n
      endif
    enddo
    if ( best_next == 0 ) return
    n = best_next
    if ( s1(n) /= cur0 .and. s2(n) /= cur0 ) best_next = 0
    if ( best_next /= 0 ) then
      if ( aniso(n) < 0.5_dp*mg_line_aniso ) best_next = 0
    endif
    ! the line must follow the stiff direction of the current cell
    if ( best_next /= 0 ) then
      if ( wbest < 0.5_dp*wmax(cur0) ) best_next = 0
    endif
  end function

end subroutine


!=======================================================================================================
! Matrices and solves
!=======================================================================================================

subroutine line_prepare(ls, nc, w, vol, a0, dt, cfl, dtau, mut)
!
! First stage of a pseudo step: the pseudo time step of the line cells (from their off-line faces), the block
! tridiagonal matrix M of every line from the state w, and its block LU factorisation. dtau on entry: the
! explicit local pseudo time step (never made smaller).
!
  implicit none
  type(line_set), intent(inout) :: ls
  integer,  intent(in) :: nc
  real(dp), intent(in) :: w(nvar,nc), vol(nc), a0, dt, cfl
  real(dp), intent(inout) :: dtau(nc)
  real(dp), intent(in) :: mut(nc)     ! eddy viscosity (zero without a model)

  real(dp), allocatable :: q(:,:), offb(:)
  real(dp) :: qa(nvar), qb(nvar), qf(nvar), n(3), are, lam, nu, ja(nvar,nvar), jb(nvar,nvar), pm(nvar,nvar), &
              db(nvar,nvar), off, vis, dtl
  integer :: k, pos, a, b, i, j, kk

  if ( ls%nlines == 0 ) return

  allocate( q(nvar,nc) )
  ls%Dm = 0.0_dp; ls%Um = 0.0_dp; ls%Lm = 0.0_dp
  allocate( offb(ls%nlc) )
  offb = 0.0_dp
  do i = 1, nc
    if ( ls%lineof(i) > 0 ) then
      q(:,i) = prim_from_con( w(:,i) )
    endif
  enddo
  do pos = 1, ls%nlc                       ! neighbours across off-line faces
    do kk = ls%optr(pos), ls%optr(pos+1)-1
      j = ls%onb(kk)
      if ( ls%lineof(j) <= 0 ) q(:,j) = prim_from_con( w(:,j) )
    enddo
  enddo

  ! Links along the lines
  do k = 1, ls%nlines
    do pos = ls%ptr(k), ls%ptr(k+1)-2
      a = ls%cell(pos); b = ls%cell(pos+1)
      are = sqrt( sum( ls%sl(:,pos)**2 ) )
      if ( are <= 0.0_dp ) cycle
      n = ls%sl(:,pos)/are
      qa = q(:,a); qb = q(:,b)
      call flux_jacobian( qa, n, are, ja )
      call flux_jacobian( qb, n, are, jb )
      call face_coefficients( qa, qb, n, are, lam, nu )
      if ( viscous ) nu = nu + gamma*(mut(a)+mut(b))/(Pr_t*(qa(1)+qb(1)))
      qf = 0.5_dp*( qa + qb )
      call pinv_matrix( qf, pm )
      db = 0.5_dp*lam*pm
      vis = nu*are/ls%dl(pos)
      ls%Dm(:,:,pos)   = ls%Dm(:,:,pos)   + 0.5_dp*ja + db
      ls%Um(:,:,pos)   = ls%Um(:,:,pos)   + 0.5_dp*jb - db
      ls%Dm(:,:,pos+1) = ls%Dm(:,:,pos+1) - 0.5_dp*jb + db
      ls%Lm(:,:,pos+1) = ls%Lm(:,:,pos+1) - 0.5_dp*ja - db
      do i = 2, nvar
        ls%Dm(i,i,pos)   = ls%Dm(i,i,pos)   + vis
        ls%Um(i,i,pos)   = ls%Um(i,i,pos)   - vis
        ls%Dm(i,i,pos+1) = ls%Dm(i,i,pos+1) + vis
        ls%Lm(i,i,pos+1) = ls%Lm(i,i,pos+1) - vis
      enddo
    enddo
  enddo

  ! Boundary faces of the line cells: dissipation-type diagonal terms (and the wall shear / heat flux)
  do k = 1, ls%nb
    a = ls%bcell(k)
    pos = position_of( a )
    are = sqrt( sum( ls%bsf(:,k)**2 ) )
    if ( are <= 0.0_dp ) cycle
    n = ls%bsf(:,k)/are
    qa = q(:,a)
    lam = are*speed_pc( qa, n )
    if ( .not. ls%bon(k) ) then
      ! across the line: explicit, part of the pseudo time step
      offb(pos) = offb(pos) + lam
      if ( viscous ) offb(pos) = offb(pos) + 2.0_dp*are*(nu_b( qa ) + gamma*mut(a)/(Pr_t*qa(1)))/ls%bdn(k)
      cycle
    endif
    call pinv_matrix( qa, pm )
    ls%Dm(:,:,pos) = ls%Dm(:,:,pos) + 0.5_dp*lam*pm
    if ( viscous .and. ls%bwall(k) ) then
      call viscous_coefficient( qa, qa, nu )
      vis = nu*are/ls%bdn(k)
      do i = 2, nvar
        ls%Dm(i,i,pos) = ls%Dm(i,i,pos) + vis
      enddo
    endif
  enddo

  ! Pseudo time step of the line cells from the off-line faces, and the cell terms of M
  do pos = 1, ls%nlc
    i = ls%cell(pos)
    qa = q(:,i)
    off = offb(pos)
    do kk = ls%optr(pos), ls%optr(pos+1)-1
      qb = q(:,ls%onb(kk))
      are = sqrt( sum( ls%osf(:,kk)**2 ) )
      if ( are <= 0.0_dp ) cycle
      n = ls%osf(:,kk)/are
      call face_coefficients( qa, qb, n, are, lam, nu )
      if ( viscous ) nu = nu + gamma*(mut(i)+mut(ls%onb(kk)))/(Pr_t*(qa(1)+qb(1)))
      off = off + lam + 2.0_dp*nu*are/ls%od(kk)
    enddo
    dtl = dtau(i)*dtau_ratio_max
    if ( off > 0.0_dp ) dtl = min( dtl, cfl*vol(i)/( 0.5_dp*off ) )
    dtau(i) = max( dtau(i), dtl )
    call pinv_matrix( qa, pm )
    ls%pmc(:,:,pos) = pm
  enddo

  call line_refactor( ls, vol, a0, dt, dtau )

contains

  real(dp) function nu_b(qq)
    real(dp), intent(in) :: qq(nvar)
    real(dp) :: nn
    call viscous_coefficient( qq, qq, nn )
    nu_b = nn
  end function

  integer function position_of(cell0)
    ! position of a cell in ls%cell (searched along its line)
    integer, intent(in) :: cell0
    integer :: kl, pp
    kl = ls%lineof(cell0)
    position_of = ls%ptr(kl)
    do pp = ls%ptr(kl), ls%ptr(kl+1)-1
      if ( ls%cell(pp) == cell0 ) then
        position_of = pp
        return
      endif
    enddo
  end function

end subroutine


subroutine line_refactor(ls, vol, a0, dt, dtau)
!
! Cell terms V ( P^-1 ainv/dtau + a0/dt ) added to the line part of M and the block LU factorisation
! (D' = D - L X(pos-1), Dinv = D'^-1, X = Dinv U).
!
  implicit none
  type(line_set), intent(inout) :: ls
  real(dp), intent(in) :: vol(:), a0, dt, dtau(:)
  real(dp) :: dmat(nvar,nvar), ta
  integer :: k, pos, p0, p1, i, j

  ta = 0.0_dp
  if ( a0 /= 0.0_dp ) ta = a0/dt
  do k = 1, ls%nlines
    p0 = ls%ptr(k); p1 = ls%ptr(k+1)-1
    do pos = p0, p1
      i = ls%cell(pos)
      dmat = ls%Dm(:,:,pos) + vol(i)*ls%pmc(:,:,pos)/dtau(i)
      do j = 1, nvar
        dmat(j,j) = dmat(j,j) + vol(i)*ta
      enddo
      if ( pos > p0 ) dmat = dmat - matmul( ls%Lm(:,:,pos), ls%X(:,:,pos-1) )
      call invert( dmat, ls%Dinv(:,:,pos) )
      if ( pos < p1 ) ls%X(:,:,pos) = matmul( ls%Dinv(:,:,pos), ls%Um(:,:,pos) )
    enddo
  enddo

end subroutine


subroutine line_stage(ls, nc, vol, alpha, g, wk, wnew)
!
! wnew = wk + alpha M^-1 V g on the line cells (block tridiagonal solves); g = G (not preconditioned) of the
! stage. A cell whose state would become non-physical keeps wk. Other cells are not touched.
!
  implicit none
  type(line_set), intent(inout) :: ls
  integer,  intent(in) :: nc
  real(dp), intent(in) :: vol(nc), alpha, g(nvar,nc), wk(nvar,nc)
  real(dp), intent(inout) :: wnew(nvar,nc)

  integer :: k, p0, p1, pos, i
  real(dp) :: rhs(nvar), tmp(nvar), wn(nvar)

  if ( ls%nlines == 0 ) return

  do k = 1, ls%nlines
    p0 = ls%ptr(k); p1 = ls%ptr(k+1)-1
    do pos = p0, p1
      i = ls%cell(pos)
      rhs = vol(i)*g(:,i)
      if ( pos > p0 ) rhs = rhs - matmul( ls%Lm(:,:,pos), ls%yw(:,pos-1) )
      ls%yw(:,pos) = matmul( ls%Dinv(:,:,pos), rhs )
    enddo
    ! back substitution; the solution dW is kept in yw
    do pos = p1-1, p0, -1
      tmp = matmul( ls%X(:,:,pos), ls%yw(:,pos+1) )
      ls%yw(:,pos) = ls%yw(:,pos) - tmp
    enddo
    do pos = p0, p1
      i = ls%cell(pos)
      wn = wk(:,i) + alpha*ls%yw(:,pos)
      if ( physical_state( wn ) ) then
        wnew(:,i) = wn
      else
        wnew(:,i) = wk(:,i)
      endif
    enddo
  enddo

end subroutine


!=======================================================================================================
! Local ingredients
!=======================================================================================================

pure subroutine flux_jacobian(q, n, are, aj)
!
! aj = |S| dF_n/dW (conservative variables) of the Euler flux through a face of area |S| and unit normal n,
! at the primitive state q = (rho, u, v, w, p).
!
  implicit none
  real(dp), intent(in)  :: q(nvar), n(3), are
  real(dp), intent(out) :: aj(nvar,nvar)

  real(dp) :: u, v, ww, ke, un, h, g1

  g1 = gamma - 1.0_dp
  u = q(2); v = q(3); ww = q(4)
  ke = 0.5_dp*( u*u + v*v + ww*ww )
  un = u*n(1) + v*n(2) + ww*n(3)
  h = total_enthalpy( q )

  aj(1,:) = [ 0.0_dp, n(1), n(2), n(3), 0.0_dp ]
  aj(2,:) = [ g1*ke*n(1) - u*un, un + (2.0_dp-gamma)*u*n(1), u*n(2) - g1*v*n(1), u*n(3) - g1*ww*n(1), g1*n(1) ]
  aj(3,:) = [ g1*ke*n(2) - v*un, v*n(1) - g1*u*n(2), un + (2.0_dp-gamma)*v*n(2), v*n(3) - g1*ww*n(2), g1*n(2) ]
  aj(4,:) = [ g1*ke*n(3) - ww*un, ww*n(1) - g1*u*n(3), ww*n(2) - g1*v*n(3), un + (2.0_dp-gamma)*ww*n(3), g1*n(3) ]
  aj(5,:) = [ un*( g1*ke - h ), h*n(1) - g1*u*un, h*n(2) - g1*v*un, h*n(3) - g1*ww*un, gamma*un ]
  aj = are*aj

end subroutine


pure real(dp) function speed_pc(q, n)
! Largest signal speed of the (preconditioned) system in direction n.
  implicit none
  real(dp), intent(in) :: q(nvar), n(3)
  real(dp) :: c, un, mr2
  c = sound_speed( q(1), q(5) )
  un = abs( q(2)*n(1) + q(3)*n(2) + q(4)*n(3) )
  if ( preconditioning ) then
    mr2 = min( 1.0_dp, max( sum(q(2:4)**2)/c**2, mach_floor**2, (u_unsteady/c)**2 ) )
    speed_pc = 0.5_dp*( (1.0_dp+mr2)*un + sqrt( ((1.0_dp-mr2)*un)**2 + 4.0_dp*mr2*c**2 ) )
  else
    speed_pc = un + c
  endif
end function


pure subroutine viscous_coefficient(qa, qb, nu)
! Effective kinematic viscosity of the thin-layer flux (as in the spectral radius of the residual).
  implicit none
  real(dp), intent(in)  :: qa(nvar), qb(nvar)
  real(dp), intent(out) :: nu
  real(dp) :: ta, tb, mu, kc
  nu = 0.0_dp
  if ( .not. viscous ) return
  ta = temperature( qa(1), qa(5) ); tb = temperature( qb(1), qb(5) )
  mu = dynamic_viscosity( 0.5_dp*(ta+tb) )
  kc = thermal_conductivity( mu )
  nu = max( 4.0_dp/3.0_dp, gamma*kc/(mu*cp_gas) )*mu/( 0.5_dp*(qa(1)+qb(1)) )
end subroutine


pure subroutine face_coefficients(qa, qb, n, are, lam, nu)
! lam = lambda |S| (inviscid, preconditioned signal speed); nu = effective kinematic viscosity.
  implicit none
  real(dp), intent(in)  :: qa(nvar), qb(nvar), n(3), are
  real(dp), intent(out) :: lam, nu
  lam = are*max( speed_pc( qa, n ), speed_pc( qb, n ) )
  call viscous_coefficient( qa, qb, nu )
end subroutine


pure subroutine pinv_matrix(q, pm)
!
! Inverse of the low-Mach preconditioner of the state q (primitive): P^-1 = I + (1/K - 1) r l^T, K = Mr^2,
! l = dp/dW, r = dW/dp at constant entropy and velocity (see dbns_dualtime). Identity without preconditioning.
!
  implicit none
  real(dp), intent(in)  :: q(nvar)
  real(dp), intent(out) :: pm(nvar,nvar)

  real(dp) :: c2, ke, mr2, l(nvar), r(nvar), drdp
  integer :: i, j

  pm = 0.0_dp
  do i = 1, nvar
    pm(i,i) = 1.0_dp
  enddo
  if ( .not. preconditioning ) return

  ke = 0.5_dp*sum( q(2:4)**2 )
  c2 = gamma*q(5)/q(1)
  mr2 = min( 1.0_dp, max( 2.0_dp*ke/c2, mach_floor**2, u_unsteady**2/c2 ) )
  l = [ (gamma-1.0_dp)*ke, -(gamma-1.0_dp)*q(2), -(gamma-1.0_dp)*q(3), -(gamma-1.0_dp)*q(4), gamma-1.0_dp ]
  drdp = 1.0_dp/c2
  r = [ drdp, q(2)*drdp, q(3)*drdp, q(4)*drdp, 1.0_dp/(gamma-1.0_dp) + ke*drdp ]
  do j = 1, nvar
    do i = 1, nvar
      pm(i,j) = pm(i,j) + (1.0_dp/mr2 - 1.0_dp)*r(i)*l(j)
    enddo
  enddo

end subroutine


pure logical function physical_state(wc)
  implicit none
  real(dp), intent(in) :: wc(nvar)
  physical_state = .false.
  if ( wc(1) <= 0.0_dp ) return
  if ( wc(5) - 0.5_dp*sum(wc(2:4)**2)/wc(1) <= 0.0_dp ) return
  physical_state = .true.
end function


subroutine invert(a, ainv)
! Inverse of a 5 x 5 matrix, Gauss-Jordan with partial pivoting.
  implicit none
  real(dp), intent(in)  :: a(nvar,nvar)
  real(dp), intent(out) :: ainv(nvar,nvar)
  real(dp) :: m(nvar,2*nvar), t(2*nvar), piv
  integer :: i, j, k, ip

  m(:,1:nvar) = a
  m(:,nvar+1:) = 0.0_dp
  do i = 1, nvar
    m(i,nvar+i) = 1.0_dp
  enddo
  do k = 1, nvar
    ip = k
    do i = k+1, nvar
      if ( abs(m(i,k)) > abs(m(ip,k)) ) ip = i
    enddo
    if ( abs(m(ip,k)) < tiny(1.0_dp) ) then
      write(*,'(a)') '  dbns: singular block in the line solver'
      stop
    endif
    if ( ip /= k ) then
      t = m(k,:); m(k,:) = m(ip,:); m(ip,:) = t
    endif
    piv = 1.0_dp/m(k,k)
    m(k,:) = m(k,:)*piv
    do i = 1, nvar
      if ( i == k ) cycle
      piv = m(i,k)
      if ( piv /= 0.0_dp ) m(i,:) = m(i,:) - piv*m(k,:)
    enddo
  enddo
  do j = 1, nvar
    ainv(:,j) = m(:,nvar+j)
  enddo

end subroutine


subroutine sort_index(n, key, perm)
! Stable merge sort: key(perm) ascending.
  implicit none
  integer, intent(in) :: n, key(n)
  integer, intent(out) :: perm(n)
  integer, allocatable :: tmp(:)
  integer :: width, i, lo, mid, hi, a, b, k
  allocate( tmp(n) )
  do i = 1, n
    perm(i) = i
  enddo
  width = 1
  do while ( width < n )
    lo = 1
    do while ( lo <= n )
      mid = min( lo+width-1, n ); hi = min( lo+2*width-1, n )
      a = lo; b = mid+1; k = lo
      do while ( a <= mid .and. b <= hi )
        if ( key(perm(b)) < key(perm(a)) ) then
          tmp(k) = perm(b); b = b + 1
        else
          tmp(k) = perm(a); a = a + 1
        endif
        k = k + 1
      enddo
      do while ( a <= mid )
        tmp(k) = perm(a); a = a + 1; k = k + 1
      enddo
      do while ( b <= hi )
        tmp(k) = perm(b); b = b + 1; k = k + 1
      enddo
      lo = lo + 2*width
    enddo
    perm(1:n) = tmp(1:n)
    width = 2*width
  enddo
end subroutine

end module dbns_lines
