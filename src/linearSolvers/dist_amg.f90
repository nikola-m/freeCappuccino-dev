module dist_amg
!
! Purpose:
!   Distributed (global) aggregation algebraic multigrid for sparse systems with square blocks of size bs (bs = 1
!   scalar equations, 3 or 4 for block coupled systems), used as a preconditioner of a flexible CG or flexible GMRES
!   iteration. Works unchanged in a serial and in a domain decomposed (MPI SPMD) run.
!
! Description:
!   The usual preconditioner of a parallel run is block local: ILU/IC or an AMG hierarchy built from the part of the
!   matrix that lives in the subdomain, with the couplings across process boundaries dropped. Its quality degrades as
!   the number of subdomains grows (the iteration count of the Krylov method grows with it). Here the hierarchy is
!   global:
!
!   * Aggregates never cross a process boundary (each cell belongs to an aggregate of its own process), so the
!     prolongation P (piecewise constant) is process local, the restriction is P^T and the Galerkin coarse
!     operator A_c = P^T A P has the couplings across process boundaries: the coarse level is the matrix of the
!     whole problem, distributed over the processes, with a halo of its own (type xhalo_t of module mpi_module).
!     The coarse halo is built from the aggregate numbers of the halo cells of the fine level, no global
!     numbering is needed on the fine levels.
!   * Aggregation: double pairwise matching on the strongest couplings (aggregates of up to 4 cells, coarsening
!     factor about 4), restricted to the cells of the process. For bs>1 the strength of connection is the Frobenius
!     norm of D_i^-1 A_ij.
!   * Cycle: K-cycle (two steps of a flexible minimal residual iteration on every coarse level, as in AGMG of Y. Notay)
!     or V-cycle. The unsmoothed (piecewise constant) interpolation is compensated by the K-cycle, the convergence
!     does not depend on the problem size.
!   * Smoother: hybrid symmetric Gauss-Seidel (forward before, backward after the coarse correction; inside the process
!     Gauss-Seidel, across the process boundaries Jacobi, optionally with the l1 term added to the diagonal for the
!     convergence guarantee) or the block ILU(0) of the process part (block systems).
!   * Coarsest level: gathered on all processes, dense LU (the same on all processes) - the coarse problem is
!     solved exactly, whatever the number of processes.
!   Thus the preconditioner changes with the decomposition only through the smoother at the process interfaces and
!   the aggregates that cannot cross them; the iteration counts do not grow with the number of subdomains.
!
!   Matrix of the process in CSR with the rows of the n cells; the columns > n are halo cells (the matrix of the
!   solvers: kpro, columns of the boundary slots), they are renumbered here n+1..n+nh in the order of the halo
!   faces of fine_halo. The matrix is not required to be symmetric (K-cycle is of GCR type, FGMRES outside).
!
!   The structure of the hierarchy (aggregates, coarse patterns) is built when called with rebuild=.true., otherwise
!   only the values are refreshed (Galerkin sums through the stored map, smoother factorisation).
!
! Usage:
!   scalar systems of csrsolve : solver names 'amgcg' (SPD) and 'amggmres' (general) call dam_csr_solve
!   block systems              : dam_setup_block / dam_fgmres (coupled solver)
!
  use mpi_module, only: fine_halo, xhalo_t, xhalo_from_halo, xhalo_setup, xhalo_exchange, par_sum, par_max, abort_run, &
                        nproc, myid

  implicit none
  private

  integer, parameter :: dp = kind(1.0d0)

  type dlevel
    integer :: n = 0, nh = 0, nnz = 0, nc = 0
    integer, allocatable :: ia(:), ja(:), dg(:)
    integer, allocatable :: agg(:)          ! [n+nh] row -> coarse row; halo column -> coarse halo column (nc+..)
    integer, allocatable :: emap(:)         ! [nnz] fine nonzero -> coarse nonzero
    integer, allocatable :: perm(:)         ! (level 1) position in the matrix of the caller -> position here
    real(dp), allocatable :: val(:,:,:)     ! (bs,bs,nnz)
    real(dp), allocatable :: dinv(:,:,:), lu(:,:,:)
    type(xhalo_t) :: xh
    real(dp), allocatable :: x(:,:), b(:,:), r(:,:), y(:,:)       ! (bs,n+nh)
    real(dp), allocatable :: kc(:,:), kz(:,:), kq(:,:), kd(:,:), kw(:,:), kr(:,:)   ! K-cycle work (levels >= 2)
    logical :: kcyc = .false.
    character(len=4) :: sm = 'gs'         ! smoother of the level: 'gs' or 'ilu0'
    ! global data of the coarsest level
    integer :: ng = 0, goff = 0
    logical :: direct = .false.
    real(dp), allocatable :: dense(:,:)
    integer, allocatable :: piv(:)
    integer :: nnzg = 0, nrowg = 0
  end type

  type dam_hierarchy
    logical :: built = .false.
    integer :: bs = 1, nlev = 0, ncall = 0
    integer :: sig = 0           ! signature of the sparsity pattern of the matrix the structure was built for
    character(len=4) :: smoother = ' '   ! blank: dam_smoother
    type(dlevel), allocatable :: lev(:)
    real(dp), allocatable :: xe(:,:)        ! vector with halo for the outer iteration
  end type

  ! Parameters
  integer, public  :: dam_max_levels  = 25
  integer, public  :: dam_coarse_size = 300        ! dense LU of the coarsest level if the number of unknowns <= this
  real(dp), public :: dam_theta       = 0.25_dp    ! strength threshold of the matching
  integer, public  :: dam_npass       = 2          ! pairwise passes per level: 1 (aggregates of 2) or 2 (of 4)
  integer, public  :: dam_nu1         = 1          ! pre-smoothing sweeps
  integer, public  :: dam_nu2         = 1          ! post-smoothing sweeps
  integer, public  :: dam_cycle       = 2          ! 1 = V, 2 = K cycle
  real(dp), public :: dam_kratio      = 0.65_dp    ! K-cycle at a level only if its nonzeros are < this * those of the finer level
  real(dp), public :: dam_ktol        = 0.25_dp    ! K-cycle: second step skipped if the residual dropped below this
  character(len=4), public :: dam_smoother = 'gs'  ! 'gs' or 'ilu0'
  logical, public  :: dam_l1          = .true.     ! l1 term in the smoother at process interfaces
  integer, public  :: dam_rebuild     = 5          ! structure rebuilt every dam_rebuild-th call of a scalar solve
  integer, public  :: dam_restart     = 10         ! FGMRES restart length
  integer, public  :: dam_verbose     = 0

  ! Hierarchies of the fields solved by dam_csr_solve (by name)
  type(dam_hierarchy), target, save :: store(16)
  character(len=24), save :: sname(16) = ''
  integer, save :: nstore = 0

  public :: dam_hierarchy, dam_setup_scalar, dam_setup_block, dam_cg, dam_fgmres, dam_solve_block, dam_solve_scalar, dam_csr_solve
  public :: dam_report, dam_matvec
  public :: dam_next_rebuild

contains

!=============================================================================
! Small dense block helpers (bs <= 4 in practice)
!=============================================================================

  pure subroutine mv_sub(bs, A, x, t)
    ! t = t - A x
    integer, intent(in) :: bs
    real(dp), intent(in) :: A(bs,bs), x(bs)
    real(dp), intent(inout) :: t(bs)
    integer :: p, q
    if ( bs == 4 ) then
      t(1) = t(1) - ( A(1,1)*x(1) + A(1,2)*x(2) + A(1,3)*x(3) + A(1,4)*x(4) )
      t(2) = t(2) - ( A(2,1)*x(1) + A(2,2)*x(2) + A(2,3)*x(3) + A(2,4)*x(4) )
      t(3) = t(3) - ( A(3,1)*x(1) + A(3,2)*x(2) + A(3,3)*x(3) + A(3,4)*x(4) )
      t(4) = t(4) - ( A(4,1)*x(1) + A(4,2)*x(2) + A(4,3)*x(3) + A(4,4)*x(4) )
      return
    endif
    do q = 1, bs
      do p = 1, bs
        t(p) = t(p) - A(p,q)*x(q)
      end do
    end do
  end subroutine

  pure subroutine mv_add(bs, A, x, t)
    ! t = t + A x
    integer, intent(in) :: bs
    real(dp), intent(in) :: A(bs,bs), x(bs)
    real(dp), intent(inout) :: t(bs)
    integer :: p, q
    if ( bs == 4 ) then
      t(1) = t(1) + ( A(1,1)*x(1) + A(1,2)*x(2) + A(1,3)*x(3) + A(1,4)*x(4) )
      t(2) = t(2) + ( A(2,1)*x(1) + A(2,2)*x(2) + A(2,3)*x(3) + A(2,4)*x(4) )
      t(3) = t(3) + ( A(3,1)*x(1) + A(3,2)*x(2) + A(3,3)*x(3) + A(3,4)*x(4) )
      t(4) = t(4) + ( A(4,1)*x(1) + A(4,2)*x(2) + A(4,3)*x(3) + A(4,4)*x(4) )
      return
    endif
    do q = 1, bs
      do p = 1, bs
        t(p) = t(p) + A(p,q)*x(q)
      end do
    end do
  end subroutine

  pure subroutine mm_sub(bs, A, B, C)
    ! C = C - A B
    integer, intent(in) :: bs
    real(dp), intent(in) :: A(bs,bs), B(bs,bs)
    real(dp), intent(inout) :: C(bs,bs)
    integer :: p, q, r
    do q = 1, bs
      do r = 1, bs
        do p = 1, bs
          C(p,q) = C(p,q) - A(p,r)*B(r,q)
        end do
      end do
    end do
  end subroutine

  pure subroutine mm(bs, A, B, C)
    ! C = A B
    integer, intent(in) :: bs
    real(dp), intent(in) :: A(bs,bs), B(bs,bs)
    real(dp), intent(out) :: C(bs,bs)
    integer :: p, q, r
    C = 0.0_dp
    do q = 1, bs
      do r = 1, bs
        do p = 1, bs
          C(p,q) = C(p,q) + A(p,r)*B(r,q)
        end do
      end do
    end do
  end subroutine

  subroutine blk_inv(bs, a, ainv)
    ! Gauss-Jordan inverse with partial pivoting (a zero pivot is replaced by a tiny number)
    integer, intent(in) :: bs
    real(dp), intent(in)  :: a(bs,bs)
    real(dp), intent(out) :: ainv(bs,bs)
    real(dp) :: m(bs,2*bs), t, f
    integer :: i, j, k, p
    if ( bs == 1 ) then
      if ( abs(a(1,1)) < 1.0e-300_dp ) then
        ainv(1,1) = 1.0e300_dp
      else
        ainv(1,1) = 1.0_dp/a(1,1)
      endif
      return
    endif
    m = 0.0_dp
    m(:,1:bs) = a
    do i = 1, bs
      m(i,bs+i) = 1.0_dp
    end do
    do k = 1, bs
      p = k
      do i = k+1, bs
        if ( abs(m(i,k)) > abs(m(p,k)) ) p = i
      end do
      if ( p /= k ) then
        do j = 1, 2*bs
          t = m(k,j); m(k,j) = m(p,j); m(p,j) = t
        end do
      end if
      if ( abs(m(k,k)) < 1.0e-300_dp ) m(k,k) = 1.0e-300_dp
      t = 1.0_dp/m(k,k)
      m(k,:) = m(k,:)*t
      do i = 1, bs
        if ( i /= k ) then
          f = m(i,k)
          if ( f /= 0.0_dp ) m(i,:) = m(i,:) - f*m(k,:)
        end if
      end do
    end do
    ainv = m(:,bs+1:2*bs)
  end subroutine

!=============================================================================
! Level operations
!=============================================================================

  subroutine alloc_work(L, bs)
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    integer :: nt
    nt = L%n + L%nh
    if ( allocated(L%x) ) deallocate( L%x, L%b, L%r, L%y )
    allocate( L%x(bs,nt), L%b(bs,nt), L%r(bs,nt), L%y(bs,nt) )
    L%x = 0.0_dp; L%b = 0.0_dp; L%r = 0.0_dp; L%y = 0.0_dp
  end subroutine

  subroutine alloc_kwork(L, bs)
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    integer :: nt
    nt = L%n + L%nh
    if ( allocated(L%kc) ) deallocate( L%kc, L%kz, L%kq, L%kd, L%kw, L%kr )
    allocate( L%kc(bs,nt), L%kz(bs,nt), L%kq(bs,nt), L%kd(bs,nt), L%kw(bs,nt), L%kr(bs,nt) )
    L%kc = 0.0_dp; L%kz = 0.0_dp; L%kq = 0.0_dp; L%kd = 0.0_dp; L%kw = 0.0_dp; L%kr = 0.0_dp
  end subroutine

  subroutine lvl_matvec(L, bs, x, y)
    ! y(:,1:n) = A x ; the halo values of x (rows n+1..n+nh) are exchanged first
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    real(dp), intent(inout) :: x(:,:)
    real(dp), intent(inout) :: y(:,:)
    integer :: i, k
    real(dp) :: t(bs), s
    call xhalo_exchange( L%xh, bs, L%n, x )
    if ( bs == 1 ) then
      do i = 1, L%n
        s = 0.0_dp
        do k = L%ia(i), L%ia(i+1)-1
          s = s + L%val(1,1,k)*x(1,L%ja(k))
        end do
        y(1,i) = s
      end do
    else
      do i = 1, L%n
        t = 0.0_dp
        do k = L%ia(i), L%ia(i+1)-1
          call mv_add( bs, L%val(:,:,k), x(:,L%ja(k)), t )
        end do
        y(:,i) = t
      end do
    endif
  end subroutine

  subroutine lvl_resid(L, bs, x, b, r)
    ! r = b - A x
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    real(dp), intent(inout) :: x(:,:)
    real(dp), intent(in) :: b(:,:)
    real(dp), intent(inout) :: r(:,:)
    integer :: i, k
    real(dp) :: t(bs), s
    call xhalo_exchange( L%xh, bs, L%n, x )
    if ( bs == 1 ) then
      do i = 1, L%n
        s = b(1,i)
        do k = L%ia(i), L%ia(i+1)-1
          s = s - L%val(1,1,k)*x(1,L%ja(k))
        end do
        r(1,i) = s
      end do
    else
      do i = 1, L%n
        t = b(:,i)
        do k = L%ia(i), L%ia(i+1)-1
          call mv_sub( bs, L%val(:,:,k), x(:,L%ja(k)), t )
        end do
        r(:,i) = t
      end do
    endif
  end subroutine

!=============================================================================
! Fine level: compact numbering of the halo columns, sorted rows
!=============================================================================

  subroutine fine_pattern(h, bs, n, ia, ja)
    type(dam_hierarchy), intent(inout), target :: h
    integer, intent(in) :: bs, n, ia(:), ja(:)
    type(dlevel), pointer :: L
    integer, allocatable :: smap(:), orig(:)
    integer :: nnz, nh, mx, i, k, l_, t, to, c

    h%bs = bs
    h%sig = pattern_sig( n, ia, ja )
    if ( allocated(h%lev) ) deallocate( h%lev )
    allocate( h%lev(dam_max_levels) )
    L => h%lev(1)
    nnz = ia(n+1) - 1
    nh = fine_halo%n
    L%n = n; L%nh = nh; L%nnz = nnz
    call xhalo_from_halo( L%xh, fine_halo )

    mx = max( n, maxval(ja(1:nnz)) )
    allocate( smap(mx) )
    smap = 0
    do i = 1, nh
      if ( fine_halo%slot(i) <= mx ) smap(fine_halo%slot(i)) = n + i
    end do
    allocate( L%ia(n+1), L%ja(nnz), L%dg(n), L%perm(nnz), orig(nnz) )
    L%ia = ia(1:n+1)
    do k = 1, nnz
      c = ja(k)
      if ( c > n ) then
        c = smap(c)
        if ( c == 0 ) call abort_run( 'dist_amg: matrix column outside the halo' )
      endif
      L%ja(k) = c
      orig(k) = k
    end do
    do i = 1, n
      do k = ia(i)+1, ia(i+1)-1
        t = L%ja(k); to = orig(k); l_ = k-1
        do while ( l_ >= ia(i) )
          if ( L%ja(l_) <= t ) exit
          L%ja(l_+1) = L%ja(l_); orig(l_+1) = orig(l_); l_ = l_-1
        end do
        L%ja(l_+1) = t; orig(l_+1) = to
      end do
      L%dg(i) = 0
      do k = ia(i), ia(i+1)-1
        if ( L%ja(k) == i ) L%dg(i) = k
      end do
      if ( L%dg(i) == 0 ) call abort_run( 'dist_amg: zero diagonal block position' )
    end do
    do k = 1, nnz
      L%perm(orig(k)) = k
    end do
    if ( allocated(L%val) ) deallocate( L%val )
    allocate( L%val(bs,bs,nnz) )
    L%val = 0.0_dp
    deallocate( smap, orig )
  end subroutine

!=============================================================================
! Aggregation: pairwise matching on the strongest couplings, inside the process
!=============================================================================

  subroutine match(n, ia, ja, s, rmax, theta, agg, nc)
    integer, intent(in) :: n, ia(:), ja(:)
    real(dp), intent(in) :: s(:), rmax(:), theta
    integer, intent(out) :: agg(n), nc
    integer, allocatable :: deg(:), order(:), pos(:)
    integer :: i, j, k, p, best, mxd
    real(dp) :: smax

    allocate( deg(n), order(n) )
    mxd = 0
    do i = 1, n
      deg(i) = 0
      do k = ia(i), ia(i+1)-1
        j = ja(k)
        if ( j > n .or. j == i ) cycle
        if ( s(k) > 0.0_dp .and. s(k) >= theta*rmax(i) ) deg(i) = deg(i) + 1
      end do
      mxd = max( mxd, deg(i) )
    end do
    ! ascending degree (counting sort)
    allocate( pos(0:mxd+1) )
    pos = 0
    do i = 1, n
      pos(deg(i)+1) = pos(deg(i)+1) + 1
    end do
    pos(0) = 1
    do k = 1, mxd+1
      pos(k) = pos(k-1) + pos(k)
    end do
    ! pos(d) = first position of degree d  (shifted by one above): positions start at pos(d-1)
    do i = 1, n
      order(pos(deg(i))) = i
      pos(deg(i)) = pos(deg(i)) + 1
    end do

    agg = 0; nc = 0
    do p = 1, n
      i = order(p)
      if ( agg(i) /= 0 ) cycle
      best = 0; smax = 0.0_dp
      do k = ia(i), ia(i+1)-1
        j = ja(k)
        if ( j > n .or. j == i ) cycle
        if ( agg(j) /= 0 ) cycle
        if ( s(k) >= theta*rmax(i) .and. s(k) > smax ) then
          best = j; smax = s(k)
        endif
      end do
      nc = nc + 1
      agg(i) = nc
      if ( best > 0 ) agg(best) = nc
    end do
    deallocate( deg, order, pos )
  end subroutine

  subroutine members_of(n, agg, nc, first, mem)
    ! rows of each aggregate (counting sort): rows first(I):first(I+1)-1 of mem
    integer, intent(in) :: n, agg(:), nc
    integer, intent(out) :: first(nc+1), mem(n)
    integer :: i, I_
    integer, allocatable :: cnt(:)
    allocate( cnt(nc) )
    first = 0
    do i = 1, n
      first(agg(i)+1) = first(agg(i)+1) + 1
    end do
    first(1) = 1
    do I_ = 1, nc
      first(I_+1) = first(I_) + first(I_+1)
    end do
    cnt = 0
    do i = 1, n
      mem(first(agg(i)) + cnt(agg(i))) = i
      cnt(agg(i)) = cnt(agg(i)) + 1
    end do
    deallocate( cnt )
  end subroutine

  subroutine aggregate(L, bs, agg, nc)
    !
    ! Aggregates of the rows of level L (agg(i) = aggregate of row i, nc aggregates), none crosses the process.
    !
    type(dlevel), intent(in) :: L
    integer, intent(in) :: bs
    integer, intent(out) :: agg(L%n), nc
    real(dp), allocatable :: s(:), rmax(:), s2(:), rmax2(:), hm(:)
    integer, allocatable :: agg1(:), agg2(:), first(:), mem(:), ia2(:), ja2(:), pos(:)
    real(dp) :: dinv(bs,bs), blk(bs,bs)
    integer :: n, i, k, j, nc1, nc2, I_, J_, p, q, nn

    n = L%n
    allocate( s(L%nnz), rmax(n) )
    s = 0.0_dp
    do i = 1, n
      rmax(i) = 0.0_dp
      if ( bs == 1 ) then
        do k = L%ia(i), L%ia(i+1)-1
          if ( L%ja(k) == i ) cycle
          s(k) = max( -L%val(1,1,k), 0.0_dp )
          rmax(i) = max( rmax(i), s(k) )
        end do
      else
        call blk_inv( bs, L%val(:,:,L%dg(i)), dinv )
        do k = L%ia(i), L%ia(i+1)-1
          if ( L%ja(k) == i ) cycle
          call mm( bs, dinv, L%val(:,:,k), blk )
          s(k) = sqrt( sum(blk*blk) )
          rmax(i) = max( rmax(i), s(k) )
        end do
      endif
    end do

    allocate( agg1(n) )
    call match( n, L%ia, L%ja, s, rmax, dam_theta, agg1, nc1 )

    if ( dam_npass < 2 .or. nc1 < 2 ) then
      agg = agg1
      nc = nc1
      deallocate( s, rmax, agg1 )
      return
    endif

    ! Strength graph of the pairs: sums of the strengths between the pairs (inside the process); the halo couplings
    ! only enter the reference value (rmax2)
    allocate( first(nc1+1), mem(n) )
    call members_of( n, agg1, nc1, first, mem )
    allocate( ia2(nc1+1), ja2(L%nnz), s2(L%nnz), rmax2(nc1), pos(nc1), hm(nc1) )
    pos = 0
    ia2(1) = 1
    q = 0
    do I_ = 1, nc1
      nn = q
      hm(I_) = 0.0_dp
      do p = first(I_), first(I_+1)-1
        i = mem(p)
        do k = L%ia(i), L%ia(i+1)-1
          j = L%ja(k)
          if ( j == i ) cycle
          if ( j > n ) then
            hm(I_) = hm(I_) + s(k)
            cycle
          endif
          J_ = agg1(j)
          if ( J_ == I_ ) cycle
          if ( pos(J_) == 0 ) then
            q = q + 1
            ja2(q) = J_
            s2(q) = s(k)
            pos(J_) = q
          else
            s2(pos(J_)) = s2(pos(J_)) + s(k)
          endif
        end do
      end do
      rmax2(I_) = hm(I_)
      do k = nn+1, q
        pos(ja2(k)) = 0
        rmax2(I_) = max( rmax2(I_), s2(k) )
      end do
      ia2(I_+1) = q + 1
    end do
    allocate( agg2(nc1) )
    call match( nc1, ia2, ja2, s2, rmax2, dam_theta, agg2, nc2 )
    do i = 1, n
      agg(i) = agg2(agg1(i))
    end do
    nc = nc2
    deallocate( s, rmax, agg1, agg2, first, mem, ia2, ja2, s2, rmax2, pos, hm )
  end subroutine

!=============================================================================
! Coarse level: halo, pattern, map of the nonzeros
!=============================================================================

  subroutine build_coarse(L, Lc, bs)
    type(dlevel), intent(inout) :: L, Lc
    integer, intent(in) :: bs
    integer :: n, nh, nc, nnb, k, g, g1, g2, mx, cnt, id, nhc, I_, J_, p, i, q, kk, l_, t
    real(dp), allocatable :: ar(:)
    integer, allocatable :: nrk(:), roffc(:), req(:), hcol(:), mk(:), first(:), mem(:), mark(:), tmpia(:), cols(:)

    n = L%n; nh = L%nh; nc = L%nc
    nnb = L%xh%nnb
    ! aggregate numbers of the halo cells (numbers on the process that owns them)
    allocate( ar(n+nh) )
    ar = 0.0_dp
    ar(1:n) = real( L%agg(1:n), dp )
    call xhalo_exchange( L%xh, 1, n, ar )

    allocate( nrk(max(nnb,1)), roffc(nnb+1), req(max(nh,1)), hcol(max(nh,1)) )
    roffc(1) = 1
    do k = 1, nnb
      g1 = L%xh%roff(k); g2 = L%xh%roff(k+1) - 1
      cnt = 0
      if ( g2 >= g1 ) then
        mx = 0
        do g = g1, g2
          mx = max( mx, nint(ar(n+g)) )
        end do
        allocate( mk(mx) )
        mk = 0
        do g = g1, g2
          id = nint( ar(n+g) )
          if ( mk(id) == 0 ) then
            cnt = cnt + 1
            mk(id) = cnt
            req(roffc(k)+cnt-1) = id
          endif
          hcol(g) = nc + roffc(k) - 1 + mk(id)
        end do
        deallocate( mk )
      endif
      nrk(k) = cnt
      roffc(k+1) = roffc(k) + cnt
    end do
    nhc = roffc(nnb+1) - 1
    do g = 1, nh
      L%agg(n+g) = hcol(g)
    end do
    Lc%n = nc
    Lc%nh = nhc
    call xhalo_setup( Lc%xh, nnb, L%xh%rank, nrk, req )

    ! rows of the aggregates
    allocate( first(nc+1), mem(max(n,1)) )
    call members_of( n, L%agg, nc, first, mem )
    allocate( mark(nc+nhc), tmpia(nc+1) )
    mark = 0
    tmpia(1) = 1
    do I_ = 1, nc
      q = 0
      do p = first(I_), first(I_+1)-1
        i = mem(p)
        do k = L%ia(i), L%ia(i+1)-1
          J_ = L%agg(L%ja(k))
          if ( mark(J_) /= I_ ) then
            mark(J_) = I_; q = q + 1
          endif
        end do
      end do
      tmpia(I_+1) = tmpia(I_) + q
    end do
    allocate( cols(max(tmpia(nc+1)-1,1)) )
    mark = 0
    do I_ = 1, nc
      q = tmpia(I_)
      do p = first(I_), first(I_+1)-1
        i = mem(p)
        do k = L%ia(i), L%ia(i+1)-1
          J_ = L%agg(L%ja(k))
          if ( mark(J_) /= I_ ) then
            mark(J_) = I_; cols(q) = J_; q = q + 1
          endif
        end do
      end do
      ! sort the row
      do kk = tmpia(I_)+1, tmpia(I_+1)-1
        t = cols(kk); l_ = kk-1
        do while ( l_ >= tmpia(I_) )
          if ( cols(l_) <= t ) exit
          cols(l_+1) = cols(l_); l_ = l_-1
        end do
        cols(l_+1) = t
      end do
    end do
    Lc%nnz = tmpia(nc+1) - 1
    allocate( Lc%ia(nc+1), Lc%ja(max(Lc%nnz,1)), Lc%dg(nc) )
    Lc%ia = tmpia
    Lc%ja(1:Lc%nnz) = cols(1:Lc%nnz)
    do I_ = 1, nc
      Lc%dg(I_) = 0
      do q = Lc%ia(I_), Lc%ia(I_+1)-1
        if ( Lc%ja(q) == I_ ) Lc%dg(I_) = q
      end do
    end do
    ! map of the nonzeros
    if ( allocated(L%emap) ) deallocate( L%emap )
    allocate( L%emap(max(L%nnz,1)) )
    mark = 0
    do I_ = 1, nc
      do q = Lc%ia(I_), Lc%ia(I_+1)-1
        mark(Lc%ja(q)) = q
      end do
      do p = first(I_), first(I_+1)-1
        i = mem(p)
        do k = L%ia(i), L%ia(i+1)-1
          L%emap(k) = mark( L%agg(L%ja(k)) )
        end do
      end do
      do q = Lc%ia(I_), Lc%ia(I_+1)-1
        mark(Lc%ja(q)) = 0
      end do
    end do
    if ( allocated(Lc%val) ) deallocate( Lc%val )
    allocate( Lc%val(bs,bs,max(Lc%nnz,1)) )
    Lc%val = 0.0_dp
    deallocate( ar, nrk, roffc, req, hcol, first, mem, mark, tmpia, cols )
  end subroutine

  subroutine galerkin(L, Lc)
    type(dlevel), intent(in) :: L
    type(dlevel), intent(inout) :: Lc
    integer :: k
    Lc%val = 0.0_dp
    do k = 1, L%nnz
      Lc%val(:,:,L%emap(k)) = Lc%val(:,:,L%emap(k)) + L%val(:,:,k)
    end do
  end subroutine

!=============================================================================
! Smoothers
!=============================================================================

  subroutine smoother_setup(L, bs)
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    integer :: i, k, j, n, jj, kk
    real(dp) :: d(bs,bs), dl1
    integer, allocatable :: pos(:)
    real(dp) :: lik(bs,bs)

    n = L%n
    if ( .not. allocated(L%dinv) ) allocate( L%dinv(bs,bs,max(n,1)) )
    if ( L%sm == 'ilu0' ) then
      if ( .not. allocated(L%lu) ) allocate( L%lu(bs,bs,max(L%nnz,1)) )
      L%lu(:,:,1:L%nnz) = L%val(:,:,1:L%nnz)
      allocate( pos(n+L%nh) )
      pos = 0
      do i = 1, n
        do kk = L%ia(i), L%ia(i+1)-1
          pos(L%ja(kk)) = kk
        end do
        do kk = L%ia(i), L%ia(i+1)-1
          k = L%ja(kk)
          if ( k >= i ) exit
          call mm( bs, L%lu(:,:,kk), L%dinv(:,:,k), lik )
          L%lu(:,:,kk) = lik
          do jj = L%dg(k)+1, L%ia(k+1)-1
            j = L%ja(jj)
            if ( j > n ) exit
            if ( pos(j) /= 0 ) call mm_sub( bs, lik, L%lu(:,:,jj), L%lu(:,:,pos(j)) )
          end do
        end do
        call blk_inv( bs, L%lu(:,:,L%dg(i)), L%dinv(:,:,i) )
        do kk = L%ia(i), L%ia(i+1)-1
          pos(L%ja(kk)) = 0
        end do
      end do
      deallocate( pos )
    else
      do i = 1, n
        d = L%val(:,:,L%dg(i))
        if ( dam_l1 .and. bs == 1 ) then
          dl1 = 0.0_dp
          do k = L%ia(i), L%ia(i+1)-1
            if ( L%ja(k) > n ) dl1 = dl1 + abs( L%val(1,1,k) )
          end do
          d(1,1) = d(1,1) + dl1
        endif
        call blk_inv( bs, d, L%dinv(:,:,i) )
      end do
    endif
  end subroutine

  subroutine gs_sweep(L, bs, forward)
    ! one Gauss-Seidel sweep on the rows of the process (residual form), x has current halo values
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    logical, intent(in) :: forward
    integer :: i, k, i1, i2, di
    real(dp) :: t(bs), s

    if ( forward ) then
      i1 = 1; i2 = L%n; di = 1
    else
      i1 = L%n; i2 = 1; di = -1
    endif
    if ( bs == 1 ) then
      do i = i1, i2, di
        s = L%b(1,i)
        do k = L%ia(i), L%ia(i+1)-1
          s = s - L%val(1,1,k)*L%x(1,L%ja(k))
        end do
        L%x(1,i) = L%x(1,i) + L%dinv(1,1,i)*s
      end do
    else
      do i = i1, i2, di
        t = L%b(:,i)
        do k = L%ia(i), L%ia(i+1)-1
          call mv_sub( bs, L%val(:,:,k), L%x(:,L%ja(k)), t )
        end do
        call mv_add( bs, L%dinv(:,:,i), t, L%x(:,i) )
      end do
    endif
  end subroutine

  subroutine ilu_correction(L, bs)
    ! x <- x + (LU)^-1 (b - A x) with the ILU(0) of the process part; r = b - A x is in L%r on entry
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    integer :: i, k, j, n
    real(dp) :: t(bs), z(bs)
    n = L%n
    do i = 1, n
      t = L%r(:,i)
      do k = L%ia(i), L%dg(i)-1
        call mv_sub( bs, L%lu(:,:,k), L%y(:,L%ja(k)), t )
      end do
      L%y(:,i) = t
    end do
    do i = n, 1, -1
      t = L%y(:,i)
      do k = L%dg(i)+1, L%ia(i+1)-1
        j = L%ja(k)
        if ( j > n ) exit
        call mv_sub( bs, L%lu(:,:,k), L%r(:,j), t )
      end do
      z = 0.0_dp
      call mv_add( bs, L%dinv(:,:,i), t, z )
      L%r(:,i) = z
    end do
    L%x(:,1:n) = L%x(:,1:n) + L%r(:,1:n)
  end subroutine

  subroutine smooth_pre(L, bs)
    ! nu1 sweeps from the zero initial guess
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    integer :: s
    do s = 1, dam_nu1
      if ( L%sm == 'ilu0' ) then
        if ( s == 1 ) then
          L%r(:,1:L%n) = L%b(:,1:L%n)
        else
          call lvl_resid( L, bs, L%x, L%b, L%r )
        endif
        call ilu_correction( L, bs )
      else
        if ( s > 1 ) call xhalo_exchange( L%xh, bs, L%n, L%x )
        call gs_sweep( L, bs, .true. )
      endif
    end do
  end subroutine

  subroutine smooth_post(L, bs)
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    integer :: s
    do s = 1, dam_nu2
      if ( L%sm == 'ilu0' ) then
        call lvl_resid( L, bs, L%x, L%b, L%r )
        call ilu_correction( L, bs )
      else
        call xhalo_exchange( L%xh, bs, L%n, L%x )
        call gs_sweep( L, bs, .false. )
      endif
    end do
  end subroutine

!=============================================================================
! Coarsest level: gathered, dense LU (identical on all processes)
!=============================================================================

  subroutine coarse_factor(L, bs)
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    integer :: n, i, k, j, nn, p, gj, np, me
    real(dp), allocatable :: cntv(:), gid(:), d1(:)
    real(dp) :: t, f, dmax

    n = L%n
    np = nproc
    me = myid
    allocate( cntv(np) )
    cntv = 0.0_dp
    cntv(me+1) = real( n, dp )
    cntv = par_sum( cntv )
    L%ng = nint( sum(cntv) )
    L%goff = nint( sum(cntv(1:me)) )
    nn = bs*L%ng
    L%direct = ( nn <= max( dam_coarse_size, 1500 ) )
    if ( .not. L%direct ) then
      deallocate( cntv )
      return
    endif
    allocate( gid(n+L%nh) )
    gid = 0.0_dp
    do i = 1, n
      gid(i) = real( L%goff + i, dp )
    end do
    call xhalo_exchange( L%xh, 1, n, gid )
    allocate( d1(nn*nn) )
    ! dense matrix, column major: D(r,c) at (c-1)*nn + r
    d1 = 0.0_dp
    do i = 1, n
      do k = L%ia(i), L%ia(i+1)-1
        gj = nint( gid(L%ja(k)) )
        do j = 1, bs
          do p = 1, bs
            d1( (bs*(gj-1)+j-1)*nn + bs*(L%goff+i-1) + p ) = L%val(p,j,k)
          end do
        end do
      end do
    end do
    d1 = par_sum( d1 )
    if ( allocated(L%dense) ) deallocate( L%dense )
    if ( allocated(L%piv) ) deallocate( L%piv )
    allocate( L%dense(nn,nn), L%piv(nn) )
    L%dense = reshape( d1, [nn,nn] )
    dmax = maxval( abs(L%dense) )
    do k = 1, nn
      p = k
      do i = k+1, nn
        if ( abs(L%dense(i,k)) > abs(L%dense(p,k)) ) p = i
      end do
      L%piv(k) = p
      if ( p /= k ) then
        do j = 1, nn
          t = L%dense(k,j); L%dense(k,j) = L%dense(p,j); L%dense(p,j) = t
        end do
      end if
      if ( abs(L%dense(k,k)) < 1.0e-13_dp*dmax ) then
        L%dense(k,k) = 0.0_dp      ! singular (e.g. pure Neumann problem): this unknown is left out of the solution
      else
        do i = k+1, nn
          f = L%dense(i,k)/L%dense(k,k)
          L%dense(i,k) = f
          if ( f /= 0.0_dp ) L%dense(i,k+1:nn) = L%dense(i,k+1:nn) - f*L%dense(k,k+1:nn)
        end do
      endif
    end do
    deallocate( cntv, gid, d1 )
  end subroutine

  subroutine coarse_solve(L, bs)
    type(dlevel), intent(inout) :: L
    integer, intent(in) :: bs
    real(dp), allocatable :: v(:)
    integer :: nn, k, i, s
    real(dp) :: t

    if ( .not. L%direct ) then
      ! too large to gather: a few sweeps
      L%x = 0.0_dp
      call smooth_pre( L, bs )
      do s = 1, 7
        call smooth_post( L, bs )
      end do
      return
    endif
    nn = bs*L%ng
    allocate( v(nn) )
    v = 0.0_dp
    v( bs*L%goff+1 : bs*(L%goff+L%n) ) = reshape( L%b(:,1:L%n), [bs*L%n] )
    v = par_sum( v )
    do k = 1, nn
      if ( L%piv(k) /= k ) then
        t = v(k); v(k) = v(L%piv(k)); v(L%piv(k)) = t
      end if
      do i = k+1, nn
        v(i) = v(i) - L%dense(i,k)*v(k)
      end do
    end do
    do k = nn, 1, -1
      if ( L%dense(k,k) == 0.0_dp ) then
        v(k) = 0.0_dp
      else
        v(k) = ( v(k) - dot_product( L%dense(k,k+1:nn), v(k+1:nn) ) )/L%dense(k,k)
      endif
    end do
    L%x(:,1:L%n) = reshape( v( bs*L%goff+1 : bs*(L%goff+L%n) ), [bs,L%n] )
    deallocate( v )
  end subroutine

!=============================================================================
! Hierarchy
!=============================================================================

  subroutine finish_setup(h, rebuild)
    type(dam_hierarchy), intent(inout) :: h
    logical, intent(in) :: rebuild
    integer :: l, nc, bs
    integer, allocatable :: agg(:)
    real(dp) :: ngl, ncg, s2(2)

    bs = h%bs
    if ( rebuild ) then
      l = 1
      do
        call alloc_work( h%lev(l), bs )
        s2 = par_sum( [ real(h%lev(l)%n, dp), real(h%lev(l)%nnz, dp) ] )
        ngl = s2(1)
        h%lev(l)%nrowg = nint( s2(1) )
        h%lev(l)%nnzg = nint( s2(2) )
        if ( ngl*bs <= dam_coarse_size .or. l >= dam_max_levels ) exit
        allocate( agg(h%lev(l)%n) )
        call aggregate( h%lev(l), bs, agg, nc )
        ncg = par_sum( real(nc, dp) )
        if ( ncg > 0.9_dp*ngl .or. ncg < 1.0_dp ) then          ! coarsening stalled (the same decision on all processes)
          deallocate( agg )
          exit
        endif
        if ( allocated(h%lev(l)%agg) ) deallocate( h%lev(l)%agg )
        allocate( h%lev(l)%agg(h%lev(l)%n + h%lev(l)%nh) )
        h%lev(l)%agg = 0
        h%lev(l)%agg(1:h%lev(l)%n) = agg
        h%lev(l)%nc = nc
        deallocate( agg )
        call build_coarse( h%lev(l), h%lev(l+1), bs )
        call galerkin( h%lev(l), h%lev(l+1) )
        l = l + 1
      end do
      h%nlev = l
      do l = 2, h%nlev-1
        h%lev(l)%kcyc = ( real(h%lev(l)%nnzg,dp) <= dam_kratio*real(h%lev(l-1)%nnzg,dp) )
        call alloc_kwork( h%lev(l), bs )
      end do
      if ( allocated(h%xe) ) deallocate( h%xe )
      allocate( h%xe(bs, h%lev(1)%n + h%lev(1)%nh) )
      h%xe = 0.0_dp
      h%built = .true.
    else
      do l = 1, h%nlev-1
        call galerkin( h%lev(l), h%lev(l+1) )
      end do
    endif
    do l = 1, h%nlev
      h%lev(l)%sm = dam_smoother
      if ( h%smoother /= ' ' ) h%lev(l)%sm = h%smoother
      call smoother_setup( h%lev(l), bs )
    end do
    call coarse_factor( h%lev(h%nlev), bs )
    if ( dam_verbose > 0 .and. rebuild ) call dam_report( h )
  end subroutine

  integer function pattern_sig(n, ia, ja)
    ! Cheap signature of the sparsity pattern (the structure is rebuilt when it changes, e.g. sliding interfaces)
    integer, intent(in) :: n, ia(:), ja(:)
    integer(8) :: t
    integer :: k
    t = n
    do k = 1, n+1
      t = mod( t*31_8 + ia(k), 2147483647_8 )
    end do
    do k = 1, ia(n+1)-1
      t = mod( t*31_8 + ja(k), 2147483647_8 )
    end do
    pattern_sig = int( t )
  end function

  logical function need_rebuild(h, n, ia, ja, rebuild)
    ! Collective: the same answer on all processes
    type(dam_hierarchy), intent(in) :: h
    integer, intent(in) :: n, ia(:), ja(:)
    logical, intent(in) :: rebuild
    integer :: chg
    chg = 0
    if ( .not. h%built ) chg = 1
    if ( rebuild ) chg = 1
    if ( h%built .and. chg == 0 ) then
      if ( h%sig /= pattern_sig( n, ia, ja ) ) chg = 1
    endif
    need_rebuild = ( par_max( chg ) > 0 )
  end function

  subroutine dam_setup_scalar(h, n, ia, ja, a, rebuild)
    ! Scalar CSR matrix of the solvers (columns > n: halo slots)
    type(dam_hierarchy), intent(inout) :: h
    integer, intent(in) :: n, ia(:), ja(:)
    real(dp), intent(in) :: a(:)
    logical, intent(in) :: rebuild
    integer :: k
    logical :: rb
    rb = need_rebuild( h, n, ia, ja, rebuild )
    if ( rb ) then
      call fine_pattern( h, 1, n, ia, ja )
      h%built = .false.
    endif
    do k = 1, h%lev(1)%nnz
      h%lev(1)%val(1,1,h%lev(1)%perm(k)) = a(k)
    end do
    call finish_setup( h, rb )
  end subroutine

  subroutine dam_setup_block(h, bs, n, ia, ja, val, rebuild)
    ! Block CSR matrix with the pattern of the scalar CSR (columns > n: halo slots), val(bs,bs,nnz) in the order of ja
    type(dam_hierarchy), intent(inout) :: h
    integer, intent(in) :: bs, n, ia(:), ja(:)
    real(dp), intent(in) :: val(bs,bs,*)
    logical, intent(in) :: rebuild
    integer :: k
    logical :: rb
    rb = need_rebuild( h, n, ia, ja, rebuild )
    if ( rb ) then
      call fine_pattern( h, bs, n, ia, ja )
      h%built = .false.
    endif
    do k = 1, h%lev(1)%nnz
      h%lev(1)%val(:,:,h%lev(1)%perm(k)) = val(:,:,k)
    end do
    call finish_setup( h, rb )
  end subroutine

  subroutine dam_report(h)
    ! Collective: no call from inside a rank-dependent branch
    type(dam_hierarchy), intent(in) :: h
    integer :: l
    real(dp) :: oc
    oc = 0.0_dp
    do l = 1, h%nlev
      oc = oc + real( h%lev(l)%nnzg, dp )
    end do
    if ( myid == 0 ) then
      write(*,'(a,i0,a,i0,a,f6.3)') '  distributed AMG: block size ', h%bs, ', levels ', h%nlev, &
                                    ', operator complexity ', oc/max(real(h%lev(1)%nnzg,dp),1.0_dp)
      do l = 1, h%nlev
        write(*,'(a,i2,a,i10,a,i11,a,l1)') '    level', l, '  rows', h%lev(l)%nrowg, '  nonzeros', h%lev(l)%nnzg, &
                                           '  K-cycle ', h%lev(l)%kcyc
      end do
    endif
  end subroutine

!=============================================================================
! Cycles
!=============================================================================

  recursive subroutine cycle(h, l)
    ! approximate solution of A_l x = b_l from the zero guess: h%lev(l)%b -> h%lev(l)%x
    type(dam_hierarchy), intent(inout) :: h
    integer, intent(in) :: l
    integer :: bs, n, i, I_

    bs = h%bs
    if ( l == h%nlev ) then
      call coarse_solve( h%lev(l), bs )
      return
    endif
    n = h%lev(l)%n
    h%lev(l)%x = 0.0_dp
    call smooth_pre( h%lev(l), bs )
    call lvl_resid( h%lev(l), bs, h%lev(l)%x, h%lev(l)%b, h%lev(l)%r )
    h%lev(l+1)%b = 0.0_dp
    do i = 1, n
      I_ = h%lev(l)%agg(i)
      h%lev(l+1)%b(:,I_) = h%lev(l+1)%b(:,I_) + h%lev(l)%r(:,i)
    end do
    if ( h%lev(l+1)%kcyc .and. dam_cycle == 2 .and. l+1 < h%nlev ) then
      call kstep( h, l+1 )
    else
      call cycle( h, l+1 )
    endif
    do i = 1, n
      h%lev(l)%x(:,i) = h%lev(l)%x(:,i) + h%lev(l+1)%x(:,h%lev(l)%agg(i))
    end do
    call smooth_post( h%lev(l), bs )
  end subroutine

  recursive subroutine kstep(h, m)
    !
    ! K-cycle on level m: two steps of a flexible minimal residual (GCR) iteration for A_m x = b_m, preconditioned by
    ! the cycle of the level m. The second step is skipped if the first reduced the residual enough.
    !
    type(dam_hierarchy), intent(inout) :: h
    integer, intent(in) :: m
    integer :: bs, n
    real(dp) :: s(3), a1, a2, g, qq, cc, rr, ww

    bs = h%bs
    n = h%lev(m)%n
    h%lev(m)%kc(:,1:n) = h%lev(m)%b(:,1:n)
    call cycle( h, m )
    h%lev(m)%kz(:,1:n) = h%lev(m)%x(:,1:n)
    call lvl_matvec( h%lev(m), bs, h%lev(m)%kz, h%lev(m)%kq )
    s = par_sum( [ sum(h%lev(m)%kq(:,1:n)*h%lev(m)%kc(:,1:n)), sum(h%lev(m)%kq(:,1:n)**2), &
                   sum(h%lev(m)%kc(:,1:n)**2) ] )
    qq = s(2); cc = s(3)
    if ( qq <= 1.0e-300_dp ) return                      ! x = z already in h%lev(m)%x
    a1 = s(1)/qq
    rr = cc - a1*s(1)                                    ! |r1|^2
    h%lev(m)%x(:,1:n) = a1*h%lev(m)%kz(:,1:n)
    if ( rr <= dam_ktol**2*cc ) return
    h%lev(m)%kr(:,1:n) = h%lev(m)%kc(:,1:n) - a1*h%lev(m)%kq(:,1:n)
    h%lev(m)%b(:,1:n) = h%lev(m)%kr(:,1:n)
    call cycle( h, m )
    h%lev(m)%kd(:,1:n) = h%lev(m)%x(:,1:n)
    call lvl_matvec( h%lev(m), bs, h%lev(m)%kd, h%lev(m)%kw )
    s = par_sum( [ sum(h%lev(m)%kq(:,1:n)*h%lev(m)%kw(:,1:n)), sum(h%lev(m)%kw(:,1:n)**2), &
                   sum(h%lev(m)%kw(:,1:n)*h%lev(m)%kr(:,1:n)) ] )
    g = s(1)/qq
    ww = s(2) - g*s(1)
    if ( ww <= 1.0e-300_dp ) then
      h%lev(m)%x(:,1:n) = a1*h%lev(m)%kz(:,1:n)
      return
    endif
    a2 = s(3)/ww
    h%lev(m)%x(:,1:n) = (a1 - a2*g)*h%lev(m)%kz(:,1:n) + a2*h%lev(m)%kd(:,1:n)
  end subroutine

  subroutine precond(h, r, z)
    ! z = M^-1 r, one cycle of the finest level (r, z: (bs,n))
    type(dam_hierarchy), intent(inout) :: h
    real(dp), intent(in) :: r(:,:)
    real(dp), intent(out) :: z(:,:)
    integer :: n
    n = h%lev(1)%n
    h%lev(1)%b(:,1:n) = r(:,1:n)
    call cycle( h, 1 )
    z(:,1:n) = h%lev(1)%x(:,1:n)
  end subroutine

  subroutine dam_matvec(h, x, y)
    ! y = A x of the finest level (x(bs,n+nh), halo exchanged here)
    type(dam_hierarchy), intent(inout) :: h
    real(dp), intent(inout) :: x(:,:)
    real(dp), intent(inout) :: y(:,:)
    call lvl_matvec( h%lev(1), h%bs, x, y )
  end subroutine

!=============================================================================
! Outer iterations
!=============================================================================

  subroutine dam_cg(h, x, b, tol_rel, tol_abs, maxit, res0, resl, iters, dval, factor)
    !
    ! Flexible conjugate gradients (truncated to one previous direction) with the AMG cycle as preconditioner, for
    ! symmetric positive (semi)definite matrices. Convergence on the L1 norm of the residual, as the solvers of
    ! csrsolve. x(bs,n+nh) (halo slots are work space), b(bs,n).
    ! dval (optional): diagonal of the matrix (the first bs entries of each row, n*bs values); factor (optional):
    ! normalisation sum |dval x| after the first iteration (for the report).
    !
    type(dam_hierarchy), intent(inout) :: h
    real(dp), intent(inout) :: x(:,:)
    real(dp), intent(in) :: b(:,:)
    real(dp), intent(in) :: tol_rel, tol_abs
    integer, intent(in) :: maxit
    real(dp), intent(out) :: res0, resl
    integer, intent(out) :: iters
    real(dp), intent(in), optional :: dval(:)
    real(dp), intent(out), optional :: factor
    real(dp), allocatable :: r(:,:), z(:,:), p(:,:), q(:,:)
    real(dp) :: s(2), alpha, beta, pq
    integer :: bs, n, it

    bs = h%bs
    n = h%lev(1)%n
    allocate( r(bs,n), z(bs,n), p(bs,n+h%lev(1)%nh), q(bs,n) )
    p = 0.0_dp; q = 0.0_dp
    call lvl_resid( h%lev(1), bs, x, b, r )
    res0 = par_sum( sum(abs(r)) )
    resl = res0
    iters = 0
    if ( present(factor) ) factor = 0.0_dp
    if ( res0 < tol_abs ) return
    pq = 1.0_dp
    do it = 1, maxit
      call precond( h, r, z )
      beta = 0.0_dp
      if ( it > 1 ) then
        beta = -par_sum( sum(z*q) )/pq
      endif
      p(:,1:n) = z + beta*p(:,1:n)
      call lvl_matvec( h%lev(1), bs, p, q )
      s = par_sum( [ sum(p(:,1:n)*r), sum(p(:,1:n)*q) ] )
      pq = s(2)
      if ( abs(pq) < 1.0e-300_dp ) exit
      alpha = s(1)/pq
      x(:,1:n) = x(:,1:n) + alpha*p(:,1:n)
      r = r - alpha*q
      resl = par_sum( sum(abs(r)) )
      iters = it
      if ( it == 1 .and. present(factor) .and. present(dval) ) then
        factor = par_sum( sum( abs( dval(1:bs*n)*reshape(x(:,1:n),[bs*n]) ) ) )
      endif
      if ( resl < tol_rel*res0 .or. resl < tol_abs ) exit
    end do
    deallocate( r, z, p, q )
  end subroutine

  subroutine dam_fgmres(h, x, b, tol_rel, tol_abs, maxit, restart, res0, resf, iters)
    !
    ! Right preconditioned flexible GMRES(restart) with the AMG cycle as preconditioner; x(bs,n+nh), b(bs,n).
    ! Convergence on the 2-norm of the residual. res0, resf: initial and final 2-norms.
    !
    type(dam_hierarchy), intent(inout) :: h
    real(dp), intent(inout) :: x(:,:)
    real(dp), intent(in) :: b(:,:)
    real(dp), intent(in) :: tol_rel, tol_abs
    integer, intent(in) :: maxit, restart
    real(dp), intent(out) :: res0, resf
    integer, intent(out) :: iters
    real(dp), allocatable :: V(:,:,:), Z(:,:,:), r(:,:), w(:,:)
    real(dp), allocatable :: H_(:,:), cs(:), sn(:), g(:), yv(:), dots(:)
    real(dp) :: beta, tmp, target_res
    integer :: bs, n, m, j, i, kk, itot

    bs = h%bs
    n = h%lev(1)%n
    m = max( 1, restart )
    allocate( V(bs,n,m+1), Z(bs,n,m), r(bs,n), w(bs,n) )
    allocate( H_(m+1,m), cs(m), sn(m), g(m+1), yv(m), dots(m+1) )

    call lvl_resid( h%lev(1), bs, x, b, r )
    beta = sqrt( par_sum( sum(r*r) ) )
    res0 = beta
    resf = beta
    iters = 0
    target_res = max( tol_abs, tol_rel*res0 )
    if ( beta <= target_res ) return

    itot = 0
    outer: do
      V(:,:,1) = r/beta
      g = 0.0_dp; g(1) = beta
      H_ = 0.0_dp
      kk = 0
      do j = 1, m
        call precond( h, V(:,:,j), Z(:,:,j) )
        h%xe(:,1:n) = Z(:,:,j)
        call lvl_matvec( h%lev(1), bs, h%xe, w )
        do i = 1, j                                          ! modified Gram-Schmidt
          H_(i,j) = par_sum( sum(w*V(:,:,i)) )
          w = w - H_(i,j)*V(:,:,i)
        end do
        H_(j+1,j) = sqrt( par_sum( sum(w*w) ) )
        if ( H_(j+1,j) > 1.0e-300_dp ) V(:,:,j+1) = w/H_(j+1,j)
        do i = 1, j-1
          tmp       =  cs(i)*H_(i,j) + sn(i)*H_(i+1,j)
          H_(i+1,j) = -sn(i)*H_(i,j) + cs(i)*H_(i+1,j)
          H_(i,j)   = tmp
        end do
        tmp = sqrt( H_(j,j)**2 + H_(j+1,j)**2 )
        if ( tmp < 1.0e-300_dp ) then
          cs(j) = 1.0_dp; sn(j) = 0.0_dp
        else
          cs(j) = H_(j,j)/tmp; sn(j) = H_(j+1,j)/tmp
        endif
        H_(j,j)   = cs(j)*H_(j,j) + sn(j)*H_(j+1,j)
        H_(j+1,j) = 0.0_dp
        g(j+1) = -sn(j)*g(j)
        g(j)   =  cs(j)*g(j)
        itot = itot + 1
        kk = j
        resf = abs(g(j+1))
        if ( resf <= target_res .or. itot >= maxit ) exit
      end do
      do i = kk, 1, -1
        yv(i) = g(i)
        do j = i+1, kk
          yv(i) = yv(i) - H_(i,j)*yv(j)
        end do
        yv(i) = yv(i)/H_(i,i)
      end do
      do j = 1, kk
        x(:,1:n) = x(:,1:n) + yv(j)*Z(:,:,j)
      end do
      call lvl_resid( h%lev(1), bs, x, b, r )
      beta = sqrt( par_sum( sum(r*r) ) )
      resf = beta
      if ( beta <= target_res .or. itot >= maxit ) exit outer
    end do outer
    iters = itot
    deallocate( V, Z, r, w, H_, cs, sn, g, yv, dots )
  end subroutine

  subroutine dam_solve_block(h, x, b, tol_rel, tol_abs, maxit, restart, res0, resf, iters)
    ! FGMRES(AMG) for block systems of the solver: x(bs,n), b(bs,n) without halo slots
    type(dam_hierarchy), intent(inout) :: h
    real(dp), intent(inout) :: x(:,:)
    real(dp), intent(in) :: b(:,:)
    real(dp), intent(in) :: tol_rel, tol_abs
    integer, intent(in) :: maxit, restart
    real(dp), intent(out) :: res0, resf
    integer, intent(out) :: iters
    real(dp), allocatable :: xt(:,:)
    integer :: n
    n = h%lev(1)%n
    allocate( xt(h%bs, n + h%lev(1)%nh) )
    xt = 0.0_dp
    xt(:,1:n) = x(:,1:n)
    call dam_fgmres( h, xt, b, tol_rel, tol_abs, maxit, restart, res0, resf, iters )
    x(:,1:n) = xt(:,1:n)
    deallocate( xt )
  end subroutine

  subroutine dam_solve_scalar(h, x, b, tol_rel, tol_abs, maxit, restart, res0, res, its)
    ! FGMRES(AMG) of a scalar system whose hierarchy was set up by dam_setup_scalar: x(n), b(n) without halo slots.
    ! res0, res: L1 norms of the initial and final residual; the iteration stops on the 2-norm (tol_rel, tol_abs).
    type(dam_hierarchy), intent(inout) :: h
    real(dp), intent(inout) :: x(:)
    real(dp), intent(in) :: b(:)
    real(dp), intent(in) :: tol_rel, tol_abs
    integer, intent(in) :: maxit, restart
    real(dp), intent(out) :: res0, res
    integer, intent(out) :: its
    real(dp), allocatable :: xt(:,:), bb(:,:), r(:,:)
    real(dp) :: r20, r2f
    integer :: n
    n = h%lev(1)%n
    allocate( xt(1,n + h%lev(1)%nh), bb(1,n), r(1,n) )
    xt = 0.0_dp
    xt(1,1:n) = x(1:n)
    bb(1,1:n) = b(1:n)
    call lvl_resid( h%lev(1), 1, xt, bb, r )
    res0 = par_sum( sum(abs(r)) )
    call dam_fgmres( h, xt, bb, tol_rel, tol_abs, maxit, restart, r20, r2f, its )
    call lvl_resid( h%lev(1), 1, xt, bb, r )
    res = par_sum( sum(abs(r)) )
    x(1:n) = xt(1,1:n)
    deallocate( xt, bb, r )
  end subroutine

!=============================================================================
! Interface of csrsolve (scalar equations of the solvers)
!=============================================================================

  subroutine dam_csr_solve(solver, n, ia, ja, a, diag, fi, rhs, resor, itr_max, tol_abs, tol_rel, chvar)
    !
    ! solver 'amgcg' (flexible CG, symmetric matrices) or 'amggmres' (flexible GMRES). The hierarchy of each field
    ! (chvar) is kept between the calls.
    !
    character(len=*), intent(in) :: solver
    integer, intent(in) :: n, ia(:), ja(:), diag(:)
    real(dp), intent(in) :: a(:)
    real(dp), intent(inout) :: fi(:)
    real(dp), intent(in) :: rhs(:)
    real(dp), intent(out) :: resor
    integer, intent(in) :: itr_max
    real(dp), intent(in) :: tol_abs, tol_rel
    character(len=*), intent(in) :: chvar
    type(dam_hierarchy), pointer :: h
    real(dp), allocatable :: x(:,:), bb(:,:), dval(:), r(:,:)
    real(dp) :: res0, resl, factor
    integer :: idx, itr, i
    logical :: rebuild
    character(len=10) :: tag

    idx = find_hierarchy( chvar )
    h => store(idx)
    rebuild = dam_next_rebuild( h )
    call dam_setup_scalar( h, n, ia, ja, a, rebuild )

    allocate( x(1,n+h%lev(1)%nh), bb(1,n), dval(n) )
    x = 0.0_dp
    x(1,1:n) = fi(1:n)
    bb(1,1:n) = rhs(1:n)
    do i = 1, n
      dval(i) = a(diag(i))
    end do
    if ( solver == 'amggmres' ) then
      tag = 'AMG-GMRES'
      call dam_fgmres( h, x, bb, tol_rel, tol_abs, itr_max, dam_restart, res0, resl, itr )
      allocate( r(1,n) )
      call lvl_resid( h%lev(1), 1, x, bb, r )
      resl = par_sum( sum(abs(r)) )
      factor = par_sum( sum(abs(dval(1:n)*x(1,1:n))) )
      deallocate( r )
      resor = res0/( factor + 1.0e-20_dp )
      fi(1:n) = x(1,1:n)
      write(*,'(3a,1PE10.3,a,1PE10.3,a,I0)') '  AMG-GMRES:  Solving for ', trim(chvar), ', Initial residual = ', resor, &
            ', Final residual = ', resl/( factor + 1.0e-20_dp ), ', No Iterations ', itr
    else
      call dam_cg( h, x, bb, tol_rel, tol_abs, itr_max, res0, resl, itr, dval, factor )
      if ( itr == 0 ) then
        resor = res0
        write(*,'(3a,1PE10.3,a,1PE10.3,a)') '  AMG-CG:  Solving for ', trim(chvar), &
              ', Initial residual = ', res0, ', Final residual = ', res0, ', No Iterations 0'
      else
        resor = res0/( factor + 1.0e-20_dp )
        fi(1:n) = x(1,1:n)
        write(*,'(3a,1PE10.3,a,1PE10.3,a,I0)') '  AMG-CG:  Solving for ', trim(chvar), ', Initial residual = ', resor, &
              ', Final residual = ', resl/( factor + 1.0e-20_dp ), ', No Iterations ', itr
      endif
    endif
    deallocate( x, bb, dval )
  end subroutine

  logical function dam_next_rebuild(h)
    ! The structure of the hierarchy of a field is rebuilt every dam_rebuild-th call (the first one included).
    type(dam_hierarchy), intent(inout) :: h
    dam_next_rebuild = ( .not. h%built ) .or. ( mod( h%ncall, max(dam_rebuild,1) ) == 0 )
    h%ncall = h%ncall + 1
  end function

  integer function find_hierarchy(name) result(idx)
    character(len=*), intent(in) :: name
    integer :: i
    do i = 1, nstore
      if ( sname(i) == name ) then
        idx = i
        return
      endif
    end do
    if ( nstore >= size(store) ) call abort_run( 'dist_amg: too many fields solved by amg' )
    nstore = nstore + 1
    sname(nstore) = name
    idx = nstore
  end function

end module dist_amg
