module elast_solver
!
! Purpose:
!   Linear solvers for the block-coupled elasticity system  [A]{u} = {b}, with 3x3 tensor coefficients in block CSR format
!   (pattern ia, ja, idiag of elast_stencil), Cardiff et al. (2016) Sec. 3.3.
!
! Description:
!   The matrix is not diagonally dominant (the tangential terms contribute to the off-diagonal blocks only) and not
!   symmetric (boundary-condition equations, Finite Area terms), so the conjugate gradient method is not applicable.
!   Available, as in the paper:
!     'bicgstab' : BiCGStab, right preconditioned,
!     'gmres'    : GMRES(m), right preconditioned,
!     'direct'   : dense LU with partial pivoting (small problems only, a reference for the iterative solvers),
!   and, in addition to the paper,
!     'amg'      : flexible GMRES(m) preconditioned by one cycle of an aggregation-based algebraic multigrid with 3x3 block
!                  smoothers (src/linearSolvers/block_amg3.f90, the 3x3 version of freeCappuccino's block_amg). Intended for
!                  the cases where ILU(0) is weak, e.g. slender beams. The 'precond' argument is ignored then.
!   with preconditioners
!     'ilu0'     : block ILU(0): incomplete LU on the sparsity pattern of A, 3x3 blocks inverted exactly,
!     'jacobi'   : inverse of the 3x3 diagonal blocks,
!     'none'.
!   Before solving, every block row is multiplied by the inverse of its diagonal block (scale_by_block_diagonal), which makes
!   rows of different physical dimensions comparable: the displacement equation I u_b = U_b of a boundary face and a force
!   balance of a cell differ by many orders of magnitude. The residual norms are those of the scaled system.
!
! Reference:
!   P. Cardiff et al., Computers and Structures 175 (2016) 100-122, Sec. 3.3.
!
use types
use elast_stencil, only: ia, ja, idiag, nnz
use elast_parameters, only: amg_strength, amg_smooth, amg_cycle_type, amg_sweeps, amg_overcorr, amg_coarse_rows, amg_restart
use block_amg3, only: amg_hierarchy, amg_setup, amg_fgmres, amg_report, &
                      amg_theta, amg_smoother, amg_cycle, amg_nu1, amg_nu2, amg_ccf, amg_coarse_size, amg_verbose

implicit none

private

public :: solve_block_system
public :: scale_by_block_diagonal
public :: block_matvec
public :: inverse3x3

integer, parameter :: pre_none = 0, pre_jacobi = 1, pre_ilu0 = 2
integer :: pre_kind = pre_none
integer :: nrow = 0
integer, parameter :: maxdense = 9000                        ! Max order of the dense matrix of the direct solver
integer :: nsingular = 0                                         ! Number of (nearly) singular pivots met in a factorisation

real(dp), dimension(:,:,:), allocatable :: LU, dinv

type(amg_hierarchy) :: amg_h                                 ! Multigrid hierarchy of the 'amg' solver

contains


subroutine inverse3x3( M, Mi, ok )
!
! Purpose:
!   Inverse of a 3x3 matrix by cofactors; ok = .false. if it is singular to working precision (Mi = identity then).
!
  implicit none
  real(dp), intent(in)  :: M(3,3)
  real(dp), intent(out) :: Mi(3,3)
  logical,  intent(out) :: ok

  real(dp) :: c11, c12, c13, det, scal

  c11 = M(2,2)*M(3,3) - M(2,3)*M(3,2)
  c12 = M(2,3)*M(3,1) - M(2,1)*M(3,3)
  c13 = M(2,1)*M(3,2) - M(2,2)*M(3,1)
  det = M(1,1)*c11 + M(1,2)*c12 + M(1,3)*c13
  scal = maxval( abs(M) )**3

  if ( abs(det) <= 1.0e-14_dp*scal .or. scal == 0.0_dp ) then
    ok = .false.
    Mi = 0.0_dp
    Mi(1,1) = 1.0_dp; Mi(2,2) = 1.0_dp; Mi(3,3) = 1.0_dp
    return
  endif

  ok = .true.
  Mi(1,1) = c11/det
  Mi(1,2) = ( M(1,3)*M(3,2) - M(1,2)*M(3,3) )/det
  Mi(1,3) = ( M(1,2)*M(2,3) - M(1,3)*M(2,2) )/det
  Mi(2,1) = c12/det
  Mi(2,2) = ( M(1,1)*M(3,3) - M(1,3)*M(3,1) )/det
  Mi(2,3) = ( M(1,3)*M(2,1) - M(1,1)*M(2,3) )/det
  Mi(3,1) = c13/det
  Mi(3,2) = ( M(1,2)*M(3,1) - M(1,1)*M(3,2) )/det
  Mi(3,3) = ( M(1,1)*M(2,2) - M(1,2)*M(2,1) )/det

end subroutine


subroutine scale_by_block_diagonal( A, b )
!
! Purpose:
!   Multiplies every block row by the inverse of its diagonal block, A_ik <- D_i^-1 A_ik, b_i <- D_i^-1 b_i
!   (the diagonal block becomes the identity). The solution is unchanged.
!
  implicit none
  real(dp), intent(inout) :: A(:,:,:)
  real(dp), intent(inout) :: b(:,:)

  integer :: i, k
  real(dp) :: Di(3,3)
  logical :: ok

  nsingular = 0
  do i = 1, size(b,2)
    call inverse3x3( A(:,:,idiag(i)), Di, ok )
    if ( .not. ok ) nsingular = nsingular + 1
    do k = ia(i), ia(i+1)-1
      A(:,:,k) = matmul( Di, A(:,:,k) )
    enddo
    b(:,i) = matmul( Di, b(:,i) )
  enddo

  if ( nsingular > 0 ) write(*,'(a,i0,a)') '  elasticity: warning, ', nsingular, ' singular diagonal blocks in row scaling.'

end subroutine


subroutine block_matvec( A, xv, yv )
!
! Purpose:
!   y = A x for the block CSR matrix.
!
  implicit none
  real(dp), intent(in)  :: A(:,:,:)
  real(dp), intent(in)  :: xv(:,:)
  real(dp), intent(out) :: yv(:,:)

  integer :: i, k, j
  real(dp) :: s1, s2, s3

  do i = 1, size(xv,2)
    s1 = 0.0_dp; s2 = 0.0_dp; s3 = 0.0_dp
    do k = ia(i), ia(i+1)-1
      j = ja(k)
      s1 = s1 + A(1,1,k)*xv(1,j) + A(1,2,k)*xv(2,j) + A(1,3,k)*xv(3,j)
      s2 = s2 + A(2,1,k)*xv(1,j) + A(2,2,k)*xv(2,j) + A(2,3,k)*xv(3,j)
      s3 = s3 + A(3,1,k)*xv(1,j) + A(3,2,k)*xv(2,j) + A(3,3,k)*xv(3,j)
    enddo
    yv(1,i) = s1; yv(2,i) = s2; yv(3,i) = s3
  enddo

end subroutine


subroutine setup_preconditioner( A, kind_name )
!
! Purpose:
!   Block Jacobi (inverse diagonal blocks) or block ILU(0) factorisation.
!
! Discussion:
!   ILU(0), row by row (IKJ variant): for every L block  L_ik = A_ik U_kk^-1, and for the U blocks of row k with
!   a position in the pattern of row i,  A_ij <- A_ij - L_ik U_kj. The inverses of the pivots U_ii are stored in dinv.
!
  implicit none
  real(dp), intent(in) :: A(:,:,:)
  character(len=*), intent(in) :: kind_name

  integer :: i, k, kj, kcol, jcol, pos
  integer, dimension(:), allocatable :: wrk
  real(dp) :: Lik(3,3)
  logical :: ok

  nrow = size(ia) - 1
  nsingular = 0

  if ( allocated(LU) ) deallocate( LU )
  if ( allocated(dinv) ) deallocate( dinv )

  select case ( trim(kind_name) )

    case ( 'jacobi' )
      pre_kind = pre_jacobi
      allocate( dinv(3,3,nrow) )
      do i = 1, nrow
        call inverse3x3( A(:,:,idiag(i)), dinv(:,:,i), ok )
        if ( .not. ok ) nsingular = nsingular + 1
      enddo

    case ( 'ilu0' )
      pre_kind = pre_ilu0
      allocate( LU(3,3,nnz), dinv(3,3,nrow), wrk(nrow) )
      LU = A
      wrk = 0

      do i = 1, nrow

        do k = ia(i), ia(i+1)-1
          wrk(ja(k)) = k
        enddo

        do k = ia(i), idiag(i)-1
          kcol = ja(k)
          Lik = matmul( LU(:,:,k), dinv(:,:,kcol) )
          LU(:,:,k) = Lik
          do kj = idiag(kcol)+1, ia(kcol+1)-1
            jcol = ja(kj)
            pos = wrk(jcol)
            if ( pos > 0 ) LU(:,:,pos) = LU(:,:,pos) - matmul( Lik, LU(:,:,kj) )
          enddo
        enddo

        call inverse3x3( LU(:,:,idiag(i)), dinv(:,:,i), ok )
        if ( .not. ok ) nsingular = nsingular + 1

        do k = ia(i), ia(i+1)-1
          wrk(ja(k)) = 0
        enddo

      enddo

      deallocate( wrk )

    case default
      pre_kind = pre_none

  end select

  if ( nsingular > 0 ) write(*,'(a,i0,a)') '  elasticity: warning, ', nsingular, ' singular pivots in the preconditioner.'

end subroutine


subroutine apply_preconditioner( r, z )
!
! Purpose:
!   z = M^-1 r.
!
  implicit none
  real(dp), intent(in)  :: r(:,:)
  real(dp), intent(out) :: z(:,:)

  integer :: i, k, j
  real(dp) :: s(3)

  select case ( pre_kind )

    case ( pre_jacobi )
      do i = 1, nrow
        z(:,i) = matmul( dinv(:,:,i), r(:,i) )
      enddo

    case ( pre_ilu0 )
      ! forward substitution, L has a unit block diagonal
      do i = 1, nrow
        s = r(:,i)
        do k = ia(i), idiag(i)-1
          j = ja(k)
          s = s - matmul( LU(:,:,k), z(:,j) )
        enddo
        z(:,i) = s
      enddo
      ! backward substitution
      do i = nrow, 1, -1
        s = z(:,i)
        do k = idiag(i)+1, ia(i+1)-1
          j = ja(k)
          s = s - matmul( LU(:,:,k), z(:,j) )
        enddo
        z(:,i) = matmul( dinv(:,:,i), s )
      enddo

    case default
      z = r

  end select

end subroutine


subroutine solve_block_system( A, b, xs, solver, precond, tol, tolabs, maxit, restart, niter, relres, converged )
!
! Purpose:
!   Solves A xs = b; xs holds the initial guess on entry.
!
! Parameters:
!   Input, A(3,3,nnz), b(3,N) - (scaled) matrix and right-hand side.
!   Input/Output, xs(3,N) - solution.
!   Input, character solver ('bicgstab','gmres','amg','direct'), precond ('ilu0','jacobi','none').
!   Input, tol (relative), tolabs (absolute), maxit, restart (GMRES).
!   Output, niter - iterations, relres - final ||r||/||b||, converged.
!
  implicit none
  real(dp), intent(in)    :: A(:,:,:)
  real(dp), intent(in)    :: b(:,:)
  real(dp), intent(inout) :: xs(:,:)
  character(len=*), intent(in) :: solver, precond
  real(dp), intent(in)    :: tol, tolabs
  integer,  intent(in)    :: maxit, restart
  integer,  intent(out)   :: niter
  real(dp), intent(out)   :: relres
  logical,  intent(out)   :: converged

  real(dp) :: bnorm, r0, rf

  bnorm = sqrt( sum(b**2) )
  if ( bnorm == 0.0_dp ) then
    xs = 0.0_dp
    niter = 0
    relres = 0.0_dp
    converged = .true.
    return
  endif

  select case ( trim(solver) )

    case ( 'direct' )
      call direct_solve( A, b, xs )
      niter = 1
      call residual_norm( A, b, xs, relres )
      relres = relres/bnorm
      converged = ( relres <= max( tol, 1.0e-8_dp ) )   ! LU cannot reach a tighter residual of an ill-conditioned system
      return

    case ( 'amg' )
      amg_theta       = amg_strength
      amg_smoother    = amg_smooth
      amg_cycle       = amg_cycle_type
      amg_nu1         = amg_sweeps
      amg_nu2         = amg_sweeps
      amg_ccf         = amg_overcorr
      amg_coarse_size = amg_coarse_rows
      amg_verbose     = 1
      call amg_setup( amg_h, size(b,2), ia, ja, A, .true. )
      call amg_fgmres( amg_h, xs, b, 0.0_dp, max( tolabs, tol*bnorm ), maxit, amg_restart, r0, rf, niter )
      relres = rf/bnorm

    case ( 'gmres' )
      call setup_preconditioner( A, precond )
      call gmres_solve( A, b, xs, tol, tolabs, maxit, restart, niter, relres )

    case default
      call setup_preconditioner( A, precond )
      call bicgstab_solve( A, b, xs, tol, tolabs, maxit, niter, relres )

  end select

  converged = ( relres <= max( tol, tolabs/bnorm ) )

end subroutine


subroutine residual_norm( A, b, xs, rn )
  implicit none
  real(dp), intent(in)  :: A(:,:,:), b(:,:), xs(:,:)
  real(dp), intent(out) :: rn
  real(dp), dimension(:,:), allocatable :: r

  allocate( r(3,size(b,2)) )
  call block_matvec( A, xs, r )
  rn = sqrt( sum( (b - r)**2 ) )
  deallocate( r )

end subroutine


subroutine bicgstab_solve( A, b, xs, tol, tolabs, maxit, niter, relres )
!
! Purpose:
!   Right preconditioned BiCGStab (van der Vorst 1992).
!
  implicit none
  real(dp), intent(in)    :: A(:,:,:), b(:,:)
  real(dp), intent(inout) :: xs(:,:)
  real(dp), intent(in)    :: tol, tolabs
  integer,  intent(in)    :: maxit
  integer,  intent(out)   :: niter
  real(dp), intent(out)   :: relres

  integer :: it, n
  real(dp) :: bnorm, rnorm, thresh, rho, rho_new, alpha, beta, omega, tt, snorm
  real(dp), dimension(:,:), allocatable :: r, rhat, p, v, s, t, phat, shat

  n = size(b,2)
  allocate( r(3,n), rhat(3,n), p(3,n), v(3,n), s(3,n), t(3,n), phat(3,n), shat(3,n) )

  bnorm = sqrt( sum(b**2) )
  thresh = max( tol*bnorm, tolabs )

  call block_matvec( A, xs, r )
  r = b - r
  rnorm = sqrt( sum(r**2) )

  rhat = r
  rho = 1.0_dp; alpha = 1.0_dp; omega = 1.0_dp
  v = 0.0_dp; p = 0.0_dp
  niter = 0

  do it = 1, maxit

    if ( rnorm <= thresh ) exit

    rho_new = sum( rhat*r )
    if ( abs(rho_new) < 1.0e-300_dp ) then            ! breakdown: restart with the current residual
      rhat = r
      rho_new = sum( rhat*r )
      rho = 1.0_dp; alpha = 1.0_dp; omega = 1.0_dp
      v = 0.0_dp; p = 0.0_dp
    endif

    beta = ( rho_new/rho )*( alpha/omega )
    p = r + beta*( p - omega*v )

    call apply_preconditioner( p, phat )
    call block_matvec( A, phat, v )

    alpha = rho_new/sum( rhat*v )
    s = r - alpha*v
    niter = it

    snorm = sqrt( sum(s**2) )
    if ( snorm <= thresh ) then
      xs = xs + alpha*phat
      rnorm = snorm
      exit
    endif

    call apply_preconditioner( s, shat )
    call block_matvec( A, shat, t )

    tt = sum( t*t )
    if ( tt == 0.0_dp ) exit
    omega = sum( t*s )/tt

    xs = xs + alpha*phat + omega*shat
    r = s - omega*t
    rnorm = sqrt( sum(r**2) )
    rho = rho_new

  enddo

  relres = rnorm/bnorm

  deallocate( r, rhat, p, v, s, t, phat, shat )

end subroutine


subroutine gmres_solve( A, b, xs, tol, tolabs, maxit, m, niter, relres )
!
! Purpose:
!   Right preconditioned restarted GMRES(m), modified Gram-Schmidt Arnoldi and Givens rotations (Saad & Schultz 1986).
!
  implicit none
  real(dp), intent(in)    :: A(:,:,:), b(:,:)
  real(dp), intent(inout) :: xs(:,:)
  real(dp), intent(in)    :: tol, tolabs
  integer,  intent(in)    :: maxit, m
  integer,  intent(out)   :: niter
  real(dp), intent(out)   :: relres

  integer :: n, i, j, k, jj
  real(dp) :: bnorm, rnorm, thresh, beta, denom, tmp
  real(dp), dimension(:,:),   allocatable :: r, w
  real(dp), dimension(:,:,:), allocatable :: V, Z
  real(dp), dimension(:,:), allocatable :: H
  real(dp), dimension(:), allocatable :: cs, sn, g, y

  n = size(b,2)
  allocate( r(3,n), w(3,n), V(3,n,m+1), Z(3,n,m), H(m+1,m), cs(m), sn(m), g(m+1), y(m) )

  bnorm = sqrt( sum(b**2) )
  thresh = max( tol*bnorm, tolabs )
  niter = 0
  rnorm = 0.0_dp

  outer: do

    call block_matvec( A, xs, r )
    r = b - r
    beta = sqrt( sum(r**2) )
    rnorm = beta
    if ( beta <= thresh .or. niter >= maxit ) exit outer

    V(:,:,1) = r/beta
    g = 0.0_dp
    g(1) = beta
    H = 0.0_dp
    jj = 0

    do j = 1, m

      call apply_preconditioner( V(:,:,j), Z(:,:,j) )
      call block_matvec( A, Z(:,:,j), w )

      do i = 1, j
        H(i,j) = sum( w*V(:,:,i) )
        w = w - H(i,j)*V(:,:,i)
      enddo
      H(j+1,j) = sqrt( sum(w**2) )
      if ( H(j+1,j) > 0.0_dp ) V(:,:,j+1) = w/H(j+1,j)

      do i = 1, j-1
        tmp      =  cs(i)*H(i,j) + sn(i)*H(i+1,j)
        H(i+1,j) = -sn(i)*H(i,j) + cs(i)*H(i+1,j)
        H(i,j)   = tmp
      enddo

      denom = sqrt( H(j,j)**2 + H(j+1,j)**2 )
      if ( denom == 0.0_dp ) then
        cs(j) = 1.0_dp; sn(j) = 0.0_dp
      else
        cs(j) = H(j,j)/denom
        sn(j) = H(j+1,j)/denom
      endif
      H(j,j) = denom
      H(j+1,j) = 0.0_dp
      g(j+1) = -sn(j)*g(j)
      g(j)   =  cs(j)*g(j)

      niter = niter + 1
      rnorm = abs( g(j+1) )
      jj = j
      if ( rnorm <= thresh .or. niter >= maxit ) exit

    enddo

    do i = jj, 1, -1
      tmp = g(i)
      do k = i+1, jj
        tmp = tmp - H(i,k)*y(k)
      enddo
      y(i) = tmp/H(i,i)
    enddo
    do k = 1, jj
      xs = xs + y(k)*Z(:,:,k)
    enddo

    if ( rnorm <= thresh .or. niter >= maxit ) exit outer

  enddo outer

  ! true residual
  call block_matvec( A, xs, r )
  relres = sqrt( sum( (b - r)**2 ) )/bnorm

  deallocate( r, w, V, Z, H, cs, sn, g, y )

end subroutine


subroutine direct_solve( A, b, xs )
!
! Purpose:
!   Dense LU decomposition with partial pivoting of the 3N x 3N matrix. Reference solution for small cases, such as the slender
!   cantilever, for which the ILU(0) preconditioned Krylov solvers are slow (the paper uses a direct solver for that case, too).
!
  implicit none
  real(dp), intent(in)  :: A(:,:,:), b(:,:)
  real(dp), intent(out) :: xs(:,:)

  integer :: n, nd, i, j, k, kk, ir, ic, ip
  real(dp), dimension(:,:), allocatable :: D
  real(dp), dimension(:), allocatable :: f, rowtmp
  real(dp) :: piv, fac
  character(len=12) :: dtxt

  write( dtxt, '(i0)' ) maxdense
  n  = size(b,2)
  nd = 3*n

  if ( nd > maxdense ) then
    write(*,'(a,i0,a)') '  elasticity: linear_solver = direct needs a dense matrix of order ', nd, &
                        ' (max '//trim(adjustl(dtxt))//'): use an iterative solver.'
    stop
  endif

  ! The matrix is stored transposed, D(j,i) = A(i,j), so that the elimination runs along contiguous columns.
  allocate( D(nd,nd), f(nd), rowtmp(nd) )
  D = 0.0_dp
  do i = 1, n
    do k = ia(i), ia(i+1)-1
      j = ja(k)
      do ir = 1, 3
        do ic = 1, 3
          D(3*(j-1)+ic, 3*(i-1)+ir) = A(ir,ic,k)
        enddo
      enddo
    enddo
    f(3*(i-1)+1:3*i) = b(:,i)
  enddo

  do k = 1, nd
    ip = k
    piv = abs(D(k,k))
    do i = k+1, nd
      if ( abs(D(k,i)) > piv ) then
        piv = abs(D(k,i)); ip = i
      endif
    enddo
    if ( piv == 0.0_dp ) then
      write(*,'(a)') '  elasticity: singular matrix in the direct solver.'
      stop
    endif
    if ( ip /= k ) then
      rowtmp = D(:,k); D(:,k) = D(:,ip); D(:,ip) = rowtmp
      fac = f(k); f(k) = f(ip); f(ip) = fac
    endif
    do i = k+1, nd
      if ( D(k,i) == 0.0_dp ) cycle
      fac = D(k,i)/D(k,k)
      D(k+1:nd,i) = D(k+1:nd,i) - fac*D(k+1:nd,k)
      f(i) = f(i) - fac*f(k)
    enddo
  enddo

  do i = nd, 1, -1
    piv = f(i)
    do kk = i+1, nd
      piv = piv - D(kk,i)*f(kk)
    enddo
    f(i) = piv/D(i,i)
  enddo

  do i = 1, n
    xs(:,i) = f(3*(i-1)+1:3*i)
  enddo

  deallocate( D, f, rowtmp )

end subroutine

end module elast_solver
