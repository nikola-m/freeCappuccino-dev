module dbns_multigrid
!
! Purpose:
!   Full Approximation Scheme (FAS) agglomeration multigrid and Full Multigrid (FMG-FAS) for the steady
!   pseudo-time iterations and the dual-time sub-iterations of the density-based solver.
!
! Description:
!   Follows Lygidakis, Sarakinos & Nikolos, Adv. Eng. Softw. 101 (2016) 77-97, sec. 3, for a cell-centred
!   discretisation. With the extensive residual of level l
!       E_l(W) = R_l(W) - V (a0 W + a1 W^n + a2 W^(n-1))/dt       (a0 = 0 for steady)
!   (R_1 = second-order fine residual of dbns_residual, R_l>1 = first-order coarse residual below), level l
!   solves  E_l(W_l) + P_l = 0  with the forcing term P_1 = 0 and, after the restriction from level l,
!       W_(l+1)^(0) = sum V_i W_i / V_I                               (Eq. 14, volume-weighted)
!       P_(l+1)     = sum (E_l + P_l)_i  -  E_(l+1)(W_(l+1)^(0))      (Eqs. 15-18)
!   (sums over the cells i of agglomerate I). The physical time levels W^n, W^(n-1) are restricted in the
!   same way at the start of every physical step. Smoother on every level: the 4-stage point-implicit
!   pseudo-time scheme of dbns_dualtime with low-Mach preconditioning (mg_pre sweeps before, mg_post after the
!   coarse-grid correction, V or W cycle). Prolongation of the correction dW_I = W_I - W_I^(0):
!     'injection' : dW_i = dW_I                                                (Eq. 19)
!     'distance'  : dW_i = sum_K |x_i-x_K|^-4 dW_K / sum_K |x_i-x_K|^-4 over the parent agglomerate and its
!                   coarse neighbours touching the same boundary regions                   (Eq. 20)
!   optionally followed by one volume-weighted averaging of the corrections over the cell and its face
!   neighbours (Eq. 21, mg_smooth_correction). Default: 'distance' + averaging - with plain injection the
!   piecewise-constant corrections excite the second-order fine operator and deep V cycles diverge
!   (lid-driven cavity 64x64, 5 levels). A cell whose corrected state would have non-positive density or pressure keeps
!   its old state (fix-up). The coarse residual: first-order inviscid flux (same Riemann solver, no
!   reconstruction), thin-layer viscous flux (mu |S| dU/d, mu |S| d(|U|^2/2)/d + k |S| dT/d), boundary
!   conditions through the ghost states of dbns_boundary with the area-weighted reference states.
!
!   FMG-FAS (steady): the initial field is restricted to level mg_fmg_start, FAS cycles with that level as
!   the finest are run until the residual has dropped by mg_fmg_tol (at most mg_fmg_cycles), the solution
!   correction is prolongated to the next finer level, and so on up to level 2; then the normal FAS cycles on
!   level 1 follow (Lygidakis et al. sec. 3.2).
!
!   Parallel run: the agglomerates stay inside the subdomains (dbns_agglomeration); on the coarse levels the
!   process faces are inner faces whose neighbour state (primitives, temperature, mu_t) is received through the
!   halo of the level before every coarse residual. The prolongation and the correction smoothing use the local
!   coarse/fine neighbours only.
!
use types
use geometry, only: numCells, bctype
use dbns_parameters
use dbns_physics
use dbns_fluxes, only: inviscid_flux
use dbns_boundary, only: boundary_ghost
use dbns_fields, only: con, con0, con_nm1, mu_t, isothermal
use dbns_dualtime, only: dual_step_setup, dual_step_finish, pseudo_time_step, fine_operator, residual_norm, &
                         precondition_state
use dbns_lines, only: fine_lines, build_lines, line_prepare, line_stage
use dbns_agglomeration
use mpi_module, only: halo_exchange, par_min
use dbns_parallel, only: zone_rank

implicit none

private

real(dp), allocatable :: gfine(:,:)
real(dp), allocatable :: rn_level(:)   ! residual of every level before its first sweep (mg_verbose)

public :: mg_init, mg_steady_iteration, mg_advance_dual_step, mg_fmg_prelim

contains


subroutine mg_init
  implicit none
  call build_levels
  if ( mg_smoother == 'line' ) call build_all_lines
  allocate( rn_level(nlev) )
  rn_level = 0.0_dp
  allocate( gfine(nvar,numCells) )
  if ( nlev < 2 .and. mg_levels > 1 ) write(*,'(a)') '  multigrid: only one level could be built - single-grid iterations'
end subroutine


subroutine build_all_lines
! Lines of the block line-implicit smoother on every level (level 1 in dbns_lines::fine_lines).
  implicit none
  integer :: l
  logical, allocatable :: bempty(:), bwall(:)
  write(*,'(a)') '  Line-implicit smoother (anisotropy >= '//trim(ftoa(mg_line_aniso))//'):'
  do l = 1, min( nlev, mg_line_levels )
    associate( L_ => lev(l) )
      allocate( bempty(L_%nfb), bwall(L_%nfb) )
      bempty = ( bctype(L_%bzone(1:L_%nfb)) == 'empty' )
      bwall  = ( bctype(L_%bzone(1:L_%nfb)) == 'wall' )
      if ( l == 1 ) then
        call build_lines( fine_lines, L_%nc, L_%nfi, L_%own, L_%nei, L_%sf, L_%dpn, L_%nfb, L_%bown, bempty, bwall, &
                          L_%bsf, L_%bdn, 'level 1' )
      else
        call build_lines( L_%lines, L_%nc, L_%nfi, L_%own, L_%nei, L_%sf, L_%dpn, L_%nfb, L_%bown, bempty, bwall, &
                          L_%bsf, L_%bdn, 'level '//trim(itoa_(l)) )
      endif
      deallocate( bempty, bwall )
    end associate
  enddo
  write(*,'(a)') ' '
end subroutine


function itoa_(i) result(s)
  integer, intent(in) :: i
  character(len=12) :: s
  write(s,'(i0)') i
end function


function ftoa(x) result(s)
  real(dp), intent(in) :: x
  character(len=12) :: s
  write(s,'(f0.1)') x
end function


!=======================================================================================================
! Entry points
!=======================================================================================================

subroutine mg_steady_iteration(rnorm)
! One FAS cycle towards the steady state. rnorm = RMS of R/vol (fine) before the cycle.
  implicit none
  real(dp), intent(out) :: rnorm
  lev(1)%force = 0.0_dp
  call restrict_mut
  call fas_cycle( 1, 1, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, rnorm )
  if ( mg_verbose ) write(*,'(a,10es11.3)') '    residual of levels 1..: ', rn_level
end subroutine


subroutine mg_advance_dual_step(dt, dt_max, ninner, rnorm0, rnorm)
!
! One physical time step; the pseudo-time sub-iterations are FAS cycles. Same arguments as advance_dual_step.
!
  implicit none
  real(dp), intent(out) :: dt
  real(dp), intent(in)  :: dt_max
  integer,  intent(out) :: ninner
  real(dp), intent(out) :: rnorm0, rnorm

  real(dp) :: a0, a1, a2
  integer :: k, l

  dt = min( dt_fixed, dt_max )
  call dual_step_setup( dt, a0, a1, a2 )
  con0 = con

  ! Physical time levels on the coarse grids
  do l = 1, nlev-1
    if ( l == 1 ) then
      call restrict_state( 1, con0, lev(2)%con0 )
      call restrict_state( 1, con_nm1, lev(2)%con_nm1 )
    else
      call restrict_state( l, lev(l)%con0, lev(l+1)%con0 )
      call restrict_state( l, lev(l)%con_nm1, lev(l+1)%con_nm1 )
    endif
  enddo

  rnorm0 = 0.0_dp
  ninner = 0
  do k = 1, max( inner_iterations, 1 )
    call restrict_mut
    call fas_cycle( 1, 1, a0, a1, a2, dt, rnorm )
    if ( mg_verbose ) write(*,'(a,i4,a,10es11.3)') '    cycle ', k, '  residual of levels 1..: ', rn_level
    ninner = k
    if ( k == 1 ) rnorm0 = max( rnorm, tiny(1.0_dp) )
    if ( k > 1 .and. rnorm <= inner_tolerance*rnorm0 ) exit
  enddo

  call dual_step_finish( dt )

end subroutine


subroutine mg_fmg_prelim(ncyc_total)
!
! Preliminary FMG stage for steady runs: nested iterations from level mg_fmg_start up to level 2.
! ncyc_total - number of coarse cycles run (for the report).
!
  implicit none
  integer, intent(out) :: ncyc_total
  integer :: ls, l, k
  real(dp) :: rnorm, r0

  ncyc_total = 0
  ls = min( mg_fmg_start, nlev )
  if ( ls < 2 ) return

  ! Initial field on the coarse levels
  call restrict_state( 1, con, lev(2)%con )
  do l = 2, ls-1
    call restrict_state( l, lev(l)%con, lev(l+1)%con )
  enddo

  do l = ls, 2, -1
    lev(l)%force = 0.0_dp
    r0 = 0.0_dp
    do k = 1, mg_fmg_cycles
      call fas_cycle( l, l, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, rnorm )
      ncyc_total = ncyc_total + 1
      r0 = max( r0, rnorm )
      if ( rnorm <= mg_fmg_tol*r0 ) exit
    enddo
    write(*,'(a,i0,a,i5,a,es10.3)') '  FMG: level ', l, ', cycles ', min(k,mg_fmg_cycles), &
                                    ', residual drop ', rnorm/max(r0,tiny(1.0_dp))
    ! W_(l-1) <- W_(l-1) + I (W_l - R W_(l-1))
    if ( l-1 == 1 ) then
      call restrict_state( 1, con, lev(2)%con_r )
    else
      call restrict_state( l-1, lev(l-1)%con, lev(l)%con_r )
    endif
    call prolongate_correction( l-1 )
  enddo
  write(*,'(a)') ' '

end subroutine


!=======================================================================================================
! FAS cycle
!=======================================================================================================

recursive subroutine fas_cycle(l, ltop, a0, a1, a2, dt, rnorm)
!
! One FAS cycle with level l as the current and ltop as the finest level of the cycle (force(ltop) = 0).
! rnorm is set on level ltop: RMS of the level residual before the first smoothing sweep.
!
  implicit none
  integer,  intent(in) :: l, ltop
  real(dp), intent(in) :: a0, a1, a2, dt
  real(dp), intent(inout) :: rnorm

  integer :: s, ic, ncyc, i, ic2
  real(dp) :: rn

  do s = 1, mg_pre
    call smooth( l, a0, a1, a2, dt, rn )
    if ( s == 1 .and. l == ltop ) rnorm = rn
    if ( s == 1 ) rn_level(l) = rn
  enddo

  if ( l < nlev ) then

    ! Extensive residual (with forcing) of level l after the pre-smoothing -> lev(l)%res
    call level_operator( l, a0, a1, a2, dt )

    ! Restriction of the state and of the residual
    if ( l == 1 ) then
      call restrict_state( 1, con, lev(2)%con )
    else
      call restrict_state( l, lev(l)%con, lev(l+1)%con )
    endif
    lev(l+1)%con_r = lev(l+1)%con

    lev(l+1)%force = 0.0_dp
    do i = 1, lev(l)%nc
      ic2 = lev(l)%parent(i)
      lev(l+1)%force(:,ic2) = lev(l+1)%force(:,ic2) + lev(l)%res(:,i)
    enddo
    call coarse_operator( l+1, a0, a1, a2, dt, .false. )   ! E_(l+1)(W^(0)) without forcing -> res
    lev(l+1)%force = lev(l+1)%force - lev(l+1)%res

    ncyc = 1
    if ( mg_cycle == 'W' .and. l+1 < nlev ) ncyc = 2
    do ic = 1, ncyc
      call fas_cycle( l+1, ltop, a0, a1, a2, dt, rn )
    enddo

    call prolongate_correction( l )

    do s = 1, mg_post
      call smooth( l, a0, a1, a2, dt, rn )
    enddo

  endif

end subroutine


subroutine smooth(l, a0, a1, a2, dt, rnorm)
! One pseudo-time sweep (4 stages) on level l.
  implicit none
  integer,  intent(in) :: l
  real(dp), intent(in) :: a0, a1, a2, dt
  real(dp), intent(out) :: rnorm
  if ( l == 1 ) then
    call pseudo_time_step( a0, a1, a2, dt, rnorm )
  else
    call coarse_smooth( l, a0, a1, a2, dt, rnorm )
  endif
end subroutine


subroutine level_operator(l, a0, a1, a2, dt)
! lev(l)%res = E_l(W_l) + P_l (extensive).
  implicit none
  integer,  intent(in) :: l
  real(dp), intent(in) :: a0, a1, a2, dt
  integer :: i
  if ( l == 1 ) then
    call fine_operator( a0, a1, a2, dt, gfine )
    do i = 1, numCells
      lev(1)%res(:,i) = gfine(:,i)*lev(1)%vol(i)
    enddo
  else
    call coarse_operator( l, a0, a1, a2, dt, .true. )
  endif
end subroutine


subroutine restrict_mut
! Eddy viscosity of the coarse levels (frozen during a cycle).
  implicit none
  integer :: l, i, ic
  if ( .not. has_mut ) return
  lev(1)%mut = mu_t(1:numCells)
  do l = 1, nlev-1
    lev(l+1)%mut = 0.0_dp
    do i = 1, lev(l)%nc
      ic = lev(l)%parent(i)
      lev(l+1)%mut(ic) = lev(l+1)%mut(ic) + lev(l)%vol(i)*lev(l)%mut(i)
    enddo
    do ic = 1, lev(l+1)%nc
      lev(l+1)%mut(ic) = lev(l+1)%mut(ic)/lev(l+1)%vol(ic)
    enddo
  enddo
end subroutine


subroutine restrict_state(l, wf, wc)
! wc = volume-weighted mean of wf over the agglomerates of level l+1 (Eq. 14).
  implicit none
  integer,  intent(in) :: l
  real(dp), intent(in) :: wf(:,:)
  real(dp), intent(out) :: wc(:,:)
  integer :: i, ic
  wc = 0.0_dp
  do i = 1, lev(l)%nc
    ic = lev(l)%parent(i)
    wc(:,ic) = wc(:,ic) + lev(l)%vol(i)*wf(:,i)
  enddo
  do ic = 1, lev(l+1)%nc
    wc(:,ic) = wc(:,ic)/lev(l+1)%vol(ic)
  enddo
end subroutine


subroutine prolongate_correction(l)
!
! W_l += I( W_(l+1) - W_(l+1)^(0) ), injection or inverse-distance weighting, optional averaging, fix-up.
!
  implicit none
  integer, intent(in) :: l

  real(dp), allocatable :: dc(:,:), df(:,:), ds(:,:)
  integer :: i, ic, j, k, nf
  real(dp) :: wsum, wk, d2
  integer(8) :: m0

  associate( C_ => lev(l+1), F_ => lev(l) )

  nf = F_%nc
  allocate( dc(nvar,C_%nc), df(nvar,nf) )
  dc = C_%con - C_%con_r

  if ( mg_prolongation == 'distance' ) then
    do i = 1, nf
      ic = F_%parent(i)
      m0 = C_%mask(ic)
      d2 = sum( (F_%xc(:,i) - C_%xc(:,ic))**2 )
      wk = 1.0_dp/max( d2, 1.0e-30_dp )**2
      wsum = wk
      df(:,i) = wk*dc(:,ic)
      do j = C_%adj_ptr(ic), C_%adj_ptr(ic+1)-1
        k = C_%adj(j)
        if ( C_%mask(k) /= m0 ) cycle
        d2 = sum( (F_%xc(:,i) - C_%xc(:,k))**2 )
        wk = 1.0_dp/max( d2, 1.0e-30_dp )**2
        wsum = wsum + wk
        df(:,i) = df(:,i) + wk*dc(:,k)
      enddo
      df(:,i) = df(:,i)/wsum
    enddo
  else
    do i = 1, nf
      df(:,i) = dc(:,F_%parent(i))
    enddo
  endif

  if ( mg_smooth_correction ) then
    allocate( ds(nvar,nf) )
    do i = 1, nf
      ds(:,i) = F_%vol(i)*df(:,i)
      wsum = F_%vol(i)
      do j = F_%adj_ptr(i), F_%adj_ptr(i+1)-1
        k = F_%adj(j)
        ds(:,i) = ds(:,i) + F_%vol(k)*df(:,k)
        wsum = wsum + F_%vol(k)
      enddo
      ds(:,i) = ds(:,i)/wsum
    enddo
    df = ds
  endif

  df = mg_correction_factor*df
  if ( l == 1 ) then
    call add_correction( nf, con, df )
  else
    call add_correction( nf, F_%con, df )
  endif

  end associate

end subroutine


subroutine add_correction(n, w, dw)
! w += dw cell by cell, unless the corrected state is not physical.
  implicit none
  integer, intent(in) :: n
  real(dp), intent(inout) :: w(nvar,n)
  real(dp), intent(in) :: dw(nvar,n)
  integer :: i
  real(dp) :: wn(nvar)
  do i = 1, n
    wn = w(:,i) + dw(:,i)
    if ( physical(wn) ) w(:,i) = wn
  enddo
end subroutine


logical function physical(wc)
  real(dp), intent(in) :: wc(nvar)
  physical = .false.
  if ( wc(1) <= 0.0_dp ) return
  if ( wc(5) - 0.5_dp*sum(wc(2:4)**2)/wc(1) <= 0.0_dp ) return
  physical = .true.
end function


!=======================================================================================================
! Coarse levels: residual and smoother
!=======================================================================================================

subroutine coarse_operator(l, a0, a1, a2, dt, with_force)
! lev(l)%res = R_l(con) - V (a0 con + a1 con0 + a2 con_nm1)/dt [+ force]; spectral radii.
  implicit none
  integer,  intent(in) :: l
  real(dp), intent(in) :: a0, a1, a2, dt
  logical,  intent(in) :: with_force
  integer :: i

  associate( L_ => lev(l) )
  call coarse_residual( L_, L_%con, L_%res )
  if ( a0 /= 0.0_dp ) then
    do i = 1, L_%nc
      L_%res(:,i) = L_%res(:,i) - L_%vol(i)*( a0*L_%con(:,i) + a1*L_%con0(:,i) + a2*L_%con_nm1(:,i) )/dt
    enddo
  endif
  if ( with_force ) L_%res = L_%res + L_%force
  end associate

end subroutine


subroutine coarse_smooth(l, a0, a1, a2, dt, rnorm)
!
! 4-stage point-implicit pseudo-time sweep on coarse level l for E_l(W) + P_l = 0 (as pseudo_time_step on the
! fine mesh, with the coarse CFL number mg_coarse_cfl). Cells that become non-physical keep con^(0).
!
  implicit none
  integer,  intent(in) :: l
  real(dp), intent(in) :: a0, a1, a2, dt
  real(dp), intent(out) :: rnorm

  real(dp), parameter :: alpha(4) = [ 0.25_dp, 1.0_dp/3.0_dp, 0.5_dp, 1.0_dp ]
  real(dp), allocatable, save :: gsave(:,:)
  integer :: i, istage
  real(dp) :: fac, dmin
  logical :: uselines

  associate( L_ => lev(l) )

  uselines = L_%lines%nlines > 0
  if ( uselines ) then
    if ( allocated(gsave) ) then
      if ( size(gsave,2) < L_%nc ) deallocate( gsave )
    endif
    if ( .not. allocated(gsave) ) allocate( gsave(nvar,L_%nc) )
  endif

  L_%conk = L_%con

  do istage = 1, 4

    call coarse_residual( L_, L_%con, L_%res )
    do i = 1, L_%nc
      L_%g(:,i) = ( L_%res(:,i) + L_%force(:,i) )/L_%vol(i)
      if ( a0 /= 0.0_dp ) L_%g(:,i) = L_%g(:,i) - ( a0*L_%conk(:,i) + a1*L_%con0(:,i) + a2*L_%con_nm1(:,i) )/dt
    enddo

    if ( istage == 1 ) then
      do i = 1, L_%nc
        if ( preconditioning ) then
          L_%dtau(i) = mg_coarse_cfl*L_%vol(i)/( 0.5_dp*max( L_%specrad_pc(i), tiny(1.0_dp) ) )
        else
          L_%dtau(i) = mg_coarse_cfl*L_%vol(i)/( 0.5_dp*max( L_%specrad(i), tiny(1.0_dp) ) )
        endif
      enddo
      if ( .not. local_dtau ) then
        dmin = par_min( minval( L_%dtau ) )
        L_%dtau = dmin
      endif
      rnorm = residual_norm( L_%nc, L_%con, L_%g )
      if ( uselines ) call line_prepare( L_%lines, L_%nc, L_%con, L_%vol, a0, dt, mg_line_cfl, L_%dtau, L_%mut )
    endif

    do i = 1, L_%nc
      L_%sdt(i) = alpha(istage)*L_%dtau(i)*a0/dt
    enddo

    if ( uselines ) gsave(:,1:L_%nc) = L_%g

    if ( preconditioning ) call precondition_state( L_%nc, L_%con, L_%g, L_%sdt )

    do i = 1, L_%nc
      fac = alpha(istage)*L_%dtau(i)/( 1.0_dp + L_%sdt(i) )
      L_%con(:,i) = L_%conk(:,i) + fac*L_%g(:,i)
    enddo
    if ( uselines ) call line_stage( L_%lines, L_%nc, L_%vol, alpha(istage), gsave(:,1:L_%nc), &
                                     L_%conk, L_%con )
    do i = 1, L_%nc
      if ( .not. physical( L_%con(:,i) ) ) L_%con(:,i) = L_%conk(:,i)
    enddo

  enddo

  end associate

end subroutine


subroutine coarse_residual(L, w, r)
!
! First-order residual of an agglomerated level: r = - sum_f (F_inv - F_vis); spectral radii in L.
!
  implicit none
  type(mg_level), intent(inout) :: L
  real(dp), intent(in)  :: w(nvar,L%nc)
  real(dp), intent(out) :: r(nvar,L%nc)

  real(dp), allocatable, save :: q(:,:), tc(:), qx(:,:)
  integer :: f, a, b, k, ib, nt
  real(dp) :: flux(nvar), fvis(nvar), qg(nvar), qf(nvar), smax, smax_pc, are, n(3), d, nu, Tg, mutb

  nt = L%nc + L%nfb
  if ( allocated(q) ) then
    if ( size(q,2) < nt ) deallocate( q, tc, qx )
  endif
  if ( .not. allocated(q) ) allocate( q(nvar,nt), tc(nt), qx(nvar+2,nt) )

  do a = 1, L%nc
    q(:,a) = prim_from_con( w(:,a) )
    tc(a) = temperature( q(1,a), q(5,a) )
  enddo

  ! halo cells of the process faces: state (q, T, mu_t) at position nc + boundary face
  if ( L%halo%n > 0 ) then
    do a = 1, L%nc
      qx(1:nvar,a) = q(:,a); qx(nvar+1,a) = tc(a); qx(nvar+2,a) = L%mut(a)
    enddo
    call halo_exchange( L%halo, qx(:,1:nt) )
    do k = L%nc+1, nt
      q(:,k) = qx(1:nvar,k); tc(k) = qx(nvar+1,k)
    enddo
  endif

  r = 0.0_dp
  L%specrad = 0.0_dp
  L%specrad_pc = 0.0_dp

  do f = 1, L%nfi
    a = L%own(f); b = L%nei(f)
    are = sqrt( sum(L%sf(:,f)**2) )
    if ( are <= 0.0_dp ) cycle
    call inviscid_flux( q(:,a), q(:,b), L%sf(1,f), L%sf(2,f), L%sf(3,f), flux, smax, smax_pc )
    if ( viscous ) then
      d = L%dpn(f)
      call thin_layer( q(:,a), tc(a), q(:,b), tc(b), are, d, 0.5_dp*(L%mut(a)+L%mut(b)), fvis, nu )
      flux = flux - fvis
      smax = smax + 2.0_dp*nu/d
      smax_pc = smax_pc + 2.0_dp*nu/d
    endif
    r(:,a) = r(:,a) - flux
    r(:,b) = r(:,b) + flux
    L%specrad(a) = L%specrad(a) + smax*are
    L%specrad(b) = L%specrad(b) + smax*are
    L%specrad_pc(a) = L%specrad_pc(a) + smax_pc*are
    L%specrad_pc(b) = L%specrad_pc(b) + smax_pc*are
  enddo

  do k = 1, L%nfb
    a = L%bown(k); ib = L%bzone(k)
    are = sqrt( sum(L%bsf(:,k)**2) )
    if ( are <= 0.0_dp ) cycle
    if ( zone_rank(ib) >= 0 ) then
      ! process face: inner face with the halo cell b, only the own cell is updated
      b = L%nc + k
      call inviscid_flux( q(:,a), q(:,b), L%bsf(1,k), L%bsf(2,k), L%bsf(3,k), flux, smax, smax_pc )
      if ( viscous ) then
        d = sqrt( sum( (L%bxn(:,k) - L%xc(:,a))**2 ) )
        call thin_layer( q(:,a), tc(a), q(:,b), tc(b), are, d, 0.5_dp*(L%mut(a)+qx(nvar+2,b)), fvis, nu )
        flux = flux - fvis
        smax = smax + 2.0_dp*nu/d
        smax_pc = smax_pc + 2.0_dp*nu/d
      endif
      r(:,a) = r(:,a) - flux
      L%specrad(a) = L%specrad(a) + smax*are
      L%specrad_pc(a) = L%specrad_pc(a) + smax_pc*are
      cycle
    endif
    if ( bctype(ib) == 'empty' ) then
      r(2:4,a) = r(2:4,a) - q(5,a)*L%bsf(:,k)
      cycle
    endif
    n = L%bsf(:,k)/are
    call boundary_ghost( ib, n(1), n(2), n(3), L%bq(:,k), L%bT(k), q(:,a), qg )
    call inviscid_flux( q(:,a), qg, L%bsf(1,k), L%bsf(2,k), L%bsf(3,k), flux, smax, smax_pc )
    if ( viscous ) then
      ! face state 0.5 (interior + ghost) at the normal distance bdn
      qf = 0.5_dp*( q(:,a) + qg )
      Tg = temperature( qg(1), qg(5) )
      mutb = L%mut(a)
      if ( bctype(ib) == 'wall' ) then
        mutb = 0.0_dp
        if ( isothermal(ib) ) Tg = 2.0_dp*L%bT(k) - tc(a)   ! face temperature = wall temperature
      endif
      call thin_layer( q(:,a), tc(a), qf, 0.5_dp*(tc(a)+Tg), are, L%bdn(k), mutb, fvis, nu )
      flux = flux - fvis
      smax = smax + nu/L%bdn(k)
      smax_pc = smax_pc + nu/L%bdn(k)
    endif
    r(:,a) = r(:,a) - flux
    L%specrad(a) = L%specrad(a) + smax*are
    L%specrad_pc(a) = L%specrad_pc(a) + smax_pc*are
  enddo

end subroutine


subroutine thin_layer(qa, ta, qb, tb, are, d, mut, fvis, nu)
!
! Thin-layer viscous flux between the states a and b at distance d through a face of area are:
! [0, mu dU/d, mu d(|U|^2/2)/d + k dT/d] * are;  nu = effective kinematic viscosity for the time step.
!
  implicit none
  real(dp), intent(in) :: qa(nvar), ta, qb(nvar), tb, are, d, mut
  real(dp), intent(out) :: fvis(nvar), nu
  real(dp) :: mu, kc, c

  mu = dynamic_viscosity( 0.5_dp*(ta+tb) )
  kc = thermal_conductivity( mu )
  mu = mu + mut
  kc = kc + mut*cp_gas/Pr_t
  c = are/d
  fvis(1) = 0.0_dp
  fvis(2:4) = mu*c*( qb(2:4) - qa(2:4) )
  fvis(5) = mu*c*0.5_dp*( sum(qb(2:4)**2) - sum(qa(2:4)**2) ) + kc*c*( tb - ta )
  nu = max( 4.0_dp/3.0_dp, gamma*kc/(mu*cp_gas) )*mu/( 0.5_dp*(qa(1)+qb(1)) )

end subroutine

end module dbns_multigrid
