module dbns_dualtime
!
! Purpose:
!   Dual time stepping (time-accurate, implicit in physical time) and steady pseudo-time iterations,
!   with optional low-Mach preconditioning. Port of mod_dual_time / mod_preconditioning of dbns3d.
!
! Description:
!   Physical time ('dual'): the BDF discretisation of  d(con)/dt = R(con)/vol  is
!
!       G(con) = R(con)/vol - ( a0 con + a1 con^n + a2 con^(n-1) )/dt = 0,
!
!   with variable-step BDF2 (w = dt/dt_old):  a0 = (1+2w)/(1+w), a1 = -(1+w), a2 = w^2/(1+w),
!   or BDF1 (a0 = 1, a1 = -1, a2 = 0; always for the first step). 
!
!   The nonlinear system is solved by marching
!
!       d(con)/dtau = P G(con)
!
!   in pseudo time with the 4-stage scheme (Jameson), alpha = 1/4, 1/3, 1/2, 1, and the point-implicit
!   treatment of the physical-time term (Melson, Sanetrik & Atkins 1993):
!
!       con^(k) = con^(0) + alpha_k dtau* P [ R(con^(k-1))/vol - (a0 con^(0) + a1 con^n + a2 con^(n-1))/dt ],
!
!       dtau* = dtau / (1 + alpha_k a0 dtau/dt),
!
!   which keeps the pseudo-time scheme stable for dtau >> dt. 'steady' is the same without the BDF term (a0 = 0).
!
!   The pseudo time step is local (per cell, local_dtau = T) or global:
!
!       dtau = pseudo_cfl * vol / (1/2 sum_f lambda_f |S_f|),
!
!   lambda_f = |u_n|+c, or the preconditioned signal speed when preconditioning is on.
!
!   Low-Mach preconditioning (rank-one pressure scaling, dbns3d):
!
!       P G = G + (M_r^2 - 1) r (l . G),   
!       l = dp/dcon,  
!       r = dcon/dp at constant entropy and velocity,
!       M_r = min(1, max(|u|/c, mach_floor, L_ref/(pi dt c))),
!
!   L_ref = unsteady_lref (default: largest extent of the domain, 0: no bound); 
!
!   The last bound (dual time only) is the unsteady preconditioning of Venkateswaran & Merkle (AIAA 95-0078): 
!   For physical steps shorter than the acoustic transit time the preconditioner is switched off gradually, 
!   otherwise the sub-iterations stall.
!
!   In the (p, u, s) variables this multiplies only the pressure equation of the pseudo-time system by M_r^2,
!   so the acoustic speed of the pseudo-time system becomes O(|u|) (Turkel 1987; Weiss & Smith 1995):
!   all waves have similar speeds and the pseudo-time iterations converge independently of the Mach number.
!
!   P is nonsingular, so the converged solution (G = 0) does not depend on it. 
!
!   The ACCURACY at low Mach number is a property of the spatial discretisation: use flux_scheme = 'ausm+up' or lowmach_fix = T.
!
use types
use geometry, only: numCells, vol, xc, yc, zc
use dbns_parameters
use dbns_fields, only: con, con0, conk, con_nm1, gres, res, specrad, specrad_pc, mu_t
use dbns_residual, only: compute_residual
use dbns_turbulence, only: turb_stage, turb_new_step, turb_finish_step
use dbns_lines, only: fine_lines, line_prepare, line_stage
use mpi_module, only: par_sum, par_min, par_max

implicit none

private

real(dp) :: dt_old = 0.0_dp   ! previous physical time step (variable-step BDF2)
integer  :: npos_fix = 0       ! cell-stage updates rejected by positivity_fix since the last monitor line
integer  :: nold = 0          ! 1 when con_nm1 holds a valid time level n-1

public :: dt_old, nold, npos_fix
public :: advance_dual_step, steady_iteration, precondition, precondition_state
public :: dual_step_setup, dual_step_finish, pseudo_time_step, fine_operator, residual_norm

contains


subroutine advance_dual_step(dt, dt_max, ninner, rnorm0, rnorm)
!
! One physical time step of size dt = min(dt_fixed, dt_max) with pseudo-time sub-iterations.
! ninner - pseudo-time iterations used, rnorm0/rnorm - RMS of G at the first/last iteration.
!
  implicit none
  real(dp), intent(out) :: dt
  real(dp), intent(in)  :: dt_max
  integer,  intent(out) :: ninner
  real(dp), intent(out) :: rnorm0, rnorm

  real(dp) :: a0, a1, a2
  integer :: k

  dt = min( dt_fixed, dt_max )

  call dual_step_setup( dt, a0, a1, a2 )

  con0 = con                     ! time level n (initial guess for n+1)

  rnorm0 = 0.0_dp
  ninner = 0
  do k = 1, max( inner_iterations, 1 )
    call pseudo_time_step( a0, a1, a2, dt, rnorm )
    ninner = k
    if ( k == 1 ) rnorm0 = max( rnorm, tiny(1.0_dp) )
    if ( k > 1 .and. rnorm <= inner_tolerance*rnorm0 ) exit
  enddo

  call dual_step_finish( dt )

end subroutine


subroutine dual_step_setup(dt, a0, a1, a2)
!
! BDF coefficients of the physical step dt and the unsteady bound of the preconditioner.
!
  implicit none
  real(dp), intent(in)  :: dt
  real(dp), intent(out) :: a0, a1, a2

  real(dp) :: om
  real(dp), save :: lref = 0.0_dp

  ! Unsteady preconditioning: the reference velocity is not allowed below L_ref/(pi dt)
  if ( lref <= 0.0_dp ) then
    if ( unsteady_lref < 0.0_dp ) then
      lref = max( par_max(maxval(xc(1:numCells)))-par_min(minval(xc(1:numCells))), &
                  par_max(maxval(yc(1:numCells)))-par_min(minval(yc(1:numCells))), &
                  par_max(maxval(zc(1:numCells)))-par_min(minval(zc(1:numCells))) )
    else
      lref = unsteady_lref
    endif
  endif
  u_unsteady = lref/( 3.14159265358979_dp*dt )

  if ( bdf_order >= 2 .and. nold == 1 .and. dt_old > 0.0_dp ) then
    om = dt/dt_old
    a0 = (1.0_dp + 2.0_dp*om)/(1.0_dp + om)
    a1 = -(1.0_dp + om)
    a2 = om**2/(1.0_dp + om)
  else
    a0 = 1.0_dp; a1 = -1.0_dp; a2 = 0.0_dp
  endif

  if ( turbulent ) call turb_new_step

end subroutine


subroutine dual_step_finish(dt)
! Shift the time levels after a converged physical step (con0 holds level n).
  implicit none
  real(dp), intent(in) :: dt
  if ( turbulent ) call turb_finish_step
  con_nm1 = con0
  dt_old = dt
  nold = 1
end subroutine


subroutine fine_operator(a0, a1, a2, dt, g)
!
! g = G(con) = R(con)/vol - (a0 con + a1 con0 + a2 con_nm1)/dt on the fine mesh (second-order residual);
! a0 = 0: steady operator R/vol. Used by the multigrid for the restriction of the residual.
!
  implicit none
  real(dp), intent(in)  :: a0, a1, a2, dt
  real(dp), intent(out) :: g(nvar,numCells)
  integer :: inp

  call compute_residual
  do inp = 1, numCells
    g(:,inp) = res(:,inp)/vol(inp)
    if ( a0 /= 0.0_dp ) g(:,inp) = g(:,inp) - ( a0*con(:,inp) + a1*con0(:,inp) + a2*con_nm1(:,inp) )/dt
  enddo

end subroutine


real(dp) function residual_norm(n, conv, g)
!
! RMS over cells of the residual, each equation scaled by the cell state (den, den*c, den*E): dimensionless.
! Global (all processes) in a parallel run.
!
  implicit none
  integer,  intent(in) :: n
  real(dp), intent(in) :: conv(nvar,n), g(nvar,n)
  integer :: inp
  real(dp) :: ssum, dsc

  ssum = 0.0_dp
  do inp = 1, n
    dsc = conv(1,inp)*sqrt( gamma*(gamma-1.0_dp)*( conv(5,inp)/conv(1,inp) &
          - 0.5_dp*sum( conv(2:4,inp)**2 )/conv(1,inp)**2 ) )
    ssum = ssum + ( g(1,inp)/conv(1,inp) )**2 + sum( g(2:4,inp)**2 )/dsc**2 + ( g(5,inp)/conv(5,inp) )**2
  enddo
  residual_norm = sqrt( par_sum(ssum)/max(par_sum(n),1) )

end function


subroutine steady_iteration(rnorm)
!
! One pseudo-time iteration towards the steady state. rnorm = RMS of R/vol before the update.
!
  implicit none
  real(dp), intent(out) :: rnorm

  call pseudo_time_step( 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, rnorm )

end subroutine


subroutine pseudo_time_step(a0, a1, a2, dt, rnorm)
!
! 4-stage pseudo-time step for G(con) = R/vol - (a0 con + a1 con0 + a2 con_nm1)/dt.
!
  implicit none
  real(dp), intent(in)  :: a0, a1, a2, dt
  real(dp), intent(out) :: rnorm

  real(dp), parameter :: alpha(4) = [ 0.25_dp, 1.0_dp/3.0_dp, 0.5_dp, 1.0_dp ]
  real(dp), allocatable, save :: dtau(:), sdt(:), gsave(:,:)
  real(dp) :: dtau_min, fac
  integer :: inp, istage
  logical :: uselines

  if ( .not. allocated(dtau) ) allocate( dtau(numCells), sdt(numCells), gsave(nvar,numCells) )
  uselines = fine_lines%nlines > 0

  conk = con     ! con^(0) of the pseudo step

  do istage = 1, 4

    call compute_residual

    ! The a0 term is taken at con^(0) of the pseudo step (= conk) in every stage: together with the
    ! factor 1/(1 + alpha dtau a0/dt) below this is the point-implicit treatment of Melson et al.
    ! (con^(k) (1 + alpha dtau a0/dt) = con^(0) + alpha dtau [R(con^(k-1))/vol - (a0 con^(0) + a1 con^n
    !  + a2 con^(n-1))/dt]); at stage 1 con = conk and gres is the true residual G.
    do inp = 1, numCells
      gres(:,inp) = res(:,inp)/vol(inp)
      if ( a0 /= 0.0_dp ) gres(:,inp) = gres(:,inp) - ( a0*conk(:,inp) + a1*con0(:,inp) + a2*con_nm1(:,inp) )/dt
    enddo

    if ( istage == 1 ) then
      ! Pseudo time step from the spectral radii of the first stage
      do inp = 1, numCells
        if ( preconditioning ) then
          dtau(inp) = pseudo_cfl*vol(inp)/( 0.5_dp*max( specrad_pc(inp), tiny(1.0_dp) ) )
        else
          dtau(inp) = pseudo_cfl*vol(inp)/( 0.5_dp*max( specrad(inp), tiny(1.0_dp) ) )
        endif
      enddo
      if ( .not. local_dtau ) then
        dtau_min = par_min( minval( dtau ) )
        dtau = dtau_min
      endif
      ! Convergence measure: RMS of the unpreconditioned residual, each equation scaled by the cell state
      ! (den, den*c, den*E), so that the number is dimensionless and comparable between cases
      rnorm = residual_norm( numCells, con, gres )
      ! Line-implicit cells: larger pseudo time step (off-line faces only) and the block matrices
      if ( uselines ) call line_prepare( fine_lines, numCells, con, vol, a0, dt, mg_line_cfl, dtau, mu_t(1:numCells) )
    endif

    do inp = 1, numCells
      fac = alpha(istage)*dtau(inp)
      sdt(inp) = fac*a0/dt
    enddo

    if ( uselines ) gsave = gres

    ! k, omega: same stage, loosely coupled, with the mass fluxes of this residual evaluation
    if ( turbulent ) call turb_stage( istage, alpha(istage), dtau, a0, a1, a2, dt )

    if ( preconditioning ) call precondition( gres, sdt )

    do inp = 1, numCells
      fac = alpha(istage)*dtau(inp)/( 1.0_dp + sdt(inp) )
      con(:,inp) = conk(:,inp) + fac*gres(:,inp)
    enddo

    if ( uselines ) call line_stage( fine_lines, numCells, vol, alpha(istage), gsave, conk, con )

    if ( positivity_fix ) then
      do inp = 1, numCells
        if ( .not. admissible( con(:,inp) ) ) then
          con(:,inp) = conk(:,inp)
          npos_fix = npos_fix + 1
        endif
      enddo
    endif

  enddo

end subroutine


pure logical function admissible(wc)
! Positive density and internal energy.
  implicit none
  real(dp), intent(in) :: wc(nvar)
  admissible = .false.
  if ( .not. wc(1) > 0.0_dp ) return
  admissible = ( wc(5) - 0.5_dp*sum(wc(2:4)**2)/wc(1) > 0.0_dp )
end function


subroutine precondition(g, sdt)
! Preconditioning of the fine-mesh residual g with the state in con.
  implicit none
  real(dp), intent(inout) :: g(nvar,numCells)
  real(dp), intent(in) :: sdt(numCells)
  call precondition_state( numCells, con, g, sdt )
end subroutine


subroutine precondition_state(n, conv, g, sdt)
!
! g <- K_eff-preconditioned g for every cell (see the module header), state conv (n cells, any grid level).
! sdt = alpha dtau a0/dt of the point-implicit physical-time term (0 for steady). With the rank-one
! projector Pi = r l^T (l.r = 1) and P = I + (K-1) Pi, the point-implicit stage update
!   (I + s P) dcon = alpha dtau P G  gives  dcon = alpha dtau/(1+s) [ I + (K_eff-1) Pi ] G,
!   K_eff = K (1+s)/(1+s K),
! i.e. the same scalar factor 1/(1+s) as without preconditioning and a weaker preconditioner when the
! physical time step is small (s large): the physical-time term then damps the pressure mode at its
! full rate instead of a rate scaled by M_r^2 (which stalls the sub-iterations).
!
  implicit none
  integer,  intent(in) :: n
  real(dp), intent(in) :: conv(nvar,n)
  real(dp), intent(inout) :: g(nvar,n)
  real(dp), intent(in) :: sdt(n)

  integer :: inp
  real(dp) :: den, uu, vv, ww, ke, pp, c2, mr2, drdp, s, l(nvar), r(nvar)

  do inp = 1, n
    den = conv(1,inp)
    uu = conv(2,inp)/den
    vv = conv(3,inp)/den
    ww = conv(4,inp)/den
    ke = 0.5_dp*( uu**2 + vv**2 + ww**2 )
    pp = max( (gamma-1.0_dp)*( conv(5,inp) - den*ke ), 1.0e-14_dp )
    c2 = gamma*pp/den
    mr2 = min( 1.0_dp, max( 2.0_dp*ke/c2, mach_floor**2, u_unsteady**2/c2 ) )
    mr2 = mr2*( 1.0_dp + sdt(inp) )/( 1.0_dp + sdt(inp)*mr2 )

    ! l = dp/dcon
    l(1) = (gamma-1.0_dp)*ke
    l(2) = -(gamma-1.0_dp)*uu
    l(3) = -(gamma-1.0_dp)*vv
    l(4) = -(gamma-1.0_dp)*ww
    l(5) = (gamma-1.0_dp)
    ! r = dcon/dp, isentropic, frozen velocity
    drdp = 1.0_dp/c2
    r(1) = drdp
    r(2) = uu*drdp
    r(3) = vv*drdp
    r(4) = ww*drdp
    r(5) = 1.0_dp/(gamma-1.0_dp) + ke*drdp

    s = sum( l*g(:,inp) )
    g(:,inp) = g(:,inp) + (mr2 - 1.0_dp)*s*r
  enddo

end subroutine

end module dbns_dualtime
