module dbns_time
!
! Purpose:
!   Explicit time integration of  d(con)/dt = R(con)/vol  for the density-based solver.
!
! Description:
!   time_scheme = 'euler' : forward Euler
!                 'rk2'   : SSP RK2 (Heun)
!                 'rk3'   : SSP RK3 of Shu & Osher (1988), TVD under CFL <= 1
!                 'rk4'   : classical 4-stage Runge-Kutta (not SSP)
!   The time step is global (time-accurate): dt = cfl * min_P vol_P / (1/2 sum_f lambda_f |S_f|),
!   where lambda_f = |u_n|+c (+ 2 nu_eff/d for Navier-Stokes). With the factor 1/2 'cfl' is the usual
!   1D Courant number (on a uniform 1D mesh dt = cfl*dx/(|u|+c)); in 2D/3D the directional numbers add up.
!   The face spectral radii are accumulated during the first residual evaluation of the step,
!   so the time step does not need a separate face loop.
!
use types
use geometry, only: numCells, vol
use dbns_parameters
use dbns_fields, only: con, con0, conk, res, specrad
use dbns_residual, only: compute_residual

implicit none

private

public :: advance_one_step, stable_time_step

contains


real(dp) function stable_time_step()
!
! Global explicit time step from the spectral radii of the last residual evaluation.
!
  implicit none
  integer :: inp

  if ( dt_fixed > 0.0_dp ) then
    stable_time_step = dt_fixed
    return
  endif

  stable_time_step = huge(1.0_dp)
  do inp = 1, numCells
    if ( specrad(inp) > 0.0_dp ) then
      stable_time_step = min( stable_time_step, cfl*vol(inp)/(0.5_dp*specrad(inp)) )
    endif
  enddo

end function


subroutine advance_one_step(dt, dt_max)
!
! Advances con by one time step. dt is computed here (CFL-based, clipped to dt_max) and returned.
!
  implicit none
  real(dp), intent(out) :: dt
  real(dp), intent(in)  :: dt_max

  integer :: inp

  con0 = con

  ! Stage 1 residual at time level n also provides the time step
  call compute_residual
  dt = min( stable_time_step(), dt_max )

  select case ( time_scheme )

  !--------------------------------------------------------------------------
  ! Forward Euler:
  !
  !   U^{n+1} = U^n + dt * RHS(U^n)
  !--------------------------------------------------------------------------
  case ( 'euler' )

    do inp = 1, numCells
      con(:,inp) = con0(:,inp) + dt/vol(inp)*res(:,inp)
    enddo

  !--------------------------------------------------------------------------
  ! 2nd-order explicit Runge-Kutta:
  !
  !   U1      = U^n + dt RHS(U^n)
  !   U^{n+1} = 0.5 (U^n + U1 + dt RHS(U1))
  !--------------------------------------------------------------------------
  case ( 'rk2' )

    do inp = 1, numCells
      con(:,inp) = con0(:,inp) + dt/vol(inp)*res(:,inp)
    enddo
    call compute_residual
    do inp = 1, numCells
      con(:,inp) = 0.5_dp*( con0(:,inp) + con(:,inp) + dt/vol(inp)*res(:,inp) )
    enddo

  !--------------------------------------------------------------------------
  ! 3rd-order TVD Runge-Kutta, SSPRK3:
  !
  !   U1 = U^n + dt RHS(U^n)
  !
  !   U2 = 3/4 U^n + 1/4 U1 + 1/4 dt RHS(U1)
  !
  !   U^{n+1} = 1/3 U^n + 2/3 U2 + 2/3 dt RHS(U2)
  !--------------------------------------------------------------------------
  case ( 'rk3' )

    do inp = 1, numCells
      con(:,inp) = con0(:,inp) + dt/vol(inp)*res(:,inp)
    enddo
    call compute_residual
    do inp = 1, numCells
      con(:,inp) = 0.75_dp*con0(:,inp) + 0.25_dp*( con(:,inp) + dt/vol(inp)*res(:,inp) )
    enddo
    call compute_residual
    do inp = 1, numCells
      con(:,inp) = 1.0_dp/3.0_dp*con0(:,inp) + 2.0_dp/3.0_dp*( con(:,inp) + dt/vol(inp)*res(:,inp) )
    enddo

  !--------------------------------------------------------------------------
  ! Classic 4th-order Runge-Kutta.
  !--------------------------------------------------------------------------
  case ( 'rk4' )

    ! k1
    do inp = 1, numCells
      conk(:,inp) = res(:,inp)
      con(:,inp)  = con0(:,inp) + 0.5_dp*dt/vol(inp)*res(:,inp)
    enddo
    ! k2
    call compute_residual
    do inp = 1, numCells
      conk(:,inp) = conk(:,inp) + 2.0_dp*res(:,inp)
      con(:,inp)  = con0(:,inp) + 0.5_dp*dt/vol(inp)*res(:,inp)
    enddo
    ! k3
    call compute_residual
    do inp = 1, numCells
      conk(:,inp) = conk(:,inp) + 2.0_dp*res(:,inp)
      con(:,inp)  = con0(:,inp) + dt/vol(inp)*res(:,inp)
    enddo
    ! k4
    call compute_residual
    do inp = 1, numCells
      con(:,inp) = con0(:,inp) + dt/(6.0_dp*vol(inp))*( conk(:,inp) + res(:,inp) )
    enddo

  end select

end subroutine

end module dbns_time
