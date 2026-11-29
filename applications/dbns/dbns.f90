program dbns
!
! Purpose:
!   dbns - Density-Based Navier-Stokes solver for compressible flows, explicit in time.
!   A freeCappuccino application (applications/dbns).
!
! Description:
!   Cell-centred finite volumes on arbitrary polyhedral meshes in the freeCappuccino native format.
!   One time step is the classical  reconstruction - fluxes - evolution  cycle:
!     reconstruction : limited linear (MUSCL) reconstruction of the primitive variables [den,u,v,w,p]
!                      with freeCappuccino gradients (Gauss / least squares) and limiters,
!     fluxes         : approximate Riemann solvers (Roe, HLLC, AUSM+, Rusanov) + optional viscous fluxes,
!                      boundary conditions through ghost states stored in the boundary part of the field arrays,
!     evolution      : explicit Runge-Kutta (Euler, RK2, SSP-RK3, RK4) with a global CFL time step.
!
!   Usage (in a case directory with polyMesh/ and 0/U, 0/p, 0/T):
!     dbns <input.nml>
!
!   See examples/dbns/README.md, TECHNICAL_DESCRIPTION.md and QUICK_REFERENCE.md.
!
!  Author:
!    freeCappuccino contributors, port of the 'dbns3d' explicit density-based solver.
!
use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
use types
use geometry
use sparse_matrix, only: create_CSR_matrix
use gradients, only: lstsq, lstsq_qr, lstsq_dm, lstsq_fw, gauss, node_gauss, limiter, create_lsq_grad_matrix
use field_initialization, only: initialize_vector_field, initialize_scalar_field
use dbns_parameters
use dbns_physics
use dbns_fields
use dbns_residual, only: update_primitive_fields
use dbns_time, only: advance_one_step
use dbns_output

implicit none

integer :: itime, iwt
real(dp) :: time, dt, dt_max
logical :: write_now
integer :: ilast_write
real(dp) :: cpu0, cpu1

!
! > Input, mesh, sparsity pattern (needed by the fC limiters), gradient matrices
!
write(*,'(a)') ' '
write(*,'(a)') '  dbns - density-based compressible flow solver (freeCappuccino application)'
write(*,'(a)') ' '

call read_dbns_input

call read_mesh

call create_CSR_matrix

gauss = .false.; lstsq = .false.; lstsq_qr = .false.; lstsq_dm = .false.; lstsq_fw = .false.; node_gauss = .false.
limiter = 'none'
select case ( gradient_scheme )
  case ( 'lsq' )
    lstsq = .true.
  case ( 'wlsq' )
    lstsq_dm = .true.
  case default
    gauss = .true.
end select
call create_lsq_grad_matrix

call allocate_dbns_fields

call initialize_dbns

!
! > Time loop
!
time = 0.0_dp
itime = 0
iwt = 1

call update_primitive_fields
call open_monitor
call clear_samples
call write_solution( itime, time )
ilast_write = itime
if ( sample_interval > 0 ) call write_samples( time )

call cpu_time( cpu0 )

time_loop: do while ( time < t_end*(1.0_dp-1e-12_dp) .and. itime < max_steps )

  ! Largest step that does not overshoot the end time or the next output time
  dt_max = t_end - time
  if ( iwt <= nwrite_times ) dt_max = min( dt_max, write_times(iwt) - time )

  call advance_one_step( dt, dt_max )

  time = time + dt
  itime = itime + 1

  if ( any( ieee_is_nan(con) ) ) then
    write(*,'(a,i0,a,es12.5)') '  dbns: NaN in the solution at step ', itime, ', t = ', time
    call update_primitive_fields
    call write_solution( itime, time )
    stop
  endif

  call update_primitive_fields

  if ( mod(itime, max(monitor_interval,1)) == 0 ) call write_monitor( itime, time, dt )

  write_now = .false.
  if ( iwt <= nwrite_times ) then
    if ( time >= write_times(iwt)*(1.0_dp-1e-12_dp) ) then
      write_now = .true.
      iwt = iwt + 1
    endif
  endif
  if ( write_interval > 0 ) then
    if ( mod(itime, write_interval) == 0 ) write_now = .true.
  endif
  if ( write_now ) then
    call write_solution( itime, time )
    ilast_write = itime
  endif

  if ( sample_interval > 0 ) then
    if ( mod(itime, sample_interval) == 0 ) call write_samples( time )
  endif

enddo time_loop

call cpu_time( cpu1 )

call write_monitor( itime, time, dt )
if ( ilast_write /= itime ) call write_solution( itime, time )

write(*,'(a)') ' '
write(*,'(a,i0,a,es14.6)') '  dbns: finished, steps = ', itime, ', t = ', time
write(*,'(a,f12.2,a,es11.4,a)') '  CPU time = ', cpu1-cpu0, ' s  (', (cpu1-cpu0)/max(itime,1)/numCells*1e6, &
                                ' us per cell per step)'
write(*,'(a)') ' '

contains


subroutine initialize_dbns
!
! Initial and reference boundary fields from 0/U, 0/p and 0/T (fC field_initialization module):
! internalField  -> initial state (uniform or nonuniform list),
! boundaryField  -> reference states of the boundary conditions (Dirichlet values; Neumann zeroGradient copies
!                   the initial interior value). den = p/(Rgas*T).
! A 'wall' patch with Dirichlet T is isothermal (Navier-Stokes only).
!
  implicit none

  integer :: inp, ib, i, iface, ijp, ijb

  call initialize_vector_field( u, v, w, dUdxi, 1, 'U' )
  call initialize_scalar_field( p, dPdxi, 4, 'p' )
  call initialize_scalar_field( T, dTdxi, 7, 'T' )

  do ib = 1, numBoundaries
    isothermal(ib) = ( bctype(ib) == 'wall' .and. bcDFraction(7,ib) > 0.5_dp )
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      ! Boundary entries that were not given in 0/ take the value of the owner cell
      if ( p(ijb) <= 0.0_dp ) p(ijb) = p(ijp)
      if ( T(ijb) <= 0.0_dp ) T(ijb) = T(ijp)
    enddo
  enddo

  do inp = 1, numTotal
    if ( p(inp) <= 0.0_dp .or. T(inp) <= 0.0_dp ) then
      write(*,'(a,i0)') '  dbns: non-positive initial p or T at position ', inp
      stop
    endif
    den(inp) = p(inp)/( Rgas*T(inp) )
  enddo

  do i = 1, numBoundaryFaces
    ijb = numCells + i
    qbnd(:,i) = fields_to_prim(ijb)
    Tbnd(i) = T(ijb)
  enddo

  do inp = 1, numCells
    con(:,inp) = con_from_prim( fields_to_prim(inp) )
  enddo

  write(*,'(a)') ' '
  write(*,'(a)') '  Boundary conditions (bcname, bctype):'
  do ib = 1, numBoundaries
    if ( isothermal(ib) .and. viscous ) then
      write(*,'(4x,a,1x,a,a)') bcname(ib), bctype(ib), ' (isothermal)'
    else
      write(*,'(4x,a,1x,a)') bcname(ib), bctype(ib)
    endif
  enddo
  write(*,'(a)') ' '

end subroutine

end program dbns
