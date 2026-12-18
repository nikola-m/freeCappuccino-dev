program dbmf
!
! Purpose:
!   dbmf - Density-Based Multi-Fluid solver: compressible flow of two gases (or stiffened-gas fluids) separated by a
!   diffuse interface, e.g. shock-wave / helium-bubble interaction and the Richtmyer-Meshkov instability.
!   A freeCappuccino application (applications/dbmf).
!
! Description:
!   Cell-centred finite volumes on arbitrary polyhedral meshes in the freeCappuccino native format, for the
!   five-equation model of Allaire, Clerc & Kokh (2002) written in the quasi-conservative form of Abgrall (1996):
!   mixture density, momentum, total energy, mass of fluid 1 (den*Y) and the volume fraction alpha of fluid 1, with the
!   mixture stiffened-gas equation of state. One time step is the classical reconstruction - fluxes - evolution cycle:
!     reconstruction : limited linear (MUSCL) reconstruction of the primitive variables [den,u,v,w,p,Y,alpha]
!                      with freeCappuccino gradients (Gauss / least squares) and limiters; optional THINC
!                      sharpening of alpha,
!     fluxes         : HLLC (or Rusanov) approximate Riemann solver with the contact-consistent flux of alpha and the
!                      term alpha div(U) (pressure equilibrium across material interfaces is preserved),
!                      optional viscous fluxes with Sutherland + Wilke mixture transport,
!                      boundary conditions through ghost states stored in the boundary part of the field arrays,
!     evolution      : explicit Runge-Kutta (Euler, RK2, SSP-RK3, RK4) with a global CFL time step.
!   Restart files, VTU/ParaView output (alpha, Y, schlieren, vorticity), monitor file with integral quantities.
!
!   Usage (in a case directory with polyMesh/ and 0/U, 0/p, 0/T, 0/alpha):
!     dbmf <input.nml>
!
!   See examples/dbmf/README.md, TECHNICAL-DESCRIPTION.md and QUICK-REFERENCE.md.
!
use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
use types
use geometry
use gradients, only: lstsq, lstsq_qr, lstsq_dm, lstsq_fw, gauss, node_gauss, limiter, create_lsq_grad_matrix
use field_initialization, only: initialize_vector_field, initialize_scalar_field
use mpi_module, only: setup_process_connectivity
use dbmf_parameters
use dbmf_physics
use dbmf_fields
use dbmf_residual, only: update_primitive_fields
use dbmf_time, only: advance_one_step
use dbmf_output

implicit none

integer :: itime, iwt
real(dp) :: time, dt, dt_max
logical :: write_now
integer :: ilast_write
real(dp) :: cpu0, cpu1
integer :: istart

!
! > Input, mesh, gradient matrices (no sparse matrix pattern: the limiters are face based)
!
write(*,'(a)') ' '
write(*,'(a)') '  dbmf - density-based multifluid compressible flow solver (freeCappuccino application)'
write(*,'(a)') ' '

call read_dbmf_input

call init_physics

call read_mesh

! Serial run: sets up the (empty) 'process' patch flags that the fC gradient routines look at
call setup_process_connectivity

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

call allocate_dbmf_fields

call initialize_dbmf

!
! > Time loop
!
time = 0.0_dp
itime = 0

if ( restart ) call read_restart( itime, time )
istart = itime

! First output time after the start time
iwt = 1
do while ( iwt <= nwrite_times )
  if ( write_times(iwt) > time*(1.0_dp+1e-12_dp) ) exit
  iwt = iwt + 1
enddo

call update_primitive_fields
call open_monitor
if ( .not. restart ) then
  call clear_samples
  con0 = con
  call write_solution( itime, time )
  if ( sample_interval > 0 ) call write_samples( time )
endif
ilast_write = itime

call cpu_time( cpu0 )

time_loop: do

  if ( time >= t_end*(1.0_dp-1e-12_dp) .or. itime >= max_steps ) exit time_loop

  ! Largest step that does not overshoot the end time or the next output time
  dt_max = t_end - time
  if ( iwt <= nwrite_times ) dt_max = min( dt_max, write_times(iwt) - time )

  call advance_one_step( dt, dt_max )

  time = time + dt
  itime = itime + 1

  if ( any( ieee_is_nan(con) ) ) then
    write(*,'(a,i0,a,es12.5)') '  dbmf: NaN in the solution at step ', itime, ', t = ', time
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
    call write_restart( itime, time )
    ilast_write = itime
  endif

  if ( sample_interval > 0 ) then
    if ( mod(itime, sample_interval) == 0 ) call write_samples( time )
  endif

enddo time_loop

call cpu_time( cpu1 )

if ( itime > istart ) call write_monitor( itime, time, dt )
if ( ilast_write /= itime ) then
  call write_solution( itime, time )
  call write_restart( itime, time )
endif

write(*,'(a)') ' '
write(*,'(a,i0,a,es14.6)') '  dbmf: finished, steps = ', itime, ', t = ', time
write(*,'(a,f12.2,a,es11.4,a)') '  CPU time = ', cpu1-cpu0, ' s  (', (cpu1-cpu0)/max(itime-istart,1)/numCells*1e6, &
                                ' us per cell per step)'
write(*,'(a)') ' '

contains


subroutine initialize_dbmf
!
! Initial and reference boundary fields from 0/U, 0/p, 0/T and 0/alpha (fC field_initialization module):
! internalField  -> initial state (uniform or nonuniform list),
! boundaryField  -> reference states of the boundary conditions (Dirichlet values; Neumann zeroGradient copies
!                   the initial interior value).
! alpha is the volume fraction of fluid 1 (e.g. helium). The two fluids are initially in thermal and mechanical
! equilibrium at (p, T): den = [alpha (p+pinf1)/R1 + (1-alpha)(p+pinf2)/R2]/T and Y = alpha den1/den.
! A 'wall' patch with Dirichlet T is isothermal (Navier-Stokes only).
!
  implicit none

  integer :: inp, ib, i, iface, ijp, ijb

  call initialize_vector_field( u, v, w, dUdxi, 1, 'U' )
  call initialize_scalar_field( p, dPdxi, 4, 'p' )
  call initialize_scalar_field( T, dTdxi, 7, 'T' )
  call initialize_scalar_field( alf, dAdxi, 9, 'alpha' )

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
      write(*,'(a,i0)') '  dbmf: non-positive initial p or T at position ', inp
      stop
    endif
    alf(inp) = min( max( alf(inp), 0.0_dp ), 1.0_dp )
    den(inp) = density_from_pTa( p(inp), T(inp), alf(inp) )
    Ym(inp)  = massfraction_from_pTa( p(inp), T(inp), alf(inp) )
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

end program dbmf
