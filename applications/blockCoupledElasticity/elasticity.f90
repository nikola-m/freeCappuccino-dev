program elasticity
!
! Purpose:
!   elasticity - block-coupled cell-centred finite volume solver for linear elasticity on unstructured meshes.
!   A freeCappuccino application (applications/blockCoupledElasticity).
!
! Description:
!   Implementation of the methodology of Cardiff, Tukovic, Jasak and Ivankovic, 'A block-coupled Finite Volume methodology
!   for linear elasticity and unstructured meshes', Computers and Structures 175 (2016) 100-122:
!     - the three displacement components are solved for simultaneously in one block-coupled linear system,
!       3x3 tensor coefficients, one block row per cell and one per boundary face (boundary-face values are unknowns),
!     - normal face derivatives: central differencing with the implicit over-relaxed non-orthogonal correction,
!     - tangential face derivatives: Finite Area method with least squares cell-centre-to-node interpolation, which
!       extends the implicit stencil to all cells and boundary faces sharing a node with the cell (point neighbours),
!     - boundary conditions as additional equations: displacement, traction (pressure), symmetry plane,
!     - block BiCGStab or GMRES with block ILU(0) preconditioning, or a dense direct solver for small cases.
!   Any cell shape of the freeCappuccino native mesh format (tetrahedra, hexahedra, prisms, polyhedra with up to nomax nodes
!   per face) is treated in the same way.
!
!   Usage (in a case directory with polyMesh/):
!     elasticity <input.nml>          (default input file: elasticity.nml)
!
!   See examples/blockCoupledElasticity/README.md, TECHNICAL_DOCUMENTATION.md and QUICK_REFERENCE.md.
!
use types
use geometry
use elast_parameters
use elast_stencil
use elast_fields
use elast_assembly
use elast_solver
use elast_post
use elast_output

implicit none

integer  :: niter, ic, imax
real(dp) :: relres, t_start, t_solve0, t_solve1, t_end, umag, umax
logical  :: converged

write(*,'(a)') ' '
write(*,'(a)') '  elasticity - block-coupled finite volume solver for linear elasticity (freeCappuccino application)'
write(*,'(a)') ' '

call cpu_time( t_start )

call read_elasticity_input

call read_mesh

!
! > Extended point-neighbour stencil and least squares nodal interpolation weights
!
call create_extended_stencil
call compute_point_weights( pc_weighting )

call allocate_elast_fields
call setup_boundary_conditions
call init_assembly

!
! > Assembly of the block-coupled system, Algorithms 1 and 2 and the boundary-condition equations
!
call assemble_system

!
! > Solution
!
call scale_by_block_diagonal( Amat, rhs )

call cpu_time( t_solve0 )
call solve_block_system( Amat, rhs, u, linear_solver, preconditioner, solver_tol, solver_tol_abs, solver_maxit, &
                         gmres_restart, niter, relres, converged )
call cpu_time( t_solve1 )

call write_monitor( niter, relres, converged, t_solve1 - t_solve0 )

if ( .not. converged ) write(*,'(a)') '  elasticity: WARNING - the linear solver did not converge to the requested tolerance.'

!
! > Post-processing and output
!
call compute_stress_fields

umax = 0.0_dp
imax = 1
do ic = 1, numCells
  umag = sqrt( sum( u(:,ic)**2 ) )
  if ( umag > umax ) then
    umax = umag
    imax = ic
  endif
enddo
write(*,'(a)') ' '
write(*,'(a,es14.6,a,3es12.4)') '  max |u| at cell centres = ', umax, ' m, at x = ', xc(imax), yc(imax), zc(imax)
write(*,'(a,es14.6,a)') '  max von Mises stress    = ', maxval(vonMises), ' Pa'

call compute_patch_forces

if ( check_linear_field ) call compare_with_linear_field

call write_solution
call write_samples

call cpu_time( t_end )

write(*,'(a)') ' '
write(*,'(a,f10.3,a)') '  elasticity: finished, total CPU time = ', t_end - t_start, ' s'
write(*,'(a)') ' '

end program elasticity
