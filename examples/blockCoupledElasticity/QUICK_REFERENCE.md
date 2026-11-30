# elasticity - quick reference

## Build / run
```sh
make execut=bin/elasticity makefile_dir=applications/blockCoupledElasticity BUILD_DIR=build-elasticity
cd <case> && <repo>/bin/elasticity [input.nml]          # default input file: elasticity.nml
```
Case: `polyMesh/{points,faces,owner,neighbour,boundary,size}` (native format) and the namelist. `polyMesh/cells` (VTK cell type +
0-based node list per cell) is needed only for `vtk/elasticity.vtu`. No `0/` directory.

## Namelist `&elasticity_input` (defaults in brackets)
| group | parameter | meaning |
|-------|-----------|---------|
| case | `title` ['elasticity'] | |
| material | `E_young` [200e9], `nu_poisson` [0.3] | uniform isotropic material, Pa |
| | `plane_stress` [F] | T: plane-stress lambda (use with symmetry/empty front and back) |
| | `body_force(3)` [0] | N/m3, e.g. `0, 0, -77000` |
| BCs | `bc_patch(i)`, `bc_type(i)`, `bc_value(1:3,i)`, `bc_linear(i)` [i = 1..30] | by patch name of `polyMesh/boundary` |
| test | `linear_u0(3)`, `linear_G(9)` [0] | linear field u_i = u0_i + G_ij x_j, G row by row (G11 G12 G13 G21 ...) |
| | `check_linear_field` [F] | print the error with respect to that field |
| discretisation | `pc_weighting` ['arithmetic' \| 'inverse_distance' \| 'inverse_distance_sq'] | weights of point-cell neighbours in the nodal least squares |
| | `nonorth_correction` [T] | implicit non-orthogonal correction (F: orthogonal approximation) |
| solver | `linear_solver` ['bicgstab' \| 'gmres' \| 'amg' \| 'direct'] | `amg`: FGMRES + 3x3 block algebraic multigrid (slender bodies); `direct`: dense LU, at most 9000 unknowns |
| | `preconditioner` ['ilu0' \| 'jacobi' \| 'none'] | 3x3 block ILU(0) / block Jacobi |
| | `solver_tol` [1e-10], `solver_tol_abs` [1e-30], `solver_maxit` [2000], `gmres_restart` [40] | residual of the block-diagonally scaled system, relative to the right hand side |
| multigrid | `amg_strength` [0.25], `amg_smooth` ['ilu0' \| 'gs'], `amg_cycle_type` [2: W, 1: V], `amg_sweeps` [1], `amg_overcorr` [1.0], `amg_coarse_rows` [16], `amg_restart` [100] | only for `linear_solver = 'amg'`; `preconditioner` is ignored then |
| output | `write_vtk` [T] | `vtk/elasticity.vtu` |
| | `sample_patches(10)` [none] | `sample_<patch>.dat` |

## Boundary conditions (`bc_type`)
| `bc_type` | `bc_value` | equation of the boundary-face unknown |
|-----------|------------|----------------------------------------|
| `displacement` | U_b [m] | u_b = U_b, Eq. (17) |
| `traction` | T_b [Pa] | F_b(u) = T_b abs(S_b), Eq. (18) |
| `pressure` | (p, -, -) [Pa] | traction T_b = -p n (n outward from the body), positive p compresses |
| `symmetry` | - | (nn) u_b = 0 and zero tangential traction, Eqs. (20), (21) |
| `free` | - | traction-free (default for every patch that is not listed) |

`empty` and `symmetry` patches of `polyMesh/boundary` that are not listed become `symmetry`: a 2-D mesh with `empty` front and back
is a **plane strain** problem (or plane stress with `plane_stress = .true.`). With `bc_linear(i) = .true.` a `displacement` patch takes
u_b = u0 + G x_b and a `traction` patch the exact traction n.sigma(G) of the linear field (patch test). `periodic` is not supported.

## Output
| file | contents |
|------|----------|
| `vtk/elasticity.vtu` | point data U (interpolated to the nodes); cell data sigma_xx, sigma_yy, sigma_zz, sigma_xy, sigma_yz, sigma_xz, vonMises |
| `vtk/elasticity.dat` | per cell, full precision: `x y z ux uy uz sxx syy szz sxy syz sxz vonMises` |
| `monitor_elasticity` | unknowns, solver, preconditioner, iterations, relative residual, converged, solver time |
| `patch_forces.dat` | `patch area Fx Fy Fz`: force on the body through each patch (reaction for `displacement`) |
| `sample_<patch>.dat` | `xf yf zf ux uy uz` of the boundary faces of the listed patches |
| stdout | material, BC table, solver summary, max displacement and von Mises stress, global equilibrium error, patch-test errors |

## Example namelist (plane-strain cantilever, tip traction)
```fortran
&elasticity_input
  title = 'cantilever'
  E_young = 200e9   nu_poisson = 0.3
  bc_patch(1) = 'left'   bc_type(1) = 'displacement'   bc_value(1:3,1) = 0, 0, 0
  bc_patch(2) = 'right'  bc_type(2) = 'traction'       bc_value(1:3,2) = 0, 1e6, 0
  sample_patches(1) = 'right'                    ! top / bottom: free, front / back (empty): plane strain
  linear_solver = 'amg'  solver_tol = 1e-9
/
```

## Typical problems
| message / symptom | cause |
|-------------------|-------|
| `converged = F`, residual stagnates | slender body with ILU(0): use `linear_solver = 'amg'` (or `direct` for small cases); `solver_tol` below 1e-10 can be out of reach for an ill-conditioned system |
| `singular matrix in the direct solver` / huge displacements | one cell layer of an orthogonal hexahedral 2-D mesh with symmetry on both sides, free ends: use two layers (`mkcase.py --nz 2`) |
| `patch ... not in polyMesh/boundary` | name in the namelist differs from the mesh |
| `periodic patches are not supported` | mesh has a periodic pair |
| patch test error 1e-1 | faces not planar, or `nonorth_correction = F` |
