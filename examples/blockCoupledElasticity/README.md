# elasticity - block-coupled finite volume solver for linear elasticity

Standalone freeCappuccino application (`applications/blockCoupledElasticity`) which implements the methodology of

> P. Cardiff, Z. Tukovic, H. Jasak, A. Ivankovic, *A block-coupled Finite Volume methodology for linear elasticity and
> unstructured meshes*, Computers and Structures 175 (2016) 100-122.

The three displacement components are solved for **simultaneously**: one 3x3 block per pair of coupled unknowns, a single block
sparse matrix, no segregated/outer iterations. The unknowns are the displacements of the cell centres **and** of the boundary-face
centres (Eq. 24 of the paper), so that displacement, traction and symmetry conditions are all equations of the same system.

* static, small-strain, isotropic Hooke's law, 3-D, plane strain and plane stress (2-D meshes with one or more cell layers)
* arbitrary polyhedral cells of the freeCappuccino native mesh format (faces with up to `nomax` = 6 nodes, planar)
* normal derivatives by central differencing, tangential derivatives by the Finite Area method with least squares nodal
  interpolation, implicit non-orthogonal correction, extended (point-neighbour) implicit stencil
* BCs: `displacement`, `traction`, `pressure`, `symmetry`, `free`
* solvers: BiCGStab or GMRES(m) with 3x3-block ILU(0) / block Jacobi preconditioners, **FGMRES preconditioned by an aggregation
  algebraic multigrid with 3x3 blocks** (`block_amg3`, for the cases where ILU(0) fails), dense LU for small cases
* output: ParaView `.vtu` (displacement as smooth point data, stress components and von Mises as cell data), full precision `.dat`, patch forces and equilibrium check,
  boundary-face samples, built-in patch test (exact linear field)

## Build and run
```sh
make execut=bin/elasticity makefile_dir=applications/blockCoupledElasticity BUILD_DIR=build-elasticity   # or ./Allmake
cd <case> && <repo>/bin/elasticity [input.nml]        # default input file: elasticity.nml
```
A case is a freeCappuccino native mesh (`polyMesh/{points,faces,owner,neighbour,boundary,size}`, plus `polyMesh/cells` for the
`.vtu` output) and one namelist `&elasticity_input`, see `QUICK_REFERENCE.md`. There is no `0/` directory: boundary
conditions are given in the namelist, by patch name.

## Examples in this folder
```sh
python3 mkcase.py patch      CASE --n 6 --seed 1          # linear field on perturbed tetrahedra (patch test)
python3 mkcase.py cantilever CASE --ny 4 --nz 2           # slender beam, 20 ny x ny x nz hexahedra (--tets: 6 tets per hex), AMG solver
python3 mkcase.py column     CASE --nz 20                 # confined column under gravity (--tets)
python3 mkcase.py cylinder   CASE --nr 20 --nt 40         # thick-walled cylinder, Lame solution
./run_validation.sh [bin/elasticity] [workdir] [--quick]  # all of them + comparison with the closed-form solutions
```
`common/fcmesh.py` writes the native mesh format (tetrahedra, hexahedra, prisms) and checks the mesh (closed cells, positive
volumes, no folded cells). `check.py` evaluates the results. Python 3 + numpy only.

## Validation (`run_validation.sh`, all numbers produced by this code, serial, about 25 s)

| case | what is checked | result |
|------|-----------------|--------|
| patch test, 384 and 1296 randomly perturbed tetrahedra (3 seeds), displacement + traction patches, non-symmetric gradient | linear field reproduced | `max abs(u-u_exact)/max abs(u_exact)` 2e-12 ... 6e-11, stress 3e-12 ... 7e-11 (solver tolerance 1e-12); the same test fails with 17 % error if the non-orthogonal correction is switched off |
| slender cantilever (Sec. 4.1 of the paper), plane strain, tip load 0.1 MN, analytical tip deflection 0.01456 m | tip deflection, 160 ... 5760 hexahedra (20 ny x ny x 2, ny = 2, 3, 4, 6, 8, 12), block AMG + FGMRES | error 10.08 / 4.96 / 2.89 / 1.31 / 0.73 / 0.31 % (tip 0.013092 ... 0.014516 m), observed order 1.75 / 1.88 / 1.95 / 2.03 / 2.15 |
| confined column under gravity, closed form | displacement, hexahedra and tetrahedra, 3 meshes each | max error 2.5e-3 / 6.3e-4 / 1.6e-4 (hex), order 2.00; tetrahedra order 1.98 / 1.93; lateral displacement 1e-21 (hex), 1e-10 (tets) |
| thick-walled cylinder under internal pressure (Lame), plane strain, quarter model, 50 ... 3200 hexahedra | L2 error of u_r | 1.9e-2 / 5.2e-3 / 1.3e-3 / 3.4e-4, order 1.87 / 1.94 / 1.97; BiCGStab+ILU(0) needs 42 / 55 / 93 / 151 iterations |
| the same with `plane_stress = .true.`, 800 cells | L2 error of u_r against the plane-stress Lame solution | 1.3e-3 |
| global equilibrium (every case) | sum of boundary forces + body force | 1e-13 relative |

Stresses are cell-centre values from the Gauss gradient. Their maximum-norm error is dominated by the cells next to the boundary and
converges with first order (cylinder, `sigma_r/p_i`: 0.16 / 0.079 / 0.039 / 0.019).

## Things to know (limitations and observations)

* **Slender 2-D beams and the linear solver.** BiCGStab and GMRES(40) with ILU(0) are poor on the slender cantilever (the paper
  used a direct solver for it): BiCGStab needs 423 / 1893 / 3406 / 3563 iterations on 160 / 360 / 640 / 1440 cells and does not
  converge on 2560 cells (relative residual 1e-3 after 5000 iterations), GMRES(40) stagnates. `linear_solver = 'amg'`
  (FGMRES(100) + one W-cycle of an aggregation multigrid with 3x3 blocks, ILU(0) smoother, `src/linearSolvers/block_amg3.f90`, the 3x3
  version of `block_amg.f90`) needs 49 / 56 / 59 / 83 / 100 iterations for 160 ... 2560 cells (0.02 s ... 0.6 s; BiCGStab: 0.2 s ... 15 s on
  160 ... 1440 cells) and 584 for 5760 cells (3 s), residual 1e-9. The iteration count still grows slowly with the mesh (plain
  aggregation, no smoothing of the prolongation); `amg_restart` matters: FGMRES(40) takes 6-20 times as many iterations. On the 3-D
  cylinder (3200 cells) it needs 53 iterations against 129 for BiCGStab+ILU(0). The dense `direct` solver (at most 9000 unknowns,
  `maxdense` in `elast_solver.f90`) remains available as the reference.
* **One cell layer across the thickness with two symmetry planes.** For an *orthogonal hexahedral* one-cell-thick slab with
  `empty`/`symmetry` front and back faces, a free end and free sides, the matrix is singular (null vector: uniform axial stretch
  `u_x ~ x`, `u_z = 0`) and nearly singular when the mesh is slightly skewed; with tetrahedra it is regular. With two or more cell layers
  the matrix is regular (condition number 2.5e5 for the 160-cell beam). I have not found the reason; the patch test is not affected.
  The cantilever examples therefore use `--nz 2`. A beam with a single cell across its height is meaningless, use `ny >= 2`.
* Faces must be planar for the exactness of the patch test (the tests use tetrahedra, whose faces always are).
* Uniform material only (the arrays are per cell, only the input is uniform); static; periodic patches are rejected;
  at most `nomax` = 6 nodes per face (limit of the geometry reader); serial.
* The paper's Fig. 7/Table 1 data (other codes, timings) were not reproduced; only the closed-form tip deflection was.

## Files of the application (`applications/blockCoupledElasticity`)

| file | contents |
|------|----------|
| `elast_parameters.f90` | namelist, Lame coefficients, BC kinds |
| `elast_stencil.f90` | extended point-neighbour block-CSR stencil, least squares nodal weights |
| `elast_fields.f90` | arrays, mapping of the patches to BC kinds |
| `elast_assembly.f90` | face force operator (Algorithms 1 and 2), BC equations, assembly |
| `elast_solver.f90` | block scaling, ILU(0), BiCGStab, GMRES(m), AMG-preconditioned FGMRES, dense LU |
| `elast_post.f90` | gradient, stress, patch forces, equilibrium check, patch-test comparison |
| `elast_output.f90` | `.vtu` (nodal U via `interpolate_to_nodes`), `.dat`, monitor, samples |
| `src/linearSolvers/block_amg3.f90` | 3x3 block algebraic multigrid (copy of `block_amg.f90` with block size 3) |
| `elasticity.f90` | main program |

More: `TECHNICAL_DOCUMENTATION.md` (method, formulas, deviations from the paper), `QUICK_REFERENCE.md` (input and output).
