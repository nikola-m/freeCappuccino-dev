# amr - adaptive mesh refinement with a refinement tree

Adaptive mesh refinement (AMR) for freeCappuccino, for meshes of **arbitrary polyhedral cells**. It is a set of modules in
`src/mesh` and a standalone application (`applications/amr`) that adapts a case: the mesh and the restart file of the case are
read, cells are refined and coarsened, the new mesh is written together with the restart file mapped to it.

* **refinement tree** (`refinement_tree.f90`), after W.F. Mitchell, *A refinement-tree based partitioning method for dynamic load
  balancing with adaptively refined grids*, J. Parallel Distrib. Comput. 67 (2007) 417-429: every cell of the initial mesh is the
  root of a binary tree, refining a cell bisects it by a plane, the leaves are the cells of the mesh. 48 bytes per node. Tree
  based partitioning: leaves in depth-first order, roots along a Morton curve, equal weight pieces.
* **mesh cutter** (`mesh_cutter.f90`): bisects any polyhedral cell by a plane of any orientation, so the refinement can be
  **anisotropic** and works for hexahedra, tetrahedra, prisms, pyramids and general polyhedra alike. The mesh stays conforming
  in the face based sense: a face next to a refined cell is cut too, the neighbour simply gets one more face, so no hanging
  node treatment is needed in the finite volume code.
* **candidates** (`candidates_hessian.f90`): error estimate from the Hessian, `eta = n^T |H| n h_n^2`, the direction of the split is
  the one with the largest `eta` (normals of the cell faces, or eigenvectors of `|H|`); thresholds, maximum level, minimum
  volume, maximum number of cells, grading. Any other estimate can be given instead of the Hessian.
* **driver** (`amr.f90`): keeps the initial mesh and the tree, regenerates the mesh by replaying the cuts of the tree (this is what
  makes coarsening possible), transfers the fields (limited linear prolongation, volume weighted restriction, conservative mass
  flux), maps the restart file, gives the partition of the cells.

## Build and run
```sh
make execut=bin/amr makefile_dir=applications/amr BUILD_DIR=build-amr      # or ./Allmake
cd <case> && <repo>/bin/amr [amr.nml]                                      # default input file: amr.nml
```
Input of the case: `polyMesh/` (native mesh), `restart` (written by the solver, only if the indicator is taken from the solution).
Output goes to `out_dir`: the adapted `polyMesh/`, the mapped `restart`, `vtk/mesh/` (templates for the VTK output of the solver),
`amr/` (the initial mesh and the tree: the state of the adaptation, which is what the next run in `out_dir` reads),
`amr/partition` if `nparts > 1`. The solver is then run in `out_dir` (copy the `0/` directory and the input file, `lread = T`):
```sh
cd amr_out && cp -r ../0 . && cp ../input.nml . && <repo>/bin/cappuccino input.nml monitor restart
```
Namelist `&amr_input`, see `QUICK_REFERENCE.md`; the algorithms are in `TECHNICAL_DOCUMENTATION.md`.

## Examples in this folder
```sh
./run_validation.sh [repo] [workdir] [--quick]     # everything below, about 15 s
python3 ghia_check.py CASE [CASE ...]              # 2D lid driven cavity Re = 100 against Ghia et al. (1982), any mesh
test_mesh_cutter [ncuts]                           # random cuts on the polyMesh of the current directory
test_amr_map                                       # refine / coarsen cycle with field transfer, on the current polyMesh
```
`run_validation.sh` builds the application and the two test programs (`gfortran -fcheck=all`), generates the meshes with the
case generators of the other examples (`../coupledPU/mkcase.py`, `../blockCoupledElasticity/mkcase.py`) and runs

1. `test_mesh_cutter` on a hexahedral 6x6x6 cube, a perturbed tetrahedral mesh (1296 cells) and a 2D mesh: closure of every cell,
   positive volumes, orientation of faces, sorted inner faces, conservation of volume, write and read of the native mesh;
2. `test_amr_map` on the same three meshes: seven passes (refine at x = 0.3 twice, move the feature to x = 0.7 and refine and
   coarsen, then remove it and coarsen back) with transfer of a linear field, a non-linear field and the mass flux of a constant
   velocity;
3. the application with the analytic indicator, four runs in a row, the state of the tree is read back each time;
4. the lid driven cavity at Re = 100 on a 16x16 mesh, adapted three times from the solution (u, v) and solved again from the
   mapped restart file, compared with Ghia et al. and with uniform meshes.

## What was verified (gfortran 13, `-O3`, serial)

| test | result |
|------|--------|
| cutter, 150 cuts, planes parallel to the axes / normal to a face of the cell | hexahedra 0 + 0 refused, tetrahedra 1 + 0, 2D 0 + 0; closure `<= 1e-16`, volume error `<= 1e-14`, no wrong orientation |
| cutter, 150 cuts, random direction (oblique planes) | refused: hexahedra 12, tetrahedra 3, 2D 18 (a refused cut leaves the mesh unchanged); the same checks hold |
| adaptation cycle, 7 passes, hexahedra / tetrahedra / 2D | cells 216 -> 288 -> 423 -> 360 -> 431 -> 288 -> 216 -> 216 (hexahedra), back to the initial mesh, volumes identical |
| | linear field transferred exactly: error `<= 1e-14`; integral of a non-linear field conserved to `<= 4e-15`; no new extremum |
| | mass flux of a constant velocity: error `<= 9e-17`; every new cell conservative to `<= 1e-16`; no face needs the fallback |
| application, 64000 hexahedra, sphere indicator | 12992 cells refined: 0.07 s to generate the mesh; second step 76992 -> 97015 cells: 0.19 s; the whole run 1.8 / 2.9 s |
| memory of the state (initial mesh + current mesh + tree) | 583 bytes per cell (64000 -> 76992 cells), the tree alone 48 bytes per node |
| restart mapping | identity adaptation: the solver converges at its first iteration; the integral of `u` is conserved to `1e-13` |
| tree partition of 76992 cells into 16 parts | imbalance 1.000 (equal weights; the cuts are made on the leaf order) |

Lid driven cavity, Re = 100, difference to the 15 tabulated points of the centrelines of Ghia et al. (`ghia_check.py`; 16x16
start, `frac_refine = 0.35`, `max_level = 3`, `eta_coarsen = 0`, the solver converged to `tolerance = 1e-9` after every adaptation):

| mesh | cells | max difference of `u` | of `v` | rms |
|------|------:|----------------------:|-------:|----:|
| uniform 16x16 | 256 | 0.0771 | 0.0198 | 0.0166 |
| adapted once | 345 | 0.0072 | 0.0103 | 0.0039 |
| uniform 20x20 | 400 | 0.0240 | 0.0115 | 0.0067 |
| adapted twice | 465 | 0.0099 | 0.0094 | 0.0044 |
| uniform 24x24 | 576 | 0.0050 | 0.0041 | 0.0025 |
| adapted three times | 627 | 0.0052 | 0.0061 | 0.0033 |
| uniform 32x32 | 1024 | 0.0036 | 0.0053 | 0.0023 |

The adapted mesh with 345 cells is better than the uniform one with 400; with 627 cells it is not better than the uniform one
with 576. The estimate here (relative to the range of `u` and `v`) refines the lid layer and the corners; the faces between a
coarse and a fine cell are not corrected for non-orthogonality by the solver (the line between the cell centres misses the
centre of the face), which costs accuracy. The test shows that the whole chain works and that the mapped solution is a good start
(the error of the cavity centrelines drops by a factor of 4 with 35% more cells), it does not show a general gain of
adaptivity over uniform refinement.

## Limitations
* **Serial.** The partition of the cells to processes by the refinement tree is computed and written (`amr/partition`), but the
  redistribution of the mesh with MPI (`src-par`) is not implemented, the adaptation itself runs on one process.
* A face has at most `nomax = 6` nodes (the dimension of `geometry`). A cut that would create a larger face is refused (nothing
  changes). Refusals are rare for cuts normal to a face of the cell and more frequent for oblique planes (`mode = 'hessian'`):
  2-12% in the random-direction test above; a refused cut at refinement time just leaves the cell as it is, and one that fails
  when the mesh is regenerated prunes the subtree (counted in the output as `cuts refused by the cutter`).
* Only the file `restart` of the solver is mapped (all records of `numTotal` reals, the mass flux, the records of the wall faces);
  the restart files of the additional models (`hemodynamics`, `clsvof`, `phaseChange`) and `statistics` are not. Values on
  boundary faces are those of the old boundary face they come from (piecewise constant), the solver sets them again from the
  boundary conditions.
* Periodic boundaries (`numPeriodic > 0`) are not supported. Cell centroids use the formulas of `geometry` for planar faces;
  strongly warped faces are only as good as the geometry module is for them.
* The adaptation is a pre/post-processing step: the solver does not adapt during a run. The state of the adaptation is in the `amr/`
  directory of the adapted case; if the mesh in `polyMesh` is replaced by another one the state must be deleted.
* Wall distance and other fields that depend only on the mesh are computed by the solver at start, no record in `restart`.
* The accuracy of the solver on meshes with hanging faces is that of its schemes on non-orthogonal polyhedral meshes, see the
  table above.

## Files
```
src/mesh/refinement_tree.f90        refinement tree, partitioning                 (module refinement_tree)
src/mesh/mesh_cutter.f90            cutting of polyhedral cells                   (module mesh_cutter)
src/mesh/candidates_hessian.f90     Hessian, direction, candidates, constraints   (module candidates_hessian)
src/mesh/amr.f90                    adaptation driver, field and restart mapping  (module amr)
applications/amr/                   the application (amr_main.f90, files, directories)
examples/amr/                       tests, validation script, Ghia check, README, TECHNICAL_DOCUMENTATION, QUICK_REFERENCE
```
