# amr - quick reference

## Build / run
```sh
make execut=bin/amr makefile_dir=applications/amr BUILD_DIR=build-amr          # or ./Allmake
cd <case> && <repo>/bin/amr [amr.nml]                                            # default input file: amr.nml
cd <out_dir> && cp -r ../0 . && cp ../input.nml . && <repo>/bin/cappuccino input.nml monitor restart    # solver on the adapted case (lread = T)
examples/amr/run_validation.sh [repo] [workdir] [--quick]                        # all tests, about 15 s
```
Case: `polyMesh/{size,points,faces,owner,neighbour,boundary}` (native format), `restart` if the indicator comes from the solution.
Output in `out_dir`: `polyMesh/`, `vtk/mesh/`, `restart` (mapped), `amr/{base/polyMesh,tree}` (state), `amr/partition` (`nparts > 1`).
To continue the adaptation run `amr` in `out_dir` (it reads `amr/`). Delete `amr/` if the mesh in `polyMesh` is replaced.

## Namelist `&amr_input` (defaults in brackets)
| group | parameter | meaning |
|-------|-----------|---------|
| case | `title` ['amr'] | |
| indicator | `indicator` ['restart' \| 'analytic'] | field(s) of the restart file, or an analytic smoothed step |
| | `restart_file` ['restart'] | |
| | `fields(8)` ['speed'] | any of `u v w p te ed t speed` (speed = \|U\|); the estimate of each is divided by the range of the field, the largest is used |
| | `analytic_kind` ['plane' \| 'sphere'], `analytic_center(3)` [0], `analytic_normal(3)` [1,0,0], `analytic_radius` [0.25], `analytic_width` [0.05] | `tanh(d/width)`, d = signed distance to the plane (normal) or the sphere |
| direction | `mode` ['faces' \| 'hessian'] | split in the direction of the face normals (aligned with the mesh), or of the eigenvectors of the Hessian (oblique planes) |
| selection | `eta_refine` [1e-2] | refine the cells with `eta >=` this (fraction of the range of the field) |
| | `frac_refine` [0] | if > 0: refine this fraction of the cells with the largest `eta` (instead of `eta_refine`) |
| | `eta_coarsen` [-1] | merge sibling cells with `eta <` this; < 0: 0.1 x the refinement threshold; 0: only cells with no variation |
| constraints | `max_level` [4] | maximum depth of the refinement tree |
| | `min_vol` [0] | the half of the cell must not be smaller |
| | `max_cells` [1e8] | |
| | `grade_ratio` [0] | > 0: the half of a cell must not be smaller than the smallest neighbour / `grade_ratio` |
| output | `out_dir` ['amr_out'], `state_dir` ['amr'] | `state_dir`: state of the previous adaptation, read from the case directory |
| | `density` [1] | for the fallback of the flux reconstruction only |
| | `nparts` [1] | > 1: write `amr/partition`, report the imbalance |
| | `write_vtk` [T] | `vtk/mesh` templates |

## Report of the application
`cells selected for refinement: S, done: D` - `D < S` if the cutter refused cuts; `pairs selected for coarsening`; `cuts refused by the cutter when the mesh was generated` (pruned);
`cells: old -> new`; `new cells: same as before / parts of old cells / made of old cells`; `new mesh: closure, min volume, negative volumes, bad face orientation, max points of a face`;
`restart file mapped: n fields, flux, wall fields, records copied`; `faces of the flux taken from the velocity` (should be 0);
`relative change of the integral of u` (conservation of the transfer, ~1e-13).

## Modules and routines
| module | main routines |
|--------|---------------|
| `refinement_tree` | `reftree_init`, `reftree_bisect`, `reftree_collapse`, `reftree_compact`, `reftree_leaves`, `reftree_subtree_leaves`, `reftree_find_leaf_ancestor`, `reftree_partition`, `reftree_sfc_order`, `reftree_write/read`, `reftree_memory`, `sort_keys` |
| `mesh_cutter` | `polymesh_from_geometry`, `polymesh_read_native`, `polymesh_copy`, `polymesh_cut_cell(pm,c,nx,ny,nz,d,ok,newCell[,minFrac,vneg,vpos])`, `polymesh_finalize`, `polymesh_geometry`, `polymesh_check`, `polymesh_cell_extent`, `polymesh_write_native(pm,dir)` (writes `dir/polyMesh`), `polymesh_write_vtk_templates`, `polymesh_memory`; public `cut_reason` |
| `candidates_hessian` | `hessian_scalar_field(phi,hess)`, `eigen_sym3`, `candidates_direction`, `candidates_error(pm,phi,opt,eta,ndir)`, `candidates_select_cells(pm,tree,cellnode,cvol,eta,ndir,opt,nref,refCell,refD,nco,coNode[,thr])`; type `candidate_options_type` |
| `amr` | `amr_init`, `amr_read_state`, `amr_write_state`, `amr_replay`, `amr_adapt(a,eta,ndir,opt,map,stats)`, `amr_map_field(map,old,new[,limit])`, `amr_map_flux`, `amr_reconstruct_flux`, `amr_map_restart`, `amr_restart_field`, `amr_partition`, `amr_memory`; types `amr_type`, `amr_map_type`, `amr_stats_type` |

## Using it from a program
```fortran
use geometry, only: read_mesh
use candidates_hessian
use amr
type(amr_type) :: a ; type(amr_map_type) :: map ; type(amr_stats_type) :: stats ; type(candidate_options_type) :: opt
call read_mesh                                   ! the mesh and its geometry in the module geometry
call amr_init( a )                               ! or amr_read_state( a, 'amr', ok )
opt%maxLevel = 3 ; opt%fracRefine = 0.1_dp ; opt%etaCoarsen = 0.0_dp
call candidates_error( a%cur, phi, opt, eta, ndir )      ! phi(numTotal); or your own eta(1:nCells), ndir(1:3,1:nCells)
call amr_adapt( a, eta, ndir, opt, map, stats )          ! a%cur is the new mesh, a%tree the new tree
call amr_map_field( map, phiOld, phiNew )                ! phiNew(1:nNew+nNewB)
call polymesh_write_native( a%cur, 'out' )               ! out/polyMesh/...
call amr_write_state( a, 'out/amr' )
```
`candidates_error` and the volumes of `candidates_select_cells` use the cells of `a%cur`; `candidates_error` reads the geometry of the `geometry` module, which must be that of `a%cur` (the application runs once per
mesh). With an own error estimate several adaptation steps can be done in one program (see `test_amr_map`).

## Cut refusal codes (`cut_reason`)
1 zero normal; 2 cell with < 4 or > 64 faces; 3, 5-8 work arrays; 4 plane outside the cell; 9, 10 clipped face with < 3 or > `nomax` (6) points; 11-13 cut edges cannot be assembled; 14 chain of cut edges not closed;
15 more than one loop; 16 cut face with > `nomax` points; 17 non-positive volume; 18 volumes do not add up; 19 part smaller than `minFrac` (1e-4).

## Restart records (`write_restart_files`)
`(itime,time)`, [`gradpcmf`], `flmass` (numFaces) `u v w p te ed t vis` (numTotal) `visw` (wall faces) `uo vo wo teo edo to` (numTotal). Recognised by size, see `TECHNICAL_DOCUMENTATION.md`.

## Tree file `amr/tree`
`nAdapt`; `nRoots nNodes`; `nRoots` lines of `rootOrder`; `nNodes` lines `parent child1 child2 level nx ny nz d`.
