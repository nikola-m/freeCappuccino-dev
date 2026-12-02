# AMI quick reference

Lookup tables only. Concepts: [TECHNICAL_DOCUMENTATION.md](TECHNICAL_DOCUMENTATION.md); workflow and results:
[README.md](README.md).

## Case setup checklist

| File | Entry |
|---|---|
| `polyMesh/boundary` | `<nameA> ami <nfaces> <startFace>` and the same for B |
| `0/U`, `0/p`, ... | for both patches: `Neumann` / `zeroGradient` (dummy) |
| `vtk/mesh/mesh_<ib>_0.vtp` | empty template for each `ami` patch (`ib` = position of the patch in `boundary`) |
| `input.nml` | optional AMI parameters below; `gauss = F`, `lstsq = T` recommended (static interface) |
| sliding: `input.nml` | `ltransient = T`, `bdf = T`, `DynamicMesh = T`, `gauss = T`, `ami_slide = T`, `ami_slide_side`, `mm_motion` with its parameters, `mm_fixed_patch` if needed; `urfU + urfP <= 1` |
| sliding: `polyMesh/boundary` | every patch in one block only (completely in the moving region or completely outside); the walls of the moving region are `wall` |

Run: `cappuccino input.nml monitor restart`.

## Namelist parameters (`&input`)

| Parameter | Default | Meaning |
|---|---|---|
| `ami_patchA(k)`, `ami_patchB(k)` | `''` | Names of the patches of interface k (up to 8). Not needed with exactly two `ami` patches. |
| `ami_tol` | `1e-2` | Largest accepted deviation of the coverage of any face from 1 (fraction of its area); larger: fatal error. |
| `ami_cosMin` | `0.5` | Faces are candidates only if the cosine of the angle between their outward normals is below `-ami_cosMin`. |
| `ami_gap` | `0.25` | Bounding boxes are expanded by `ami_gap*sqrt(face area)`. |
| `ami_epsArea` | `1e-9` | Overlaps smaller than this fraction of the smaller face are dropped. |
| `ami_search` | `'front'` | `'front'` advancing front, `'brute'` all pairs. |
| `ami_verbose` | `F` | Also run the brute force search and compare; detailed report. |
| `ami_slide` | `F` | The side `ami_slide_side` of the interface moves (rigid motion, `DynamicMesh = T`); the supermesh is rebuilt in every time step. |
| `ami_slide_side` | `'A'` | `'A'` or `'B'`: the side of the pair of `ami` patches whose region (cells connected to that patch) moves. |
| `mm_fixed_patch(k)` | `''` | Wall patches inside the moving region that are at rest (up to 8), e.g. the stationary outer cylinder of a rotor block. |
| `mm_motion`, `mm_omega`, `mm_center`, `mm_axis`, `mm_vel`, `mm_amp`, `mm_freq` | | Rigid motion of the moving region (`rotate`, `translate`, `oscillate`), parameters of the moving mesh module; `user` is refused with a sliding interface. |

## Fortran interface (`use ami`)

| Name | Use |
|---|---|
| `ami_setup` | Called once from `main.f90` after `read_mesh`; builds the supermesh and modifies the mesh. |
| `nAMI`, `amiface(k)` | Number of interfaces; data of interface k (type `ami_interface`: faces of A and B, overlaps, area vectors, new face numbers, weights). |
| `ami_AtoB(a,phiA,phiB)`, `ami_BtoA(a,phiB,phiA)` | Galerkin projection of a piecewise constant face field between the patches. |
| `ami_update(talk)` | Sliding: rebuilds the supermesh for the current node coordinates and replaces the faces of the interface. Called by `moving_mesh`. |
| `ami_changed` | `T` if the pairs of cells changed in the last `ami_update` (face numbers changed; `main` creates the sparse matrix pattern again). |
| `ami_map(old)`, `ami_nFacesPrev`, `ami_remap_faces(arr)` | Old face number to new (0: gone); number of faces before; remaps an array of faces (inner and boundary). |
| `ami_zone(cell)` | `T` for the cells of the moving region. `ami_closure`: largest cell closure at the interface of the last update. |

## Lines of the report in `monitor`

| Line | Healthy value |
|---|---|
| `Supermesh faces (overlaps)` | number of polygons before merging |
| `Advancing front: pair tests N (all pairs: M)` | N much smaller than M |
| `Seed searches over the whole patch B` | small (about the number of disconnected parts) |
| `Verification, brute force search` (`ami_verbose`) | total area difference 0 |
| `Coverage of the faces by overlaps` | 1 within `ami_tol`; above 1 means geometric mismatch of the patches |
| `Mismatch of the area vectors of the patches` | round-off for matching surfaces |
| `Max. relative correction of the area vector of an overlap` | round-off for plane interfaces; percent for faceted curved ones |
| `Residual of the sums of area vectors` | about 1e-16 |
| `Sums of Galerkin weights per face` | 1 |
| `Cell closure ... at the interface` | about 1e-16 |
| `Sliding mesh: moving region has N cells and M nodes, K wall faces move with it.` | the region you expect; the wall faces are the moving walls |
| `Sliding mesh: max node displacement = d, supermesh faces n, pairs changed T/F, cell closure c, max correction m, swept volume of fixed boundary faces v` (every time step) | `c` below 1e-12; `v` about 0 (round-off); `pairs changed T` in some steps; the number of supermesh faces varies slowly |
| `Warning: AMI area vector correction, component k not converged, residual r` | should not appear; the cells at the interface are not closed if it does |

## Error messages

| Message (start) | Cause / remedy |
|---|---|
| `the faces of amiA are not covered by the faces of amiB` (or reverse) | Patches do not overlap completely, wrong patch membership of faces, or mismatch larger than `ami_tol`; see the coverage lines in the monitor. |
| `the patches of type ami come in pairs` | Odd number of `ami` patches. |
| `ami_patchA/ami_patchB are given, but there are no boundary patches of type ami` | Namelist and `boundary` disagree. |
| `the patches X and Y do not overlap` / `the patch X or Y has no faces` | Wrong pairing or empty patch; check `ami_patchA/B` and the geometry. |
| `no boundary patch named ...`, `more than one pair of patches of type ami`, `... is not in exactly one pair` | Pairing errors; give `ami_patchA(k)`, `ami_patchB(k)`. |
| `the boundary patches are not listed in the order of their faces (startFace)` | `polyMesh/boundary` must list patches in the order of their faces. |
| `the area vector of a supermesh face changed direction in the correction` / `a supermesh face is not directed from the owner cell to the neighbour cell` | Interface meshes are too distorted or the surfaces are not facing each other; check the orientation of the patches. |
| `a cell has faces on both sides of the interface` | A cell touches both patches; not supported. |
| `AMI interfaces that do not slide (set ami_slide = T)` (from `moving_mesh`) | `DynamicMesh = T` with `ami` patches needs `ami_slide = T`. |
| `ami_slide = T needs DynamicMesh = T.` | Set both. |
| `mm_motion = user with a sliding interface` | Use `rotate`, `translate` or `oscillate`. |
| `Sliding interface: restart of the simulation is not supported` | Start at time 0. |
| `Sliding interface: N nodes are shared by the moving region and the region at rest.` | The two sides need separate nodes. |
| `Sliding interface: the patch X has faces in the moving region and outside of it.` | One patch per block (split the patch in the mesh). |
| `Sliding interface: mm_fixed_patch X is not a wall patch in the moving region.` | Name of a wall patch of the moving region. |
| `a sliding interface is supported for a single pair of AMI patches` / `ami_slide_side has to be A or B.` | One pair only; side `A` or `B`. |
| `the two sides of the interface are connected through other faces` | The moving region reaches the other side by inner faces: the mesh is connected around the interface. |

## `mkami.py`

```
python3 mkami.py {couette|channel|annulus|taylor|slide} <dir> [--conforming] [--match] [--refine R] [--search front|brute]
                 [--gradient lsq|gauss] [--verbose] [--numstep N] [--tol solver_tol] [--ami_tol ami_tol]
                 [--dt T] [--omega W] [--side A|B] [--maxit N] [--nu NU]
```

`--match`: coinciding faces on the two sides. `--conforming`: one mesh without interface (the reference). `--tol` is the
convergence tolerance of the solver, `--ami_tol` is the namelist parameter `ami_tol`. `taylor`, `slide` (sliding mesh, transient,
Gauss gradients): `--dt` time step, `--omega` angular velocity of the moving block, `--side` which block moves, `--maxit` SIMPLE
iterations per step, `--nu` viscosity (`taylor`); `--numstep` defaults to 100 for them.

## `runtests.py`

```
python3 runtests.py [--exe ../../bin/cappuccino] [--work runs] [couette search matching channel annulus taylor slide]
```
