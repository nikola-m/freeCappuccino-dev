# Arbitrary Mesh Interface (AMI) in freeCappuccino

Two mesh blocks that are generated separately (different resolution, different cell shapes, different tessellation of a
curved surface) are joined over a **non-conformal interface**. The solver treats the interface as if it were part of the mesh:
no special boundary conditions, no interpolation of fluxes, and the fluxes are conservative to round-off. One side of the
interface can **slide** (rotate, translate) along the other one in a transient simulation with a moving mesh: the supermesh is then
rebuilt in every time step (turbomachinery-type rotor-stator interfaces, see *Sliding mesh* below).

How it works in one paragraph: the faces of the two interface patches are intersected pairwise (the *supermesh*), and every
overlap polygon becomes an ordinary **inner face** between the cell of side A and the cell of side B. The overlap area vectors
are adjusted minimally so that every cell stays a closed polyhedron. The details are in
[TECHNICAL_DOCUMENTATION.md](TECHNICAL_DOCUMENTATION.md), the parameters and messages in
[QUICK_REFERENCE.md](QUICK_REFERENCE.md).

## Contents of this folder

| File | Purpose |
|---|---|
| `mkami.py` | Generates a complete case (native `polyMesh`, `0/U`, `vtk/mesh` templates, `input.nml`), static and sliding. |
| `ami_tools.py` | Reads a case and its `restart` file in Python (geometry, fields, face fluxes), statistics of the sliding mesh from `monitor`. |
| `runtests.py` | Runs the cases below and checks the results. Exit status = number of failed checks. |

Source code: `src/mesh/ami_geometry.f90`, `src/mesh/ami_supermesh.f90`, `src/mesh/ami.f90`; for the sliding mesh also
`src/mesh/moving_mesh.f90`.

## Quick start

```bash
make                                              # from the repository root, builds bin/cappuccino
cd examples/ami
python3 runtests.py                               # all tests, about 85 s
python3 mkami.py annulus run/annulus --verbose --ami_tol 0.05
cd run/annulus && ../../../../bin/cappuccino input.nml monitor restart
python3 mkami.py taylor run/taylor --refine 2 --numstep 60 --dt 0.02 --omega 1.0 --ami_tol 0.05   # sliding mesh
cd run/taylor && ../../../../bin/cappuccino input.nml monitor restart
```

`python3 mkami.py -h` lists all options. The AMI report is written at the top of the `monitor` file, see the quick reference
for the meaning of every line.

## Using AMI with your own mesh

1. In the `polyMesh/boundary` file give the two interface patches the type `ami`.
2. In the files of the initial fields (`0/U`, `0/p`, ...) give both patches a dummy entry `Neumann` / `zeroGradient`;
   it is never used, the faces of the patches no longer exist after the setup.
3. Provide an empty VTK template (`vtk/mesh/mesh_<patch number>_0.vtp`) for each `ami` patch, as `mkami.py` does.
4. With exactly two `ami` patches nothing else is needed. For several interfaces set `ami_patchA(k)`, `ami_patchB(k)` in
   the `&input` namelist. If the surfaces of the two sides differ geometrically (curved interface, different tessellation),
   increase `ami_tol` to the expected relative mismatch of the areas.
5. Use least-squares gradients (`gauss = F`, `lstsq = T`): see the remark on Gauss gradients below. (Sliding meshes need
   Gauss gradients, the moving mesh module requires them.)

## Test cases and verified results

All numbers are from `runtests.py` (SIMPLE, laminar, least-squares gradients, `gfortran -O3`; the same checks pass with a
`-O0 -fcheck=all` build, in which no bounds or allocation error occurred; round-off sized values differ between the builds).

| Case | Interface | What is checked | Result |
|---|---|---|---|
| `couette` | plane, parallel to the flow, 7x4x3 / 11x5x5 cells | linear Couette profile | max error of u 2.9e-13, cell closure 4.3e-17 |
| `search` | as above | advancing front against all-pairs search | identical overlaps (same number, total area difference 0) with 389 pair tests instead of 1155; identical solutions (difference 0) |
| `matching` | channel, coinciding faces | AMI mesh against the conforming mesh | max difference of u, v, w, p below 1.2e-12 |
| `channel` | plane, normal to the flow, 10x8x3 / 14x11x4 cells | mass flux through the 108 supermesh faces against inlet flux | relative difference 4.0e-13; inlet + outlet 9.4e-13; pressure drop differs by 0.48 % from the conforming mesh |
| `annulus` | cylinder, 16 and 28 facets per circle, 4x16x24 / 4x28x32 cells | annular Poiseuille flow, flux balance of block A | flux balance 6.2e-15, closure 3.4e-16; see below |

Annulus, error of the axial velocity against the analytic solution, normalized with the inlet velocity (region
2 < z < 3):

| Mesh | cells | max error AMI | max error conforming mesh (resolution of the coarse block in both blocks) |
|---|---|---|---|
| `--refine 1` | 5120 (AMI) / 3072 | 0.141 | 0.168 |
| `--refine 2` | 40960 (AMI) / 24576 | 0.0387 | 0.0455 |

The error is a plain resolution error (second order: factor 3.6 per refinement) and is not caused by the interface: the
matching-faces AMI mesh and the conforming mesh agree to 2e-14.

## Sliding mesh

Set `DynamicMesh = T`, `ami_slide = T` and describe the motion with the moving mesh parameters (`mm_motion = 'rotate'`,
`mm_omega`, `mm_center`, `mm_axis`; or `translate`, `oscillate`). The cells connected through inner faces to the `ami` patch on
the side `ami_slide_side` (`'A'` or `'B'`, the order of the patches in the pair) form the moving region; it moves as a rigid body,
the rest of the mesh does not move, and the mesh is never deformed. In every time step the nodes are moved, the supermesh of the
interface is built again for the new positions, and the solver continues with the new set of inner faces. Parameter tables,
messages and limits: [QUICK_REFERENCE.md](QUICK_REFERENCE.md); the algorithm: section 8 of
[TECHNICAL_DOCUMENTATION.md](TECHNICAL_DOCUMENTATION.md).

Requirements on the case:

1. The two sides of the interface have separate nodes and are connected only over the interface (the setup stops otherwise).
2. Every boundary patch lies either completely inside the moving region or completely outside of it (generate the mesh with one
   patch per block, as `mkami.py` does).
3. Walls inside the moving region move with it (the fluid has the velocity of the wall). A wall of the moving region that is
   at rest, e.g. the outer cylinder of a rotor that touches it, is listed in `mm_fixed_patch`.
4. The interface has to be a surface of revolution (rotation) or a plane (translation) so that the two sides keep covering each
   other.
5. Laminar flow, SIMPLE or PISO, `bdf = T`, Gauss gradients, no restart from a file (the existing restrictions of the moving mesh
   module).

The velocity is the absolute velocity; the mass flux through the faces of the supermesh is an ordinary flux between two cells
(grid flux zero). `mkami.py taylor` and `mkami.py slide` generate the test cases. Under-relaxation: the sum
`urfU + urfP` should not exceed 1 in these transient runs (`urfU = 0.9` with `urfP = 0.3` made SIMPLE diverge with a fixed mesh as
well, in the first version of the case generator); the cases use 0.7 and 0.3.

### Verified results

Numbers of `runtests.py taylor slide` (SIMPLE, laminar, Gauss gradients, `gfortran -O3`; the same with the `-O0 -fcheck=all` build).

**Taylor-Couette flow** (`taylor`): the inner cylinder (R1 = 0.5, block A, 4r x 16r x 2 cells, r = refine) rotates with angular
velocity omega, the outer cylinder (R2 = 1, block B, 4r x 28r x 2 cells) is at rest, nu = 1, interface at r = 0.75, 60 steps of
dt = 0.02 (t = 1.2, steady). Errors of the azimuthal velocity against the analytic solution `u = A r + B/r` (circular cylinders,
the meshes are polygons), in units of omega R1:

| Run | omega | cells | max error of `u_theta` | max `|u_r|` | time steps with new cell pairs |
|---|---|---|---|---|---|
| `taylor_r1` | 1 | 352 | 0.1052 | 2.9e-3 | 22 of 60 |
| `taylor_r2` | 1 | 1408 | 0.0430 | 1.3e-3 | 43 of 60 |
| `taylor_slow` | 0.01 | 1408 | 0.0429 | 1.2e-3 | 1 of 60 |
| `taylor_fast` | 4 | 1408 | 0.0443 | 1.3e-3 | 60 of 60 |

The error is the resolution error of the faceted meshes (ratio 2.4 between the two meshes, not the second order of a smooth
problem because the geometry error of the polygons is part of it) and does not depend on the rotation speed: from an almost
static interface to one that has a new set of cell pairs in every step the error changes by 3 %. Continuity error (average local)
of the last iteration of every step at most 4.3e-10, cell closure at the interface at most 2.0e-14 in every step.

**Axial flow, rotating outer block** (`slide`): annular Poiseuille flow (`annulus` geometry, 4 x 16 x 24 / 4 x 28 x 32 cells, length 4,
nu = 0.1) in which block B rotates over the interface while the walls stay at rest, so the flow must not change. B turns by 4 of its
28 cells (2 pi / 7 rad in t = 3.2, 160 steps) and the mesh is then the initial one again. The fields are compared with a run with
omega = 0, cell by cell. The set of overlapping cells changes in 32 of the 160 steps.

| Field | max difference / max value |
|---|---|
| `u`, `v` | 1.8e-3, 1.7e-3 |
| `w` | 1.2e-3 |
| `p` | 1.8e-4 |

The difference does not decrease with the time step (0.01 instead of 0.02: 1.9e-3 for `w`), so it is the effect of the different
discrete geometry during the motion, not of the time discretization. Continuity error at most 2.1e-9, cell closure at most 1.6e-14.
The run with the sliding interface took 25 s, the one with the static interface 28 s (5120 cells, 160 steps).

## Limitations and known behaviour

* **Sliding mesh:** one interface (one pair of `ami` patches), one moving region that moves as a rigid body, no mesh deformation
  together with it, no restart from a file, Gauss gradients only, laminar incompressible flow (the limits of the moving mesh
  module). Cyclic AMI with a transformation (periodic passages of a turbomachine, one blade per row) is not implemented, so a
  full annulus has to be meshed. The motion of the interface patches themselves is ignored in the grid flux, which is exact for
  motion tangential to the interface; the error is of order `(omega dt)^2` otherwise. `moving_mesh.f90` stops with a message if
  `ami` patches are present and `ami_slide` is not set.
* **Face numbering changes** when the set of overlapping cell pairs changes (the sparse matrix pattern is created again, sorted,
  in that time step). Post-processing that follows faces by number between time steps must not assume they stay the same.
* **The interface must be fully covered.** A patch whose coverage by the other one deviates by more than `ami_tol` stops the
  run. For polygonal approximations of a curved surface the deviation is of order 1 - cos(pi/n) for n facets per circle
  (1.1 % in the annulus case, hence `--ami_tol 0.05` there). The overlap area vectors are corrected to remove it
  (the largest relative correction in the annulus case is 4.3 %) and the cells stay exactly closed, but the geometry of the
  two sides is not identical and this is an error of the geometric representation, not of the method.
* **Gauss gradients are not exact for linear fields on stretched or skewed meshes** (about 1e-4 for the Couette case,
  with or without AMI). The tests use least-squares gradients so that the AMI error is not masked by this.
* The projection `ami_AtoB`/`ami_BtoA` is piecewise constant. It preserves the integral of a field up to the mismatch of the
  two patches (4e-3 for a linear field in the annulus case), and it is not used by the solver itself, which needs only
  the supermesh faces. It is provided for post-processing and for coupling of other fields.
* The VTK-template writer in `mkami.py` supports hexahedral blocks only.
* No parallel (`src-par`) version.

## Bugs in the existing code found on the way

* `src/cappuccino/init.f90` (`uav = flomas/(densit*outare)`): the division is evaluated also when the case has no outlet
  (`outare = 0`, e.g. Couette flow). It is harmless without floating point traps; a build with
  `-ffpe-trap=invalid,zero,overflow` stops there (the run with `-fcheck=all -ffpe-trap=overflow` is clean). Not changed in
  this patch series.
