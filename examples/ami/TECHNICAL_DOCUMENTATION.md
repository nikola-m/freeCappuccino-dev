# AMI: technical documentation

Method, data flow and design decisions of the Arbitrary Mesh Interface and of the sliding mesh built on it. For usage and results see
[README.md](README.md); for parameter and message tables see [QUICK_REFERENCE.md](QUICK_REFERENCE.md).

## 1. Design: the interface as inner faces

freeCappuccino is face based: every discretization loops over `1..numInnerFaces` with `owner(iface)`, `neighbour(iface)`
and the area vector `arx, ary, arz`, and over boundary faces by patch. Two ways to couple non-conformal patches are
common: (a) a boundary condition on each side that interpolates the neighbour values with weights, or (b) a change of the
mesh topology. This implementation is (b):

* each overlap of a face of patch A with a face of patch B (a polygon of the *supermesh*) becomes one inner face,
  `owner` = the lower of the two cell numbers, `neighbour` = the higher one;
* the boundary faces of the two patches are removed; the patches remain in the boundary list with `nfaces = 0`;
* `facint` and `Df` of the new faces are computed with the same formulas as in `geometry.f90`
  (`interpolation_coeff_variant`).

Consequence: no equation, gradient scheme or solver has to know about the interface, and the flux through a supermesh face
is a single number that leaves one cell and enters the other, so the scheme is **conservative by construction**. The cost is
that the mesh is modified after it has been read (`ami_setup` is called right after `read_mesh`).

Renumbering done in `ami_insert_faces`: new faces are appended to the inner faces (`numInnerOld + g`), all boundary faces
shift by `nNew - nOld`, and `numInnerFaces`, `numBoundaryFaces`, `numFaces`, `numTotal`, `nfaces`, `startFace`,
`iBndValueStart`, `startFaceTwin` (periodic) and the arrays `owner`, `arx..arz`, `xf..zf`, `facint`, `Df`, `node`, `nnodes`
are updated. The new faces have no nodes (`nnodes = 0`), which matters for post-processing that writes faces by nodes.

## 2. Supermesh construction (`ami_geometry`, `ami_supermesh`)

### 2.1 Overlap of two faces

Faces may be non-planar and non-convex. Both are split into the triangle fans `(1,k+1,k+2)` used for the area vector in
`geometry.f90`, projected orthogonally on the plane through the centroid of the face A with the normal along its area
vector, and every triangle of A is clipped against every triangle of B (Sutherland-Hodgman). Triangles are convex, so
each clip is exact; the sum of the clipped areas and area-weighted centroids gives the overlap area and centroid
(`ami_face_overlap`). The overlap is measured in the plane of A, which is a first-order estimate for a curved interface; the
area vectors are corrected in section 3.

### 2.2 Search: advancing front (`supermesh_search`)

The faces of A are processed in breadth-first order over their node-sharing neighbours.

1. **Seed.** For a face of A the first candidate of B is taken from the overlaps already found for an adjacent, already
   processed face of A. Only if there is none (the first face, or a disconnected part of the patch) is the whole patch B
   searched; these searches are counted (`ss_nfallback`, "Seed searches over the whole patch B").
2. **Front.** From the seed, the faces of B are visited breadth-first through shared nodes. A face of B that overlaps the
   current face of A with an area larger than `ami_epsArea` times the smaller face is accepted and its neighbours are queued;
   other faces are not expanded.
3. **Pair test.** Before clipping, a pair is rejected unless the faces face each other (cosine of the angle between the
   outward normals below `-ami_cosMin`) and their bounding boxes, expanded by `ami_gap*sqrt(area of the face of A)`,
   intersect.

`ami_search = 'brute'` tests all pairs and `ami_verbose = T` runs both and reports the difference. The work is counted in
`ss_ntest` (pair tests) and `ss_nclip` (clippings). In the annulus case 23833 pair tests are needed against 344064 for all
pairs; the cost of the front grows with the number of faces, while the all-pairs cost grows with its square.

## 3. Exact closure of the cells (`ami_balance`)

A conservative coupling is not enough: for a uniform flow `u = const` the divergence of a cell is `u . sum_f S_f`, so the
cells must be closed polyhedra, `sum_f S_f = 0`, also across the interface. With the geometric overlap area vectors `S_ij`
that is only true if the overlaps of every face add up to the face's own area vector. For a curved interface or different
tessellations they do not. The overlap area vectors are therefore corrected, with the smallest weighted change:

```
minimize   sum_ij |dS_ij|^2 / w_ij            w_ij = |S_ij| (area of the overlap)
subject to sum_j (S_ij + dS_ij) =  S_A,i      for every face i of A
           sum_i (S_ij + dS_ij) = -S_B,j      for every face j of B
```

The constraints are written for the bipartite graph whose vertices are the faces of A and B and whose edges are the
overlaps. The Lagrange multipliers solve a weighted graph-Laplacian system (one per vector component), solved with Jacobi
preconditioned conjugate gradients, and `dS_ij` follows from them. The change of an overlap is therefore proportional to its
size, and plane interfaces need only round-off sized corrections (about 2e-14 in the Couette case).

The system is solvable only if the total area vectors of A and B are opposite. If they differ (the patches are not
geometrically identical) the difference is distributed over the faces of B and reported as *Mismatch of the area vectors of
the patches*. After the correction the residuals of the sums are about 4e-16 and the closure of every cell at the interface
is about 2e-16 (reported by `ami_report_closure`).

Two properties of the system matter when the interface slides (section 8), because overlaps of vanishing area and graphs that
fall apart appear for particular positions of the two meshes:

* The matrix has one null vector for every **connected part** of the graph (for example slabs of a cylinder in which the axial
  grid lines of the two blocks coincide), so the right hand side is made compatible in every part, not only globally. With
  a globally compatible but locally incompatible right hand side, CG stagnated and the cells at the interface were not
  closed (up to 6e-4 in some steps of a sliding run).
* The tolerance is the larger of `1e-14` times the norm of the right hand side and `1e-14` times the sum of the face areas of A divided by
  the square root of their number; the right hand side can itself be round-off, which a purely relative tolerance cannot resolve. The method is
  restarted from the true residual when the recurrence loses accuracy, and a warning is printed if the true residual stays
  above 100 times the tolerance.

## 4. Galerkin weights and projection

For the supermesh, the L2 (Galerkin) projection of a piecewise constant field from A to B uses the weights
`wB_ij = |S_ij| / sum_k |S_kj|` (the fraction of the face j of B covered by the overlap with i), and from B to A
`wA_ij = |S_ij| / sum_k |S_ik|`:

```
phiB_j = sum_i wB_ij phiA_i        phiA_i = sum_j wA_ij phiB_j
```

A constant field is reproduced exactly (sum of weights 1, error 2e-16 in the reports), and the integral
`sum_j |S_B,j| phiB_j` equals `sum_i |S_A,i| phiA_i` when the patches coincide. This is implemented in `ami_AtoB` and
`ami_BtoA`. The solver does not use the projection: it uses the faces. The weights are the same quantity the faces carry
(an overlap is the fraction of each of the two faces it touches), which is the sense in which "the AMI weights define the
contribution of each face as a fraction of the face area in the overlapping face".

References: Farrell, Maddison, CMAME 200 (2011) 89-100 (local Galerkin projection); Farrell, Piggott, Pain, Gorman, Wilson,
CMAME 198 (2009) 2632-2642 (supermesh construction). They are cited for the supermesh and the Galerkin projection; the
face-insertion and the closure correction above are the design of this implementation.

## 5. Merging, ordering and the final mesh

In `ami_insert_faces` the overlaps of all interfaces are put in one list. The area vector of an overlap points out of the
cell of A; when the cell of A has the higher number than the cell of B, the pair is swapped and the vector reversed, so that
the owner is always the lower cell. The list is sorted by the `int64` key `owner*(numCells+1) + neighbour` (heap sort,
`sort_keys`) and overlaps with equal keys are merged into one face: a cell of A can touch a cell of B through more than
one pair of faces, and two cells share one face in the mesh data structure. Merging sums the area vectors (so the sums of
section 3 are kept) and area-weights the centroids. The result is ordered by (owner, neighbour). A pair of cells that
have faces on both sides of the interface at once is a fatal error.

`group_pairs` is a different, small helper of `ami_balance`: a counting sort that lists the overlaps of every face.

## 6. Source map

| Unit | Contents |
|---|---|
| `ami_geometry` | `ami_plane_basis`, `ami_clip_convex`, `ami_polygon_area_centroid`, `ami_face_overlap` |
| `ami_supermesh` | `supermesh_search` (front and brute force), types `overlap_list` and `face_set` (faces of a patch described by nodes), `face_set_geometry`, face data and node adjacency, search counters |
| `ami` | `ami_setup` (pairing, driver), `ami_init_patches`, `ami_build_interface` (repeatable), `ami_balance`, `group_pairs`, `ami_insert_faces`, `sort_keys`, reports, `ami_AtoB`, `ami_BtoA`, parameters; sliding: `ami_find_zone`, `ami_update`, `ami_remap_faces`, `ami_free_overlaps` |
| `moving_mesh` | for the sliding mesh: `mm_init_sliding`, `mm_rigid_setup`, `mm_rigid_point`, `mm_rigid_vector`, `mm_step_sliding` |

Integration points: `src/cappuccino/files` (three new files after `geometry.f90`, before `moving_mesh.f90`),
`main.f90` (`call ami_setup` after `call read_mesh`; `create_CSR_matrix` again after `mm_advance` when `ami_changed`),
`read_input.f90` (namelist), `sparse_matrix.f90` (`create_CSR_matrix` can be called again), `moving_mesh.f90` (sliding mesh;
AMI together with a mesh motion that does not slide is refused).

## 7. Things that are easy to get wrong

* **Gradients.** Gauss gradients have a baseline error of about 1e-4 for a linear field on stretched meshes. Judge the
  interface with least-squares gradients.
* **Face centroids of a polygonal ring** lie at `R cos(dtheta/2)`, not at `R`: classify patches of a faceted cylinder by
  the nearest radius, not by a tight tolerance (this was the cause of a failing annulus case during development).
* **Coverage above 1.** Excess coverage is the geometric mismatch of the two polygonal surfaces, not a search error; see
  `ami_tol`.
* **Timing figures.** Pair tests (`ss_ntest`) are the meaningful cost measure; the number of clippings is not comparable
  between the two searches because of the bounding-box prefilter.

## 8. Sliding mesh

The AMI of the previous sections is the interface of a static mesh. A sliding interface needs nothing new in the discretization,
because the supermesh faces are ordinary inner faces; what is new is that they are rebuilt in every time step and that the mesh on
one side moves.

### 8.1 What moves

`ami_find_zone` marks the cells of the side `ami_slide_side` that touch the interface and everything connected to them through inner
faces (flood fill). This moving region must not contain a cell of the other side (otherwise the setup stops), and `mm_init_sliding`
requires that the region has its own nodes and that every boundary patch is completely inside or outside of it. The region moves
as a **rigid body** (`mm_motion = rotate`, `translate`, `oscillate`; nodes at time t are the initial nodes plus `mm_displacement(t)`,
so the mesh is a function of time only). There is no mesh deformation (no RBF); the cell volumes do not change.

The finite volume geometry of the region is not recomputed from the nodes but transformed with the rigid motion of the time step
(`Rrig`, `Trig`: Rodrigues rotation about `mm_axis` through `mm_center`): cell centres and face centres are points, area vectors are
vectors. The interpolation factors `facint` and the diffusion coefficients `Df` depend only on distances and angles inside the
region and therefore stay as they are. Faces between the region and the rest do not exist as such: the patches of the interface
have `nfaces = 0`; their faces are kept as `face_set` objects (nodes, owner cells, area vector, centroid) and the geometry of
the supermesh is computed from the current node coordinates.

### 8.2 One time step (`mm_step_sliding`)

1. The mass fluxes become absolute (`flmass = flmass + flmass_grid`), the old node coordinates and wall face centres are stored.
2. The nodes of the region are moved, then cell centres, face centres and area vectors of the region (inner faces, boundary faces of its
   patches).
3. Swept volumes of the faces from the existing `mm_swept_volumes` (exact for the linear motion of the nodes; faces without nodes,
   i.e. the supermesh faces, give zero), and `flmass_grid = den/dt * flux_grid`. For a rigid motion the sum over the faces of a cell is zero
   to round-off (measured: 1e-17), so `vol = volo` and the volume source of the pressure equation vanishes.
4. The velocity of the fluid at the moving walls is set to the velocity of the face (the normal component corrected with the swept
   volume as in the deforming-mesh case). Walls in `mm_fixed_patch` are skipped.
5. `ami_update`: the supermesh is built again for the new positions, the area vectors are balanced (section 3), and the faces are
   inserted. The new faces carry grid flux zero and the absolute mass flux `den_f (u_f . S)` interpolated from the velocity of the
   previous time level.
6. The fluxes become relative to the new mesh again (`flmass = flmass - flmass_grid`).

The velocity is the absolute velocity and the convection uses the relative flux (arbitrary Lagrangian-Eulerian form), as for the
deforming mesh. The supermesh faces do not move normal to themselves when the interface is a surface of revolution (rotation) or
a plane (translation); the motion of the patch faces themselves is neglected in the grid flux, an error of order `(omega dt)^2` for
a rotation about an axis that is not the axis of the surface.

### 8.3 Renumbering when the cell pairs change

`ami_insert_faces` does the work of the first setup again with the numbers of the previous interface faces replaced. If the set of
(owner, neighbour) pairs is the same as in the previous step (most steps: the overlaps change continuously and a pair appears or
disappears only when a vertex passes an edge), only the geometry of the faces is overwritten (`ami_changed = .false.`). Otherwise
the faces are sorted again, the boundary faces shift, and `ami_map` (old face to new face, 0 if the face disappeared) and
`ami_nFacesPrev` are set. `moving_mesh` then remaps all face arrays that persist between time steps with `ami_remap_faces`
(`flux_grid`, `flmass_grid`, `flmass`, `flmasso`, `flmassoo`, `flmassooo`), and `main` calls `create_CSR_matrix` again, because the
pattern of the sparse matrix depends on the faces. The linear solvers keep no state tied to the pattern. The boundary value arrays
are indexed by `numCells + ib` and are not affected (`numTotal` does not change); `create_CSR_matrix` was made callable more than
once for this (it releases and allocates the pattern and `h(nnz)`; the source and coefficient vectors are allocated only once).

### 8.4 Why this is robust, and what it does not do

* The supermesh is built from nodes, so any position of the two meshes gives a valid, closed, conservative interface: coverage,
  closure and flux balance are properties of every step (reported in the monitor line `Sliding mesh: max node displacement = ...`:
  displacement, number of supermesh faces, whether the pairs changed, cell closure, largest correction, swept volume of fixed
  boundary faces).
* The interface needs to be fully covered in every step, hence a surface of revolution (rotation) or a plane (translation). A
  rotor that leaves the stator behind a plane interface would need a different treatment.
* Not covered: several sliding interfaces, cyclic AMI (an interface that is partially covered, mapped by a rotation: one blade
  passage), restart, deforming meshes, compressible flow.

### 8.5 Things that are easy to get wrong in a sliding simulation

* **Under-relaxation.** SIMPLE with `urfU = 0.9` and `urfP = 0.3` diverges exponentially for the transient Taylor-Couette case with a
  completely static mesh as well (continuity error grows by a factor of 8 in ten iterations), which at first looked like a defect of
  the sliding mesh. It was not: `urfU = 0.7` or `urfP = 0.1` converges. Check this first when a moving-mesh case diverges.
* **`merge()` evaluates both arguments**: `merge(a%cell(i), b%cell(i), cond)` reads out of bounds when the arrays have different
  sizes (found with `-fcheck=all` in `ami_find_zone`).
* **Slivers are normal.** A sliding interface passes through positions where overlaps of arbitrarily small area exist. They are kept
  (up to `ami_epsArea`); the closure solver of section 3 has to be robust against them.
