# amr - technical documentation

Modules: `refinement_tree`, `mesh_cutter`, `candidates_hessian`, `amr` (all in `src/mesh`, in this order in `src/cappuccino/files`)
and the application `applications/amr/amr_main.f90`.

## 1. Overview of one adaptation step

```
 mesh (polyMesh) + tree state (amr/) + field(s) -> eta(c), n(c)             candidates_hessian
 eta, n, constraints   -> cells to bisect (plane n.x = d), sibling pairs to merge
 tree: bisect leaves, collapse pairs                                         refinement_tree
 new mesh = replay of all cuts of the tree, in node order, on the initial mesh   amr_replay -> mesh_cutter
 map old cells -> new cells from the two trees (same / part of / made of)    build_map
 fields: prolongation (limited linear), restriction (volume average), flux   amr_map_field, amr_map_flux
 write mesh, state, restart, partition
```
The initial mesh is never modified. The current mesh is a function of the initial mesh and the tree only. That is the point of
Mitchell's refinement tree: refinement is a local operation on the tree (a leaf gets two children), coarsening is the inverse (two
sibling leaves are removed), and the mesh, the load balancing and the field transfer are all derived from the tree.

## 2. Refinement tree (`refinement_tree`)

Binary tree stored in arrays (no pointers, no allocation per node):

| array | meaning |
|-------|---------|
| `parent(node)` | parent node, 0 for a root |
| `child(1:2,node)` | children, 0 for a leaf; `child(1)` is the part on the negative side of the plane |
| `level(node)` | depth, -1 for a removed node |
| `plane(1:4,node)` | `nx, ny, nz, d` of the plane `n.x = d` of an internal node (unit normal) |
| `rootOrder(i)` | roots in the order of traversal (Morton order of the centroids, `reftree_sfc_order`) |

`nRoots` roots (the cells of the initial mesh) are numbered `1..nRoots` and never removed; the children of a node are always numbered after it, so replaying
the nodes in increasing order is a valid order of cuts. 4 integers and 4 reals per node: 48 bytes (`reftree_memory`).
`nLeaves` is the number of cells of the current mesh.

| routine | what it does |
|---------|--------------|
| `reftree_init(tree,nRoots)` | tree of `nRoots` roots |
| `reftree_bisect(tree,node,nx,ny,nz,d,c1,c2)` | leaf -> internal node, two new leaves |
| `reftree_collapse(tree,node,ok)` | merge the two leaf children of `node` back into it |
| `reftree_compact(tree,old2new)` | remove flagged nodes, parents stay before children |
| `reftree_leaves`, `reftree_subtree_leaves` | leaves in the depth-first order, leaves below a node (iterative, with a stack) |
| `reftree_find_leaf_ancestor(tree,node,flag)` | first node with `flag > 0` on the path to the root |
| `reftree_partition(weight,nparts,part,imbalance)` | cut the leaf list into pieces of equal weight |
| `reftree_sfc_order(x,y,z,order)` | Morton order of points (21 bits per coordinate, heap sort of the keys) |
| `reftree_write`, `reftree_read` | formatted file: `nRoots nNodes`, `rootOrder`, one line per node `parent child1 child2 level nx ny nz d` |

**Partitioning (Mitchell's RTK).** Leaves in depth-first order (first child first, roots by `rootOrder`) form a one dimensional list in
which neighbours in the list are close in space; a piece of this list of the right weight is a compact subdomain.
`reftree_partition` assigns every leaf, by the position of its middle in the cumulative weight, to one of `nparts` pieces. After a
refinement only the cuts move. `amr_partition` gives the process of every cell of the current mesh (weights default to 1) and the
application writes it to `amr/partition` (one number per cell, 0-based). In the test with 76992 cells in 16 parts the imbalance
is 1.000. The mesh is not redistributed: see the limitations in `README.md`.

## 3. Mesh cutter (`mesh_cutter`)

### Data (`polymesh_type`)
Face based description of freeCappuccino with the four entities of the mesh: **points** `px,py,pz`; **faces** `fnode(nomax,f)`, `fnn(f)`
(node list, normal outward from the owner), `fown(f)`, `fnbr(f)` (0 on the boundary), `fpatch(f)`; **cells** as lists of faces
`cface(c)%v(1:n)`; **edges** are implicit in the node lists and are tracked where a cut splits one (the edge registry below). `fbase(f)` is the face of the
initial mesh the face is a part of (0 for a face made by a cut). Arrays have room to grow; the mesh is *finalized*
(`polymesh_finalize`) into the layout of `geometry`: inner faces first, `owner < neighbour`, sorted by owner and neighbour, the boundary faces
grouped by patch in the order of the patches. The cut cells keep the numbers: the negative part keeps `c`, the positive part is `nCells+1`.

### Cutting a cell (`polymesh_cut_cell(pm,c,n,d,ok,newCell)`)
1. **Classification.** The signed distance of every point of the cell to the plane; a tolerance (relative to the extent of the cell) puts points
   on the plane. The plane must pass through the inside of the cell.
2. **Intersection points.** A point on each cut edge (an edge with end points on different sides), shared by the faces that have the edge.
   *Hanging vertices*: a face of the cell that was already cut from the other side has points on its edges that are not in the node
   lists of this cell's faces: the edge registry (a hash table keyed by the sorted pair of end points, `edgesplit_get/put`) is used to
   expand the polygons of the faces with the points that earlier cuts made on their edges, recursively. An intersection point that
   coincides (within `1e-6` of the cell size) with an existing point of the cell on the plane is that point (*welding*); this is the case when
   cuts of two cells cross on a shared edge.
3. **Clipping of faces.** Every face crossing the plane becomes two faces (negative and positive part), points in a straight line are removed (a face
   keeps at most `nomax` points). Both keep the owner and the neighbour of the original; a neighbour on the other side of the face gets an
   additional face. Faces entirely on one side stay as they are.
4. **Cut face.** The edges in the plane of the negative side polygons, reversed, are chained into one closed loop: the new inner face,
   owner = negative part, neighbour = positive part. If the edges do not form a single loop (non-convex cell cut in several places),
   the cut is refused.
5. **Checks, then commit.** Volumes of both parts (positive, each at least `minFrac` of the volume, default `1e-4`), sum equal to the volume of the cell (`1e-8`),
   the size of the cut face. Nothing is changed in the mesh before all checks pass: `ok = .false.` and `cut_reason` (public) says why.

Reasons of refusal (`cut_reason`): 1 normal of zero length, 2 cell with too many or less than 4 faces, 3 overflow of the work arrays, 4 plane does not
cross the cell, 5-8 work arrays of the faces too small, 9 and 10 a clipped face (negative / positive part) would have less than 3 or more than `nomax` points, 11-13 the edges of the cut
cannot be assembled, 14 the chain of the cut edges does not close, 15 the cut edges make more than one loop, 16 cut face with more than `nomax` points,
17 a part with zero or negative volume, 18 volumes do not add up, 19 a part smaller than `minFrac`. In the tests 14 is by far the most frequent (oblique planes in cells with hanging vertices); 9 and 10 occur rarely.

### Geometry and checks
`polymesh_geometry(pm,g)` computes cell centres and volumes, area vectors, face centres and the interpolation factor of inner faces with the formulas of
`geometry` (triangulated faces, the decomposition of Wang for volume and centroid, `facint` of the variant `|jP|/(|jP|+|jN|)`):
the numbers are identical to those of the module (tested in `test_mesh_cutter`). `polymesh_check` reports the largest closure error
`|sum S| / sum |S|`, negative volumes, faces with a wrong orientation, wrong order and the largest face. `polymesh_cell_extent` gives the range of
the projections of the points of a cell on a direction, needed to choose the plane.

### Input and output
`polymesh_from_geometry` (from the `geometry` module), `polymesh_read_native(pm,dir)` reads `dir/{size,points,faces,owner,neighbour,boundary}`;
`polymesh_write_native(pm,dir)` writes `dir/polyMesh/...` (note: the directory that contains `polyMesh`), points that are no longer used are dropped.
`polymesh_write_vtk_templates(pm,dir)` writes `dir/vtk/mesh/mesh_0_0.vtu` (cells as VTK polyhedra, type 42) and `mesh_<ib>_0.vtp`, the templates
the solver's VTK writer completes with the fields; the layout is the one of `examples/coupledPU/vtkmesh.py`.

## 4. Candidates and directions (`candidates_hessian`)

**Hessian.** `hessian_scalar_field(phi,hess)`: the gradient by the Gauss theorem (linear interpolation of `phi` to the inner faces with `facint`, the boundary value
`phi(numCells+iface-numInnerFaces)` on boundary faces), then the Gauss theorem once more for each component of the gradient (linear interpolation of the
gradient to inner faces, the cell gradient on boundary faces); symmetrised. `hess(:,c) = (xx,xy,xz,yy,yz,zz)`.

**Eigenvectors.** `eigen_sym3(a,lam,vec)`: Jacobi rotations, eigenvalues in the order of decreasing absolute value.

**Error and direction.** For the direction `n`, `eta(n) = n^T |H| n  h_n^2`, `|H| = R |Lambda| R^T`, `h_n` the extent of the cell in the direction `n` (this
is the interpolation error of a linear representation, over the cell, in the direction `n`; it has the dimension of the field). The candidates are the distinct (angle of
less than `acos(dirTol)`, 0.99) normals of the faces of the cell (`mode = 'faces'`, the direction stays aligned with the mesh, the default) or the three
eigenvectors of `|H|` (`mode = 'hessian'`, the most effective direction according to the Hessian, but the planes are oblique and more cuts are
refused). `eta(c)` is the largest `eta(n)`, the direction is that `n`, the plane is at the middle of the
extent of the cell in the direction `n`: `d = (smin+smax)/2`. If only the cell sizes matter, `hess = I` gives `eta = h^2` and the longest direction
(used in `test_amr_map`).

**Another error estimator.** `candidates_select_cells` takes any `eta(1:nCells)` and `ndir(1:3,1:nCells)`; with `candidates_direction(pm,c,hess,...)` and an
arbitrary symmetric `hess` the direction is chosen in the same way.

**Selection (`candidates_select_cells`).** The threshold is `etaRefine`, or, if `fracRefine > 0`, the value such that that fraction of the cells is above it (60 bisections of the
threshold, `O(60 N)`). The candidates are sorted by decreasing `eta` and the constraints are applied one by one:
`level(node) < maxLevel`, `volume/2 >= minVol`, grading (`gradeRatio > 0`: `volume/2 >= (volume of the smallest neighbour)/gradeRatio`; a face based method does not need grading
for the correctness, only for the quality of the mesh), at most `maxCells` cells in total (the largest `eta` first). Coarsening: two cells that are the two children of one node and
both have `eta < etaCoarsen` (default `0.1 *` the threshold of refinement) and are not marked for refinement are merged (the node is returned in `coNode`).
The cutting planes are those of `ndir` and `d`: for a cell cut after a refinement the plane is that of the cell it is in at the time of the selection.

## 5. Driver (`amr`)

### State (`amr_type`)
`base` (initial mesh, with the lists of faces), `cur` (current mesh), `tree`, `cellnode(c)` (the leaf of cell `c`), `nAdapt`. Memory in the test with 76992 cells:
583 bytes per cell for all three (the two meshes dominate), `amr_memory(a)`.

### Regeneration of the mesh (`amr_replay`)
`nodeCell(root i) = i`. For every node in increasing order that is an internal node and has a cell, cut that cell by the plane of the node: `nodeCell(child1) = c`,
`nodeCell(child2) = newCell`. If the cutter refuses a cut, the subtree is **pruned** (the node becomes a leaf, the descendants are flagged removed and skipped, `nLeaves`
is corrected), so the tree always describes the mesh that exists. After the replay the mesh is finalized and `cellnode` is filled from the leaves. The cost is that of the
cuts, `O(number of cuts)`, independent of the cells that are not cut: 12992 cuts in 0.07 s, 20023 cuts in 0.19 s (the second includes the cuts of the first step: 33000).
Replaying all cuts, instead of cutting the current mesh, is what allows coarsening and keeps the registry of split edges consistent with the tree.

### Map between meshes (`build_map`)
From the old tree and the new (not compacted) tree, which share the node numbers. For a new cell `n`: if `n` is a leaf of the old tree, it is the **same cell** (`kind = 0`);
if an ancestor of `n` is an old leaf, it is a **part of an old cell** (`kind = 1`, `src`); otherwise `n` was an internal node of the old tree and the cell is **made of** the old leaves
below it (`kind = 2`, list `rptr/rlist`). Boundary faces: for every new boundary face the old boundary face with the same `fbase` that is the closest (`bsrc`), found with a sorted
list of `(fbase, face)` keys and a binary search. The map keeps the old mesh and the geometry of both meshes (`gOld`, `gNew`).

### Cell fields (`amr_map_field(map,phiOld,phiNew[,limit])`)
Arrays have the layout of the solver, `numTotal` = cells followed by boundary faces.
* kind 0: copy.
* kind 1: `phi_old(P) + alpha grad(phi).(x_new - x_P)`. The gradient is a weighted least squares gradient (weights `1/d^2`, neighbours across inner faces, boundary faces by the boundary value at the face centre):
  exact for a linear field on any mesh; a ridge is added only if the 3x3 matrix is nearly singular (a one layer mesh), the gradient normal to the layer is then zero.
  `alpha` is the Barth-Jespersen limiter (so that no value of the reconstruction exceeds the minimum and maximum of the cell and its neighbours at the face centres), `limit = .false.` switches it off.
* kind 2: volume weighted average of the old cells.
* boundary values: the value of the old boundary face (`bsrc`), piecewise constant; this keeps a Dirichlet value exactly.

**Conservation.** The centroids of the children of a cell, weighted by their volumes, are the centroid of the cell, so `sum V_child (phi_P + alpha g.(x_child - x_P)) = V_P phi_P`
for any gradient and any `alpha`; restriction is the volume average. The integral of a field over the domain is therefore conserved up to the accuracy of the centroids (`1e-16` for planar faces,
see the table in the README). The prolongation of a linear field is exact (limiter off).

### Mass flux (`amr_map_flux`)
Continuity is the property of the flux a segregated solver needs most: a flux reconstructed from the mapped velocity (`rho u_f . S`) is not conservative, and a restart from it
needs about 60 iterations to recover even if the mesh did not change. `amr_map_flux` keeps the flux of the solver:
* new inner face between `A` and `B`, both the same as before or made of old cells: the sum of the old fluxes through the old faces between the old cells of `A` and of `B` (oriented from `A` to `B`);
* a part of an old cell is one of the two: the new face is a part of an old face, it gets the flux density of the closest old face between the old cells, times its own area vector `S_new.S_old/|S_old|^2 flux_old`;
* a face inside an old cell (the cut face): the flux that makes the cell conservative; solved cell by cell for a cell that has one unknown face (iterating up to 20 times, so chains of cuts are solved);
* boundary faces: the flux density of the old boundary face (`bsrc`) times the new area vector;
* any face left (`nFallback`; none in the tests): `rho u_f . S` from the mapped velocity.

For a constant velocity the flux is exact on all faces (`<= 9e-17`) for hexahedra, tetrahedra and 2D meshes, over refinement and coarsening.

### Restart file (`amr_map_restart`)
The restart file of the solver (`write_restart_files`) is a gfortran unformatted sequential file with 4 byte record markers. It is read as raw records (`amr_read_records`) and the kind of
a record is recognised by its size: `numTotal` reals (a field: `u, v, w, p, te, ed, t, vis, uo, vo, wo, teo, edo, to`) mapped with `amr_map_field`;
`numFaces` reals (the mass flux, `flmass`) mapped with `amr_map_flux` using the three records that follow it (`u,v,w`); a number of reals equal to the number of faces of the patches of type `wall` (`visw`):
the value of the old wall face; any other record (`itime, time`, `gradpcmf`, empty arrays) is copied. Records are written back with `amr_write_records`.
`amr_restart_field` reads one field of the restart file, `offset` records after the flux (`u` = 1, `v` = 2, `w` = 3, `p` = 4, `te` = 5, `ed` = 6, `t` = 7), for the error estimate.
The recognition by size stops working if `numTotal = numFaces` (the code stops).

## 6. Application (`applications/amr`)
1. read the namelist, `read_mesh` of `geometry` (cell geometry, boundaries),
2. read the state (`amr/`) or start from the mesh as the initial mesh (`amr_init`; the roots are put in Morton order),
3. error estimate: for every field (the range normalised Hessian estimate, largest over the fields) or the analytic indicator,
4. `amr_adapt`, report (selected and done cells, refused cuts, cells before and after, time of the mesh generation, quality of the new mesh, memory),
5. write `polyMesh/`, `vtk/mesh/` templates, `amr/{base/polyMesh,tree}`, the restart file (conservation of `u` is reported), the partition.
`analytic` indicators: `tanh(d/width)` with `d` the signed distance to a plane or a sphere, at cell centres and boundary face centres.

## 7. Cost and scaling
* Hessian estimate: two sweeps over the faces for the Gauss gradients, `O(F)`, and per cell a Jacobi decomposition and the projection on `n_faces` directions with the cell extent, `O(F)`;
* selection: `O(N)`, plus a sort of the candidates (heap sort of `int8` keys, `O(N log N)`);
* mesh generation: `O(cuts)`, the work per cut is linear in the number of points of the faces of the cell, with a bounded work space (64 faces, 16 points per face, 256 new points per cut);
* map: `O(N)` plus the sorting of the boundary faces; field transfer `O(F)` per field.
Measured: 64000 hexahedra, 12992 cuts: mesh 0.07 s; the application (reading, estimate, writing) 1.8 s on one core.

## 8. Parallel use
The module is serial, in `src`. What the design offers for `src-par`: (1) the tree is local data of a root, so a process can hold the trees of its roots only; the partition by `reftree_partition` assigns
whole leaves in the order of the depth-first traversal, and changes only a little after adaptation; (2) a cut changes only the faces of the cell and of its neighbours, so an adaptation step needs the
exchange of the faces on the process interfaces (the faces that are split must be split in the same way on both sides: the same plane, stored in the tree, determines the same intersection points);
(3) the edge registry is local. Not done: the exchange of the tree between processes, the migration of cells, the update of the interface communication tables.

## 9. Known limitations and open points
* `nomax = 6`; oblique cuts in cells with several hanging vertices are refused in a few per cent of cases (the reason is almost always 14: the chain of the cut edges does not close because an existing point
  lies on a cut edge under another edge id; the welding handles the common case, not all). Refusals are safe.
* The error estimator uses Gauss gradients with linear face interpolation, which is first order accurate on skewed faces (hanging faces included): the Hessian is only a rough indicator at coarse-fine interfaces.
* Accuracy of the solver on meshes with hanging faces: see the Ghia comparison in `README.md`; a face based correction for the deviation between the line of the cell centres and the face centre
  would be the next improvement (outside this module).
* The restart records of the additional models and the file `statistics` are not mapped; `lread = T` of the solver needs the mapped `restart` and the `0/` directory.
* Boundary face values are piecewise constant after a refinement.
