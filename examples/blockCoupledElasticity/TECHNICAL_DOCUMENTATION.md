# elasticity - technical documentation

Reference: P. Cardiff, Z. Tukovic, H. Jasak, A. Ivankovic, Computers and Structures 175 (2016) 100-122 (equation numbers below refer
to it). Source: `applications/blockCoupledElasticity/`.

## 1. Model

Small-strain linear elasticity, static equilibrium of every cell,

    sum_f F_f + f V = 0,    F_f = n_f . sigma_f |S_f|,    sigma = mu (grad u + grad u^T) + lambda tr(grad u) I      (Eqs. 1-5)

mu = E / (2(1+nu)), lambda = nu E / ((1+nu)(1-2nu)) (3-D, plane strain) or nu E / ((1+nu)(1-nu)) (plane stress, `plane_stress`).
`f` is the body force per unit volume. The displacement `u` is stored at cell centres and at boundary-face centres: N = numTotal =
numCells + numBoundaryFaces block rows (Eq. 24), the standard freeCappuccino layout (boundary face `iface` owns unknown
`numCells + iface - numInnerFaces`). The system is `A u = b` with 3x3 blocks, solved in one go.

## 2. Face force operator (`face_flux_operator`, Algorithms 1 and 2)

For a face with outward (owner) normal n = S/|S|, `d` the vector between the two cell centres (owner to boundary-face centre on
boundary faces) and C = mu I + (mu+lambda) n n = (2mu+lambda) n n + mu (I - n n):

* traction split T = T_n + T_t, Eq. (6);
* **normal part**, central differencing, Eqs. (7), (8): `C Df (u_N - u_P)` with `Df = |S|^2/(S.d)` (= |Delta_f|/|d_f|, geometry module's `Df`);
* **tangential part**, Finite Area method, Eqs. (9)-(12), (15), (16): the surface gradient of the face is the sum over the edges e,
  `grad_t u = 1/|S| sum_e L_e m_e (x) u_e`, `m_e = e x n` the in-plane unit conormal (the sign is fixed to point away from the face
  centre, so it does not depend on the node order), `u_e` the edge value (mean of the two end-point nodal values). It enters F as
  `1/2 w_{p,pc} L_e [ mu m_e (x) n + lambda n (x) m_e ] u_pc` for every end point p and every point-cell neighbour pc of p;
* **non-orthogonal correction**, implicit: `kappa = S - Df d` and the additional block `1/2 w L_e (kappa.m_e)/|S| C` on the same
  entries (Algorithm 2). This uses the extended stencil (Fig. 4): the row of an entity couples to all entities that share a node.

The force on the neighbour is -F, so every inner face is assembled once and the discretisation is conservative. Matrix sign:
positive diagonal (the paper's matrix with the opposite sign): inner face adds `-B` to row P and `+B` to row N, `b = f V`.

### Nodal interpolation (`compute_point_weights`, Eqs. 13, 14)
Nodal values are the least squares linear fit through all point-cell neighbours (cells and boundary faces) of the node, with weights
`omega_j` (`pc_weighting`: 1, 1/|r_j - r_p|, 1/|r_j - r_p|^2), evaluated at the node. This is linear in the neighbour values, so
the weights `w_j` (sum = 1, linear fields exact) are computed once and stored (`nodew`). The 3x3 normal matrix is inverted by an
eigen-decomposition pseudo-inverse (a flat neighbourhood gives the minimum-norm fit).

### Two printed formulas
The non-orthogonal term of Algorithm 2 is printed without `1/|S|`, and Algorithm 1 has a factor `|S|` that makes the normal term
dimensionally inconsistent (`kappa` is an area vector, `Df` is already area/length). Implemented without both. Check: patch test,
2e-12 with the factor, 15 % without it (the case `patch --n 4 --seed 1`).

## 3. Boundary conditions (`assemble_system`, boundary part)
Each boundary face has one block row (3 equations) for its unknown u_b, and its force operator also enters the owner cell
equation (that is how the boundary value couples with the interior):

| kind | row of u_b |
|------|-----------|
| `displacement` | u_b = U_b (identity block), Eq. (17) |
| `traction` / `pressure` / `free` | F_b(u) = T_b |S_b|, Eq. (18); `pressure`: T = -p n; `free`: T = 0 |
| `symmetry` | `(nn) u_b + (I - nn)[(u_b - u_P) + (1/Df)(kappa . grad_t u)_b] = 0`: normal displacement zero (Eq. 20) plus zero normal gradient of the tangential displacement (Eq. 21), both in one block row; the tangential part is scaled so that the diagonal block is I |

The same operator gives the reactions: `compute_patch_forces` sums F_b(u) over the faces of a patch; the global balance
`sum F_b + f V_total = 0` is printed (1e-13 relative in all validation cases).

## 4. Linear system (`elast_stencil`, `elast_solver`)
* Block CSR `ia, ja, idiag`, one 3x3 block per entry, columns sorted per row; `find_entry` is a binary search. The stencil is built from
  the node -> entity connectivity (a row couples to all entities that share a node), memory about 9 x 8 B x nnz.
* Rows are multiplied by the inverse of their diagonal block (diagonal becomes I), which equilibrates cell and boundary rows
  (stiffness 1e11 Pa against unit identity rows).
* `bicgstab` (default) and `gmres` (restart `gmres_restart`) with right preconditioning; 3x3-block **ILU(0)** (`ilu0`, IKJ variant on
  the stencil pattern), block Jacobi, or none; `direct`: dense LU with partial pivoting (limit `maxdense` = 9000 unknowns);
  `amg`: right-preconditioned flexible GMRES(`amg_restart`) with one cycle of `block_amg3` as preconditioner. The hierarchy is built
  from the scaled matrix: aggregation on the Frobenius norm of D_i^-1 A_ij (strength `amg_strength`), piecewise constant prolongation,
  Galerkin coarse operators, W-cycle, 3x3 block ILU(0) (or Gauss-Seidel) smoother, dense LU on the coarsest level (<= `amg_coarse_rows`).
  It is the 3x3 copy of freeCappuccino's 4x4 `block_amg.f90`: only the block size and the unrolled small-matrix helpers changed.
* Convergence: `||b - A x|| / ||b|| <= solver_tol` (on the scaled system), or absolute `solver_tol_abs`.

## 5. Post-processing (`elast_post`)
Gauss gradient on the cell, face values from the nodal values with the triangle-fan weights of `geometry.f90` (the face centroid
used by the mesh reader) on inner faces and the unknown u_b on boundary faces: exact for linear fields on any mesh with planar faces.
The `.vtu` displacement is point data: `interpolate_to_nodes` (elast_stencil) applies the nodal least squares weights to the cell and
boundary-face unknowns, exact for linear fields (checked on the patch test to the Float32 resolution of the file).
Stress sigma = mu (G + G^T) + lambda tr(G) I, stored in VTK order (xx, yy, zz, xy, yz, xz), von Mises sqrt(3/2 s:s).

## 6. Code map

| module / routine | role |
|------------------|------|
| `elast_parameters`: `read_elasticity_input`, `lame_coefficients` | namelist, validation |
| `elast_stencil`: `create_extended_stencil`, `compute_point_weights`, `sym3_pinv`, `find_entry` | pattern and nodal weights |
| `elast_fields`: `allocate_elast_fields`, `setup_boundary_conditions` | arrays, patch -> kind |
| `elast_assembly`: `face_conormal`, `face_geometry`, `face_flux_operator`, `symmetry_row_operator`, `boundary_displacement`, `boundary_traction`, `assemble_system` | operator and matrix |
| `elast_solver`: `scale_by_block_diagonal`, `setup_preconditioner`, `bicgstab_solve`, `gmres_solve`, `direct_solve` | linear algebra |
| `elast_post`: `compute_stress_fields`, `compute_patch_forces`, `compare_with_linear_field` | results |
| `elast_output`: `write_solution`, `write_samples`, `write_monitor` | files |

## 7. Validation: see `README.md`. Summary of what each test exercises
* patch test: all terms of the face operator (normal, tangential, non-orthogonal), displacement and traction rows, nodal weights,
  Gauss gradient, on skewed tetrahedra;
* cantilever: bending, coupling of the displacement components, traction/displacement/free/symmetry patches;
* column: body force, symmetry rows, hexahedra and tetrahedra; cylinder: curved geometry, `pressure` patches, plane strain/stress.
Not validated: non-uniform material, polyhedra with more than 4 nodes per face other than quadrilaterals (the examples contain
triangles and quadrilaterals), large meshes (largest case 3200 cells).

## 8. Known limitations and open points
Listed in `README.md`, "Things to know": ILU(0) on slender beams (use `amg`; its iteration count grows slowly with the mesh), singular one-layer orthogonal hexahedral 2-D
slab with two symmetry planes (cause not found), planar faces, `nomax` = 6, uniform material, static, serial, no periodic patches.
