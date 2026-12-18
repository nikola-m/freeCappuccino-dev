# Parallel (MPI) pressure-based solver `cappuccino-mpi`

The pressure-based solver in `src/cappuccino` can be built as a serial program (`bin/cappuccino`) or as an SPMD program
for distributed memory (`bin/cappuccino-mpi`). Both are made from the same sources: the MPI version is compiled with
`-DUSE_MPI` and `FC=mpif90`; without `USE_MPI` all parallel calls reduce to identities (empty halos, `par_sum(x) = x`).
`./Allmake` builds both (the MPI one only if `mpif90` is found).

```sh
cd case                      # native mesh in polyMesh/, initial fields in 0/, input.nml
decomposeMesh 4 metis        # or rcb / rib; creates processor0..3/ (mesh, 0/ fields, cellmap, facemap, process)
mpirun -np 4 cappuccino-mpi input.nml monitor restart
```
Every process changes into `processorN/` at start (`parallel_start`), reads the case-level input file as `../input.nml`, and
writes its monitor, restart and VTK files there. Process 0 additionally writes `solution_fields_<itime>.vtm` into the case
directory, which collects the pieces of all processes (open it in ParaView). The VTK templates (`vtk/mesh`) of a subdomain
are created at start from its native mesh when they are missing. Restart works on the same decomposition. `decomposeMesh <n> [method] restart` splits the restart file of the undecomposed case.
The standard output of the processes other than 0 goes to `processorN/log`.

## Method
* Cell-based domain decomposition, one halo layer. Subdomain boundaries are patches of type `process`.
* The halo value of the neighbour cell across a `process` face lives in the boundary slot `numCells + k`
  (`= iBndValueStart(ib) + i`) of the `numTotal` arrays, where the serial code keeps the boundary value.
  `halo_exchange(fine_halo, phi)` (1d and 2d versions, non-blocking) refreshes these slots.
* A process face is an *inner-like* face whose neighbour is the halo slot. Each assembly routine (momentum, pressure
  correction, scalars, turbulence, energy, coupled p-U, ASIMPLE) exchanges the fields it needs, computes the face coefficients
  with the same routine as for inner faces (passing `iface`, `facint(iface)`, `Df(iface)`), and fills **only the owner row**:
  `a(kpro(iface-numInnerFaces)) = coefficient`, `a(diag(ijp)) -= coefficient`, `su(ijp) += source`. The neighbouring process does
  the same independently; the discrete equations are symmetric so fluxes agree up to the sign.
* The CSR matrix has extra columns for the halo cells (column index > numCells, last in the row), so
  `a(diag) = sp - sum(off-diagonal)` works unchanged. `kpro(:)` indexes these elements.
* Gradients: `grad`/`grad_gauss`/`grad_lsq`... copy the field, exchange it, compute, exchange the gradient (the gradient is valid
  in the halo). The caller's own halo is not refreshed: exchange your field before using `phi(ijn)` of process faces.
* Global quantities: `par_sum`, `par_min`, `par_max`, `par_any`; the reference pressure cell `pRefCell` is a case-global index
  (`local_cell`, `global_cell_value`).
* Linear solvers (GS, dpcg, iccg, bicgstab, GMRES): halo exchange of the iterate before every matrix-vector product, global
  dot products; ILU/IC preconditioners are block-local (subdomain), which increases the iteration counts (about 2x for PCG-IC0
  in 2 subdomains, and it keeps growing with the number of subdomains).
* **Global AMG** (`src/linearSolvers/dist_amg.f90`, iteration counts independent of the number of subdomains): aggregation AMG
  whose aggregates stay inside a process (pairs of pairs on the strongest couplings, factor ~4 per level), so that the
  prolongation is process-local while the Galerkin operators `P^T A P` keep the couplings across process boundaries: every
  coarse level is the distributed matrix of the whole problem, with a halo of its own (`xhalo_t`, `xhalo_setup`,
  `xhalo_exchange` in `mpi_module`; the coarse halo is built from the aggregate numbers of the halo cells, no global numbering
  of the fine levels). K-cycle (two flexible minimal-residual steps per coarse level, as AGMG) or V-cycle; hybrid symmetric
  Gauss-Seidel (Jacobi between processes, l1 term at the interfaces) or process-local block ILU(0) as smoother; the coarsest
  level (<= `dam_coarse_size` unknowns) is gathered on all processes and solved by a dense LU, i.e. exactly. Block size 1
  (scalar equations), 3 or 4 (block-coupled). Use it as
  * `lSolverP = 'amgcg'` (also `lSolverU`, `lSolverT`... ): flexible CG, symmetric matrices (pressure, Poisson-type
    equations); `'amggmres'`: flexible GMRES, for the others. The hierarchy of each field is kept between the calls, the
    aggregates are rebuilt every `dam_rebuild`-th call (default 5) or when the sparsity pattern changes, the values are
    refreshed in every call. The tolerances are those of the other `csrsolve` solvers (L1 residual).
  * block-coupled solver: `cpl_amg = 'auto'` (default: global AMG in a parallel run, `block_amg` in a serial run), `'global'`,
    `'local'`; the smoother follows `amg_smoother` (ilu0 by default).
  * all-speeds SIMPLE `asimple_lSolverP = 'amg'`: `pamg_amg = 'auto'|'global'|'local'`.
  Parameters (`dam_*`, namelist): `dam_cycle` (1 V, 2 K), `dam_smoother` ('gs' or 'ilu0': prefer ilu0 on meshes with high
  aspect ratio cells: stretched 2D test 29 -> 15 iterations), `dam_nu1/2`, `dam_theta`, `dam_npass`, `dam_coarse_size`,
  `dam_kratio`, `dam_rebuild`, `dam_verbose` (prints the levels). Iterations per solve, 3D cavity 40^3 (64000 cells) on
  1/2/4/8 subdomains (`examples/parallelAMG/scaling.sh`): pressure ICCG to 1e-6: 79/96/96/96, AMG-CG: 12.3/12.3/12.3/12.4;
  coupled p-U FGMRES per outer iteration: AMG of a subdomain 3.9/8.8/10.1/12.0, global AMG 3.9 on all.

## What is parallel
SIMPLE, PISO (BDF1/2/3, CN), the block-coupled p-U solver (also compressible/all-speeds), ASIMPLE all-speeds SIMPLE, the
compressible `cplbc_*` boundary conditions of both (face-local; the patch area of mass-flow inlets is summed over processes),
temperature, concentration, energy, wall distance, turbulence models using `transport_scalar` and `k_eqn_eddy`
(k-epsilon family, k-omega SST and relatives, Spalart-Allmaras), SGS models with fvx gradients (Gauss, no limiter), all linear
solvers listed above, restart, VTK output.

* Porous media (`porous_media`): zones given by box/cylinder/file (file indices are case-global, mapped with `local_cell`), the
  resistance halos, the body force weighted face pressure on process faces (`process_face_pressure`), global monitors and
  profiles written by process 0 into the case directory. SIMPLE and coupled p-U, as in a serial run.
* Phase change (`phase_change`): the Newton linearised enthalpy equation has process-face rows (the matrix coefficients use the
  halo values of `h`, `T`, `tau = dT/dh`, `c` and of the liquid fraction used for the conductivity); melt fraction, energy
  balance, extrema and the history file are global (process 0 writes `phasechange_history.dat` into the case directory).
* Two-phase CLSVOF (`clsvof`, `twophase_pressure`): geometric (PLIC) advection with the planes of the halo cells as donors on
  process faces; the volume defects clipped from `vof` are passed to the cells of the neighbouring process (`halo_add`, the
  reverse of `halo_exchange`); the layers of the narrow band of the level set are counted through process faces (waves which
  leave the subdomain are sent to all processes with `allgather_real` and continued by the process which owns the cell, at
  most `cl_band+1` rounds); surface tension, the balanced-force correction `fbal` and the volume flux `flvol` are also
  defined on process faces. Serial and parallel results agree to round-off in the advection tests and to the tolerance of the
  linear solvers in the flow cases.

* Statistics (time averaging) are cell based, every process averages its own cells; `statistics.restart` (written with the
  restart files in the `processor<N>` directory, read for `lread = T`) continues the averaging. Monitors (`monitors` file in the
  case directory): `surf_avg_shear`, `wall_force`, `wall_pressure` (the faces of the boundary in the global face order) and
  `mean_ke_diss` give the global values, files are written by process 0 into the case directory. New monitor `probes <file>`
  (x y z per line): the history `probes.dat` of u, v, w, p (and k) in the cells with the nearest centres.
* Turbulence models: all models of `TurbulenceModels` work in parallel (those with own assembly: curvature sensor of the CA
  models, FS-DES, dynamic one-equation SGS use process faces and halo values; the reports are global).

* Moving mesh (`DynamicMesh`, RBF deformation): the control points (nodes of the boundary patches, not of the process patches) of all
  processes are collected and merged (the nodes on the process interfaces appear once, sorted by coordinates), so every process
  solves the same RBF system and moves its nodes consistently; the displacement of a node is a function of its initial
  coordinates only. Faces on process patches are split into triangles from the vertex with the lowest initial coordinates on both
  sides, which makes the geometry and the swept volumes (grid fluxes) of the two sides exactly opposite. After every mesh
  step the centres and volumes of the halo cells are exchanged and the interpolation factor and Df of the process faces are
  recalculated (`mm_refresh_halos`); the grid fluxes of the process faces enter SIMPLE and PISO. The space conservation error
  stays at round-off. Restart works as in a serial run (and has the same small mismatch with an uninterrupted run).
* AMI (arbitrary mesh interface), static and sliding: the supermesh is built from the complete patches, therefore
  `decomposeMesh` puts all cells that own a face of a patch of type `ami` (both sides) into one subdomain (the part that holds most
  of them; it reports their share, which determines the load imbalance). That process builds the supermesh before the halo is
  set up (the supermesh faces are inner faces of that subdomain), the other processes have empty AMI patches. In a sliding
  interface the moving region (`ami_find_zone_par`) is found by propagation through the inner faces and across the process faces,
  all processes move their nodes of the region rigidly, the interface process rebuilds the supermesh in every step
  (`faceGlobal` and the sparse pattern follow its renumbering). Only a single pair of AMI patches slides (as in a serial run);
  the restart of a sliding case is not supported (as in a serial run).
* AMR (application `amr`, offline): adaptive refinement of a parallel run is a cycle of three tools, see
  `examples/amr/parallel_cycle.sh`: `decomposeMesh reconstruct N` puts the restart files of the subdomains together in one
  restart file of the undecomposed mesh, `amr amr.nml` (with `nparts = N`) adapts the mesh and maps the restart file and writes the
  partition by the refinement tree (`amr/partition`), `decomposeMesh N file=amr/partition restart` splits the adapted mesh and
  the mapped restart file into the subdomains. Restart records are recognised by their size (field, flux, wall field, other
  records are copied).

* Gradients `lstsq`, `lstsq_qr`, `lstsq_dm`, `lstsq_fw` use the centre of the halo cell on a process face (`xcb`); `node_gauss`
  interpolates the cell values to the nodes with weights that include the cells of the other processes: the nodes of the process
  faces are collected into a list shared by all processes (sorted by coordinates, `node_interpolation`), and the nodal sums
  (pseudo-Laplacian moments, sums of weights, interpolated values) are completed with one reduction over that list. The nodal
  values (also those written to the VTK files) are equal to those of a serial run. At nodes where all pseudo-Laplacian weights
  vanish (the corner of a Cartesian mesh) inverse distance weights are used (the weights were 0/0 = NaN before, also in serial).
* MHD (`calcEpot`, electric potential formulation): the induced current is exchanged, the reference value of the potential
  is taken from the process that holds the reference cell, the explicit operators (`explDiv`, ...) interpolate with the
  same scheme at the process faces as at the inner faces. Test case: a 2D channel one cell deep (`mkcase.py channel` of
  `examples/coupledPU`, or `examples/hartmann/mkhartmann2d.py`), `decomposeMesh`, compare with the serial run.
* Hemodynamics: the shape of the inlet profile (patch rim, normalisation) is calculated from the faces of the whole patch
  (gathered on all processes; a patch can be split between processes), flow rates and the outlet split are sums over all
  processes; the area statistics of the WSS and the flow rates and pressures of the openings (`wall_hemodynamics.dat`,
  `openings.dat`) are reduced and written by process 0 (in `processor0`); the time integrals (TAWSS, OSI) are per process
  (`processorN/wss_accum`) and survive a restart on the same decomposition. The file with the waveform is searched in the
  working directory (`processorN`) and in the case directory. The block-coupled solver works with hemodynamics.

## Not parallel yet (the program stops with a message, see `read_input.f90`)
Adaptation inside the parallel solver loop (the adaptation is offline, see above), two-phase flow with open (inlet/outlet)
boundaries (only wall, symmetry, empty and process patches are supported by `clsvof` also in a serial run), porous media with
PISO/ASIMPLE, LIS solvers, the block-coupled solver with `cpl_rcInteriorOnly`. Not tested: `rsm_full`, `transition_sst`,
`SAS_k_omega_sst` (they diverge in the serial test setups used, with the same
result in a parallel run; their parallel code paths are the shared ones).

## Rules for new code
1. Loops over all boundaries that set `phi(ijb) = phi(ijp)` must skip `bctype == 'process'` (they would overwrite halo values).
2. Exchange fields before they are read at `ijn` of a process face; arrays used there must be sized `numTotal`.
3. Whole-array operations on `numTotal` arrays with `numCells` arrays: slice with `(1:numCells)`.
4. Sums over cells that are used globally need `par_sum`; do not use `stop`, use `abort_run`.
5. Do not assemble the neighbour row of a process face.
