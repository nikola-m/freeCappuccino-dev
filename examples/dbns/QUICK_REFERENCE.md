# dbns / dbns-fmg-fas - quick reference

## Build / run
```sh
make execut=bin/dbns makefile_dir=applications/dbns BUILD_DIR=build-dbns
make execut=bin/dbns-fmg-fas makefile_dir=applications/dbns-fmg-fas BUILD_DIR=build-dbns-fmg-fas
cd <case> && <repo>/bin/dbns [input.nml]          # default input file: dbns.nml
cd <case> && <repo>/bin/dbns-fmg-fas [input.nml]  # same namelist + the mg_* parameters below
```
`dbns-fmg-fas` = `dbns` + agglomeration multigrid (FAS cycles, FMG start-up) for `time_scheme = 'steady'` and `'dual'`;
explicit schemes and `mg_levels = 1` run exactly as `dbns` (bit-identical results).
Case: `polyMesh/{points,faces,owner,neighbour,boundary,size,cells}`, `0/U`, `0/p`, `0/T`, namelist.
`polyMesh/cells` (VTK cell type + 0-based node list per cell) is needed only for the VTU output.

### Parallel (MPI, domain decomposition) - `dbns-fmg-fas` only
```sh
./Allmake                                          # also builds bin/dbns-fmg-fas-mpi (if mpif90 exists) and bin/decomposeMesh
make execut=bin/dbns-fmg-fas-mpi makefile_dir=applications/dbns-fmg-fas BUILD_DIR=build-dbns-fmg-fas-mpi FC=mpif90 FPPFLAGS=-DUSE_MPI
make execut=bin/decomposeMesh makefile_dir=applications/decomposeMesh BUILD_DIR=build-decomposeMesh FPPFLAGS=-DMETIS LDLIBS=-lmetis
cd <case> && <repo>/bin/decomposeMesh 4 [metis|rib|rcb]        # -> processor0..3/{polyMesh,0}
mpirun -np 4 <repo>/bin/dbns-fmg-fas-mpi [input.nml]            # same namelist, read from the case directory
```
Same sources as the serial binary (`-DUSE_MPI` selects MPI; the serial build contains no MPI calls and refuses a mesh with
`process` patches). Each rank works in `processorN/` (rank > 0: stdout in `processorN/log`). Process boundaries: patches of type
`process` (`procBoundary<p>to<q>`), non-blocking halo exchange. Output: `vtk/dbns_NNNNNN.pvtu` + `vtk/dbns.pvd` in the case
(pieces in `processorN/vtk/`), `vtk/*.dat`, `sample_*.dat`, wall data and `monitor_dbns` collected in global cell/face order;
restart files per process (restart with the same decomposition). Single grid / explicit: same result as serial to round-off;
multigrid: agglomerates stay inside subdomains, so the cycles differ slightly from serial (same converged solution).

## Namelist `&dbns_input` (defaults in brackets)
| group | parameter | meaning |
|-------|-----------|---------|
| case | `title` ['dbns'], `mesh_format` ['nativeMesh'] | |
| gas | `gamma` [1.4], `Rgas` [287.058], `Prandtl` [0.72] | perfect gas |
| viscous | `viscous` [F], `viscosity_law` ['constant' \| 'sutherland'], `mu_ref` [1.716e-5], `T_ref` [273.15], `S_suth` [110.4] | NS terms |
| SGS | `sgs_model` ['none' \| 'smagorinsky' \| 'wale' \| 'sigma' \| 'vreman'], `C_sgs` [-1 = model default], `Pr_t` [0.9] | algebraic eddy viscosity, needs `viscous` |
| RANS (`dbns-fmg-fas`) | `turbulence_model` ['none' \| 'sst'], `turb_production` ['vorticity' \| 'strain'], `turb_limiter` ['strain' \| 'vorticity'], `turb_a1` [0.31], `turb_Tu` [2e-3], `turb_mut_ratio` [0.1], `turb_dtau_factor` [5], `turb_second_order` [F] | k-omega SST, matrix free, advanced in the flow stages; needs `viscous`, 'steady' or 'dual', an inlet/farfield patch for the free stream; see `examples/swbliCylinder` |
| robustness / output (`dbns-fmg-fas`) | `positivity_fix` [T], `restart_reset` [F], `write_wall` [T] | reject non-physical updates (reported); restart with t = 0; `vtk/wall_NNNNNN.dat` (p, q_w, shear, y+) |
| flux | `flux_scheme` ['hllc' \| 'roe' \| 'ausm+' \| 'ausm+up' \| 'slau' \| 'slau2' \| 'rusanov'], `entropy_fix` [0.1], `limiter_pressure_damping` [F], `pressure_damping_power` [3] | Roe entropy fix, fraction of \|u_n\|+c |
| | `lowmach_fix` [F] | Thornber velocity-jump scaling (low-Mach accuracy of roe/hllc) |
| space | `reconstruction` ['linear' \| 'constant'] | MUSCL / 1st order |
| | `gradient_scheme` ['gauss' \| 'lsq' \| 'wlsq'] | fC gradients |
| | `slope_limiter` ['Venkatakrishnan' \| 'Barth-Jespersen' \| 'Michalak' \| 'none'], `venkat_K` [0.01], `limiter_ghosts` [T] | face-based limiters (no CSR) |
| time | `time_scheme` ['rk3' \| 'euler' \| 'rk2' \| 'rk4' \| 'dual' \| 'steady'], `cfl` [0.5], `dt_fixed` [0 = CFL; required for 'dual'] | |
| | `t_end` [1.0], `max_steps` [1000000] | steady: max pseudo iterations |
| dual/steady | `bdf_order` [2], `inner_iterations` [50], `inner_tolerance` [1e-3] | dual: sub-iterations per step |
| | `pseudo_cfl` [1.5], `local_dtau` [T], `steady_tolerance` [1e-8] | 4-stage pseudo-time scheme |
| | `preconditioning` [F], `mach_floor` [0.1] | low-Mach preconditioner, M_r >= mach_floor (about M_inf) |
| | `unsteady_lref` [-1] | dual: M_r >= L_ref/(pi dt c); < 0: L_ref = domain extent, 0: off, > 0: given length (use 0 or the body length for a body in a large far field) |
| restart | `restart` [F], `restart_file` ['restart_dbns'] | written with every solution output and at the end |
| multigrid (`dbns-fmg-fas` only) | `mg_levels` [4] | number of grid levels (1 = single grid); fewer if coarsening stops (< 8 cells or > 80 % kept) |
| | `mg_agglomeration` ['isotropic' \| 'directional'], `mg_max_agg` [0 = 4 in 2D / 8 in 3D], `mg_max_agg_bnd` [0 = 2 / 4], `mg_max_angle` [20] | growth by shared-face count or by \|S\|/d; agglomerate size limits; max. angle between boundary normals (deg) |
| | `mg_cycle` ['V' \| 'W'], `mg_pre` [1], `mg_post` [0] | cycle type, smoothing sweeps before/after the coarse-grid correction |
| | `mg_prolongation` ['distance' \| 'injection'], `mg_smooth_correction` [T], `mg_correction_factor` [1] | correction transfer (Eqs. 19-21 of Lygidakis et al. 2016) |
| | `mg_coarse_cfl` [-1 = `pseudo_cfl`] | pseudo CFL on the coarse levels |
| | `mg_fmg` [F], `mg_fmg_start` [3], `mg_fmg_cycles` [100], `mg_fmg_tol` [1e-2] | FMG start-up (steady): first level, max. cycles and residual drop per level |
| | `mg_smoother` ['point' \| 'line'], `mg_line_aniso` [8], `mg_line_cfl` [0.4], `mg_line_levels` [99] | block line-implicit smoother in cells with anisotropy (AR^2) >= `mg_line_aniso`; CFL in the weak directions (0.4 steady; up to 1.0 dual); levels using lines. Needs `local_dtau = T`, steady or dual time |
| | `mg_write_levels` [T], `mg_verbose` [F] | `agglomerate_L<l>` fields in the VTU files; residual of every level for every cycle (dual) |
| output | `monitor_interval` [10] | line in `monitor_dbns` + stdout every N steps |
| | `write_times` [none, up to 50] | VTU/.dat at these times (time step clipped to hit them) |
| | `write_interval` [0] | VTU every N steps as well |
| | `sample_patches` [none, up to 10], `sample_interval` [0] | `sample_<patch>.dat`: xf yf zf den u v w p of the owner cells, block per time `# t = ...` |

## Boundary types (`polyMesh/boundary`) and the data they take from `0/`
| bctype | uses | notes |
|--------|------|-------|
| `wall` | U (wall velocity), T if Dirichlet (isothermal, NS only) | slip for Euler, no-slip for NS |
| `symmetry`, `empty` | - | `empty` = 2D front/back, exact pressure flux, not in dt |
| `inlet` | U, p, T | full state imposed (supersonic / post-shock inflow) |
| `subsonicInlet` | U, T | subsonic inflow, p extrapolated |
| `outlet`, `pressure` | p | static pressure if subsonic, else extrapolation |
| `farfield` | U, p, T | Riemann invariants; good for subsonic in/outflow and for shock tubes; not with preconditioning at M << 0.1 |
| `transmissive` | - | zero gradient |
For patches that take data, give the value as `Dirichlet` (uniform or nonuniform) in the `0/` files.

## Output
- `vtk/dbns_NNNNNN.vtu` + `vtk/dbns.pvd` (ParaView, with physical time): density, U, p, T, Mach (+ mu_t with SGS;
  + `agglomerate_L2..` with `dbns-fmg-fas`).
- `restart_dbns`: binary restart, rewritten at every output.
- `vtk/dbns_NNNNNN.dat`: `x y z den u v w p T Mach` per cell, header `# time = ... step = ...`.
- `monitor_dbns`: step, t, dt, RMS of d(con)/dt (5 eqs), p min/max, max Mach, inner iterations, pseudo residual (dual: last/first;
  steady: residual / running maximum). Appended to on restart.
- Run in separate directories for different settings (output names do not contain the case settings).
- MPI run: `vtk/dbns_NNNNNN.pvtu` (+ `dbns.pvd`) in the case directory, pieces `processorN/vtk/dbns_NNNNNN.vtu` with the extra
  cell field `process` (rank); the text outputs are written once, in global order; `restart_dbns` in every `processorN/`.

## Recipes
```
! shock tube, sharp:
flux_scheme='roe'  slope_limiter='Barth-Jespersen'  time_scheme='rk3'  cfl=0.5
! 2D/3D unstructured, smooth limiter (better on skewed cells):
flux_scheme='hllc' gradient_scheme='lsq' slope_limiter='Venkatakrishnan'  cfl=0.6
! very strong shocks / robustness first:
flux_scheme='rusanov'  (or reconstruction='constant' to start)  cfl=0.4
! 2D on a one-layer mesh: front/back patches as 'empty'
! steady low-Mach flow (any M <= 0.3):
time_scheme='steady' preconditioning=.true. mach_floor=M_inf  flux_scheme='ausm+up'  (or 'roe' + lowmach_fix=.true.)  pseudo_cfl=1.5
! unsteady low-Mach flow, dt >> acoustic time step:
time_scheme='dual' dt_fixed=... preconditioning=.true. flux_scheme='roe' lowmach_fix=.true. inner_tolerance=1e-3
! dbns-fmg-fas, steady (lid-driven cavity, flat plate):
mg_levels=4..6  mg_cycle='W'  (defaults otherwise: V(1,0) cycles, isotropic agglomeration, distance prolongation + averaging)
! dbns-fmg-fas, dual time on stretched airfoil meshes (NACA 0012 C-grid, M = 0.02):
mg_levels=5 mg_cycle='W' mg_pre=2 inner_iterations=25 unsteady_lref=0.0 slope_limiter='none' pseudo_cfl=0.7 mg_smoother='line' mg_line_aniso=8 mg_line_cfl=1.0   (high aspect ratio, e.g. airfoil boundary layer)
!   (25 cycles leave the sub-iteration residual at ~0.8: raise inner_iterations or lower dt for time accuracy)
! continue a run:
restart=.true.   (t_end / max_steps can be raised; numerics may be changed, e.g. switch the limiter off)
! LES smoke: viscous=.true. sgs_model='wale'  (3D mesh; sigma and WALE vanish in 2D)
```

## Example scripts (`examples/dbns`)
| script | does |
|--------|------|
| `sodShockTube/mksod.py case --nx N` | mesh, 0/, namelists `dbns-{roe,hllc,ausm}.nml` |
| `sodShockTube/sod_check.py file.dat[:label] ... --png f.png` | exact Riemann solution, L1 errors, plot |
| `annularShock/mkannulus.py case --option {1A,1B,1C,2A,2B,2C} [--nr 104 --ntheta 0 --flux hllc --limiter Venkatakrishnan --cfl 0.6 --tend ms]` | Volkov annular channel, R-H post-shock inlet, `case_info.txt` |
| `annularShock/plot_fields.py case --var {den,p,Umag,Mach} --png f.png` | 2x4 contour panels at the written times |
| `annularShock/wall_mach.py case [--thr 0.2 --win 25 --csv f.csv] --png f.png` | Mw/M0 vs l on both walls |
| `run_validation.sh [bin] [workdir] [--quick]` | all of the above |
| `common/hexmesh.py` | writes native polyMesh (+ `cells`) and `0/` files from a list of hexahedra |
| `common/compare_fields.py a.dat b.dat` | rms/max difference of \|U\| and p - mean between two solutions |
| `lowMach/mkcavity.py case [--nx 64 --Re 100 --M 0.1 --flux ausm+up --lowmach-fix --no-precond --cfl 1.5]` | lid-driven cavity, isothermal walls, steady namelist |
| `lowMach/cavity_check.py file.dat[:label] ... [--png f.png]` | centreline velocities against Ghia et al. (Re 100), pressure range, density variation |
| `lowMach/mkairfoil_dbns.py case [--grid o\|c --nt 121 --nr 56 --M 0.02 --Re 5000 --farfield --limiter ... --flux roe --maxit N --unsteady DT --tunsteady T]` | NACA 0012 with `coupledPU/mkairfoil.py`, dbns namelist; `--unsteady`: also `dbns-unsteady.nml` (dual time from the steady restart, multigrid, unlimited, t_end = N + T) |
| `lowMach/airfoil_forces.py case [file.dat] [--cp f.dat --png f.png]` | Cd (pressure/viscous), Cl, Cp, Cf |
| `lowMach/airfoil_force_history.py case [--t0 T --tavg T0 --out f.dat --png f.png]` | Cd(t), Cl(t) from `sample_wall.dat`, time averages for t >= T0, dominant frequency / Strouhal number of Cl |
| `lowMach/mkplate.py case [--Re 1e4 --M 0.1 --nx 100 --ny 48 --y1 5e-4]` | laminar flat plate |
| `lowMach/plate_check.py case [file.dat] [--png f.png]` | Cf against Blasius |
