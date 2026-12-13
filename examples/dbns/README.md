# dbns / dbns-fmg-fas - density-based solvers for compressible flow

`dbns` is a stand-alone freeCappuccino application (`applications/dbns`) for compressible flow of a perfect gas.
It is a port of the `dbns3d` solver by Nikola Mirkov: explicit Runge-Kutta in time, MUSCL reconstruction of primitive variables,
approximate Riemann solvers at the faces, ghost-cell boundary conditions; dual time stepping and steady pseudo-time
iterations with low-Mach preconditioning; restart files; algebraic SGS models. The hard-coded mesh, I/O and gradient/limiter
code of `dbns3d` are replaced by the freeCappuccino infrastructure. The only change in `src/` is the new face-based slope
limiter `slope_limiter_face_based` in `gradients.f90` (no CSR matrix needed, ghost values in the bounds).

| part | file (`applications/dbns/`) | what |
|------|------|------|
| driver | `dbns.f90` | program `dbns`: input, mesh, initial fields, time loop, output |
| input | `dbns_parameters.f90` | namelist `dbns_input`, state-vector layout `ieq_den .. ieq_en` |
| gas | `dbns_physics.f90` | `prim_from_con`, `con_from_prim`, sound speed, enthalpy, viscosity law |
| fluxes | `dbns_fluxes.f90` | `inviscid_flux`: Roe (Harten fix), HLLC, AUSM+, AUSM+-up, Rusanov; Thornber low-Mach fix |
| fields | `dbns_fields.f90` | `den,u,v,w,p,T` (size `numTotal`), gradients, `con`, `res` |
| BCs | `dbns_boundary.f90` | `boundary_state`: ghost state for wall, symmetry, empty, inlet, outlet, pressure, farfield, transmissive |
| residual | `dbns_residual.f90` | reconstruction -> fluxes -> residual, viscous fluxes, spectral radius |
| SGS | `dbns_sgs.f90` | Smagorinsky, WALE, sigma, Vreman eddy viscosity |
| time | `dbns_time.f90` | Euler, SSP-RK2, SSP-RK3, RK4, CFL time step |
| dual time | `dbns_dualtime.f90` | BDF1/BDF2 dual time stepping, steady pseudo-time iterations, low-Mach preconditioner |
| output | `dbns_output.f90` | monitor, VTU/PVD + ASCII `.dat`, wall sampling, restart file |

**`dbns-fmg-fas`** (`applications/dbns-fmg-fas`) is the same solver with an **agglomeration multigrid**: every steady
pseudo-time iteration and every dual-time sub-iteration is a Full Approximation Scheme V or W cycle on coarse grids built by
agglomerating the fine cells, with an optional Full Multigrid start-up (Lygidakis, Sarakinos & Nikolos 2016). It reads the
same cases and namelists (plus `mg_*` parameters), gives the same results with `mg_levels = 1`, and runs the explicit schemes
exactly as `dbns`. Section "Multigrid" below and `TECHNICAL_DESCRIPTION.md` section 10.

| part | file (`applications/dbns-fmg-fas/`) | what |
|------|------|------|
| driver | `dbns_fmg_fas.f90` | `dbns.f90` + multigrid set-up, FMG start-up, FAS cycles in the time loop |
| coarse grids | `dbns_agglomeration.f90` | advancing-front agglomeration from the walls, coarse faces/volumes/boundary faces |
| cycles | `dbns_multigrid.f90` | first-order + thin-layer coarse residual, coarse smoother, restriction, forcing, prolongation, V/W, FMG |

Reused from freeCappuccino: `geometry` (`read_mesh`, native polyMesh), `gradients` (Gauss/LSQ/WLSQ, face-based limiters),
`field_initialization` (0/U, 0/p, 0/T), `output` (VTU writer), `utils`.
Documents: `TECHNICAL_DESCRIPTION.md` (method, equations, design), `QUICK_REFERENCE.md` (input, BCs, recipes).

## Build and run
```sh
make execut=bin/dbns makefile_dir=applications/dbns BUILD_DIR=build-dbns   # or ./Allmake
make execut=bin/dbns-fmg-fas makefile_dir=applications/dbns-fmg-fas BUILD_DIR=build-dbns-fmg-fas
python3 examples/dbns/sodShockTube/mksod.py sod --nx 200
cd sod && ../bin/dbns dbns-hllc.nml                    # argument: namelist file (default dbns.nml)
python3 ../examples/dbns/sodShockTube/sod_check.py vtk/dbns_000174.dat:hllc --png sod.png
bash examples/dbns/run_validation.sh [bin/dbns] [workdir] [--quick]    # cases 1-3 + multigrid cavity (about 5 min)
```
A case directory holds `polyMesh/` (native format, including `cells` for VTU output), `0/U`, `0/p`, `0/T` and the
namelist. Results go to `vtk/dbns_NNNNNN.vtu` (+ `vtk/dbns.pvd` for ParaView), `vtk/dbns_NNNNNN.dat` (cell centre
values, ASCII), `monitor_dbns`, and with sampling `sample_<patch>.dat`.
The case generators write hexahedral meshes with `examples/dbns/common/hexmesh.py` (no external mesher needed);
any native-format freeCappuccino mesh works.

**Parallel runs (`dbns-fmg-fas-mpi`).** `./Allmake` builds the MPI version from the same sources (`FC=mpif90
FPPFLAGS=-DUSE_MPI`) and the decomposition tool. In the case directory: `<repo>/bin/decomposeMesh N` (METIS graph
partitioning when built with METIS, otherwise recursive inertial bisection) writes `processor0..N-1/`, then
`mpirun -np N <repo>/bin/dbns-fmg-fas-mpi dbns.nml`. Checked against the serial binary (2 cores):

| case | processes | result | steps / cycles | speed-up |
|------|-----------|--------|----------------|----------|
| Sod, Roe / HLLC / AUSM+ (200 cells) | 3 | max difference 1-3e-16 | 176 = 176 | - |
| annular channel 1B (24 k cells, Venkatakrishnan) | 2 | rel. difference <= 5e-9, same wall Mach curves | 1298 = 1298 | 1.67 |
| cavity 32x32, single grid | 2 | rel. difference 1e-9 | 6142 = 6142 | 1.8 |
| cavity 32x32, FAS V, 4 levels | 2 / 4 | same Ghia errors, rel. difference <= 3e-7 | 217 / 219 vs 199 | - |
| laminar flat plate, W line smoother, 4 levels | 2 | rel. difference <= 4e-6 (tolerance 1e-6) | 349 vs 269 | - |
| M 7.2 plate (swbliCylinder --plate2d), SST, single grid | 2 | rel. difference 1e-13 after 200 steps | - | 1.85 |
| same, SST + 3-level FAS (first-order start) | 2 | converged | 450 vs 457 | 1.9 |
| Sod restart at t = 0.1 | 3 | bit-identical to the uninterrupted run | - | - |

With multigrid the agglomerates and the lines of the line smoother end at process boundaries, so the cycles are not the same as
in the serial run. On the plate the 2-process runs need 30-40 % more cycles (METIS 349, `rcb`/`rib` 378, which cut no lines at
all): the cost comes from the coarse levels being split at the process boundary (no coarse correction across it), not from the
lines; on the cavity the increase is 10 %.

## Case 1: Sod shock tube (`sodShockTube/`)
1 x 0.01 x 0.01 tube, 200 x 1 x 1 cells, left/right `farfield`, sides `empty`. R = 1, (den, u, p) = (1, 0, 1) | (0.125, 0, 0.1),
t = 0.2, MUSCL + Barth-Jespersen, Gauss gradients, SSP-RK3, CFL 0.5. `mksod.py` writes one namelist per flux.
L1 errors against the exact solution (`sod_check.py`, Toro ch. 4; p* = 0.303130, u* = 0.927453):

| flux | L1 den | L1 u | L1 p |
|------|--------|------|------|
| Roe   | 2.29e-3 | 4.33e-3 | 1.51e-3 |
| HLLC  | 2.51e-3 | 4.64e-3 | 1.67e-3 |
| AUSM+ | 2.06e-3 | 4.13e-3 | 1.22e-3 |
| AUSM+-up | 2.79e-3 | 5.44e-3 | 2.02e-3 |
| Rusanov | 3.49e-3 | 5.71e-3 | 2.34e-3 |
| Roe, 1st order (`reconstruction = 'constant'`) | 1.31e-2 | 2.32e-2 | 1.13e-2 |

With the face-based limiter (bounds include the ghosts, extrapolation to face centroids) the errors are 40-45 % lower than
with the former CSR-based fC limiter (Roe 4.11e-3 / 7.42e-3 / 3.05e-3). Roe: Venkatakrishnan 2.79e-3, Michalak 2.36e-3 in density.
Total variation of density 0.891 against 0.875 for the exact solution (plateau ripples of about 2e-4). Dual time stepping
(BDF2, dt = 0.002, acoustic CFL 0.76, 8 sub-iterations per step) gives L1 den 2.25e-3.
Cost about 2.1 us per cell per RK3 step (gfortran -O3, one core).

## Case 2: shock propagation in an annular channel (`annularShock/`)
Reproduces Volkov et al., *Fluids* 2025, 10, 295 ("Shock Wave Propagation", project files): a plane shock of Mach M0 enters a
90-degree bend between two concentric walls and diffracts. Channel 1: Ri = 48.9 mm, Ro = 101.1 mm; channel 2: Ri = 123.9 mm,
Ro = 176.1 mm. Options 1A/1B/1C: M0 = 1.7/2.1/2.7 (channel 1), 2A/2B/2C: M0 = 1.2/1.9/2.9 (channel 2).
Air at 293 K and 1 bar ahead of the shock; the inlet imposes the Rankine-Hugoniot post-shock state, walls are slip walls (inviscid,
as in the paper). One cell layer in z (`empty` front/back).
```sh
python3 annularShock/mkannulus.py ann1B --option 1B         # --nr 104 (radial cells), --flux, --limiter, --cfl, --tend
cd ann1B && ../bin/dbns                                     # writes at the times of the paper figures, samples both walls
python3 ../annularShock/plot_fields.py . --var den --png den.png       # 2x4 panels as Figs 7/10 (den, p, Umag, Mach)
python3 ../annularShock/wall_mach.py . --png mach.png                  # Mw/M0 vs l = R theta/(Ro-Ri) as Fig 12
```
`wall_mach.py` tracks the leading pressure front on each wall (p > 1.2 p1), differentiates theta_s(t) with a moving linear fit,
Mw = R dtheta/dt / c1.

Results (channel 1: 104 x 235 cells, about 1 min each; channel 2: 104 x 469 cells, 4.5 min; HLLC, Venkatakrishnan,
CFL 0.6), compared with the paper's statement
"maximum on the outer wall about 1.3 M0, minimum on the inner wall about 0.7 M0, decreasing to 0.6 M0 with increasing M0":

| option | M0 | outer wall max Mw/M0 | inner wall min Mw/M0 (at l = 1.47) |
|--------|----|------|------|
| 1A | 1.7 | 1.36 | 0.66 |
| 1B | 2.1 | 1.39 | 0.64 |
| 1C | 2.7 | 1.43 | 0.59 |
| 2B | 1.9 | 1.22 | 0.72 (at l = 3.0), then sharp rise to 0.91 at l = 3.35 |

The density/pressure fields show the structure of Figs 6-11: bending front, Mach stem and triple point near the outer wall,
reflected shock and contact surface, weakening front along the inner wall. Our mesh has 24 k cells against 650 k triangles in
the paper, so the Mach stem and slip line are more smeared. For channel 2 (Fig 19b: outer maximum about 1.22 M0, inner
minimum about 0.65 M0 followed by a sharp rise near l = 3 when the triple point reaches the inner wall) dbns gives the same
outer curve and the same jump at l = 3.1, with a shallower inner minimum (0.72). The outer-wall maximum comes out 5-10 % above the paper's
"about 1.3"; the trend with M0 (higher outer maximum, lower inner minimum) is the same.

## Case 3: low Mach number (`lowMach/`)
Steady and unsteady low-Mach flows with `time_scheme = 'steady' | 'dual'` and `preconditioning = T`.

**Lid-driven cavity**, Re = 100, isothermal walls (with adiabatic walls the lid keeps heating the cavity and there is no steady
state), 32 x 32 cells, non-dimensional (rho = U_lid = R = 1):
```sh
python3 lowMach/mkcavity.py cav --nx 32 --M 0.01            # --flux ausm+up (default) | roe --lowmach-fix, --no-precond
cd cav && ../bin/dbns && python3 ../lowMach/cavity_check.py vtk/dbns_006142.dat --png cav.png
```
| M | flux | iterations to 1e-7 | max \|u - Ghia\| | max \|v - Ghia\| | (rho_max - rho_min)/rho |
|---|------|------|------|------|------|
| 0.1   | AUSM+-up | 6049 | 0.0037 | 0.0052 | 2.5e-2 |
| 0.01  | AUSM+-up | 6142 | 0.0034 | 0.0056 | 2.5e-4 |
| 0.001 | AUSM+-up | 6142 | 0.0034 | 0.0056 | 2.5e-6 |
| 0.01, 0.001 | Roe + `lowmach_fix` | 6142 | 0.0044 | 0.0065 | |

Convergence does not depend on the Mach number and the density variation scales with M^2 (incompressible limit). Roe
without the fix diverges with preconditioning; without preconditioning it stalls at 9e-7 after 9000 iterations.
Unsteady (impulsive lid, M = 0.1, `dual`, BDF2, Roe + fix): velocity within 0.4-6e-3 U_lid (rms) of explicit RK3 at t = 0.5, 1, 2;
65 sub-iterations per step at dt = 0.02 (100 at 0.04, 36 at 0.01). At M = 0.1 dual time is slower than explicit RK3
(14-20 s against 6.7 s); its advantage grows as M decreases.

**NACA 0012**, Re = 5000, alpha = 0, M = 0.02, O-grid of `coupledPU/mkairfoil.py` (far field R = 20 c, first cell 1e-3 c),
velocity inlet + pressure outlet far field as in the coupled pressure-based runs, preconditioned steady iterations, AUSM+-up.
The O-grid's fan of rays behind the trailing edge (non-orthogonality 60 deg, aspect ratio 400) makes unlimited linear
reconstruction diverge during the impulsive start (with any flux and with LSQ gradients), so the run is done in two stages:
Venkatakrishnan limiter to convergence, then restart with `slope_limiter = 'none'` (stable from the converged state):
```sh
python3 lowMach/mkairfoil_dbns.py naca --nt 201 --nr 96 --M 0.02 --Re 5000
cd naca && ../bin/dbns                                    # limited, 1e-6 after about 25000 iterations
sed -i "s/^  slope_limiter = .*/  slope_limiter = 'none'/; s/max_steps = .*/max_steps = 60000/; s|^/$|  restart = .true.\n/|" dbns.nml
../bin/dbns && python3 ../lowMach/airfoil_forces.py . --png cp.png
```
| mesh | scheme | Cd | pressure | friction |
|------|--------|----|----------|----------|
| 121 x 56 | Roe + `lowmach_fix`, limited | 0.0625 | 0.0237 | 0.0389 (Cp/Cf oscillate odd-even for x/c > 0.75) |
| 121 x 56 | AUSM+-up, limited | 0.0653 | 0.0254 | 0.0399 |
| 121 x 56 | AUSM+-up, unlimited | 0.0636 | 0.0242 | 0.0394 |
| 201 x 96 | AUSM+-up, limited | 0.0618 | 0.0232 | 0.0386 |
| 201 x 96 | AUSM+-up, unlimited | **0.0576** | 0.0209 | 0.0367 |
| 201 x 96 | fC coupled pressure-based, all-speeds and incompressible (`coupledPU/README.md`) | 0.05568 | | |

dbns is 3.5 % above the pressure-based solvers on the 201 x 96 mesh; the limiter alone adds 7 % there, so the limited result
is not usable for drag. Roe + `lowmach_fix` converges only to 1e-3 and gives an odd-even mode in the thick aft boundary layer
(the Thornber scaling removes most of the velocity dissipation); AUSM+-up (whose pressure diffusion couples p and u) is smooth
and converges to 1e-6, but needs `pseudo_cfl = 0.7` (1.5 diverges). The `farfield` boundary condition diverged with
preconditioning at M = 0.02 (it works at M = 0.1). About 12 iterations/s on 19 k cells (one core).

**Flat plate** (viscous check): Re_L = 1e4, M = 0.1, 100 x 48 cells (80 on the plate, first cell 5e-4), AUSM+-up, unlimited,
preconditioned, `subsonicInlet` + `pressure`:
```sh
python3 lowMach/mkplate.py plate && cd plate && ../bin/dbns && python3 ../lowMach/plate_check.py . --png cf.png
```
Cf within +0.5 % (mean) / 2.1 % (max) of Blasius 0.664/sqrt(Re_x) for 0.1 <= x <= 0.9; plate drag +3.2 % above 1.328/sqrt(Re_L)
(of which +1.7 % is the 2.326/Re_L correction of the leading-edge region). 29951 iterations to 1e-6, 6.4 min.

**Restart**: `restart = T` continues from `restart_dbns`; explicit (Sod, restart at t = 0.1) and dual-time (cavity, restart at t = 1)
continuations are bitwise identical to uninterrupted runs.

**SGS** (smoke test only, not validated): cavity Re = 1e4, M = 0.3, RK3, 400 steps, each model runs without NaN with mu_t >= 0;
max mu_t/mu = 9.2 (Smagorinsky), 0.68 (Vreman), 0.44 (WALE), 2e-6 (sigma: vanishes for 2D flow, as designed).

## Multigrid (`dbns-fmg-fas`)
Same cases and namelists; the `mg_*` parameters (`QUICK_REFERENCE.md`) switch the steady pseudo-time iterations and the
dual-time sub-iterations to FAS cycles on agglomerated grids (defaults: 4 levels, isotropic agglomeration, V(1,0), distance-weighted
prolongation with volume-weighted smoothing). `mg_levels = 1` reproduces `dbns` bit for bit (cavity, 300 iterations); Sod
(explicit) is identical; steady multigrid restarts continue bit for bit. The agglomerates of every level are written to the
VTU files (`agglomerate_L2`, ...) and drawn by `common/plot_agglomeration.py`:
```sh
cd cav && ../bin/dbns-fmg-fas                       # dbns.nml of mkcavity.py; add mg_cycle = 'W', mg_fmg = T, ...
python3 ../examples/dbns/common/plot_agglomeration.py . --levels 2 3 4 --png agg.png
```
Steady cases, same tolerances as the single-grid runs; one CPU core, runs timed one at a time; one V(1,0) cycle costs about
1.5 fine sweeps, W(1,0) 1.8, W(2,0) 3:

| case | single grid | V(1,0) | W(1,0) | speed-up (best) |
|------|------|------|------|------|
| cavity 32^2, Re 100, M 0.01 (4 levels) | 6142 it, 18.8 s | 199 cyc, 0.69 s | 83 cyc, 0.36 s | 52 |
| cavity 64^2 (5 levels) | 18650 it, 204 s | 190 cyc, 3.27 s | 110 cyc, 2.13 s | 96 |
| cavity 128^2 (6 levels) | not run | 224 cyc, 16 s | 203 cyc, 18 s | |
| flat plate 100 x 48, AR up to 400 (4 levels) | 29951 it, 384 s | 2543 cyc, 49.8 s | 525 cyc, 11.0 s | 35 |

The converged solutions are those of the single grid: cavity errors against Ghia et al. unchanged (32^2: u 0.0034, v 0.0056),
plate Cf +0.52 % (mean) of Blasius. FMG (`mg_fmg = T`, start on level 3) on the 32^2 cavity: 181 V cycles, 0.64 s against 0.69 s
from the uniform start - at Re = 100 the flow has no fine-grid structure that a coarse start-up would save. Directional
agglomeration (`mg_agglomeration = 'directional'`) gives the same cycle counts on these meshes (cavity V 209, plate W 524).

**NACA 0012, unsteady** (Re = 5000, alpha = 0, M = 0.02). The flow behind the airfoil has no steady state: the stalling
convergence of the coupled pressure-based solver (`coupledPU/README.md`, Cd = 0.05568) is that of a time-dependent flow, and
Cd has to be computed by averaging. C-grid 201 x 96 (42 240 cells, wake resolved), steady start-up with the limiter (600
iterations, `dbns`), then dual time unlimited with dt = 0.005 s (c/U = 0.147 s, 29 steps per convective time) and 25 W(2,0)
cycles per step on 5 levels (42240 / 10767 / 2795 / 750 / 213 cells):
```sh
python3 lowMach/mkairfoil_dbns.py nacaC --grid c --nt 201 --nr 96 --M 0.02 --Re 5000 --maxit 600 --unsteady 0.005 --tunsteady 2.5
cd nacaC && ../bin/dbns && ../bin/dbns-fmg-fas dbns-unsteady.nml          # about 10 s per time step
python3 ../examples/dbns/lowMach/airfoil_force_history.py . --t0 600 --tavg 1.0 --png history.png
```
| averaging window | Cd | pressure | friction | Cl | peak-to-peak Cd | St (Cl spectrum) |
|------|------|------|------|------|------|------|
| t = 1.0 - 2.5 s (10.2 c/U) | 0.05243 | 0.01820 | 0.03423 | 0 (std 9e-5) | 9.4e-4 | 1.37 |
| t = 1.5 - 2.5 s (6.8 c/U) | 0.05237 | 0.01818 | 0.03420 | 0 (std 3e-5) | 3.5e-4 | 1.32 |
| fC coupled pressure-based, O-grid 201 x 96 (stalled steady iterations) | 0.05568 | | | | | |

**The oscillation decays in this run.** Peak-to-peak Cd falls by a factor of 2 every 0.25 s (4.1e-3 at t = 0.4-0.65 s,
6.7e-4 at 1.15-1.4 s, 4.3e-5 at 2.4-2.5 s; Cl the same), with St = f c/U = 1.3-1.4 and 21 time steps per period, so the
solution tends to a steady state with Cd = 0.0523, and the time average equals the steady value. This does not confirm the
sustained unsteadiness of the pressure-based runs, and it is not a test of it either: 25 W(2,0) cycles per step reduce the
sub-iteration residual only to 0.74-0.80 of its value at the start of the step (`inner_tolerance` 1e-4 is never reached), so the
dual-time steps are far from converged and act partly as damped pseudo-time steps; with 21 steps per period BDF2 also damps
the mode. A conclusive run needs converged sub-iterations (the line-implicit smoother below, `mg_smoother = 'line'`, is now available
for this; this table was computed with the point smoother) and dt <= 0.0025 s - at least 4 times the 84 min of this one. The 6 % gap to the coupled solver mixes mesh (C- against O-grid), scheme and this
damping. Equal-cost comparison on one dual step: 25 W(2,0) cycles (11.2 s) against 75 single-grid sweeps (11.1 s) - multigrid
reduces the residual, the single grid leaves it at 1.09 of its start value.

**Line-implicit smoother (`mg_smoother = 'line'`, `dbns-fmg-fas`).** Same dual steps (restart of this run, ten steps checked, `mg_line_aniso = 8`,
`mg_line_cfl = 1.0`, W(2,0), 25 cycles per step; the full time history was not recomputed):

| | point | line |
|------|------|------|
| residual reduction per cycle (cycles 5-25), steps 1-3 | 0.89 / 0.92 / 0.94 | 0.80 / 0.87 / 0.88 |
| step end / start residual (cycle 25 / cycle 1), steps 1-3 | 0.048 / 1.08 / 0.75 | 0.003 / 0.30 / 0.20 |
| same, steps 4-10 (range) | 0.43-1.09 | 0.10-0.52 |
| CPU per step (10 steps) | 104 s | 149 s (+43 %) |

Reaching the 0.2 reduction of step 3 would take about 140 point cycles, so the lines are about 4 times faster for the same reduction.
Still not converged to `inner_tolerance` in 25 cycles (asymptotic rate 0.90-0.94 against 0.97-0.98). Steady flat plate (the laminar plate case used for the multigrid tests): 269 cycles / 8.6 s against 525 / 12.9 s with `mg_line_cfl = 0.4`.
