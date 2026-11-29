# dbns - explicit density-based solver for compressible flow

`dbns` is a stand-alone freeCappuccino application (`applications/dbns`) for unsteady compressible flow of a perfect gas.
It is a port of the `dbns3d` solver by Nikola Mirkov: explicit Runge-Kutta in time, MUSCL reconstruction of primitive variables,
approximate Riemann solvers at the faces, ghost-cell boundary conditions. The hard-coded mesh, I/O and gradient/limiter
code of `dbns3d` are replaced by the freeCappuccino infrastructure; nothing in `src/` is changed.

| part | file (`applications/dbns/`) | what |
|------|------|------|
| driver | `dbns.f90` | program `dbns`: input, mesh, initial fields, time loop, output |
| input | `dbns_parameters.f90` | namelist `dbns_input`, state-vector layout `ieq_den .. ieq_en` |
| gas | `dbns_physics.f90` | `prim_from_con`, `con_from_prim`, sound speed, enthalpy, viscosity law |
| fluxes | `dbns_fluxes.f90` | `inviscid_flux`: Roe (Harten fix), HLLC, AUSM+, Rusanov |
| fields | `dbns_fields.f90` | `den,u,v,w,p,T` (size `numTotal`), gradients, `con`, `res` |
| BCs | `dbns_boundary.f90` | `boundary_state`: ghost state for wall, symmetry, empty, inlet, outlet, pressure, farfield, transmissive |
| residual | `dbns_residual.f90` | reconstruction -> fluxes -> residual, viscous fluxes, spectral radius |
| time | `dbns_time.f90` | Euler, SSP-RK2, SSP-RK3, RK4, CFL time step |
| output | `dbns_output.f90` | monitor, VTU/PVD + ASCII `.dat`, wall sampling |

Reused from freeCappuccino: `geometry` (`read_mesh`, native polyMesh), `gradients` (Gauss/LSQ/WLSQ, all limiters),
`sparse_matrix` (CSR, needed by the limiters), `field_initialization` (0/U, 0/p, 0/T), `output` (VTU writer), `utils`.
Documents: `TECHNICAL_DESCRIPTION.md` (method, equations, design), `QUICK_REFERENCE.md` (input, BCs, recipes).

## Build and run
```sh
make execut=bin/dbns makefile_dir=applications/dbns BUILD_DIR=build-dbns   # or ./Allmake
python3 examples/dbns/sodShockTube/mksod.py sod --nx 200
cd sod && ../bin/dbns dbns-hllc.nml                    # argument: namelist file (default dbns.nml)
python3 ../examples/dbns/sodShockTube/sod_check.py vtk/dbns_000174.dat:hllc --png sod.png
sh examples/dbns/run_validation.sh [bin/dbns] [workdir] [--quick]    # everything below (about 4 min)
```
A case directory holds `polyMesh/` (native format, including `cells` for VTU output), `0/U`, `0/p`, `0/T` and the
namelist. Results go to `vtk/dbns_NNNNNN.vtu` (+ `vtk/dbns.pvd` for ParaView), `vtk/dbns_NNNNNN.dat` (cell centre
values, ASCII), `monitor_dbns`, and with sampling `sample_<patch>.dat`.
The case generators write hexahedral meshes with `examples/dbns/common/hexmesh.py` (no external mesher needed);
any native-format freeCappuccino mesh works.

## Case 1: Sod shock tube (`sodShockTube/`)
1 x 0.01 x 0.01 tube, 200 x 1 x 1 cells, left/right `farfield`, sides `empty`. R = 1, (den, u, p) = (1, 0, 1) | (0.125, 0, 0.1),
t = 0.2, MUSCL + Barth-Jespersen, Gauss gradients, SSP-RK3, CFL 0.5. `mksod.py` writes one namelist per flux.
L1 errors against the exact solution (`sod_check.py`, Toro ch. 4; p* = 0.303130, u* = 0.927453):

| flux | L1 den | L1 u | L1 p |
|------|--------|------|------|
| Roe   | 4.11e-3 | 7.42e-3 | 3.05e-3 |
| HLLC  | 4.20e-3 | 7.65e-3 | 3.14e-3 |
| AUSM+ | 3.81e-3 | 6.95e-3 | 2.75e-3 |
| Rusanov | 5.27e-3 | 8.88e-3 | 3.75e-3 |
| Roe, 1st order (`reconstruction = 'constant'`) | 1.31e-2 | 2.32e-2 | 1.13e-2 |
| HLLC, LSQ + Venkatakrishnan, RK4 | 2.96e-3 | 5.42e-3 | 2.03e-3 |

No overshoots at the shock or contact; the expansion has no entropy glitch. Cost about 1.9 us per cell per RK3 step (gfortran -O3, one core).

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
