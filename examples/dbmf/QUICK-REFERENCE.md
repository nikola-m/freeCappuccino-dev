# dbmf - quick reference

## Build / run
```sh
./Allmake                                                   # builds all apps, including bin/dbmf
make execut=bin/dbmf makefile_dir=applications/dbmf BUILD_DIR=build-dbmf
cd <case> && <repo>/bin/dbmf [input.nml]                    # default input file: dbmf.nml
```
Case directory: `polyMesh/{points,faces,owner,neighbour,boundary,size,cells}`, `0/U`, `0/p`, `0/T`, `0/alpha`, the namelist.
`polyMesh/cells` (VTK cell type + node list) is needed for the VTU output only. Serial only (no MPI).

Fields (OpenFOAM-like, read by the freeCappuccino field initialisation): `0/U` velocity [m/s], `0/p` pressure [Pa], `0/T`
temperature [K], `0/alpha` **helium volume fraction** [-]. Density and mass fraction follow from `(p, T, alpha)`.
Patches that take data (`inlet`, `subsonicInlet`, `outlet`, `pressure`, `farfield`, moving `wall`) use `Dirichlet` entries.

## Examples (`examples/dbmf/`)
| directory | what | run |
|---|---|---|
| `contactAdvection` | He slab in air, uniform `p`, `u`: tests pressure equilibrium; variants hllc, hllc-venkat, hllc-thinc, hllc-first, rusanov | `python3 mkcontact.py <dir>; cd <dir>; dbmf dbmf-hllc.nml; python3 check_contact.py vtk/dbmf_NNNNNN.dat` |
| `contactAdvection/model_comparison.py` | conservative `rho Gamma` vs quasi-conservative `alpha`, stand-alone 1D | `python3 model_comparison.py` |
| `twoFluidShockTube` | air/He Riemann problem vs exact solution | `python3 mktube.py <dir>; ...; python3 check_tube.py ...` |
| `shockHeliumBubble` | Ms = 1.22 shock / He bubble, 2D cylinder or 3D sphere | see below |
| `run_validation.sh` | all of the above with pass/fail checks | `bash run_validation.sh <repo>/bin/dbmf <workdir> [--quick]` |

### Shock-bubble recipe
```sh
python3 shockHeliumBubble/mkbubble.py run2d --dim 2 --h 1e-3 --tend 3e-4 --dt_out 5e-5   # writes mesh, 0/, 4 namelists
cd run2d && <repo>/bin/dbmf dbmf.nml > log.txt                  # default HLLC + MUSCL(Venkatakrishnan) + RK3
python3 ../shockHeliumBubble/plot_bubble.py vtk/dbmf_0*.dat --png bubble.png   # numerical schlieren, one panel per file
```
`mkbubble.py` options: `--dim 2|3`, `--h` (cell size, m), `--Ms` (1.22), `--radius` (0.025), `--Lx` (0.325), `--Ly` (0.0445),
`--xb` (bubble centre 0.15), `--xs` (initial shock 0.10), `--alpha_in` (He volume fraction in the bubble, 1.0), `--p1`
(101325), `--T1` (300), `--tend` (7e-4), `--dt_out` (5e-5), `--nsub` (6, sub-samples for the cell-average of `alpha`).
It writes `dbmf.nml` (default), `dbmf-thinc.nml` (THINC `alpha`), `dbmf-first.nml` (first order), `dbmf-viscous.nml`
(Navier-Stokes).
Cost: about 2.1 microseconds per cell per step (one core); `h = 1 mm` 2D (14300 cells) to 3e-4 s: 1752 steps, 52 s.

## Namelist `&dbmf_input` (defaults in brackets)
**Fluids** (fluid 1 = helium, `alpha` = its volume fraction; fluid 2 = air; stiffened gas `p_inf`)

| parameter | default | meaning |
|---|---|---|
| `gamma1, pinf1, Rgas1, molmass1` | 1.6667, 0, 2077.1, 0.004003 | fluid 1 (He) [-, Pa, J/(kg K), kg/mol] |
| `gamma2, pinf2, Rgas2, molmass2` | 1.4, 0, 287.058, 0.02897 | fluid 2 (air) |

**Transport**

| parameter | default | meaning |
|---|---|---|
| `viscous` | `.false.` | Navier-Stokes terms on |
| `viscosity_law` | `'wilke'` | `'wilke'` (Sutherland per gas + Wilke mixing) or `'constant'` |
| `mu_const`, `Prandtl_const` | 1.8e-5, 0.72 | for `'constant'` |
| `mu_ref1, T_ref1, S_suth1, Prandtl1` | 1.963e-5, 273.15, 79.4, 0.67 | helium Sutherland |
| `mu_ref2, T_ref2, S_suth2, Prandtl2` | 1.716e-5, 273.15, 110.4, 0.72 | air Sutherland |

**Numerics**

| parameter | default | meaning |
|---|---|---|
| `flux_scheme` | `'hllc'` | `'hllc'` or `'rusanov'` |
| `reconstruction` | `'linear'` | `'linear'` (MUSCL on primitives) or `'constant'` (first order) |
| `gradient_scheme` | `'gauss'` | `'gauss'`, `'lsq'`, `'wlsq'` |
| `slope_limiter` | `'Venkatakrishnan'` | `'Barth-Jespersen'`, `'Venkatakrishnan'`, `'Michalak'`, `'none'` |
| `venkat_K` | 0.01 | Venkatakrishnan constant |
| `limiter_ghosts` | `.true.` | ghost-cell values enter the limiter bounds |
| `interface_sharpening` | `'none'` | `'none'` or `'thinc'` |
| `thinc_beta` | 1.6 | THINC steepness (1.1 smooth ... 2.0 sharp) |
| `thinc_eps` | 1e-4 | THINC acts where `eps < alpha < 1-eps` |
| `alpha_tol` | 1e-3 | `alpha` kept in `[-alpha_tol, 1+alpha_tol]` |

**Time and I/O**

| parameter | default | meaning |
|---|---|---|
| `time_scheme` | `'rk3'` | `'euler'`, `'rk2'`, `'rk3'` (SSP), `'rk4'` |
| `cfl` | 0.4 | CFL number (global, adaptive time step) |
| `dt_fixed` | 0 | `>0`: fixed time step |
| `t_end`, `max_steps` | 1.0, 10000000 | end of run |
| `restart`, `restart_file` | `.false.`, `'restart_dbmf'` | continue from a restart file |
| `title` | `'dbmf'` | label |
| `monitor_interval` | 10 | monitor line every N steps |
| `write_interval` | 0 | VTU every N steps (`>0`) |
| `write_times(200)` | -1 | list of output times (time step clipped to hit them) |
| `write_dt` | 0 | output every `write_dt` seconds (when `write_times` is empty) |
| `sample_patches(10)`, `sample_interval` | `' '`, 0 | patch sampling |

## Boundary types
| `bctype` | data from | meaning |
|---|---|---|
| `wall` | `0/U` (wall velocity), `0/T` if Dirichlet | slip for `viscous = .false.`; no-slip for NS, adiabatic or isothermal |
| `symmetry` | - | mirror |
| `empty` | - | 2D front/back planes (pressure flux only, no `alpha` flux) |
| `inlet` | `0/U, 0/p, 0/T, 0/alpha` | full state imposed (post-shock inflow); interior state if supersonic outflow |
| `subsonicInlet` | `0/U, 0/T, 0/alpha` | pressure from the interior |
| `outlet`, `pressure` | `0/p` | static pressure if subsonic, else interior |
| `farfield` | all | linearised acoustic characteristics |
| `transmissive` | - | zero gradient |

## Output files
| file | content |
|---|---|
| `monitor_dbmf` | one line per `monitor_interval` steps; columns: step, time, dt, L2(dden/dt), L2(dE/dt), min p, max p, max Mach, mass, mass of fluid 1, energy, min alpha, max alpha, x centroid of fluid 1, x_min (alpha>0.5), x_max (alpha>0.5), y_max, z_max |
| `vtk/dbmf_NNNNNN.vtu`, `vtk/dbmf.pvd` | ParaView: `density, U, p, T, Mach, alpha, Y, schlieren (|grad den|), vorticity` |
| `vtk/dbmf_NNNNNN.dat` | cell centres, columns `x y z den u v w p T alpha Y` (format `es17.8e3`); `alpha` clipped to [0,1] |
| `restart_dbmf` | binary stream restart file (written with each solution output) |

## Recipes
* **Sharper interface**: `interface_sharpening = 'thinc'` (`thinc_beta = 1.6`). Costs about 1e-3 relative He mass drift.
* **Robust / first runs**: `flux_scheme = 'rusanov'`, `slope_limiter = 'Barth-Jespersen'`, `cfl = 0.3`.
* **Viscous run**: `viscous = .true.`, `viscosity_law = 'wilke'`; walls become no-slip.
* **Non-default bubble** (e.g. 28 % air by volume): `mkbubble.py --alpha_in 0.72`.
* **Restart**: `restart = .true.` (reads `restart_file`); a run split anywhere gives the bit-identical result.
* **Different gases**: set `gamma*, Rgas*, molmass*` (and the Sutherland data if `viscous`).

## Troubleshooting
| symptom | cause / remedy |
|---|---|
| segmentation fault in `grad_gauss_local` | `setup_process_connectivity` was not called (`dbmf` does; applications built on the current `master` gradients need it also in serial) |
| `unsupported boundary type` | use one of the types above |
| `min alpha` in the monitor around `-1e-6` | allowed by `alpha_tol`; output files are clipped |
| pressure spikes at a water/air interface | stiffened-gas fluid with a large impedance contrast: use `flux_scheme = 'rusanov'` or `reconstruction = 'constant'` (HLLC + MUSCL is unstable there) |
| He mass drifts with THINC | expected (`Y` clipping); use `interface_sharpening = 'none'` for strict conservation |
| `time step` too small | check `max Mach` and `min p` in the monitor; lower `cfl` or switch to `Barth-Jespersen` |
