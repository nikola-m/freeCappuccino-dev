# Shock-wave / boundary-layer interaction: finite cylinder on a flat plate, Mach 7.2

Solver: `applications/dbns-fmg-fas` with the k-omega SST model (`turbulence_model = 'sst'`), advanced matrix free in the
stages of the flow smoother.

## Set-up
| item | value |
|---|---|
| free stream | M 7.2, p 414.8 Pa, T 58.08 K, air, gamma 1.4, Pr 0.72, Sutherland; U 1100 m/s, Re 7.15e6 /m |
| reservoir (back-calculated from the free stream, not measured) | T0 660 K, p0 2.06 MPa |
| geometry | sharp plate; cylinder D 12.7 mm, H 50.8 mm, flat top, axis at x = 320.1 mm from the physical leading edge |
| walls | no slip, isothermal 294 K (plate, cylinder side and top) |
| domain | half span, z = 0 symmetry plane, z <= 100 mm, y <= 127 mm, x from 4 mm ahead of the virtual leading edge to 400 mm |
| incoming layer | fully turbulent from a virtual leading edge at x = -125 mm (see below) |

Patches: `plate`, `cylSide`, `cylTop` (wall), `ahead` (symmetry, y = 0 upstream of the leading edge), `inflow` (inlet),
`top` (farfield), `outflow`, `side` (transmissive), `symm` (symmetry). The inflow is uniform free stream; no profile is imposed.

## Run
```sh
bash examples/swbliCylinder/Allrun coarse run_coarse          # generate, start, steady, post-process
cd run_coarse && ../bin/dbns-fmg-fas dbns-dual.nml            # dual time (BDF2, dt = 1 us, 1 ms) from the steady restart

python3 examples/swbliCylinder/mkswbli.py plate --plate2d --level medium     # 2D incoming boundary layer
cd plate && ../bin/dbns-fmg-fas dbns-start.nml && ../bin/dbns-fmg-fas dbns-steady.nml
python3 ../examples/swbliCylinder/postswbli.py .
```
`max_steps` counts total steps: raise it in `dbns-steady.nml` to continue (`restart = .true.` is already set).
`dbns-dual.nml` uses `restart_reset = .true.` (solution from the restart, time and step reset). To continue a dual-time run,
remove that line.

## Mesh
Plan-view multiblock quad mesh (half O-grid cylinder-to-box, butterfly over the cylinder top) extruded in y; all hexahedra.
`python3 mkswbli.py dir --level L --count` prints sizes without writing.

| level | cells | y1 plate | y1 cylinder side | dx, dz interaction | memory (estimate) |
|---|---|---|---|---|---|
| tiny (smoke test only) | 0.20 M | 52 um | 8.7 um | 2.4 mm | 0.3 GB |
| coarse | 0.45 M | 42 um | 7.1 um | 1.6 mm | 0.6 GB (measured) |
| medium | 2.2 M | 30 um | 5 um | 0.8 mm | 3 GB |
| fine | 5.3 M | 25 um | 4.2 um | 0.56 mm | 7 GB |
| xfine | 13 M | 21 um | 3.5 um | 0.4 mm | 18 GB |

Options: `--flux --limiter --pdamp 0|1` (defaults: cylinder `slau2` + Barth-Jespersen + pressure damping, plate `ausm+up` +
Venkatakrishnan), `--scale`, `--y1 --r1 --t1 --growth --hbl --hx --hr --hdev --hfar --box --width --top --xout --xle --Tw`.
Non-orthogonality: mean about 1.5 deg, max about 43 deg (O-grid box corners).

## Verified here
**2D plate, coarse (9.1 k cells), second order, steady:**
| flux, limiter | steps (1st + 2nd order) | delta99 at 245.1 mm | Cf, q_w |
|---|---|---|---|
| ausm+up, Venkatakrishnan | 457 + 344 | 6.82 mm (target 6.9) | 1.13e-3, 5.4 kW/m2 |
| slau, Venkatakrishnan | 434 + 329 | 6.81 mm | 1.13e-3, 5.4 kW/m2 |
| slau2, Venkatakrishnan | 1206 + 1158 | 6.83 mm | 1.13e-3, 5.4 kW/m2 |

y+ of the first cell centre 0.45. The virtual leading edge was calibrated for this SST model (x = -125 mm); with
-65.8 mm (reference computation) delta99 is about 5.9 mm. SST Cf is roughly 10 % below a van Driest II estimate.
Use `--xle -0.0658` to reproduce the reference geometry.

**Fay-Riddell** (postswbli.py): 176.4 kW/m2 at mid-height stagnation line (reference quotes 176).

**3D cylinder, tiny mesh (0.21 M cells), steady, NOT converged and NOT mesh converged:**
| flux, limiter | 2nd-order steps | L2(dden/dt) at end | onset ahead of axis | first reversed shear | q stagnation, mid-height | p there |
|---|---|---|---|---|---|---|
| slau2, BJ + pressure damping | 2500 | 1.3e-7, still falling | 57 mm | 53 mm | 140 kW/m2 | 27.8 kPa |
| slau2, BJ | 2500 | 4.1e-5, stalled | 59 mm | 55 mm | 143 kW/m2 | 28.1 kPa |
| ausm+up, BJ + pressure damping | 2500 (after 500 Venkatakrishnan) | 1.2e-6 | 60 mm | 55 mm | 162 kW/m2 | 31.0 kPa |
| ausm+up, Venkatakrishnan | 3000 | 2.0e-5, stalled | 59 mm | 55 mm | 141 kW/m2 | 28.9 kPa |

Reference: onset about 40 mm, q about 175 kW/m2 (Fay-Riddell 176), pitot pressure 27.9 kPa. Over the last 1000 steps the
mid-height heat flux still moved by up to 20 kW/m2 and the onset by about 1 mm (slau2 damped: reversal point 2.4 mm), so
differences between rows of that size are not significant. y+ reaches 5-7 on the plate in the interaction and 3 on the
cylinder. The 11 % excess over pitot pressure of ausm+up + damping is not expected behind a normal shock; treat its higher
q with suspicion. Coarse and finer meshes were not run to any useful state with this version.

Dual time: only 3 steps were run. With 40 sub-iterations the residual of a step drops to 0.2-0.4 (ausm+up) and only to
0.9 (slau2, from a better converged start). This is not adequate for unsteady statistics.

## Solver settings and why
* Cylinder: `slau2` with Barth-Jespersen and `limiter_pressure_damping = .true.` (gradients times sigma^3, sigma = smallest
  face pressure ratio of the cell, after the shock sensor of the RoeM scheme of Kim et al. 2003). Its residual dropped the
  furthest and its stagnation pressure matches pitot.
* The damping is not free: on the 200-cell Sod tube (HLLC, Barth-Jespersen) the L1 density error grows from 2.5e-3
  without damping to 4.1e-3 with power 1 and 5.7e-3 with power 3. Use it where a strong shock needs it.
* SLAU2 needs a smaller pseudo time step on stream-aligned faces (its pressure flux damps u_n jumps like a speed 1.5 |V|);
  the solver adds this to the spectral radius. It costs about 3 x more steps than ausm+up on the plate. SLAU (cheap on the
  plate) was not tried on the cylinder.
* Plate: `ausm+up` (`mach_floor = 1`), Venkatakrishnan, 3-level multigrid with `mg_post = 1`. With V(1,0) the second-order
  stage stalls at a relative residual of 3e-4 (k and omega are not solved on the coarse levels).
* Cylinder: single grid (in earlier tests multigrid coarse corrections drove cells ahead of the bow shock to T ~ 1 K).
* The block line-implicit smoother (`mg_smoother = 'line'`) **diverges** on this flow. Do not use it.
* `turb_dtau_factor` (default 5): pseudo step of k, omega relative to the flow; 1 converges more slowly.
* `positivity_fix` rejects non-physical stage updates and reports how many. Persistent counts mean the solution is not
  trustworthy.

## Cost (serial code)
About 4-5 us per cell per step on the single grid. Extrapolated: coarse about 2 s per step, medium about 10 s per step. The
step counts needed for the separated flow are not known. Monitor separation onset and heat flux against step number, not
just the residual. The solver has no OpenMP/MPI.

## Model limitations
Boussinesq SST without compressibility or shock-unsteadiness corrections; k not in the total energy; constant Pr_t = 0.9.
Separation length in SWBLI is sensitive to `turb_a1` (smaller: earlier separation), `turb_production`, `turb_limiter`.
The cylinder stagnation line is laminar in reality: check mu_t there when comparing heat flux. A steady RANS solution may not
exist for the separated region; then use dual time and average.
