# Transonic buffet on an OAT15A-type airfoil: unsteady RANS and global stability (buffet onset)

2D transonic buffet, M = 0.73, Re_c = 3 x 10^6, fully turbulent (k-omega SST), with the **all-speeds SIMPLE** solver
(`ASIMPLE = T`, `compressible = T`) in dual-time (BDF1) mode, plus a **global linear stability analysis** of the same discrete
solver (matrix-free time-stepper Arnoldi) to find the buffet onset and the unstable mode.

## Read this first: what this example does and does not show

* **The ONERA OAT15A coordinates are not in the repository** (they are distributed by ONERA / the AIAA Drag Prediction
  Workshop, https://aiaa-dpw.larc.nasa.gov/geometry.html, as a zip with an IGES file). They could not be downloaded in the
  environment in which this example was built. `mkoat15a.py --coords OAT15A.dat` reads the real section (two columns,
  x/c y/c, Selig order, any order of the two branches); without `--coords` a **stand-in** is used: a smooth 12.3 % thick
  supercritical-type section (flat roof, aft camber, sharp trailing edge, `oat15a_profile.py`). It is **not** the OAT15A.
* **All numbers in this README are for the stand-in.** For the stand-in at M = 0.73, alpha = 3.5 deg the flow is
  **steady and stable** (it does not buffet); its buffet onset is at alpha_c ~ 3.8 deg and St_c ~ 0.035-0.04, not the
  ~3.0-3.2 deg and St_c ~ 0.067 (f ~ 70 Hz) usually quoted for the real OAT15A (Jacquin et al., AIAA J. 47(9), 2009; literature
  values, not re-checked here). The shock also sits further aft (x/c ~ 0.64 steady) than for the real airfoil (0.45-0.55).
  What is validated here is the *machinery* (solver, monitors, post-processing, stability tool); the *OAT15A numbers* have to be
  produced by running the same scripts with the real coordinates (see "Quick start").
* Only the all-speeds SIMPLE solver can run this case. The block-coupled p-U solver (`COUPLED = T`) has no turbulence coupling in
  the compressible form (constant viscosity), so it is laminar-only; it was not used.
* The mesh is a coarse 22 500-cell C-grid (y+ < 1, 200 wall faces): a demonstration resolution, not a converged one.

## Files

| file | purpose |
|---|---|
| `mkoat15a.py` | mesh (C-grid of `../coupledPU/mkairfoil.py`), `0/` fields, `input-steady.nml`, `input-unsteady.nml`, `monitors`, `info.txt` |
| `oat15a_profile.py` | OAT15A file reader (`--coords`) and the labelled stand-in section |
| `run_case.sh` | mesh -> pseudo-time start-up -> unsteady run -> post-processing, in one command |
| `postbuffet.py` | buffet metrics: Cl/Cd/Cm statistics, frequency and Strouhal number, shock position, Cp mean/rms, damped/growing-sinusoid fit |
| `stability_arnoldi.py` | global stability: time-stepper Arnoldi around a steady base flow (needs numpy, scipy) |
| `change_alpha.py` | restart a case at another angle of attack from the restart file of another one (same mesh) |
| `onset_sweep.py` | loop over alpha: base flow, Arnoldi, critical angle by extrapolation |
| `results/` | the data and figures quoted below |
| `TECHNICAL_DOCUMENTATION.md`, `QUICK_REFERENCE.md` | methods, settings, pitfalls; cheat sheet |

Solver additions that this example needs (patch 0041, `src/io/monitors.f90`): the monitor kinds `wall_force`
(`wall_force_<patch>.dat`: t, F_x,p, F_y,p, F_x,v, F_y,v, M_z) and `wall_pressure` (`wall_pressure_<patch>.dat`: t and the wall
pressures), switched on by a file `monitors` in the case directory (written by `mkoat15a.py`). `main.f90` now also stops on NaN.

## Quick start

```sh
make                                    # in the repository root, gives bin/cappuccino
cd examples/transonicBuffetOAT15A
# stand-in section (as verified below): steady at 3.5 deg, ~1 min start-up + ~10 min for 1800 steps
./run_case.sh /tmp/a3.5 --alpha 3.5 --nsteps 1800 
# the real OAT15A:
./run_case.sh /tmp/oat --coords OAT15A.dat --alpha 3.5 --nsteps 6000    # 6000 steps = 300 c/U, TMIN=50 default for the statistics
# a buffeting stand-in case (alpha = 5 deg) started from the 3.5 deg state:
python3 mkoat15a.py /tmp/a5 --alpha 5 --nsteps 7200 && python3 change_alpha.py /tmp/a5 /tmp/a3.5/restart
cd /tmp/a5 && $OLDPWD/../../bin/cappuccino input-unsteady.nml monitor_u restart && python3 $OLDPWD/postbuffet.py . --tmin 60 --png buffet.png
# stability: base flow = final state of a case below the onset
python3 stability_arnoldi.py /tmp/a3.75 --base /tmp/a3.75/restart --full --nsteps 20 --m 60
```

Flow: chord 1 m, p_inf = 101325 Pa, T_inf = 288.15 K, U_inf = 248.35 m/s, mu from Re_c (a scaled version of the wind-tunnel
case: same M, Re_c, alpha). Time is reported as t* = t U_inf / c. dt = 2e-4 s = 0.0497 t*, 8 outer iterations per step; one
core of the build machine did ~200 steps/min on 22.5k cells.

## Results (stand-in section, 22 500-cell mesh, k-omega SST, `asimple_beta = 0`, linearUpwind, BDF1, dt = 0.0497 c/U)

**Steady flow at alpha = 3.5 deg** (marched 90 c/U from the pseudo-time start-up; Cl still creeps by ~2e-4 per c/U at the end):
Cl = 0.802, Cd = 0.02627 (pressure 0.02163, viscous 0.00464), shock at x/c = 0.642 (end of the supersonic region), max Mach 1.26,
separation at the shock foot x/c = 0.60.

**Buffet (alpha = 5 deg)**, restarted from the 3.5 deg state, 7200 steps = 358 c/U, statistics over t* = 60...358 (11 cycles):

| quantity | value |
|---|---|
| Cl mean / rms / peak-to-peak | 0.718 / 0.190 / 0.622 (0.40 ... 1.02) |
| Cd mean / rms | 0.0433 / 0.0126 |
| Cm(c/4) mean / rms | 0.049 / 0.047 |
| frequency | PSD peak St_c = 0.0344; mean period of 11 cycles 28.6 c/U -> St_c = 0.0350 (36 Hz at U = 241 m/s, c = 0.23 m) |
| shock position x_s/c | mean 0.515, std 0.148, range 0.246 ... 0.776 (sawtooth: slow downstream drift, fast upstream jump) |
| max Cp rms | 0.389 at x/c = 0.452 |

The amplitude is far larger than in the OAT15A experiment (shock excursion ~0.1 c): this section at 5 deg is deep in the
buffet range, in a stall-like relaxation cycle.

**Buffet onset by global stability analysis** (`stability_arnoldi.py --full`, T = 20 steps = 0.99 c/U, Krylov dimension 60,
base flows = marched steady states, k and omega in the state with the far wake x/c > 1.5 frozen):

| alpha [deg] | leading buffet-branch eigenvalue lambda = sigma + i omega [U/c] | St_c = omega/2 pi | residual | how obtained |
|---|---|---|---|---|
| 3.0, 3.5 | sigma ~ -0.1 (not resolved: Ritz residual 0.1-0.15, the mode merges with the cluster of slow modes) | ~ 0.03-0.04 | > 0.1 | Arnoldi |
| 3.65 | **-0.0358 +- 0.2138 i** | 0.0340 | 3e-3 | Arnoldi (base drift 5e-5: well converged steady state, Cl = 0.8268) |
| 3.75 | **-0.0061 +- 0.2456 i** | 0.0391 | 2e-4 | Arnoldi (base still ringing at the 5e-3 level in Cl: drift 1e-3, less reliable) |
| 3.85 | small saturated limit cycle: Cl amplitude 0.004, shock excursion 0.007 c, period 31.8 c/U | 0.0315 | - | nonlinear run (sigma_fit = -0.0015 over t* 55-150: saturated) |
| 4.0 | +0.007 (transient fit, growing slowly, still non-saturated at 120 c/U) | ~0.031 | - | nonlinear run |
| 5.0 | limit cycle, St_c = 0.035 | | | nonlinear run |

Result: critical angle **alpha_c ~ 3.77 deg** (linear extrapolation of sigma through the 3.65 and 3.75 points, slope 0.30 per deg per c/U; the nonlinear runs bracket it between 3.65 (steady) and 3.85 (small saturated cycle); a Hopf bifurcation with a supercritical (soft) start: the cycle amplitude at 3.85 is tiny). The unstable/least-stable mode is an oscillatory, shock-localised mode:
|p'| on the wall peaks at x/c = 0.59 (the shock) and its eigenfrequency (St_c = 0.039) is within 12 % of the St_c = 0.035 of the
nonlinear limit cycle at 5 deg (`results/mode_wall_p_a3.75.dat`, `results/ritz_a3.75.png`). That is the usual picture
(Crouch et al. 2009): a supercritical Hopf bifurcation of the steady shock-wave/boundary-layer state.

Cross-checks that were made: (i) the nonlinear run at 3.75 deg decays with sigma = -0.025 ... -0.030 (sinusoid fit of Cl(t)),
alpha = 4.0 grows (+0.007) and 5.0 saturates: the onset is bracketed by the nonlinear runs independently of the Arnoldi
method; (ii) the variant of the tool with turbulence "slaved" (default without `--full`: k, omega reset to the base values at every
evaluation) gave an UNSTABLE pair at 3.75 deg (+0.058 +- 0.238 i), contradicting the nonlinear run, so it is NOT used for results
(it overestimates growth); (iii) the force monitor agrees with `postairfoil.py` on the same state to all printed digits.
Not done: a check of the Arnoldi eigenvalue against a nonlinear run started from the eigenmode, and a variation of eps / T / m for
the full-state variant.

## Limitations (honest list)

* Not the OAT15A geometry (see above). Sharp instead of blunt trailing edge even with the real coordinates (`--coords` closes the base linearly).
* No grid or time-step convergence study; 22.5k cells with ~100 cells per surface (dx ~ 0.01 c at the shock). The onset angle and the
  frequency will move with the mesh and the turbulence model. SST, not SA (the OAT15A literature mostly uses SA/URANS-SA); no transition.
* BDF2 with `k_omega_sst` diverges (negative k after ~8 steps, see technical documentation): BDF1 is used, first order in time.
* The stability result needs a *steady* base flow of the discrete solver; the solver's steady (pseudo-time) mode stalls at a
  residual of ~1e-2 (documented in `allspeedsSimple`), so the base flow is obtained by marching in physical time below the onset
  (drift ||A(q0)-q0|| ~ 1e-3 per c/U in scaled units, printed by the tool). The unstable base flow above the onset is not available.
  The eigenvalues at alpha <= 3.5 are not converged (many slow modes with similar damping).
* The linearisation is a finite-difference one of the time-stepper (T = 1 c/U window, eps = 1e-3, one-sided), not an exact Jacobian;
  the vector in the Krylov space does not contain the mass flux, `vis` or the density of the previous level.
* Serial code; one run = one core.

Sources: Jacquin et al., AIAA J. 47(9), 2009 (OAT15A experiment); AIAA DPW-8 buffet working group test case 1b (geometry, conditions);
Crouch, Garbaruk, Magidov, Travin, JFM 628 (2009) (global stability of buffet); Edwards, Tuckerman, Friesner, Sorensen, JCP 110 (1994) and
Tuckerman & Barkley (2000) (time-stepper Arnoldi).
