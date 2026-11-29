# Technical documentation: transonic buffet example (all-speeds SIMPLE + time-stepper Arnoldi)

## 1. Case set-up (`mkoat15a.py`)

* **Geometry.** `oat15a_profile.py`. With `--coords file` the section is read (x/c, y/c; the branches are recognised by the mean
  ordinate, both are re-parametrised by sqrt(x) and interpolated with PCHIP; the trailing-edge base is closed linearly to a sharp edge
  because the C-grid generator needs a shared trailing-edge node). Without `--coords`: stand-in = Kulfan CST (order 7) least-squares
  fit of a hand-made table of a supercritical-type section (flat roof, aft loading), scaled to 12.3 % maximum thickness (at x/c = 0.37)
  plus an aft camber line `camber * 6.75 x^2 (1-x)` (default `--camber 0.01`). Printed by `python3 oat15a_profile.py [file]`.
* **Mesh.** `mkairfoil.mk.airfoil_nodes_c` is replaced by the section above and `build_c`/`hex_mesh_c` of `../coupledPU/mkairfoil.py` are used
  unchanged: single-block C-grid, 1 cell thick, `empty` front/back; patches `wall`, `far-in` (front half circle), `far-out` (aft part),
  `front-back`. Defaults `--nt 201 --nw 50 --nr 75 --R 50 --y1 5e-6`: 22 500 cells, 200 wall faces, wall-normal growth 1.215, wake
  growth 1.18, y+ < 1 at Re_c = 3e6 (y+ ~ y/c * 1.2e5), far field 50 chords. `meshquality.py`: no negative cells, non-orthogonality
  max 33.8 deg (mean 3.6), skewness max 0.16, aspect ratio max 1.5e6, neighbour volume ratio max 1.5.
* **Flow.** p_inf = 101325 Pa, T_inf = 288.15 K, M = 0.73 -> U_inf = 248.35 m/s, chord 1 m, mu = rho U / Re_c = 1.0141e-4 Pa s
  (so the time scale c/U = 4.03 ms replaces the 0.23 m / 241 m/s = 0.95 ms of the wind-tunnel model; compare in t* = t U / c).
  Constant viscosity (`cpl_sutherland = F`): `energy.f90: update_thermodynamic_properties` resets `vis` to the laminar Sutherland law
  every iteration after the turbulence model has set it, which would delete the eddy viscosity. The thermal conductivity is
  `k = cp vis / pranl` with the total `vis`, so the effective turbulent Prandtl number equals the laminar one (0.72, not 0.9).
* **Boundary conditions.** `far-in`, `far-out`: `cplbc_kind = 'riemann'` (characteristic, implicit in U_P and p_P), 0/U = free stream
  (cos alpha, sin alpha), p, T free stream. k = 1.5 (Tu U)^2 with Tu = 0.1 %, omega = k/(nu_t/nu nu) with nu_t/nu = 1 (Dirichlet on
  both far patches); wall k = 1e-12, omega set by the model in the wall cell. NOTE: the far-field boundary values are stored in the
  restart file and **override 0/U on a restart**, hence `change_alpha.py`.
* **Numerics.** All-speeds SIMPLE (`ASIMPLE = T`, `ncorr = npcor = 1`), `asimple_beta = 0` (pure upwind density, needed for shocks),
  `asimple_urfP = 0.3`, `urfU = 0.5`, linearUpwind for U and energy, first-order convection (`gds = 0`) and urf 0.5 for k and omega.
  Steady start-up `input-steady.nml`: pseudo-time CFL 5 ramped over 300 iterations (1500 iterations, ~1 min; the p' residual stalls
  at ~1.5, as documented for the all-speeds solver). Unsteady `input-unsteady.nml`: `lread = T`, `bdf = T` (BDF1), dt = 2e-4 s,
  `MAXIT = 8` outer iterations, `tolerance = 1e-14` (the stop test looks at the momentum residuals only).
* **Why BDF1.** BDF2 (`--bdf2`) with `k_omega_sst` diverges within ~8 steps from any restart, for any dt tried (2e-4 ... 5e-5) and also with
  turbulence urf = 1: k becomes negative (-4e-4) and omega explodes (1e17) - the usual lack of positivity of BDF2 for the turbulence
  scalars (explicit weights 2 phi_o - 0.5 phi_oo, `k_omega_SST.f90`, `turb_transport.f90`). Laminar BDF2 runs fine. Not fixed (candidate: BDF1 for
  the turbulence scalars only). Stability of the dual-time marching in BDF1: dt 5e-5 ... 2e-4 s (0.012 ... 0.05 c/U) tested; 2e-4 is used.
* **Cost.** ~0.04 s per outer iteration on 22.5k cells; 8 outer iterations per step -> ~200 steps/min on one core. Memory ~70 MB; when the
  AMG coarsening stalls (diverged fields) the dense coarse LU needs n^2 doubles (that was 2.2 GB for 17k cells before the NaN stop).

## 2. Monitors (`src/io/monitors.f90`)

`monitors` file in the case directory: first line the number of entries, then `<kind> <patch name>`.
* `wall_force wall` -> `wall_force_wall.dat`, one row per time level (called at the end of each time step, i.e. after the last outer
  iteration), columns `t, Fx_p, Fy_p, Fx_v, Fy_v, Mz`. Pressure part `sum p_b A` (area vector out of the fluid), viscous part
  `sum mu |A|/d_n U_t,P` (U_t = tangential part of U_P - U_wall; molecular mu: low-Re walls), moment about (0.25, 0). Dimensional,
  per mesh thickness `thickness_z = 0.1` (info.txt). Coefficients: `C = F / (0.5 rho_inf U_inf^2 t_z)`, lift normal to the free stream.
  Check: on the same state `postairfoil.py` and the monitor give Cl 0.44712, Cd 0.02172 (pressure 0.01433, viscous 0.00739).
* `wall_pressure wall` -> `wall_pressure_wall.dat`: `t, p(face 1..n)`, in the order of the patch faces.
The files are opened for appending: delete them before a fresh run (`run_case.sh` does).

## 3. Buffet metrics (`postbuffet.py`)

t* = (t - t_0) U_inf / c. Window `[tmin, tmax]`. Cl, Cd, Cm: mean, rms of the fluctuation, peak-to-peak. Frequency: Welch PSD of Cl (Hann,
segments of half the window, zero-padded 8x) peak, and the mean period from the zero up-crossings of Cl - mean (number of cycles printed);
St_c = f* (c = 1, t* units). Hz estimate at `--fref U_exp/c_exp` (default 241 m/s / 0.23 m).
Shock position: the first crossing of Cp = Cp* downstream of the upper-surface suction peak (linear interpolation between the wall
faces), Cp* = (p*/p_inf - 1)/q, p* from the free-stream stagnation pressure; NaN while no supersonic region exists. (A first version
using the steepest pressure rise failed in the separated phase of the cycle.) `cp_stats.dat`: x, y, Cp mean/rms/min/max of the wall faces.
`coefficients.dat`, `shock_position.dat`: time series. Sinusoid fit `C + A exp(sigma t) cos(omega t + phi)` over the window gives sigma and
omega of a decaying/growing oscillation (transient before saturation, or decay below the onset).

## 4. Global stability analysis (`stability_arnoldi.py`)

**Operator.** `A(q)`: state of the solver after `NS` time steps (`input-unsteady.nml` of the case, BDF1) started from the state q; it is
evaluated by writing a restart file with q in all time levels, running `cappuccino`, reading the final restart file (gfortran
unformatted records: itime/time, flmass, u, v, w, p, te, ed, t, vis, visw, uo, vo, wo, teo, edo, to). The discrete linearisation
`J = dA/dq` at the base flow q0 is applied by a one-sided finite difference, `J v ~ [A(q0 + e S v) - A(q0)] / (e S)`, `e = min(1e-3, 0.05/max|v|)`
(the amplitude bound is necessary: a unit-norm Krylov vector can be a O(1) perturbation in the thinnest wall cells and made the solver diverge).
`S`: physical scales U_inf (u, v), rho U^2 (p), U^2/cp (T), k_0 + 1e-4, omega_0 + 1. Inner product: cell-volume-weighted.
If q0 is a fixed point of the discrete map, `eig(J) = exp(lambda T)`, `lambda = ln(mu)/T` with the continuous-time eigenvalues
`lambda = sigma + i omega` of the discrete RANS operator (up to the time-discretisation error of BDF1 over T). `A(q0) - q0` is not exactly
zero because the base flow is marched, not Newton-converged; the same difference is in `A(q0 + e S v)` and cancels to first order.
**Krylov.** Arnoldi with modified Gram-Schmidt applied twice, m = 40-60, no restart, random-noise-plus-Gaussian seed around the shock;
the Ritz values are `eig(H_m)`, residual = `|h_{m+1,m} y_m| / ||y||`. Printed per step, final table sorted by sigma, `ritz.txt`, `ritz.png`, and the
wall-pressure of the leading mode (`mode_wall_p.dat`; wall-adjacent cells).
**State.** `--full`: u, v, p, T, k, omega of all cells (6 x 22 500), with k and omega perturbed and followed only for x/c < 1.5 (`--turb-xmax`): the far wake
carries k-omega perturbations passively downstream and a freely evolving far wake produced a spurious unstable real mode there
(95 % of its energy in k and omega near x/c = 2.3, coarse 16.8k-cell test mesh, depending on the amplitude: sigma = +0.2 for e = 1e-4, +0.48 for e = 1e-3, a sign of a
non-differentiable (clipped) response). Default without `--full`: turbulence *slaved* (k, omega reset to the base values at every evaluation, only
u, v, p, T in the Krylov space). That variant is cheaper and has no spurious mode, but it removed the turbulence memory and was **unstable at 3.75 deg
(+0.058) when the nonlinear run decays**, so use `--full` for results.
**Convergence.** The leading pair at 3.75 deg converged (residual 2e-4, sigma stable to 4 digits from step ~40). Below the onset the buffet branch
is strongly damped and mixed with a cluster of slow modes (sigma -0.05 ... -0.1): the Ritz values at 3.0 and 3.5 deg have residuals 0.1-0.15 after m = 60 and are only
indicative. More vectors (m = 120), a longer window (`--nsteps 40`) or shift-invert would be the next step.
**Time per evaluation.** 6-7 s on 22.5k cells (T = 20 steps); m = 60 -> 7 min.

## 5. Bugs / limits of master found while building this example

1. `main.f90`: `if (source > slarge)` never triggers on NaN, a diverged run keeps iterating (the all-speeds AMG then stalls in a dense LU of the whole fine level). Fixed in patch 0041.
2. `k_omega_SST` (probably all registry models) with `bdf2`: diverges, see above. Not fixed.
3. `energy.f90`: `update_thermodynamic_properties` overwrites `vis` when `sutherland = T` -> eddy viscosity lost; `kth = cp vis/pranl` uses the total viscosity (Pr_t = Pr). Not fixed; the example uses constant viscosity.
4. The restart keeps the old far-field boundary values (they override a modified `0/U`); a change of the free-stream needs `change_alpha.py` (or an edit of the restart).
5. The stop test uses only the momentum residuals (`tolerance` 1e-14 needed). The steady pseudo-time mode stalls (p' residual ~1.5), the same limit as in `allspeedsSimple`.
6. Compressible, turbulent, no-slip runs were listed as unverified in the all-speeds documentation. This example is one: with k-omega SST, `asimple_beta = 0`, riemann far field it is robust
   (steady, decaying, growing and limit-cycle flows all ran without a crash) but no validation against measurements was possible (no real geometry).
7. The coupled p-U solver ignores turbulence in the compressible form (documented in its header).

## 6. Reproducing the numbers of the README

```
python3 mkoat15a.py a3.5 --alpha 3.5 --nsteps 1800          # M1 mesh, defaults
cd a3.5; cappuccino input-steady.nml monitor restart; rm -f wall_*.dat; cappuccino input-unsteady.nml monitor_u restart
python3 ../postbuffet.py . --tmin 75                           # Cl 0.802, x_s 0.642
cp restart base.restart
python3 ../mkoat15a.py a3.75 --alpha 3.75 --nsteps 1800; python3 ../change_alpha.py a3.75 a3.5/base.restart   # then run, base.restart = final restart
python3 ../stability_arnoldi.py a3.75 --base a3.75/base.restart --full --nsteps 20 --m 60            # -0.0061 +- 0.2456 i
python3 ../mkoat15a.py a5.0 --alpha 5 --nsteps 7200; python3 ../change_alpha.py a5.0 a3.5/base.restart  # buffet, St 0.035
```
(the cases were run by hand in this order; `onset_sweep.py` automates the sequence.)
