# Phase change (enthalpy-porosity) — technical documentation

Module: `src/finiteVolume/fvEqnDiscretization/PhaseChange/phase_change.f90`
Hooks: `velocity.f90` (Darcy sink), `main.f90`, `init.f90`, `read_input.f90`, `writefiles.f90`, `write_restart_files.f90`.

The derivations below are the author's own, written for this implementation; they follow the cited papers in the
choice of model (enthalpy–porosity) but are not copied from them. Where a choice is an implementation decision rather
than part of the published method it is said so.

## 1. Model

Fixed grid, single set of equations for solid, mushy and liquid; no front tracking. Unknowns: `u, v, w, p` (existing
solver) and the enthalpy `h`, from which temperature `T` and liquid fraction `fl` are recovered.

### 1.1 Energy equation

With `H = cp T + L fl` and the convention of the `temperature` module (equation divided by `cp`), `Lc = L/cp`,
`h = H/cp = T + Lc fl` [K]:

    d(rho h)/dt + div(rho U h) = div( k(fl)/cp  grad T(h) )

* `rho`, `cp` are the same in both phases (`rho` = `densit`, `cp` = `pc_cp`); no shrinkage, no density-change flow.
* `k(fl) = ks + (kl - ks) fl`; the face value is the harmonic mean of the two cell values.
* Latent heat is convected with the flow because `h` (not `T`) is the convected quantity. This is what the
  source-based methods of Voller & Swaminathan achieve with an extra term; here it is automatic.

### 1.2 Enthalpy–temperature relation `T(h)`

`Tsol <= Tliq`. Piecewise linear, monotone, continuous:

| range of `h`                   | `T`                                   | `fl`                       | `tau = dT/dh`                |
|--------------------------------|---------------------------------------|----------------------------|------------------------------|
| `h <= Tsol`                    | `h`                                   | 0                          | 1                            |
| `Tsol < h < Tliq + Lc`, mushy  | `Tsol + (h - Tsol) tau`               | `(T - Tsol)/(Tliq - Tsol)` | `1/(1 + Lc/(Tliq - Tsol))`   |
| `Tsol < h < Tsol + Lc`, pure   | `Tsol`                                | `(h - Tsol)/Lc`            | 0                            |
| `h >= Tliq + Lc`               | `h - Lc`                              | 1                          | 1                            |

Pure substance: `Tsol = Tliq`. The initial liquid fraction of a cell is `fl(T)`: a cell exactly at `Tm` is solid.
A restart file stores `fl`, because a pure-substance cell at `Tm` can have any `0 < fl < 1`.

### 1.3 Momentum

Darcy sink of the Carman–Kozeny form, added to the momentum equations by `velocity.f90`:

    S = - Cd U,    Cd = C (1 - fl)^2 / (fl^3 + eps)

`Cd` is added, times the cell volume, to the diagonal (`spu, spv, spw` and `sp`), i.e. implicitly. In the solid
`Cd = C/eps` (default `1e11` kg/m3/s) which freezes the velocity; in the liquid `Cd = 0`. Buoyancy is the existing
Boussinesq force (`lbuoy`, `boussinesq`, `beta`, `tref`, `grav*`). Results depend on `C` (see section 6).

## 2. Discretization of the energy equation

Unsteady term, per cell `P` with `a0 = rho V / dt`:

* BDF1: `a0 (h - h^n)`
* BDF2: `a0 (1.5 h - 2 h^n + 0.5 h^(n-1))`; the first step of a run is BDF1 because `Too` is not initialized by the solver
  at that moment (see section 8).

`h^n` is rebuilt from the stored `To` and the stored liquid fraction of the old level (`To + Lc flo`), so no enthalpy
field has to be carried through the time shift.

### 2.1 Newton linearization of `T(h)`

Around the iterate `h^k`: `T(h) ≈ c + tau h`, with `tau = dT/dh(h^k)`, `c = T^k - tau h^k`. This is the semismooth
Newton method for the piecewise linear `T(h)`. The diffusive flux through an inner face with owner `P`, neighbour `N`,
`de = (kf/cp) Df`, is

    de ( T_P - T_N ) = de ( c_P - c_N ) + de ( tau_P h_P - tau_N h_N )

so the matrix row of `P` gets `+de tau_P` on the diagonal and `-de tau_N` off-diagonal; the `c` terms go to the right-hand
side. Both rows (`P`, `N`) use the same `de`, so the discrete system is conservative: the sum of the rows over all
cells telescopes to the boundary fluxes. This is why the energy-balance monitor (below) closes to round-off.

Convection of `h` uses `facefluxsc` (the same routine as the temperature equation) with the mass flux `flmass`, upwind
implicit, higher order deferred correction scaled by `gdsT`, scheme `cSchemeT`. The diagonal is accumulated explicitly
(not as minus the sum of the off-diagonals) because the diffusion has `tau_P` on the diagonal and `tau_N` off the diagonal.

`facefluxsc` is called twice per face per outer iteration, once with `fm = flmass, dcoef = 0` for convection of `h`
(its explicit part is the deferred correction), and once with `fm = 0, dcoef = 1` on `T` for the non-orthogonal
correction of the diffusion (explicit part, scaled by the face conductivity at assembly). This separates the two
without changing the library routine.

### 2.2 Boundary conditions

| boundary                       | treatment                                                                              |
|--------------------------------|----------------------------------------------------------------------------------------|
| `wall`, `bcDFraction(7,ib)=1`  | Dirichlet `T`: flux `de_w (T_b - T(h_P))` linearized as above; `de_w = k/cp srdw`      |
| `wall`, other                  | adiabatic, `T_b = T_P`                                                                 |
| `symmetry`, `empty`            | adiabatic                                                                              |
| `inlet`                        | convection of `h_b = T_b + Lc fl(T_b)`, diffusion with `T_b`                           |
| `outlet`, `pressure`           | convection of `h_b = h_P`, zero gradient                                               |
| `wallQFlux`, `periodic`        | not supported (stop at start-up)                                                       |

### 2.3 Newton iteration, lagged conductivity

One call of `calc_phase_change` is one outer iteration. Convection coefficients and the explicit terms are computed once
from the current velocity (`pc_prepare`); then until `max|dh|/max(Lc,1) < pc_tolF` or `pc_maxit` iterations: evaluate
`T, fl, tau, c` from `h`, assemble, solve (`csrsolve`, `lSolverT`). Typically 2–3 iterations; 1 when nothing melts.

The conductivity `k(fl)` is lagged. If `ks != kl` the heat flux into a melting cell depends on its own `fl` and the plain
lagged iteration can cycle (observed in the first step of the unequal-conductivity Stefan test). After the third
iteration the liquid fraction used for `k` is updated with a geometrically decreasing weight `0.5^(kit-3)`, so it is frozen
after about a dozen iterations and the iteration on `h` converges for that frozen `k`. The final linear system is then
exactly the one that is conserved, which keeps the energy balance at round-off. With `ks = kl` this branch is never needed.

`T`, `fl`, `Cd` are updated from the converged `h` at the end of the call; `fl` is stored also at boundary faces (zero
gradient) for output. Under-relaxation `urfT` is not used: the time stepping is implicit and Newton is converged within
the call. Convergence of the outer (SIMPLE) iteration is judged by the momentum residuals, as in the rest of the code.

## 3. Why not the source-based update?

A first version of this module updated `fl` cell by cell with frozen neighbours (Voller–Swaminathan style, source term
in the temperature equation). It worked for small diffusion numbers `D = alpha dt / dx^2` (about 1 or less) but at
`D` ≫ 1 the sub-iteration did not converge (on an 800-cell Stefan test, `D = 8` every step hit the iteration cap). The present
global Newton method on `h` converges for all tested `D` (up to `D = 64`, 5.1). It was a decision made after that
test, not one dictated by the papers.

## 4. Monitor and diagnostics

`phasechange_history.dat` (one line per time step), columns: time, step, melt fraction, volume of liquid, `Tmin`, `Tmax`,
`|U|max`, `Qwall`, `E-E0`, `Ewall`, imbalance, last `max|dh|/Lc`, number of Newton iterations.

* `E = sum rho V (cp T + L fl)`, `E0` its initial value;
* `Qwall = sum k srdw (T_b - T_P)` over isothermal wall faces (into the domain);
* `Ewall`: time integral of `Qwall` consistent with the time scheme (BDF1: `Q dt`; BDF2: `dE_n = dE_(n-1)/3 + 2/3 Q dt`);
* `imbalance = (E - E0 - Ewall)/max(|E-E0|, |Ewall|)`.

It is a check on the energy equation only: with an inlet/outlet it is not meaningful; in a coupled flow run it also contains the
effect of outer iterations not being converged within the time step (see section 5.2).

## 5. Verification

All numbers below were produced with the code in this repository (gfortran, `-O2`) by the scripts in this directory.

### 5.1 Stefan problem (1D, conduction only), exact two-phase Neumann solution

`mkpc.py stefan`: `rho = 1000, cp = 1000, L = 1e5, Tm = 300`, `ks = kl = 1`, solid at `Tm - 50`, wall at `Tm + 50`
(Stefan number 0.5), domain 0.2 m, `tend = 1000 s`, front at `s_exact = 20.53 mm`.
Relative error of the front position (volume of liquid / area):

| case                       | error at `tend` | max over `t >= 0.1 tend` | imbalance | Newton its (mean/max) |
|----------------------------|-----------------|--------------------------|-----------|-----------------------|
| nx 100,  dt 0.5            | -1.05e-2        | 4.9e-2                   | 4e-13     | 2.0 / 3               |
| nx 200,  dt 0.5            | -3.3e-3         | 1.8e-2                   | 7e-13     | 2.0 / 3               |
| nx 400,  dt 0.5            | -9.5e-4         | 8.3e-3                   | 7e-13     | 2.0 / 3               |
| nx 800,  dt 0.5            | -5.4e-4         | 3.8e-3                   | 4e-12     | 2.1 / 5               |
| nx 400,  dt 4 (D = 16)    | -1.5e-3         | 1.5e-2                   | 5e-12     | 2.4 / 6               |
| nx 400,  dt 16 (D = 64)   | -3.9e-3         | 4.5e-2                   | 3e-12     | 4.7 / 20              |
| nx 400,  dt 4, BDF2        | -5.9e-4         | 5.6e-3                   | 8e-13     | 2.4 / 6               |
| nx 400,  dt 1, solidification | -1.0e-3      | 9.1e-3                   | 3e-12     | 2.1 / 4               |
| nx 400,  dt 1, `ks=2, kl=0.5` | +9.2e-3      | 3.9e-2                   | 1e-12     | 3.1 / 19              |
| nx 400,  dt 2, `ks=2, kl=0.5`, BDF2 | +9.6e-3 | 3.9e-2                   | 2e-12     | 3.3 / 13              |
| nx 400,  dt 1, mushy `dT = 10` | +1.7e-2     | 1.7e-2                   | 2e-12     | 2.1 / 4               |

Notes. (i) The error `max over t >= 0.1 tend` is dominated by the early times, where the front has moved only a few
cells (first order accuracy in the position of the front within one cell, as for any fixed-grid method). (ii) The
exact solution is for a sharp front; in the mushy case (`dT = 10`) the numerical solution has a 10 K wide mushy zone, so
the +1.7 % is the effect of the physical model, not an error to be removed by refinement. (iii) The exact solution for
unequal conductivities is the two-phase Neumann solution, implemented in `pcutil.py`. (iv) The error in the temperature
away from the front is of order 0.1 K (0.2 % of the 50 K difference) and does not drop with mesh refinement between
nx 400 and 800 at this `dt`; it is dominated by the time discretization.

### 5.2 Gallium and tin melting in a cavity

See README for the case set up and numbers. There is **no tabulated reference data** for this problem: Hannoun et al. (2003)
publish figures (front positions, flow pattern) and show that the results differ with the mesh and the treatment;
the verification here is qualitative (flow pattern, front shape, melt fraction history) plus the energy balance.
Do not read these results as a quantitative validation against that paper.

## 6. Parameters

| name (`input.nml`) | default       | meaning                                                         |
|--------------------|---------------|-----------------------------------------------------------------|
| `phaseChange`      | `F`           | activates the module (forces `calcT = T`)                       |
| `pc_Tsol, pc_Tliq` | 302.78        | solidus / liquidus [K]; equal for a pure substance              |
| `pc_cp`            | 381.5         | specific heat [J/kg/K], both phases                             |
| `pc_L`             | 80160         | latent heat [J/kg]                                              |
| `pc_ks, pc_kl`     | 32, 32        | conductivity solid / liquid [W/m/K]                             |
| `pc_Amush`         | 1e8           | Darcy sink constant `C` [kg/m3/s]                               |
| `pc_eps`           | 1e-3          | `eps` in the sink                                               |
| `pc_maxit`         | 20            | max Newton iterations of the enthalpy equation per outer iteration |
| `pc_tolF`          | 1e-8          | Newton tolerance on `max|dh| / max(Lc,1)`                       |

Related existing parameters: `densit`, `viscos`, `beta`, `tref`, `lbuoy`, `boussinesq`, `grav*`, `cSchemeT`, `gdsT`,
`dSchemeT`, `nrelaxT`, `lSolverT` (must be `bicgstab`), `maxiterT`, `tolAbsT`, `tolRelT`. `pranl` is not used (the
conductivity is `pc_kl`); a warning is printed if `viscos*pc_cp/pc_kl` differs from `pranl`.

## 7. Limitations

* laminar flow only, no turbulence models;
* transient only, BDF1 / BDF2 (`bdf`, `bdf2`); Crank–Nicolson not supported;
* equal `rho` and `cp` in the phases; no shrinkage, no solute transport (so no macro-segregation), no dendritic
  permeability models; the Darcy constant `C` is a case-dependent modelling parameter;
* no `periodic`, `wallQFlux` boundaries, no moving mesh;
* the block-coupled (`coupled`) and all-speeds solvers have **not** been tested with it;
* parallel runs are not supported by this module (not tested);
* the Stefan front error is first order in the front position in a cell; results in the mushy zone depend on `C`, `eps`.

## 8. Defects of the existing code found while implementing this

* `temperature.f90`: `iWall` is not incremented in the adiabatic-wall branch, but `srdw` is allocated and filled over all wall faces (`geometry.f90`). If an adiabatic wall patch precedes an isothermal one, `srdw` of the wrong face is used for the isothermal wall. This module counts
  every wall face.
* `To`/`Too` are never initialized from `T` before the first step; with BDF2 the first step of `calculate_temperature`
  therefore uses `Too = 0`. This module uses BDF1 for the first step. (The same holds for `uoo` etc.)

## 9. File map

| file                                  | content                                                     |
|---------------------------------------|-------------------------------------------------------------|
| `phase_change.f90`                    | module: `pc_init, pc_time_shift, calc_phase_change, pc_monitor, pc_write_restart` |
| `examples/phaseChange/mkpc.py`        | case generator (native mesh, `0/`, `input.nml`)             |
| `examples/phaseChange/postpc.py`      | comparison with the exact solution, cavity diagnostics, plots |
| `examples/phaseChange/pcutil.py`      | mesh/field writers and readers, exact Stefan solution       |

## References

1. V. R. Voller, C. Prakash, Int. J. Heat Mass Transfer 30 (1987) 1709.
2. A. D. Brent, V. R. Voller, K. J. Reid, Numer. Heat Transfer 13 (1988) 297.
3. V. R. Voller, C. R. Swaminathan, Numer. Heat Transfer B 19 (1991) 175.
4. C. R. Swaminathan, V. R. Voller, Int. J. Numer. Methods Heat Fluid Flow 3 (1993) 233.
5. N. Hannoun, V. Alexiades, T. Z. Mai, Numer. Heat Transfer B 44 (2003) 253.
