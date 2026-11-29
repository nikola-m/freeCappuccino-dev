# phaseChange — melting and solidification by the enthalpy-porosity method

Example cases and documentation for the module `src/finiteVolume/fvEqnDiscretization/PhaseChange/phase_change.f90`.
Activated by `phaseChange = T` in `input.nml`. Companion files: `TECHNICAL_DOCUMENTATION.md` (model, discretization,
verification tables, limitations), `QUICK_REFERENCE.md` (parameters, commands).

Method (Voller & Prakash 1987; Brent, Voller & Reid 1988; Swaminathan & Voller 1993): fixed grid, enthalpy
`h = T + (L/cp) fl` is the unknown of the energy equation (solved by semismooth Newton iterations on `T(h)`), a
Carman-Kozeny Darcy sink in the momentum equations switches off the flow in the solid, Boussinesq buoyancy drives the
melt. Pure substances (`pc_Tsol = pc_Tliq`) and mushy zones are supported.

## Contents

| file          | purpose                                                                    |
|---------------|----------------------------------------------------------------------------|
| `mkpc.py`     | generates a case (native mesh, `0/U`, `0/T`, `input.nml`): `stefan`, `cavity` |
| `postpc.py`   | post-processing: Stefan comparison with the exact solution, cavity diagnostics, figure |
| `pcutil.py`   | helpers, exact two-phase Stefan (Neumann) solution                         |
| `gallium_160x112_t1140.png` | liquid fraction, T and velocity, gallium, 19 min               |

Needs Python 3 with numpy (and matplotlib for `--plot`). Build first: `make` in the repository root.

## 1. Stefan problem (verification against an exact solution)

```bash
python3 mkpc.py stefan case_stefan --nx 400 --Lx 0.2 --tend 1000 --dt 1      # --mode solidify, --bdf2, --dT 10, --ks 2 --kl 0.5
cd case_stefan && ../../../bin/cappuccino input.nml monitor restart && python3 ../postpc.py stefan .
```
Measured (nx 400, dt 0.5, equal conductivities): front position error -0.09 % at the end time, energy imbalance
7e-13, 2 Newton iterations per step. Refinement, time step, BDF2, solidification, unequal conductivities and mushy zone:
table in `TECHNICAL_DOCUMENTATION.md` section 5.1. The error against the sharp-front exact solution for a mushy zone is
the effect of the physical model.

## 2. Gallium melting in a side-heated cavity

```bash
python3 mkpc.py cavity case_ga --material gallium --nx 80 --ny 56 --dt 1 --bdf2 --tend 1140
cd case_ga && ../../../bin/cappuccino input.nml monitor restart && python3 ../postpc.py cavity . --plot
```
Setup (Hannoun, Alexiades & Mai 2003, Brent et al. 1988 data): 0.0889 x 0.0635 m, hot left wall 311 K, cold right wall and
initial temperature 301.3 K, `Tm` = 302.78 K, adiabatic top/bottom, `rho` 6093, `cp` 381.5, `k` 32, `mu` 1.81e-3,
`beta` 1.2e-4, `L` 80160, `g` = 10. Run on this repository, melt volume fraction, `dt` = 1 s, BDF2:

| mesh, convection scheme | 280 s | 570 s | 1140 s | max U at 1140 s |
|-------------------------|-------|-------|--------|-----------------|
| 80 x 56, linearUpwind   | 0.185 | 0.291 | 0.460  | 1.9e-2 m/s      |
| 80 x 56, muscl          | 0.223 | 0.373 | 0.637  | 1.9e-2 m/s      |
| 160 x 112, linearUpwind | 0.211 | 0.341 | 0.567  | 2.3e-2 m/s      |

**These runs are not mesh converged**: the melt fraction at 19 min changes by 24 % between the two linearUpwind meshes and
by 39 % between schemes on the coarse mesh, and the flow in the melt is unsteady (multicellular). The front is tilted,
wider at the top, with secondary vortices at the bottom (see the figure), which is the qualitative behaviour reported in
the literature. There is no tabulated reference data in Hannoun et al. (figures only), so no quantitative agreement is
claimed; a finer mesh study is needed for that. Energy imbalance: below 7e-5 (outer iterations tolerance, `maxit = 10`).

## 3. Tin melting

```bash
python3 mkpc.py cavity case_tin --material tin --nx 80 --ny 80 --dt 2 --bdf2 --tend 2500
```
0.1 x 0.1 m, hot wall 508 K, `Tm` = initial = cold wall = 505 K, tin properties of Hannoun et al. (see `MATERIALS` in `mkpc.py`). Default
scheme is `muscl`: with `linearUpwind` the temperature exceeded the hot wall temperature by 2 K in the thin melt layer
at Courant numbers above 1. Result on 80 x 80: melt fraction 0.063 (500 s), 0.089 (1000 s), 0.127 (2000 s), 0.142 (2500 s),
max U 1.5e-2 m/s. Only one mesh was run: no convergence claim, and no comparison with the literature was made.

## Things to know

* Limitations (laminar, transient BDF1/BDF2, equal rho/cp in phases, no periodic/wallQFlux, coupled solver untested): see section 7 of the technical documentation.
* Defects found in the existing code (iWall counter in `temperature.f90`, BDF2 first step) are in section 8 there.
* The Darcy constant `pc_Amush` and the scheme change the results; check sensitivity for your case.
