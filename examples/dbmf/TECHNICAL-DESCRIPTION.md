# dbmf - technical description

`dbmf` (`applications/dbmf`) is a density-based, explicit, compressible **multifluid** finite-volume solver for two
compressible fluids separated by a diffuse interface, written for the shock-wave / helium-bubble interaction
(Richtmyer-Meshkov instability, RMI) but usable for any two-gas (or gas / stiffened-gas) problem on the unstructured meshes of
freeCappuccino. It uses the face-based data structures of freeCappuccino (`owner`, `neighbour`, `arx..arz`, `xf..zf`,
`bctype`, `startFace`, ...), its mesh reader, gradients (`gauss`, `lsq`, `wlsq`) and the face-based slope limiters, and it
follows the structure of `applications/dbns`.

Contents: 1. model choice, 2. governing equations, 3. equation of state, 4. pressure equilibrium, 5. discretisation,
6. transport, 7. boundary conditions, 8. time integration, 9. initial conditions, 10. implementation map, 11. verification,
12. limitations, 13. references.

---------------------------------------------------------------------------------------------------------------------------

## 1. Model choice

The design notes offered two options:

1. Allaire-Clerc-Kokh five-equation model (volume fraction `alpha`, mixture stiffened gas), HLLC / AUSM+-up, THINC
   interface sharpening, or the Kapila model with compaction;
2. Abgrall's quasi-conservative model with `rho*Y` and `rho*Gamma` as conserved variables, written in the notes with a
   HLLC flux in which `rho*Gamma` is advected like a mass fraction.

**`dbmf` implements option 1** (five-equation model, quasi-conservative form of Abgrall 1996 / Johnsen & Colonius 2006,
HLLC, optional THINC). Reasons:

* **Option 2, as written, does not preserve a uniform pressure across a material interface.** `Gamma = 1/(gamma-1)` is a
  property of the fluid at a point; if `rho*Gamma` is advected as a conserved, mass-weighted quantity, the cell value of
  `Gamma` after one step is a mass-weighted average, whereas the energy equation is linear in the *volume* average of
  `Gamma`. Pressure then becomes non-uniform in the smeared interface cells and the error does not decay with mesh
  refinement. This was tested in isolation (`contactAdvection/model_comparison.py`: a helium slab in air moving at
  `u = 100 m/s`, `p = 1e5 Pa`, 1D, HLLC-type flux, same reconstruction in both variants):

  | formulation | max abs(p-p0)/p0 | max abs(u-u0)/u0 | nx = 200 -> 400 |
  |---|---|---|---|
  | `rho*Gamma` conservative (option 2 as pasted) | 1.46e-1 | 3.44e-1 | unchanged (no convergence) |
  | `alpha` quasi-conservative (this code) | 1.0e-15 | 5.0e-15 | round-off |

  Option 2 is fine when `Gamma` is transported as a *volume-fraction-like* quantity with the `Gamma div(u)` source (which
  is then the five-equation model with `Gamma = Gamma(alpha)`), and that is exactly what option 1 is for ideal gases: `Gamma`
  and `Pi` are linear functions of `alpha`, so `dbmf` is also the Abgrall Gamma-model written with `alpha`.
* The volume fraction has a direct physical meaning (bubble shape, THINC), is bounded in [0,1], and the mixture rules are
  linear in it.
* The Kapila model (pressure/velocity equilibrium with the Wood sound speed and the `K div(u)` term) was *not* chosen: for
  air/helium the difference in sound speed is below 1 % (section 3) and the extra term is not needed to reproduce the RMI.
  It remains a possible extension.

---------------------------------------------------------------------------------------------------------------------------

## 2. Governing equations

Fluid 1 is helium (volume fraction `alpha`, mass fraction `Y`), fluid 2 is air. Seven equations, 3D, inviscid part:

```
d(rho)/dt     + div(rho u)                  = 0
d(rho u)/dt   + div(rho u u + p I)          = 0
d(rho E)/dt   + div((rho E + p) u)          = 0           rho E = rho e + rho |u|^2/2
d(rho Y)/dt   + div(rho Y u)                = 0
d(alpha)/dt   + div(alpha u) - alpha div(u) = 0           (the last term makes it a transport equation, D alpha/Dt = 0)
```

State vectors (`nvar = 7`, indices `ieq_den=1, ieq_mx=2, ieq_my=3, ieq_mz=4, ieq_en=5, ieq_Y=6, ieq_al=7`):

```
conservative   con  = [ rho, rho u, rho v, rho w, rho E, rho Y, alpha ]
primitive      prim = [ rho, u,     v,     w,     p,     Y,     alpha ]
```

`rho` is the mixture density, `rho = alpha rho1 + (1-alpha) rho2`. `Y` is **not** needed by the equation of state - it
is a diagnostic/transport field (mass fraction of helium) used for the Wilke mixing rule and for the mixture output; the
interface position is carried by `alpha`.

Viscous terms (optional, `viscous = .true.`): Newtonian stress with the mixture viscosity `mu`, and Fourier heat flux with
the mixture conductivity `k`, both from Sutherland + Wilke (section 6). No species diffusion, no surface tension (for
the 25 mm bubble and 100 microsecond time scales both are negligible).

---------------------------------------------------------------------------------------------------------------------------

## 3. Equation of state

Each fluid is a stiffened gas `p = (gamma-1) rho e - gamma p_inf`. With `Gamma_k = 1/(gamma_k - 1)` and
`Pi_k = gamma_k p_inf,k/(gamma_k - 1)`, the mixture closure with pressure equilibrium is

```
rho e = Gamma p + Pi          Gamma = alpha Gamma1 + (1-alpha) Gamma2
                              Pi    = alpha Pi1    + (1-alpha) Pi2
```

(`dbmf_physics.f90`: `mix_Gamma`, `mix_Pi`). Therefore `p = (rho E - rho |u|^2/2 - Pi)/Gamma`. Both `Gamma` and `Pi` are
linear in `alpha`, which is what makes the pressure equilibrium discrete-exact (section 4).

Sound speed of the mixture closure:

```
c^2 = ((Gamma + 1) p + Pi) / (Gamma rho)
```

This is *not* Wood's formula (which belongs to the Kapila model). For ideal gases with the air/helium properties used here,
the mixture bulk modulus `rho c^2` of this closure is lower than Wood's by at most 1.44 % (at `alpha = 0.6`; `c` by 0.7 %),
and only inside the smeared interface. For stiffened gases with a large impedance contrast (water/air) the two differ much
more; see limitations.

Temperature (for transport, boundary conditions, diagnostics; it does not enter the flow equations):

```
T = [ alpha (p + p_inf1)/R1 + (1-alpha) (p + p_inf2)/R2 ] / rho
```

Inverse (`density_from_pTa`, `massfraction_from_pTa`): given `p, T, alpha`, `rho_k = (p + p_inf,k)/(R_k T)`,
`rho = alpha rho1 + (1-alpha) rho2`, `Y = alpha rho1 / rho`. Initial conditions and the `inlet`, `subsonicInlet` and
isothermal-wall boundaries use this to obtain a thermally consistent state.

Defaults: helium `gamma = 1.6667, R = 2077.1 J/(kg K), M = 4.003e-3 kg/mol`; air `gamma = 1.4, R = 287.058 J/(kg K),
M = 28.97e-3 kg/mol`. `cp_k = gamma_k R_k/(gamma_k - 1)`.

---------------------------------------------------------------------------------------------------------------------------

## 4. Pressure and velocity equilibrium

A multifluid scheme must not generate pressure and velocity oscillations at a contact discontinuity moving at constant
`u0` and `p0` (Abgrall 1996; Karni 1994). In `dbmf` this holds *exactly* (to round-off) for the whole discrete system, on
any mesh and with any reconstruction, if three conditions are met - all of which are built into the code:

1. **Primitive variables are reconstructed** (`rho, u, p, Y, alpha`), so a uniform `u0, p0` stays uniform at the face.
2. **The same face value `alpha_f` enters** the energy flux (through `rho e_f = Gamma(alpha_f) p + Pi(alpha_f)`) and the
   `alpha` flux.
3. **The face normal velocity of the HLLC contact (`S*`) equals `u0`** whenever `p_L = p_R, u_L = u_R` (true for the HLLC
   `S*` of Toro with Davis speeds), and the same `S*` is used in `alpha*div(u)`.

Proof sketch (semi-discrete, cell `P`, faces `f`, `u_n,f = u0 . n_f`): with `p = p0`, `u = u0`, mass, momentum and kinetic
energy fluxes are `rho_f u_n,f`, `rho_f u_n,f u0 + p0 n_f`, `rho_f u_n,f |u0|^2/2` and are consistent with each other;
`sum_f u_n,f |S_f| = 0` on a closed cell (so `sum p0 n_f |S_f| = 0`: the pressure flux cancels in the momentum equation and
the `p0 u_n` flux cancels in the energy equation). The remaining internal-energy flux is
`u_n,f (Gamma_f p0 + Pi_f)|S_f|` with `Gamma_f = Gamma(alpha_f)`, linear in `alpha_f`, so

```
d(Gamma p0 + Pi)/dt = (Gamma1 - Gamma2) p0 + (Pi1 - Pi2)) * d(alpha)/dt     (alpha updated as below)
d(alpha)/dt        = -(1/V) sum_f [ alpha_f u_n,f |S_f| - alpha_P u_n,f |S_f| ]
```

hence `Gamma(alpha) p0 + Pi(alpha)` equals `rho e` after the update: the pressure recovered from the energy stays `p0`. The
`alpha_P sum_f u_n,f |S_f|` term (the `alpha div(u)` source) vanishes for uniform `u0` but is what makes `alpha` a transport
equation for non-uniform `u`; it is added to the residual as `+alpha_P divu` for the owner and `-alpha_N divu` for the
neighbour of each inner face (`divu = S* |S|`). Because all fluxes are linear in `alpha_f` and `rho_f`, RK stages (convex
combinations) preserve the property.

Measured (200 cells, helium slab in air, `u0 = 100 m/s`, `p0 = 1e5 Pa`, `t = 4e-3 s`, 2nd order MUSCL + limiter):

| variant | max abs(p-p0)/p0 | max abs(u-u0)/u0 |
|---|---|---|
| HLLC, Barth-Jespersen | 0 | 0 |
| HLLC, Venkatakrishnan | 4.7e-8 | 4.3e-7 |
| HLLC + THINC | 0 | 0 |
| HLLC, first order | 0 | 0 |
| Rusanov | 0 | 0 |

(The small nonzero value with Venkatakrishnan is a property of that limiter, which is not strictly monotone; it is
at the 1e-7 level and does not grow.)

The conservative-`rho*Gamma` alternative gives 1.46e-1 and 3.44e-1 on the same problem (section 1).

---------------------------------------------------------------------------------------------------------------------------

## 5. Discretisation

### 5.1 Finite-volume update

Cell-centred, face-based loops exactly as in freeCappuccino: `do iface = 1, numInnerFaces` with
`ijp = owner(iface)`, `ijn = neighbour(iface)`, area vector `(arx, ary, arz)` pointing from owner to neighbour; the
residual is accumulated as `res(:,ijp) -= F`, `res(:,ijn) += F`, and `d con/dt = res/vol`. Boundary faces
(`numBoundaryFaces`, grouped by `bctype`) use ghost states stored in the boundary slots of the `numTotal` arrays.

### 5.2 Reconstruction

Second-order MUSCL on primitive variables at the face centroid:

`q_f = q_P + grad(q)_P . (x_f - x_P)`

Gradients are computed by freeCappuccino (`gradient_scheme = 'gauss' | 'lsq' | 'wlsq'`) and limited with the face-based
limiters `slope_limiter_face_based` (`'Barth-Jespersen'`, `'Venkatakrishnan'`, `'Michalak'`, `'none'`); ghost-cell values
enter the limiter bounds (`limiter_ghosts`). If the reconstructed density or pressure is not admissible (`<= 0`, or
`p <= p_floor`), the first-order cell value is used; `alpha_f` and `Y_f` are clipped to [0,1].

### 5.3 HLLC flux (`dbmf_fluxes.f90`)

Davis wave speeds `S_L = min(u_L - c_L, u_R - c_R)`, `S_R = max(u_L + c_L, u_R + c_R)`, contact speed (Toro)

```
S* = [ p_R - p_L + rho_L u_L (S_L - u_L) - rho_R u_R (S_R - u_R) ] / [ rho_L (S_L - u_L) - rho_R (S_R - u_R) ]
```

Star states `U*_K = rho_K (S_K - u_K)/(S_K - S*) [1, u + (S* - u_K) n, E/rho + (S* - u_K)(S* + p/(rho (S_K - u_K))), Y_K]`;
the flux is `F_K + S_K (U*_K - U_K)` where the increment is evaluated in an algebraic form proportional to `(S* - u_K)`
(no cancellation of the large stiffened-gas energy). In the `alpha` equation the flux is `alpha_K S*` (the volume fraction
is carried by the contact wave) and `divu = S* |S|`. `rho Y` in the star region is `rho* Y_K`, so `Y` is constant across the
acoustic waves. A local Lax-Friedrichs (`flux_scheme = 'rusanov'`) flux with `u* = (u_L + u_R)/2` is available; it is
more dissipative but more robust.

### 5.4 Interface sharpening - THINC (`interface_sharpening = 'thinc'`)

With MUSCL alone an air/helium interface smears over about 20 cells in 200 cells of a slab-advection test. THINC replaces
the limited linear face value of `alpha` by a hyperbolic-tangent profile in the upwind cell `U` (by the mean normal
velocity), evaluated along the line `U -> D` between cell centres (Xiao, Honma & Kono 2005; Xiao, Ii et al. 2011):

```
alpha(x) = 1/2 (1 + theta tanh(beta (x - x0)))   x in [0,1] across the cell, theta = sign(alpha_D - alpha_U)
a = exp(beta),  B = exp(theta beta (2 alpha_U - 1)),  x0 = ln( a (B - a)/(1 - a B) )/(2 beta)
alpha_f = 1/2 (1 + theta tanh(beta (1 - x0)))      (the face is at x = 1)
```

The profile has exactly the cell average `alpha_U` (verified numerically against quadrature). It is applied where
`thinc_eps < alpha_U < 1 - thinc_eps` and the limited gradient of `alpha` in `U` is monotone (has the sign of
`alpha_D - alpha_U`); elsewhere the MUSCL value is kept. The same `alpha_f` is given to the left and right face states;
each state keeps its face temperature, and `rho` and `Y` are recomputed from `(p, T, alpha_f)` so that the states remain
consistent. `thinc_beta` (default 1.6; 1.1 smooth ... 2.0 sharp) is the steepness.

Effect (200 cells, slab advection): interface cells (0.01 < alpha < 0.99): 20 (MUSCL BJ) -> 8 (THINC); L1 error of `alpha`
1.76e-2 -> 4.3e-3. Cost: THINC is not exactly conservative for helium mass, because `Y` is clipped; see limitations.

### 5.5 Time step

`dt = cfl * vol / (0.5 sum_f lambda_f |S_f|)` with `lambda_f = |u_n| + c` (maximum over the two face states), the global
minimum over cells (+ the viscous contribution `2 nu_eff/dist` when `viscous`). `dt_fixed > 0` overrides it. The step is
clipped to hit the requested output times.

---------------------------------------------------------------------------------------------------------------------------

## 6. Transport (`dbmf_transport.f90`)

Sutherland law for each gas, `mu_k = mu_ref,k (T/T_ref,k)^(3/2) (T_ref,k + S_k)/(T + S_k)`; thermal conductivity
`k_k = mu_k cp_k/Pr_k`. Mole fractions from the mass fraction, `x_1 = (Y/M1)/(Y/M1 + (1-Y)/M2)`. Wilke mixing rule

```
mu = sum_i x_i mu_i / sum_j x_j Phi_ij,
Phi_ij = [1 + sqrt(mu_i/mu_j) (M_j/M_i)^(1/4)]^2 / sqrt(8 (1 + M_i/M_j))
```

and the same rule for `k`. Verified against an independent Python implementation to 9 digits for `Y = 0 ... 1` at
`T = 300, 600 K` (e.g. `mu(300 K, air) = 1.84591625e-5`, `mu(300 K, He) = 2.09953813e-5`).
`viscosity_law = 'constant'` uses `mu_const` and `Prandtl_const` instead. Viscous face fluxes use the interpolated cell gradients with a correction along the line `P-N`; walls are no-slip, adiabatic by default and
isothermal when `0/T` has a Dirichlet (fixed value) condition on a `wall` patch.

---------------------------------------------------------------------------------------------------------------------------

## 7. Boundary conditions (`dbmf_boundary.f90`, ghost states)

| `bctype` | ghost state | notes |
|---|---|---|
| `wall` | inviscid: mirrored normal velocity (slip, wall may move in its normal direction with the velocity in `0/U`); viscous: no-slip, adiabatic or isothermal | |
| `symmetry`, `empty` | mirrored normal velocity | `empty` faces carry the exact pressure flux only and no `alpha` flux (2D cases) |
| `inlet` | full reference state from `0/U, 0/p, 0/T, 0/alpha` | supersonic outflow through the patch uses the interior state; used for the post-shock inflow |
| `subsonicInlet` | `U, T, alpha` imposed, pressure from the interior | |
| `outlet`, `pressure` | interior state; static pressure from `0/p` if subsonic | |
| `farfield` | linearised acoustic characteristics `p +- rho c u_n` | not a non-reflecting condition for strong waves |
| `transmissive` | zero gradient | |

---------------------------------------------------------------------------------------------------------------------------

## 8. Time integration (`dbmf_time.f90`)

Explicit Euler, SSP-RK2, SSP-RK3 (Shu-Osher, default), classical RK4 (`time_scheme`). After every stage `enforce_bounds`
keeps the state admissible:

* `alpha` is kept in `[-alpha_tol, 1 + alpha_tol]` (`alpha_tol = 1e-3`). Clipping `alpha` exactly to [0,1] breaks the
  pressure equilibrium, because the energy is not changed with it; the tolerance lets the small undershoots of
  second-order schemes pass, and `alpha` is clipped to [0,1] only when used (wave speeds, output files). Tails below
  `1e-14` are flushed to 0 (and `rho Y` to 0).
* `rho Y` is kept in `[0, rho]`.

The monitor file reports the raw `alpha` extremes, which can therefore be slightly outside [0,1].

---------------------------------------------------------------------------------------------------------------------------

## 9. Initial conditions of the shock-bubble example

Haas-Sturtevant / Quirk-Karni configuration: planar shock `Ms = 1.22` in air (`p1 = 101325 Pa, T1 = 300 K`) travels in +x
into a helium cylinder (2D) or sphere (3D) of radius `R = 25 mm` at rest. Post-shock state by Rankine-Hugoniot with
`gamma = 1.4`: `p2 = 159060 Pa, rho2 = 1.6194 kg/m^3, u2 = 115.84 m/s, T2 = 342.16 K`. Domain `x in [0, 0.325]`, shock at
`x = 0.10`, bubble centre at `x = 0.15`, half-height `0.0445` with symmetry about the bubble axis (2D: one cell in `z`
with `empty` planes; 3D: quarter domain). The post-shock state is initialised for `x < x_s` and imposed through the
left (`inlet`) boundary. `alpha` is the exact cell average of the sharp bubble (sub-sampled), `rho` and `Y` follow from
`(p, T, alpha)`. `mkbubble.py` writes `polyMesh`, `0/U, 0/p, 0/T, 0/alpha` and four namelists.

---------------------------------------------------------------------------------------------------------------------------

## 10. Implementation map

| file (`applications/dbmf/`) | content |
|---|---|
| `dbmf.f90` | program: input, `read_mesh`, `setup_process_connectivity`, LSQ matrix, fields, initialisation, time loop, output, restart |
| `dbmf_parameters.f90` | namelist `dbmf_input`, state-vector layout, derived `Gam1, Gam2, Pi1, Pi2, cp1, cp2` |
| `dbmf_physics.f90` | EOS: `prim_from_con`, `con_from_prim`, `sound_speed`, `total_enthalpy`, `temperature`, `density_from_pTa`, `massfraction_from_pTa` |
| `dbmf_transport.f90` | Sutherland, Wilke, mixture `mu` and `k` |
| `dbmf_fluxes.f90` | `inviscid_flux`, `hllc_flux`, `rusanov_flux`, `physical_flux` |
| `dbmf_fields.f90` | `den, u, v, w, p, T, Ym, alf` (size `numTotal`), gradients, `con`, `res`, `specrad` |
| `dbmf_boundary.f90` | `boundary_state`, `farfield_state` |
| `dbmf_residual.f90` | reconstruction, THINC, flux loops (inner and boundary), viscous fluxes, diagnostics |
| `dbmf_time.f90` | RK schemes, CFL time step, `enforce_bounds` |
| `dbmf_output.f90` | monitor, VTU/PVD + `.dat`, sampling, restart |

The mass fraction field is named `Ym` because Fortran is case-insensitive and `Yf` collides with the face coordinate `yf`
of the `geometry` module.

Note: `setup_process_connectivity` (module `mpi_module`) is called in the serial program because the freeCappuccino
gradient routines at the current `master` index `isproc`, which is allocated only there (see section 12).

---------------------------------------------------------------------------------------------------------------------------

## 11. Verification

Run everything with `bash examples/dbmf/run_validation.sh bin/dbmf <workdir> [--quick]`. Results of the final build:

**Contact advection** (section 4): pressure and velocity equilibrium to round-off (table above); interface thickness
20 (BJ) / 26 (Venkatakrishnan) / 8 (THINC) / 82 (first order) / 26 (Rusanov) cells for 200 cells.

**Conservative vs quasi-conservative `Gamma`**: 1.46e-1 vs 1.0e-15 (section 1).

**Air/helium shock tube** (400 cells, `p_L = 2e5, p_R = 1e5, t = 3e-4`; exact two-gas Riemann solution
`p* = 121203 Pa`, `u* = 119.879 m/s`): L1 relative errors

| variant | density | velocity | pressure |
|---|---|---|---|
| HLLC (BJ) | 4.11e-3 | 1.16e-2 | 1.20e-3 |
| HLLC + THINC | 2.40e-3 | 1.16e-2 | 1.20e-3 |
| first order | 1.41e-2 | 5.98e-2 | 6.81e-3 |
| Rusanov | 5.69e-3 | 1.18e-2 | 1.25e-3 |

No oscillation at the contact.

**Shock-bubble, 2D** (`h = 1 mm`, 14300 cells, `t = 3e-4 s`, 1752 steps, 52 s on one core, about 2.1 microseconds per cell per step): shock refraction,
flattening and the kidney-shaped bubble of Haas & Sturtevant; minimum pressure 1.0132e5 Pa (no undershoot); helium
mass drift 5e-6 relative (default), 9e-4 with THINC; bubble centroid `x = 0.150 -> 0.1811`.

**Mesh dependence** (2D bubble, default scheme, `t = 3e-4 s`; extents are cell-centre positions of `alpha > 0.5`, so they are
quantised by `h`):

| h [mm] | cells | He centroid x [m] | x_min [m] | x_max [m] | y_max [m] |
|---|---|---|---|---|---|
| 2 | 3564 | 0.18108 | 0.16551 | 0.19961 | 0.02731 |
| 1 | 14300 | 0.18114 | 0.16350 | 0.19950 | 0.02882 |
| 0.5 | 57850 | 0.18114 | 0.16275 | 0.19975 | 0.02925 |

The centroid (drift of the bubble) is converged to 6e-5 m; the upstream edge and the half-height converge from below/above
with decreasing differences (-2.0, -0.75 mm and +1.5, +0.43 mm), consistent with better-resolved roll-up.

**3D** (quarter sphere, `h = 3 mm`, 24300 cells, `t = 2.5e-4`): 715 steps, 35 s; qualitatively the expected
sphere -> disc/vortex-ring development.

**Viscous** (`h = 1 mm`, 2D, 100 microseconds): 542 steps, 26.5 s, no NaN.

**Restart**: a run split at step 838 (restart file) gives a result bit-identical to the uninterrupted run.

**Transport**: Wilke/Sutherland agree with an independent implementation to 9 digits.

---------------------------------------------------------------------------------------------------------------------------

## 12. Limitations and known issues

* **No MPI** (serial only). `dbns-fmg-fas` is the application with the MPI machinery.
* **No species diffusion, no surface tension, no heat conduction between phases** other than the mixture `k`.
* **Sound speed of the closure** is not Wood's; the Kapila `K div(u)` term is not implemented (air/helium: below 1 % in `c`).
* **Davis wave speeds** (simple; more dissipative than Einfeldt/Roe averages for strong shocks).
* **Helium mass conservation with THINC** is only approximate: `Y` is clipped to [0,1] face-wise; drift about 1e-3 relative in
  the 2D case, versus 5e-6 with the default scheme.
* **`alpha` is bounded in `[-alpha_tol, 1 + alpha_tol]`**, not strictly in [0,1] (section 8).
* **Stiffened-gas fluids with a large impedance contrast** (checked: water in air, density ratio about 860) are only
  smoke-tested. First-order and Rusanov+MUSCL keep `p` and `u` uniform for a moving water slab in air, but **HLLC with MUSCL
  develops a pressure instability at the water/air interface** within a few steps (initiated at round-off level, grows by
  a few hundred per step; the face `S*` stays at `u0` to 1e-13). The cause was not found. Use `flux_scheme = 'rusanov'` or
  `reconstruction = 'constant'` for such cases. Air/helium (and any ideal-gas pair) is not affected.
* **`farfield`** is the linearised acoustic characteristic condition, not a non-reflecting condition for strong waves.
* **Master issues found while developing** (not changed in `dbns`): the gradient routines at the HEAD used for this work
  (`e79ed82`) index `mpi_module:isproc`, which is allocated only by `setup_process_connectivity`; a serial program that does not
  call it crashes with a segmentation fault in `grad_gauss_local`. `bin/dbns` built from the same HEAD showed this crash
  on the Sod tube. `dbmf` calls the routine after `read_mesh`.

---------------------------------------------------------------------------------------------------------------------------

## 13. References

1. R. Abgrall, "How to prevent pressure oscillations in multicomponent flow calculations: a quasi conservative approach",
   J. Comput. Phys. 125 (1996) 150-160.
2. G. Allaire, S. Clerc, S. Kokh, "A five-equation model for the simulation of interfaces between compressible fluids",
   J. Comput. Phys. 181 (2002) 577-616.
3. E. Johnsen, T. Colonius, "Implementation of WENO schemes in compressible multicomponent flow problems",
   J. Comput. Phys. 219 (2006) 715-732.
4. A. K. Kapila et al., "Two-phase modeling of deflagration-to-detonation transition in granular materials",
   Phys. Fluids 13 (2001) 3002-3024.
5. E. F. Toro, M. Spruce, W. Speares, "Restoration of the contact surface in the HLL Riemann solver", Shock Waves 4 (1994) 25-34.
6. F. Xiao, Y. Honma, T. Kono, "A simple algebraic interface capturing scheme using hyperbolic tangent function",
   Int. J. Numer. Methods Fluids 48 (2005) 1023-1040. F. Xiao, S. Ii, C. Chen, "Revisit to the THINC scheme", J. Comput. Phys.
   230 (2011) 3333-3347.
7. J. J. Quirk, S. Karni, "On the dynamics of a shock-bubble interaction", J. Fluid Mech. 318 (1996) 129-163.
8. J. F. Haas, B. Sturtevant, "Interaction of weak shock waves with cylindrical and spherical gas inhomogeneities",
   J. Fluid Mech. 181 (1987) 41-76.
9. C. R. Wilke, "A viscosity equation for gas mixtures", J. Chem. Phys. 18 (1950) 517-519.
10. S. Karni, "Multicomponent flow calculations by a consistent primitive algorithm", J. Comput. Phys. 112 (1994) 31-43.
