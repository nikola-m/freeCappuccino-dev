# dbns - technical description

## 1. Equations
Compressible Euler / Navier-Stokes equations for a calorically perfect gas, in integral form for a cell P of volume V:

    d/dt (V U_P) + sum_f F(U_L, U_R, S_f) - sum_f F_v(grad, S_f) = 0
    U = [rho, rho u, rho v, rho w, rho E],   p = (gamma-1) (rho E - rho |u|^2/2),   p = rho R T

Conservative state `con(1:5, numCells)` (indices `ieq_den, ieq_mx, ieq_my, ieq_mz, ieq_en`); primitive state
`prim = [rho, u, v, w, p]`. The solver switches between them with `prim_from_con` / `con_from_prim` (`dbns_physics`):
the time integrator advances conservative variables (conservation of mass, momentum, energy to round-off), the
reconstruction, limiters and boundary conditions work with primitives (positivity, physically meaningful limiting).
Viscosity: constant or Sutherland, `k = mu cp / Pr`, Stokes hypothesis.

## 2. Data layout and ghost cells
All primitive fields (`den, u, v, w, p, T`) and their gradients have length `numTotal = numCells + numBoundaryFaces`,
the standard freeCappuccino layout. Position `ijb = iBndValueStart(ib) + i` of boundary face `iface = startFace(ib) + i`
holds the **ghost state** of that face (not the face value, as in the pressure-based solvers). Ghost states are produced by
one routine, `boundary_state(ib, iface, ibf, q_in, q_ghost)`, which knows all boundary types. It is used twice per residual:

1. with the owner's cell-centre state -> ghost positions of the fields. Gradients see the boundary through the
   face values `0.5 (phi_P + phi_ghost)` (passed to `grad` in a work array), so the fC Gauss/LSQ gradients work unchanged;
   the face-based limiter (section 3) also takes the ghost values into the min/max bounds.
2. with the owner's *reconstructed* face state -> right state of the boundary Riemann problem. A slip wall then sees the exact
   mirror state and the mass flux through it is zero to round-off for every flux function.

Thus the boundary face loop is the inner face loop with `ijn` replaced by a ghost: same reconstruction, same Riemann solver.
Front/back planes of 2D meshes (`empty`) are an exception: their flux is the exact `[0, p_L S, 0]` and they are excluded from
the time-step estimate, so a one-layer 3D mesh behaves as a 2D solver.

## 3. Reconstruction - fluxes - evolution
`compute_residual` (`dbns_residual`):

1. **Primitives + ghosts** (`update_primitive_fields`).
2. **Gradients** of rho, u, v, w, p with the fC `gradients` module: `gauss`, `lsq` (`lstsq`), `wlsq` (`lstsq_dm`), then
   limited by `slope_limiter_face_based` (new in `gradients.f90`, independent of the CSR matrix): one loop over inner faces
   collects min/max of the face neighbours of each cell, one loop over boundary faces adds the ghost values
   (`limiter_ghosts = T`, default); a second pair of face loops evaluates the unlimited extrapolation to every face centroid,
   d = grad(phi)_P . (r_f - r_P), and keeps the smallest factor psi over the faces of the cell:
   - `Barth-Jespersen`: psi = min(1, (phi_max - phi_P)/d) for d > 0 (min side analogous);
   - `Venkatakrishnan`: psi = (D^2 + eps^2 + 2 D d)/(D^2 + 2 d^2 + D d + eps^2), D = phi_max - phi_P (or phi_min - phi_P),
     eps^2 = K^3 (V/V_tot) (phi_max,global - phi_min,global)^2, `venkat_K` [0.01] (dimensionally consistent on any mesh);
   - `Michalak`: smooth Barth-Jespersen of Michalak & Ollivier-Gooch (JCP 228, 2009), y = D/d,
     psi = y + (3-2y_t)/y_t^2 y^2 + (y_t-2)/y_t^3 y^3 for y < y_t = 1.5, else 1.
   The old CSR-based fC limiters are untouched; dbns no longer builds the CSR pattern (`sparse_matrix.f90` stays in `files`
   only because `gradients.f90` uses its module).
3. **Reconstruction**: q_f = q_P + grad(q)_P . (r_f - r_P) on both sides of the face. If rho_f <= 0 or p_f <= 0 the
   first-order value is used (positivity fallback). `reconstruction = 'constant'` gives the first-order scheme.
4. **Riemann flux** `inviscid_flux(qL, qR, arx, ary, arz, flux, smax)`, unit normal from the fC area vector (owner -> neighbour):
   - `roe`: Roe average, |lambda| with Harten's entropy fix delta = `entropy_fix` (|u_n| + c);
   - `hllc`: Toro's HLLC, Davis/Einfeldt wave speeds S_L = min(u_nL - c_L, u_nR - c_R), S_R = max(...);
   - `ausm+`: Liou (1996), interface sound speed c_1/2 = min(c*_L^2/max(c*_L,u_nL), c*_R^2/max(c*_R,-u_nR)),
     split Mach M+-(4th order, beta = 1/8) and pressure P+-(5th order, alpha = 3/16);
   - `ausm+up`: Liou (2006), all-speed AUSM+ with pressure diffusion in the mass flux and velocity diffusion in the pressure
     flux, Kp = 0.25, Ku = 0.75, sigma = 1, f_a = M_o (2 - M_o), M_o^2 = min(1, max(Mbar^2, M_co^2)), cut-off
     M_co = max(`mach_floor`, u_unsteady/c) - the same reference Mach number as the preconditioner. Without preconditioning
     f_a = 1 (the scaled dissipation with acoustic explicit steps is unstable: Sod-type and cavity runs blew up within 50 steps);
   - `rusanov`: local Lax-Friedrichs (most dissipative, robust fallback).
   `lowmach_fix = T` (any flux) scales the velocity jump between the face states by z = min(1, max(M_L, M_R)) before the
   Riemann solver is called (Thornber et al., JCP 227, 2008): momentum dissipation then scales with |u| instead of c and the
   O(M) pressure error of Godunov schemes at low Mach number disappears; nothing changes for M >= 1.
   All return the flux through |S|, the largest wave speed |u_n| + c and the preconditioned signal speed
   0.5 [(1+M_r^2)|u_n| + sqrt(((1-M_r^2) u_n)^2 + 4 M_r^2 c^2)].
5. **Viscous flux** (if `viscous`): face gradient = interpolated cell gradients + correction along the cell-centre line
   (`(phi_N - phi_P)/d - grad_f . e) e`); at boundaries one-sided with the ghost.
   With `sgs_model` the eddy viscosity mu_t (section 6) is added to mu at the faces (linear interpolation; boundary slot
   of `mu_t` at boundary faces), and k_t = mu_t cp / `Pr_t` to the conductivity.
6. **Accumulation**: res(:,P) -= F, res(:,N) += F; spectral radius sum_f (|u_n| + c + 2 nu_eff/d)|S| (and the same with the
   preconditioned speed), nu_eff = max(4/3, gamma k/(mu cp)) (mu+mu_t)/rho.

Evolution (`dbns_time`), d(con)/dt = res/V, global time step

    dt = cfl * min_P [ V_P / (0.5 sum_f lambda_f |S_f|) ]

which is the 1D Courant number for a Cartesian cell (sum over both faces of each direction). The step is clipped so that the
solver hits `t_end` and every entry of `write_times` exactly. Schemes: `euler`; `rk2` (SSP Heun); `rk3` (Shu-Osher SSP, default);
`rk4` (classical). SSP-RK3 with the TVD-type limiters is stable up to CFL ~ 1 in 1D; 0.5-0.8 is used in the examples.

## 4. Dual time stepping, steady iterations, low-Mach preconditioning (`dbns_dualtime`)
`time_scheme = 'dual'` (fixed physical step `dt_fixed`, clipped to `t_end`/`write_times`) solves the BDF system

    G(con) = R(con)/V - (a0 con + a1 con^n + a2 con^(n-1))/dt = 0

with variable-step BDF2 (w = dt/dt_old: a0 = (1+2w)/(1+w), a1 = -(1+w), a2 = w^2/(1+w); BDF1 for the first step or
`bdf_order = 1`) by sub-iterations in pseudo time tau: 4-stage scheme (alpha = 1/4, 1/3, 1/2, 1) with the physical-time term
point-implicit (Melson, Sanetrik & Atkins 1993):

    con^(k) = con^(0) + alpha_k dtau/(1 + s_k) P [ R(con^(k-1))/V - (a0 con^(0) + a1 con^n + a2 con^(n-1))/dt ],  s_k = alpha_k a0 dtau/dt

(the a0 term is evaluated at con^(0) of the pseudo step - with con^(k-1) the stage map is unstable for dtau >> dt).
dtau = `pseudo_cfl` V/(0.5 sum_f lambda_f |S_f|), local per cell (`local_dtau`) or the global minimum. Convergence of the
sub-iterations: RMS over cells of (G_rho/rho)^2 + |G_m|^2/(rho c)^2 + (G_E/rho E)^2 below `inner_tolerance` times its first
value, at most `inner_iterations`. `time_scheme = 'steady'`: the same pseudo-time step without the BDF term, stopped when the
residual divided by its running maximum is below `steady_tolerance` (the running maximum, because an impulsive start has a
zero residual in some equations at step 1).

**Preconditioning** (`preconditioning = T`, dual/steady only), the rank-one form of dbns3d:

    P G = G + (K - 1) r (l . G),   l = dp/dcon,  r = dcon/dp (isentropic, frozen velocity),  l . r = 1,
    K = M_r^2,  M_r^2 = min(1, max(|u|^2/c^2, mach_floor^2, (u_unsteady/c)^2))

i.e. only the pressure equation of the pseudo-time system is multiplied by M_r^2, which brings the acoustic speed to O(|u|).
Combined with the point-implicit term this gives K_eff = K (1+s)/(1+sK). For dual time u_unsteady = L_ref/(pi dt), L_ref the
largest extent of the domain (unsteady preconditioning of Venkateswaran & Merkle): without it the pressure mode is damped at
rate M_r^2 only and the sub-iterations stall when dt is shorter than the acoustic transit time. P is nonsingular, so the
converged solution does not depend on it; low-Mach **accuracy** comes from the flux (`ausm+up` or `lowmach_fix`).
Roe without the fix diverges with preconditioning (its O(c) momentum dissipation is inconsistent with the slowed pressure mode).

## 5. Restart (`dbns_output`)
Unformatted stream file `restart_file` ['restart_dbns'], header `'dbns-restart-v1 '`, then numCells, nvar, step, BDF history
length, number of outputs, t, dt_old, the steady residual reference, `con`, `con^(n-1)` and the list of written VTU files (so
the `.pvd` continues). Written whenever the solution is written (`write_now`: `write_times`, `write_interval`) and at the end.
`restart = T` reads it; the run continues with the next step, the monitor file is appended to, and outputs at times already
passed are skipped. Explicit and dual-time restarts reproduce an uninterrupted run bit for bit.

## 6. Algebraic SGS models (`dbns_sgs`)
`sgs_model` = `smagorinsky` (C = 0.17), `wale` (0.325), `sigma` (1.35), `vreman` (0.0681), `C_sgs` [model default] overrides,
Delta = V^(1/3). Same formulas and constants as `src/turbulenceModels` (fC's `wale_sgs.f90`, `sigmaSGS.f90`, ...), but evaluated from
the dbns velocity gradients (which include the ghost faces), mu_t = rho (C Delta)^2 OP(grad u). The fC versions write face values on
boundaries; here the boundary slots of `mu_t` hold the face value used in the viscous flux: 0 on walls, the owner value elsewhere.
Only explicit eddy viscosity: no wall damping (WALE and sigma vanish at walls and in 2D/pure shear by construction).

## 7. Boundary conditions
Selected by `bctype` of the region in `polyMesh/boundary`; reference data come from the boundary entries of `0/U`, `0/p`, `0/T`
(Dirichlet values, density from p/(R T)).

| bctype | ghost state |
|--------|-------------|
| `wall` | Euler: slip, u_n mirrored (relative to the wall velocity). NS: no-slip u_g = 2 u_w - u_i; adiabatic, or isothermal (T_g = 2 T_w - T_i) when `0/T` is Dirichlet on the patch |
| `symmetry`, `empty` | mirror of the normal velocity |
| `inlet` | full reference state (supersonic inflow, or post-shock state as in the Volkov case); extrapolation if the interior leaves supersonically |
| `subsonicInlet` | U and T from `0/`, p extrapolated from the interior (subsonic inflow, one outgoing characteristic) |
| `outlet`, `pressure` | extrapolation; p from `0/p` if subsonic |
| `farfield` | Riemann invariants R+-= u_n +- 2c/(gamma-1), entropy and tangential velocity from the upwind side (acoustic characteristics: diverged with preconditioning at M = 0.02, use `inlet` + `pressure` at low Mach) |
| `transmissive` | zero-gradient copy |

## 8. Relation to freeCappuccino and to dbns3d
- Uses: `geometry` (mesh, `facint`, area vectors, `owner/neighbour`, boundary regions), `gradients` (with the new
  `slope_limiter_face_based`, the only change in `src/`), `field_initialization`, `output`, `utils`, the generic `Makefile`.
- Ported from dbns3d: fluxes, preconditioning (`mod_preconditioning`), dual time stepping (`mod_dual_time`), restart.
  Not ported: the hard-coded mesh and its I/O, its own gradient/limiter routines.
- Names follow fC: `ijp, ijn, ijb, iface, arx/ary/arz, xf/yf/zf, dUdxi, numCells, numTotal`.

## 9. Verification status and limits
- Sod: L1 errors in README; all fluxes and first/second order run, no NaN. The face-based Barth-Jespersen limiter (bounds
  over face neighbours + ghosts, extrapolation to face centroids) roughly halves the error of the CSR version.
- Annular channel (Volkov 2025): wall shock Mach numbers of 1A-1C and 2B within about 10 % of the paper's CFD.
- Restart: bitwise identical continuation (explicit Sod, dual-time cavity).
- Viscous terms: laminar flat plate, Cf within 0.5 % (mean) of Blasius (README).
- Low Mach (`lowMach/`): steady cavity Re 100 against Ghia et al. at M = 0.1, 0.01, 0.001 - Mach-independent convergence,
  density variation O(M^2); NACA 0012 at M = 0.02, Re 5000 against the coupled pressure-based solvers (README).
- SGS models: smoke test only (no LES validation).
- Unlimited linear reconstruction diverges during the impulsive start on the O-grid airfoil (fan of rays behind the trailing
  edge, non-orthogonality 60 deg, aspect ratio 400); limited to convergence and restarted unlimited it is stable. The limiter
  costs 7 % in Cd on 201 x 96. Roe + lowmach_fix stalls at 1e-3 with an odd-even mode in thick low-speed boundary layers;
  AUSM+-up converges to 1e-6 but needs pseudo_cfl ~ 0.7.
- `farfield` is not consistent with preconditioning at very low Mach numbers (see section 7).
- Dual time stepping is explicit in pseudo time: at M = 0.1 it is slower than explicit RK3; it pays off at lower Mach numbers
  or for steady problems.
- `inlet` imposes the full state (use `subsonicInlet` for subsonic inflow); serial.
