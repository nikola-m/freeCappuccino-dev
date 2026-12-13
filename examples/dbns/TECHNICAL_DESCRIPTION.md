# dbns / dbns-fmg-fas - technical description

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
Combined with the point-implicit term this gives K_eff = K (1+s)/(1+sK). For dual time u_unsteady = L_ref/(pi dt) (unsteady
preconditioning of Venkateswaran & Merkle), L_ref = `unsteady_lref`: by default (< 0) the largest extent of the domain, 0
switches the bound off. Without any weakening the pressure mode is damped at rate M_r^2 only and the sub-iterations stall when
dt is shorter than the acoustic transit time; K_eff already does that weakening cell by cell (s grows as dtau/dt). The
domain-extent default is wrong for a body in a large far field: for the NACA 0012 at M = 0.02 (R = 20 c, L_ref = 40 c) and a
convective step dt = c/U/37 it gives u_unsteady = 3200 m/s, M_r = 1 - preconditioning off and, through the cut-off Mach number,
the unscaled AUSM+-up dissipation - and the first dual step diverged; with `unsteady_lref = 0` it is stable. P is nonsingular, so the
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

## 10. Agglomeration multigrid: `dbns-fmg-fas` (`applications/dbns-fmg-fas`)
A second application with the same numerics as `dbns` (it is a copy of it: same namelist, same cases, same results with
`mg_levels = 1`) in which every steady pseudo-time iteration and every dual-time sub-iteration is a **Full Approximation Scheme
(FAS)** multigrid cycle on agglomerated coarse grids, optionally with a **Full Multigrid (FMG)** start-up for steady runs. The
method follows Lygidakis, Sarakinos & Nikolos, *Adv. Eng. Softw.* 101 (2016) 77-97 (project file `Lygidakis2016.pdf`), with
the node-centred median-dual setting of the paper translated to the cell-centred fC mesh: the control volumes are the cells,
the paper's "nodes" are cells and its "edges" are inner faces.

| part | file (`applications/dbns-fmg-fas/`) | what |
|------|------|------|
| driver | `dbns_fmg_fas.f90` | `dbns.f90` + `mg_init`, FMG start-up, `mg_steady_iteration` / `mg_advance_dual_step` in the time loop |
| coarse grids | `dbns_agglomeration.f90` | type `mg_level`, level 1 from `geometry`, agglomeration, coarse faces/volumes/boundary faces |
| cycles | `dbns_multigrid.f90` | coarse residual, coarse smoother, restriction, FAS forcing, prolongation, V/W cycles, FMG |
| changed | `dbns_dualtime.f90`, `dbns_boundary.f90`, `dbns_output.f90`, `dbns_parameters.f90`, `dbns_fields.f90` | reusable pieces (see below), `agglomerate_L<l>` VTU fields, `mg_*` input |

**Agglomeration** (paper sec. 3.1, steps 1-10). Level l+1 from level l by fusing neighbouring control volumes:
- Advancing front from the walls: the first seed list is the cells touching a `wall` patch (any boundary cell if there is none);
  each new agglomerate is grown from its seed, and its not yet agglomerated neighbours form the next seed list, ordered by the
  number of times the front touched them (descending), ties by the number of neighbours (ascending) (step 5).
- Growth: the eligible neighbour with the strongest connection to the agglomerate is added until the size limit (rule g):
  `mg_max_agg` interior / `mg_max_agg_bnd` boundary cells (default 4/2 in 2D - detected from `empty` patches - and 8/4 in 3D).
  Strength = number of shared faces (`mg_agglomeration = 'isotropic'`, default) or sum of |S|/d over the shared faces
  ('directional', semi-coarsening along the stiff direction of stretched cells).
- Boundary rules (a)-(e): cells are fused only if they touch exactly the same set of boundary patches (interior with interior,
  a wall cell with cells of the same wall, ...); a cell touching two or more patches other than `symmetry`/`empty`, or whose own
  boundary faces form a corner (normals > 30 deg apart), is a singleton on all coarser levels; two boundary cells are fused only
  if their mean boundary normals differ by less than `mg_max_angle` [20 deg].
- Step 7: left-over singletons (not constrained) join the eligible neighbouring agglomerate with the fewest members.
- Coarse geometry (step 10): volume = sum, centroid = volume-weighted, one coarse inner face per pair of adjacent agglomerates with
  the summed, consistently oriented area vectors of the fine faces between them; one coarse boundary face per (agglomerate,
  patch) with the summed area vector, area-weighted centre and area-weighted reference state (qbnd, Tbnd) of the boundary
  condition. `empty` faces are kept per patch, so a one-layer mesh stays 2D on every level (the summed front and back faces of an
  agglomerate cancel, as the pressure fluxes do).
- The coarsening stops when a level has fewer than 8 cells or when it would keep more than 80 % of the cells.
The level statistics are printed at start-up, and with `mg_write_levels` the VTU files get the agglomerate index of every fine
cell on each coarse level (`agglomerate_L2`, ...; `common/plot_agglomeration.py` draws them for 2D meshes).

**Coarse-level operator.** First-order (no reconstruction) inviscid flux with the same Riemann solver; thin-layer viscous flux
between the two cell centres, F_v.S = [0, mu |S| du/d, mu |S| d(|u|^2/2)/d + k |S| dT/d]; boundary faces through
`boundary_ghost` (the ghost-state routine of the fine mesh, now callable with any normal and reference state), viscous boundary
faces with the face state (q_i + q_g)/2 at the normal distance; no SGS viscosity on coarse levels. Spectral radii as on the fine
mesh (with the preconditioned speeds), so the coarse pseudo time step is CFL V/(sum lambda |S|/2) with `mg_coarse_cfl`
[= `pseudo_cfl`].

**FAS cycle.** With the extensive residual E_l(W) = R_l(W) - V (a0 W + a1 W^n + a2 W^(n-1))/dt (a0 = 0 for steady), level l
solves E_l(W_l) + P_l = 0, P_1 = 0:

    W_(l+1)^(0) = sum_i V_i W_i / V_I                                   (restriction of the state, Eq. 14)
    P_(l+1)     = sum_i (E_l + P_l)_i - E_(l+1)(W_(l+1)^(0))            (residual restriction + forcing, Eqs. 15-18)
    W_l        += I [ W_(l+1) - W_(l+1)^(0) ]                           (correction prolongation, Eqs. 19-21)

(sums over the cells i of agglomerate I). Smoother on every level: the 4-stage point-implicit pseudo-time step of section 4 with
the low-Mach preconditioner (fine level: `pseudo_time_step` itself; coarse levels: the same stages with the forcing term). `mg_pre`
sweeps before and `mg_post` after the coarse-grid correction, `mg_cycle` = V or W (W: two coarse visits per level). The physical
time levels W^n, W^(n-1) are restricted (volume-weighted) at the start of every physical step; since the BDF term is linear it
cancels in the forcing, and the coarse levels solve the same dual-time problem. A coarse-level stage or a prolongated correction
that would give non-positive density or pressure in a cell is not applied in that cell (fix-up).

**Prolongation.** `mg_prolongation = 'injection'` (Eq. 19, dW_i = dW_I) or `'distance'` (Eq. 20, inverse-distance weights
|x_i - x_K|^-4 over the parent agglomerate and its coarse neighbours touching the same boundary patches), followed with
`mg_smooth_correction` by one volume-weighted averaging of the corrections over each cell and its face neighbours (Eq. 21),
and multiplied by `mg_correction_factor` [1]. Default 'distance' + averaging: with plain injection the piecewise-constant
corrections excite the second-order fine operator - deep V cycles on the 64^2 cavity and the dual-time NACA steps diverge.

**FMG start-up** (`mg_fmg`, steady only, not on restart; paper sec. 3.2): the initial field is restricted to level
`mg_fmg_start` [3], FAS cycles with that level as the finest are run until its residual has dropped by `mg_fmg_tol` [1e-2] (at most
`mg_fmg_cycles`), the correction is prolongated to the next finer level, and so on; then the normal cycles on level 1.

**Reused / refactored pieces of `dbns`.** `dbns_dualtime`: `dual_step_setup` / `dual_step_finish` (BDF coefficients, unsteady
bound, shift of the time levels), `fine_operator` (G on the fine mesh), `residual_norm`, `precondition_state` (any level),
`pseudo_time_step` public. `dbns_boundary`: `boundary_ghost(ib, n, qref, Tref, qi, qg)`. The monitor, restart file and outputs
are those of `dbns`; the restart contains the fine solution only (the coarse levels are rebuilt from it), so steady and dual
restarts continue bit for bit.

**Cost and limits.** A V(1,0) cycle with 4-5 levels costs about 1.5 fine sweeps, W(1,0) about 1.8, W(2,0) about 3 (measured).
Average residual reduction per cycle: cavity 0.92 (V) / 0.82 (W), against 0.9974 per single-grid iteration. The point smoother is
explicit-like: on cells of high aspect ratio (airfoil boundary layer 400, C-grid wake 60) its pseudo step is set by the thin direction,
error components along the long direction are neither damped nor coarsened, and the rate degrades: on the dual-time steps of the
NACA 0012 C-grid W(2,0) reduces the residual by 0.90-0.93 per cycle (single grid 0.9995 per sweep), and when a step starts from
an already small residual the first coarse-grid corrections raise it before it falls (factor 2 in the first 2-3 cycles); 25 cycles end
at 0.74-0.80 of the starting residual. Directional agglomeration alone does not help there (it was worse than isotropic on the C-grid).
The remedy is the line-implicit smoother of the next section. Serial; the agglomeration is done once at start-up (not adapted).

**Line-implicit smoother** (`mg_smoother = 'line'`, `dbns_lines.f90`; after Mavriplis 1998, Mavriplis & Pirzadeh 1999). *Lines:* on every
level the faces get the weight w = |S|/d; a cell is a seed if max w / min w >= `mg_line_aniso` (= AR^2, default 8; cells are taken in
order of decreasing anisotropy); a line grows through the strongest connection, accepted only if it is among the two strongest of the
next cell and not weaker than half of the current cell's strongest. Cells without a line keep the point scheme. *Smoother:* the same
4-stage Runge-Kutta, but stage k solves W^(k) = W^(0) + alpha_k M^-1 V G(W^(k-1)) on the line cells, with alpha = 1/4, 1/3, 1/2, 1 outside
M and M = V ( P^-1/dtau + a0/dt I ) + J_line, block tridiagonal along each line (5 x 5 blocks), frozen at stage 1, factorised once per
sweep (block Thomas, stage solves are back substitutions). J_line per link: half the central flux Jacobian dF_n/dW |S| in conservative
variables, a dissipation 1/2 lambda_pc |S| P^-1 (lambda_pc = largest signal speed of the preconditioned system), and the thin-layer viscous
term nu |S|/d on momentum and energy. A boundary face at the end of a line (normal within 60 deg of the line direction) adds the
dissipation to the diagonal and, at walls, nu |S|/dn; other boundary faces are explicit. *Pseudo time step:* dtau = CFL V / (1/2
sum over off-line faces (lambda + 2 nu/d) |S|) with CFL = `mg_line_cfl`, i.e. the CFL refers to the weak directions; never smaller than
the point-scheme step and at most 1e4 times it. The multigrid, the first-order coarse operator and the dual-time terms are unchanged.
The flux Jacobian is checked against finite differences (1e-10).

Measured (dual-time NACA, 3-10 steps from the restart): rate 0.80-0.90 against 0.89-0.98, step-end residual 0.003-0.5 of the start
against 0.05-1.1, at +40 % CPU per cycle (about 4 times fewer cycles for equal reduction). Steady flat plate: 269 against 525 cycles.
Limits: stability. The steady plate needs `mg_line_cfl` <= 0.4-0.5 (0.7 diverges), the dual-time NACA runs at 1.0 (NaN at 1.5);
the viscous part of M is smaller than the stiffness of the discrete viscous flux (doubling it in M helps), so M is not a full
linearisation; the pressure force at walls and symmetry planes is not linearised separately (tried: worse). Unlimited convergence
to `inner_tolerance` within 25 cycles is still not reached on the NACA steps (asymptotic rate 0.90-0.94). Needs `local_dtau = T`;
with another time scheme than dual/steady the keyword is reset to 'point'. A scalar line stage (Rusanov-type Jacobian without P^-1
in M) tried earlier needed CFL 0.3 and an over-relaxation of 2 and was slower than the point smoother; it was replaced by this block form.

## 11. Parallel version (MPI, domain decomposition)

SPMD: `dbns-fmg-fas` compiled with `-DUSE_MPI` (`bin/dbns-fmg-fas-mpi`); without it the same sources build the serial binary,
which contains no MPI calls (the parallel helpers reduce to identities, `src/mpi/mpi_module.f90`).

**Decomposition** (`applications/decomposeMesh`). The cell graph (face neighbours) is partitioned with METIS (recursive bisection
for <= 8 parts, k-way above, contiguous parts) - minimum edge cut = minimum number of process faces at a given balance - or, without
METIS, by recursive inertial / coordinate bisection at the weighted median. Each part is written as a complete native case in
`processorN/`: local cells, faces and points keep the relative order of the global mesh; all global patches are kept (in the same
order, possibly empty), followed by one `process` patch per neighbour, `procBoundary<p>to<q>`, whose faces are the global inner faces
between the two parts ordered by global face index (same order on both sides; on the side where the local cell was the global
neighbour the face nodes are reversed). `polyMesh/process` lists the neighbour ranks, `cellmap`/`facemap` the global indices, `0/*`
the restricted initial fields.

**Halo.** The boundary slot `numCells + k` of a process face (where the ghost state of a physical boundary is kept) holds the
value of the cell on the other side. `mpi_module` builds a halo descriptor per neighbour (send cells = owners of the process
faces, receive slots) and exchanges any `(nv, numTotal)` array with `MPI_Irecv` / `MPI_Isend` / `MPI_Waitall` and separate
send/receive buffers; `halo_start`/`halo_finish` split the exchange so that the inner-face loop of the residual runs while the
limited gradients are in transit. The halo cell centres (`geometry: xcb, ycb, zcb`, the face centre on physical boundaries) are
exchanged once; with them a process face is an inner face with interpolation factor `fpro = |x_f - x_P| / (|x_f - x_P| + |x_f - x_N|)`
and `dfpro = S.S / S.(x_N - x_P)`; each side updates only its own cell, so the flux is computed twice with the same data.

**What is exchanged.** Primitive state (after every update of the primitives); limited gradients + viscous gradients + mu_t
(overlapped); for Gauss gradients the process-face values are interpolated, for least squares the halo value is used directly
(`xcb` = halo centre); limiter extrema include the halo cells. SST: k, omega, mu_t, F1 and (second order) their limited gradients;
the free stream is taken from the lowest rank that has an inlet / farfield patch. Global reductions: time step, `dtau` if not local,
residual norms, monitor extrema, reference lengths, Venkatakrishnan range and total volume. Wall distance: the wall triangles of
all processes are gathered on every process (exact, unchanged algorithm).

**Multigrid.** Every process agglomerates its own cells (agglomerates never cross a process boundary; process faces take no part in
the boundary rules). A coarse process face is built per pair (local agglomerate, remote agglomerate); the remote parent is received
through the finer halo, and the faces are ordered by (agglomerate of the lower rank, agglomerate of the higher rank) - the same
order on both sides. Each level has its own halo; the coarse residual treats process faces as inner faces with the received
(state, T, mu_t) and the remote coarse cell centre. The number of levels is decided from global cell counts, so all processes run the
same cycle. Prolongation and correction smoothing use local neighbours only; lines of the line smoother end at process faces.

**Output.** Each process writes its `.vtu` piece; rank 0 writes `.pvtu`/`.pvd`; the `.dat`, sample, wall and monitor files are
gathered to rank 0 in global order. Restart files are per process (same decomposition required).

**Verification** (see README): explicit and single-grid runs agree with serial to round-off (Sod 1e-16, cavity 1e-9, SST plate
1e-13), parallel restart is bit-identical, multigrid converges to the same solution in a slightly different number of cycles.
