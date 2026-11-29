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
   face values `0.5 (phi_P + phi_ghost)` (passed to `grad` in a work array), so the fC Gauss/LSQ gradients and the limiters
   work unchanged.
2. with the owner's *reconstructed* face state -> right state of the boundary Riemann problem. A slip wall then sees the exact
   mirror state and the mass flux through it is zero to round-off for every flux function.

Thus the boundary face loop is the inner face loop with `ijn` replaced by a ghost: same reconstruction, same Riemann solver.
Front/back planes of 2D meshes (`empty`) are an exception: their flux is the exact `[0, p_L S, 0]` and they are excluded from
the time-step estimate, so a one-layer 3D mesh behaves as a 2D solver.

## 3. Reconstruction - fluxes - evolution
`compute_residual` (`dbns_residual`):

1. **Primitives + ghosts** (`update_primitive_fields`).
2. **Gradients** of rho, u, v, w, p with the fC `gradients` module: `gauss`, `lsq` (`lstsq`), `wlsq` (`lstsq_dm`), limited by
   `Barth-Jespersen`, `Venkatakrishnan`, `R3`, `multidimensional` or `none`. The limiters need the CSR graph
   (`create_CSR_matrix`); they look at face neighbours only, not at ghosts.
3. **Reconstruction**: q_f = q_P + grad(q)_P . (r_f - r_P) on both sides of the face. If rho_f <= 0 or p_f <= 0 the
   first-order value is used (positivity fallback). `reconstruction = 'constant'` gives the first-order scheme.
4. **Riemann flux** `inviscid_flux(qL, qR, arx, ary, arz, flux, smax)`, unit normal from the fC area vector (owner -> neighbour):
   - `roe`: Roe average, |lambda| with Harten's entropy fix delta = `entropy_fix` (|u_n| + c);
   - `hllc`: Toro's HLLC, Davis/Einfeldt wave speeds S_L = min(u_nL - c_L, u_nR - c_R), S_R = max(...);
   - `ausm+`: Liou (1996), interface sound speed c_1/2 = min(c*_L^2/max(c*_L,u_nL), c*_R^2/max(c*_R,-u_nR)),
     split Mach M+-(4th order, beta = 1/8) and pressure P+-(5th order, alpha = 3/16);
   - `rusanov`: local Lax-Friedrichs (most dissipative, robust fallback).
   All return the flux through |S| and the largest wave speed |u_n| + c.
5. **Viscous flux** (if `viscous`): face gradient = interpolated cell gradients + correction along the cell-centre line
   (`(phi_N - phi_P)/d - grad_f . e) e`); at boundaries one-sided with the ghost.
6. **Accumulation**: res(:,P) -= F, res(:,N) += F; spectral radius sum_f (|u_n| + c + 2 nu_eff/d)|S|.

Evolution (`dbns_time`), d(con)/dt = res/V, global time step

    dt = cfl * min_P [ V_P / (0.5 sum_f lambda_f |S_f|) ]

which is the 1D Courant number for a Cartesian cell (sum over both faces of each direction). The step is clipped so that the
solver hits `t_end` and every entry of `write_times` exactly. Schemes: `euler`; `rk2` (SSP Heun); `rk3` (Shu-Osher SSP, default);
`rk4` (classical). SSP-RK3 with the TVD-type limiters is stable up to CFL ~ 1 in 1D; 0.5-0.8 is used in the examples.

## 4. Boundary conditions
Selected by `bctype` of the region in `polyMesh/boundary`; reference data come from the boundary entries of `0/U`, `0/p`, `0/T`
(Dirichlet values, density from p/(R T)).

| bctype | ghost state |
|--------|-------------|
| `wall` | Euler: slip, u_n mirrored (relative to the wall velocity). NS: no-slip u_g = 2 u_w - u_i; adiabatic, or isothermal (T_g = 2 T_w - T_i) when `0/T` is Dirichlet on the patch |
| `symmetry`, `empty` | mirror of the normal velocity |
| `inlet` | full reference state (supersonic inflow, or post-shock state as in the Volkov case); extrapolation if the interior leaves supersonically |
| `outlet`, `pressure` | extrapolation; p from `0/p` if subsonic |
| `farfield` | Riemann invariants R+-= u_n +- 2c/(gamma-1), entropy and tangential velocity from the upwind side |
| `transmissive` | zero-gradient copy |

## 5. Relation to freeCappuccino and to dbns3d
- Uses: `geometry` (mesh, `facint`, area vectors, `owner/neighbour`, boundary regions), `gradients`, `sparse_matrix`,
  `field_initialization`, `output`, `utils`, the generic `Makefile`. No change to `src/`.
- Not ported from dbns3d: the hard-coded mesh and its I/O, its own gradient/limiter routines (fC's are used), low-Mach
  preconditioning and dual-time stepping (implicit, belong in a separate module), restart files.
- Names follow fC: `ijp, ijn, ijb, iface, arx/ary/arz, xf/yf/zf, dUdxi, numCells, numTotal`.

## 6. Verification status and limits
- Sod: L1 errors in README; all four fluxes and first/second order run, no NaN, monotone profiles.
- Annular channel (Volkov 2025): wall shock Mach numbers of 1A-1C and 2B within about 10 % of the paper's CFD, including the inner-wall jump of 2B (README table).
- Viscous terms compile and run but are **not yet verified** against a reference case (Couette / flat plate is the next step).
- The fC limiters ignore the ghost values (boundary cells are limited with inner neighbours only).
- The inlet imposes the full state; for subsonic inflow use `farfield`.
- Serial, explicit, no restart. Global time step only (no local time stepping for steady problems).
