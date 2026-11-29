# Phase change — quick reference

## Switch on

```fortran
&input_parameters
  calcT       = T          ! (forced to T by phaseChange)
  lSolverT    = 'bicgstab' ! required: the matrix is nonsymmetric
  phaseChange = T
  pc_Tsol = 302.78   pc_Tliq = 302.78     ! [K] equal -> pure substance, different -> mushy zone
  pc_cp   = 381.5    pc_L    = 80160.0    ! [J/kg/K], [J/kg]
  pc_ks   = 32.0     pc_kl   = 32.0       ! [W/m/K] solid / liquid
  pc_Amush = 1e8     pc_eps  = 1e-3       ! Darcy sink  C (1-fl)^2/(fl^3+eps)
  pc_maxit = 20      pc_tolF = 1e-8       ! Newton iterations on the enthalpy
  ltransient = T     bdf = T  (or bdf2 = T)
  lbuoy = T  boussinesq = T  beta = 1.2e-4  tref = 302.78  gravy = -10
  densit = 6093  viscos = 1.81e-3         ! material of the liquid
/
```

Also needed: `calcU, calcP = T` for convection (or `calcU = F` for pure conduction), temperature boundary
conditions in `0/T` (`Dirichlet` on isothermal walls, `Neumann zeroGradient` on adiabatic ones), `0/U` with no-slip walls.

## Run

```bash
python3 mkpc.py stefan   case_s --nx 400 --dt 1               # 1D Stefan test, exact solution
python3 mkpc.py cavity   case_g --material gallium --tend 280  # gallium cavity (also: tin)
cd case_g && cappuccino input.nml monitor restart
python3 ../postpc.py cavity . --plot        # or: stefan .
```

## Output

| file                          | content                                                                 |
|-------------------------------|-------------------------------------------------------------------------|
| `vtk/...`                     | fields incl. `fl` (liquid fraction)                                     |
| `phasechange_history.dat`     | time, step, melt fraction, V_liquid, Tmin, Tmax, Umax, Qwall, E-E0, Ewall, imbalance, dh, nNewton |
| `phasechange.restart`         | `fl`, `E0`, `Ewall` for `lread = T`                                     |
| `monitor`                     | per iteration: T range, melt fraction, Newton iterations                |

## Rules of thumb

* Use a bounded convection scheme (`muscl`, `koren`, ...) when the melt layer is thin and the Courant number is above 1;
  `linearUpwind` overshot the hot wall temperature in the tin case.
* `pc_Amush` between 1e5 and 1e8 kg/m3/s; the result depends on it in the mushy zone / for pure substances through the
  one-cell interface. Check sensitivity.
* Time step: the energy equation is implicit and robust (tested up to a diffusion number `alpha dt/dx^2 = 64`); the flow
  limits the step (use `maxit = 10`, momentum residual tolerance `tolerance`).
* Energy balance: last-but-two column of `phasechange_history.dat` should be near round-off for conduction, and
  small (here ~1e-5) in flow runs with converged outer iterations.
* `T(h)`: `h <= Tsol` solid, `h >= Tliq + L/cp` liquid, between them: interface/mushy, `fl` between 0 and 1.

## Not supported

turbulence, steady runs, CN, `periodic`, `wallQFlux`, moving mesh, different `rho`/`cp` per phase, solute transport;
not tested: `coupled`, all-speeds solvers, parallel runs.
