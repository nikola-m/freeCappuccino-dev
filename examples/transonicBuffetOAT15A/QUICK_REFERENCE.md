# Quick reference: transonicBuffetOAT15A

**What is verified:** all-speeds SIMPLE + k-omega SST, dual time BDF1, M = 0.73, Re_c = 3e6, stand-in supercritical section (NOT the OAT15A;
`--coords OAT15A.dat` for the real one), 22.5k-cell C-grid. Stand-in: steady at 3.5 deg (Cl 0.802), onset ~3.8 deg, buffet at 5 deg St_c = 0.035.

| task | command |
|---|---|
| build | `make` in the repository root |
| case + start-up + unsteady + post | `./run_case.sh <dir> [--coords f] [--alpha 3.5] [--nsteps 6000] [--camber 0.01] [--model k_omega_sst]` |
| mesh options | `--nt 201 --nw 50 --nr 75 --R 50 --y1 5e-6` (y+ < 1 at Re_c = 3e6) |
| different alpha, same mesh | `mkoat15a.py <new> --alpha A` + `change_alpha.py <new> <old>/restart` (far-field values live in the restart!) |
| force / pressure logs | `monitors` file: `2` / `wall_force wall` / `wall_pressure wall` -> `wall_force_wall.dat`, `wall_pressure_wall.dat` (appended: delete before a new run) |
| buffet metrics | `postbuffet.py <dir> --tmin 50 --png buffet.png` (Cl/Cd/Cm stats, St_c, x_shock, Cp rms, sinusoid fit) |
| stability | `stability_arnoldi.py <dir> --base <restart> --full --nsteps 20 --m 60` -> `<dir>/arn/ritz.txt, ritz.png, mode_wall_p.dat` |
| onset sweep | `onset_sweep.py <work> --alphas 3.0 3.5 3.75 --m 60 [mesh options]` |

| setting | value / note |
|---|---|
| solver | `ASIMPLE = T, compressible = T, ncorr = npcor = 1, asimple_beta = 0, asimple_urfP = 0.3, urfU = 0.5, MAXIT = 8` |
| time | `ltransient = T, bdf = T` (BDF2 + k-omega SST diverges), `TIMESTEP = 2e-4` s = 0.0497 c/U (5e-5 ... 2e-4 tested), `tolerance = 1e-14` |
| far field | `cplbc_kind = 'riemann'` on `far-in`, `far-out` |
| turbulence | `TurbModel = 'k_omega_sst'`, `TurbModel%Scalar(1:2)%urf = 0.5`, `%gds = 0.0`; constant viscosity (no Sutherland with turbulence) |
| start | `input-steady.nml` (pseudo-time CFL 5, ramp 300, 1500 its) then `input-unsteady.nml` with `lread = T` |
| speed | ~200 steps/min, one core, 22.5k cells |

Time: t* = t U_inf / c, U_inf = 248.35 m/s, c = 1 m. 1 step = 0.0497 t*; a buffet period of the stand-in at 5 deg is 28.6 t* = 575 steps.
Stability: lambda = sigma + i omega in units of U_inf/c, St_c = omega/(2 pi); sigma > 0 unstable. Use `--full`; the default (slaved turbulence) is unreliable.
Troubleshooting: restart at a new alpha seems unchanged -> run `change_alpha.py`.
