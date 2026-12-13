# Periodic hills, Re_h = 10595 (ERCOFTAC case 81)

Turbulence model test: separation from a curved surface, a long shear layer, reattachment and re-acceleration, with
no inflow condition to prescribe. Reference data: wall resolved LES of Temmerman & Leschziner (`data/`), mean
separation and reattachment x/h = 0.20-0.22 and 4.56-4.72 (Froehlich et al., JFM 526, 2005).

http://cfd.mace.manchester.ac.uk/ercoftac/doku.php?id=cases:case081

## Quick start

```sh
make                                          # in the repository root
cd examples/periodic-hill
python3 mkcase.py runs/sst --model k_omega_sst
cd runs/sst && CAPPUCCINO=../../../../bin/cappuccino ./run          # screen output goes to the file 'monitor'
cd ../.. && python3 plot_profiles.py runs/sst --out figures

sh run_models.sh                              # generate, run (NJOBS=2) and compare five models
python3 mkcase.py --list                      # all models
python3 mkcase.py runs/ke --model k_epsilon_std --wallfunction      # high-Re models need the coarse wall mesh
```

Needs `numpy`, `scipy` (grid generator) and `matplotlib`.

| file              | purpose                                                                                   |
|-------------------|-------------------------------------------------------------------------------------------|
| `hillgrid.py`     | hill geometry and elliptic grid generator (`python3 hillgrid.py --plot grid.png`)          |
| `mkcase.py`       | writes a complete native-mesh case (uses the writers of `../coupledPU/mkcase.py`)          |
| `plot_profiles.py`| comparison figures and tables for any number of case folders (`LABEL=folder` to rename)    |
| `run_models.sh`   | batch driver                                                                              |
| `data/`           | LES profiles at x/h = 0.05, 0.5, 1 ... 8 and the geometry definition                       |

## Setup

* Units h = 1, U_b = 1 (bulk velocity over the crest), rho = 1, nu = 1/10595. Domain 9 x 3.036, one cell deep.
* `in` (empty) and `out` (periodic, 5th entry of `polyMesh/boundary` = start face of `in`), `bottom`, `top` walls.
* Constant mass flux. `magUbar` is the *volume* average of u, 0.721090, not 1: the section behind the crest is larger.
  The driving pressure gradient of a converged run is printed in `monitor`.
* SIMPLE, `linearUpwind` momentum convection, urfU/urfP = 0.7/0.3 (zeta-f and the wall function mesh: lower).

## Mesh

160 x 150 cells from an elliptic (Thompson-Thames-Mastin) generator with control functions for the first cell height
and wall-normal grid lines: non-orthogonality max 5.9 deg, mean 0.5 deg; first cell 2.5e-4 h on both walls; growth
ratio below 1.17. On the converged solutions the first cell centre is at y+ < 0.2 (mean about 0.06) and there are
6-7 or more cells below y+ = 2.5 everywhere on the lower wall (median 14-16, about 10 on the top wall). The minimum is
on the windward face near the crest, where u_tau peaks.

The wall function mesh (`--wallfunction`) has 160 x 44 cells, first cell 0.08 h. At this Reynolds number there is no
mesh that keeps y+ in the log layer everywhere, so treat those results as a robustness test only.

## Figures written by plot_profiles.py

`profiles_<q>.png` (profiles drawn at their stations over the hill contour, q = U, V, uv, uu, vv, k),
`stations_<q>.png` (one panel per station), `wall.png` (C_f and y+ along the lower wall), `streamlines.png`,
`summary.txt` / `summary.csv`.

Model Reynolds stresses are rebuilt as 2/3 k delta_ij - 2 nu_t S_ij + k a_ij. The a_ij part (EASM / RSM) is read from
the `a_xx` ... `a_zz` fields of `interior.vtu`.

## Results (this mesh)

| model                       | iterations | x_sep/h   | x_reat/h* | dp/dx   | rms U | rms uv | rms k |
|-----------------------------|-----------:|----------:|----------:|--------:|------:|-------:|------:|
| LES                         |            | 0.20-0.22 | 4.56-4.72 |         |       |        |       |
| `k_omega_sst`               |       6017 |      0.24 |      7.63 | 0.00812 | 0.118 | 0.0070 | 0.022 |
| `Spalart_Allmaras`          |       6021 |      0.23 |      7.75 | 0.00814 | 0.102 | 0.0063 |     - |
| `k_epsilon_zeta_f`          |      30166 |      0.28 |      6.72 | 0.00768 | 0.102 | 0.0069 | 0.014 |
| `easm_rumsey_gatski_komega` |       9631 |      0.26 |      7.74 | 0.00827 | 0.129 | 0.0080 | 0.025 |
| `ebrsm`                     |      ~14000 |     0.26 |      5.37 | 0.00856 | 0.109 | 0.0065 | 0.022 |
| `k_epsilon_std_2lewt`       |       7898 |      0.26 |      7.59 | 0.00895 | 0.058 | 0.0056 | 0.017 |
| `k_epsilon_rlzb_2lewt`      |      ~20000 |     0.26 |      7.65 | 0.00805 | 0.083 | 0.0063 | 0.021 |
| `k_epsilon_std` (wall fn.)  |       8000 |      0.47 |      4.73 | 0.0095  | 0.060 | 0.0057 | 0.015 |

* The reattachment x_reat/h needs to be recalculated - these are overestimated and need to be corrected.

The wall function run comes close to the LES reattachment on a mesh that is not adequate for wall functions; this is
not evidence that the model is better.

RMS differences are over all LES points of all stations, in units of U_b and U_b^2. The reattachment point is where
the wall shear stress changes sign; for several models a very thin backflow layer extends well past the end of the
visible recirculation, so compare `streamlines.png` and `wall.png` too.

## Known limitations

* `k_omega_earsm_wj` does not converge on this case (NaN with the default settings, slow drift with heavy
  under-relaxation).
* `k_epsilon_zeta_f` needs first order convection of the turbulence variables and strong under-relaxation.
* `k_epsilon_std` on the wall function mesh stalls at a momentum residual of about 1e-6, dp/dx steady to about 1 %.
* `k_epsilon_rng`, `k_epsilon_rlzb`, `earsm_gatski_speziale`, `rsm_full` can be generated but have not been run.
* `tolerance` is compared with raw (not normalised) residuals. Do not use 1e-5 here: the run stops while dp/dx is still
  drifting.
* The restart file does not hold all model variables (zeta, f, Reynolds stresses), a restarted zeta-f run starts a new
  transient.
* PISO was checked with `bdf`, urfU = 0.7, urfP = 0.3, dt = 0.005, restarted from the SST solution: dp/dx is
  0.0086-0.0087 against 0.0081 from SIMPLE. With both factors equal to 1 it diverged after a few hundred steps. With
  `bdf2` or `bdf3` PISO crashes (`velocity.f90` uses the never allocated `poo`; the older mass flux levels it
  extrapolates are never updated either).
* `ASIMPLE = T` and `COUPLED = T` also run this case. For the coupled solver use `urfU` = 0.8 with `cpl_tolRel = 0.001`
  when starting from scratch (with the default 0.05 the k equation blows up at start-up).

## Unsteady runs: URANS and hybrid RANS-LES models (SST family)

`mkhybrid.py` turns a converged steady case of `mkcase.py` into an unsteady one (BDF2, restart from the steady solution,
`stats_start` steps of spin-up before the time averages start):

    python3 mkcase.py sst --model k_omega_sst                       # steady baseline, run it with ./run
    python3 mkhybrid.py sst ddes --model DDES_k_omega_sst --dt 0.02 --tspin 30 --tavg 90
    python3 mkhybrid.py sst fsdes --model FS_DES_k_omega_sst --fsmode 1      # mode 2: --fsmode 2 (env FS_MODE)

Models: `k_omega_sst` (URANS), `DDES_k_omega_sst`, `IDDES_k_omega_sst`, `SAS_k_omega_sst`, `CA_DDES_k_omega_sst`,
`CA_SAS_k_omega_sst`, `FS_DES_k_omega_sst`. The statistics module writes `Uavg`, `uu_res`, `vv_res`, `ww_res`, `uv_res`
(resolved Reynolds stresses), `mueffavg` and `kmodavg` (mean modelled k) to the VTK output; `plot_profiles.py` then plots time-averaged
mean flow and total (resolved + modelled) stresses, and `hill_diag.py` prints shear-layer diagnostics (eddy viscosity relative to the
steady solution, resolved fraction of the stress). `FS_DUMP=1` makes the FS-DES model write `fsdes_dump.txt` (the trigger fields).

Three-dimensional variant: `mkcase.py <dir> --nx 64 --ny 72 --nz 12 --lz 1.5 --d1 5e-4 --stretch 1.12,10,1.3` makes a
spanwise-periodic mesh (patches `front`/`back`; the case is then homogeneous in z and the plot scripts average over z).
A hybrid run started from a spanwise-uniform steady solution stays two-dimensional; `perturb_restart.py <dir> --amp 0.05` adds random noise to the restart file.

Notes from the runs on the one-cell-deep mesh (dt 0.02, 4 outer iterations, 6000 steps): SAS and CA-SAS stay steady (reattachment 7.75),
FS-DES mode 1 runs but the mean flow is worse than steady SST, DDES, CA-DDES and FS-DES mode 2 diverge (t = 107, 79, 95). The DES filter
width is the maximum edge including the empty planes, i.e. 0.1 h here. See the paper draft for the analysis (modelled-stress depletion).
