# dbmf - shock-wave / helium-bubble interaction (Richtmyer-Meshkov instability)

`dbmf` (`applications/dbmf`) is a density-based, explicit, compressible, **multifluid** finite-volume solver for freeCappuccino:
Allaire five-equation model (volume fraction `alpha`, mixture stiffened gas) in quasi-conservative form, HLLC flux, MUSCL
reconstruction of primitive variables with freeCappuccino gradients and limiters, optional THINC interface sharpening,
SSP-RK3 in time, optional Navier-Stokes terms with Sutherland + Wilke mixture transport. Seven equations: `rho`, `rho u`
(3), `rho E`, `rho Y`, `alpha`. Fluid 1 is helium, fluid 2 is air (any two ideal / stiffened gases can be set).

The model choice (five-equation quasi-conservative `alpha` model instead of the conservative `rho*Gamma` option) is explained,
with a measurement, in [TECHNICAL-DESCRIPTION.md](TECHNICAL-DESCRIPTION.md): a moving He/air contact keeps `p` and `u`
uniform to round-off (1e-15), while the conservative `rho*Gamma` variant gives 15 % pressure and 34 % velocity errors that
do not converge with the mesh.

| document | content |
|---|---|
| [QUICK-REFERENCE.md](QUICK-REFERENCE.md) | build, run, namelist table with defaults, boundary types, output files, recipes, troubleshooting |
| [TECHNICAL-DESCRIPTION.md](TECHNICAL-DESCRIPTION.md) | model, equations, EOS, equilibrium proof, schemes, transport, BCs, verification numbers, limitations, references |

## Build
```sh
./Allmake                                                                    # builds all applications, including bin/dbmf
make execut=bin/dbmf makefile_dir=applications/dbmf BUILD_DIR=build-dbmf     # only dbmf
```
Needs `gfortran` and `python3` with `numpy` (and `matplotlib` for the plots).

## Cases (`examples/dbmf/`)
| case | purpose |
|---|---|
| `contactAdvection` | He slab in air moving at uniform `p`, `u`: pressure/velocity equilibrium and interface thickness (HLLC, Venkatakrishnan, THINC, first order, Rusanov); `model_comparison.py`: conservative vs quasi-conservative `Gamma` |
| `twoFluidShockTube` | air/helium shock tube against the exact two-gas Riemann solution |
| `shockHeliumBubble` | Ms = 1.22 shock hitting a helium cylinder (2D) or sphere (3D), Haas & Sturtevant / Quirk & Karni set-up |
| `run_validation.sh` | runs the checks above with pass/fail output (`--quick`: about 10 s) |

```sh
bash examples/dbmf/run_validation.sh bin/dbmf /tmp/dbmf-val --quick

python3 examples/dbmf/shockHeliumBubble/mkbubble.py run2d --dim 2 --h 1e-3 --tend 3e-4 --dt_out 5e-5
cd run2d && ../bin/dbmf dbmf.nml > log.txt        # (use the path of your bin/dbmf) about 1 minute on one core
python3 ../examples/dbmf/shockHeliumBubble/plot_bubble.py vtk/dbmf_0*.dat --png bubble.png
```
Open `vtk/dbmf.pvd` in ParaView for the fields (density, pressure, Mach, alpha, schlieren, vorticity).

## Results (final build)
**Equilibrium** (200 cells, He slab in air, `u = 100 m/s`, `p = 1e5 Pa`): max pressure error 0 (HLLC Barth-Jespersen, THINC,
first order, Rusanov), 4.7e-8 (Venkatakrishnan). Interface width in cells: 20 (MUSCL), 8 (THINC), 82 (first order).

![He slab, HLLC](figures/contact_hllc.png) ![He slab, THINC](figures/contact_thinc.png)

**Shock tube** (400 cells, vs exact solution, `p* = 121203 Pa`, `u* = 119.879 m/s`): L1 density error 4.1e-3 (HLLC), 2.4e-3
(THINC); no oscillation at the contact.

![shock tube](figures/shocktube.png)

**Shock-bubble, 2D** (`h = 1 mm`, `t = 0` ... `3e-4 s`): shock refraction, flattening and the kidney-shaped bubble; no pressure
undershoot (min `p` = 1.0132e5 Pa); helium mass drift 5e-6 (THINC: 9e-4). Resolution study (`h` = 2, 1, 0.5 mm): bubble
centroid 0.18108, 0.18114, 0.18114 m.

![2D shock-bubble](figures/bubble2d.png)

![THINC vs default](figures/bubble2d_thinc_comparison.png)

**3D** (quarter sphere, `h = 3 mm`, 24300 cells, `t = 2.5e-4 s`): runs in 35 s.

![3D bubble](figures/bubble3d.png)

## Limitations (details in the technical description)
Serial only; no species diffusion or surface tension; the sound speed is that of the stiffened-gas mixture closure (not Wood's,
differs from it by < 1 % for air/He); `alpha` is bounded in `[-1e-3, 1+1e-3]`; THINC does not conserve helium mass exactly;
stiffened-gas liquid/gas problems with a density ratio of about 1000 are not validated (HLLC + MUSCL was found unstable for water in
air; Rusanov and first order are fine).
