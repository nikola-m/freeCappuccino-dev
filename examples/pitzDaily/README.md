### Backward facing step (Pitz&Daily experimental case)

The case reproduces the classic experiments of Pitz & Daily (the references are primarily the 1983 AIAA Journal paper, building on the 1981 AIAA meeting paper and related thesis work). The case is widely used in the OpenFOAM community for turbulence model validation. This example is based on the pitzDaily example from OpenFOAM (v2006) tutorials. 


### Key experimental parameters (from the papers and the digitized validation setup)
- Geometry: Quasi-2D rectangular channel with rearward-facing step. Premix channel height \(H = 51\) mm (y), width 173 mm (z). Flow converges over the step back-face (area ratio ~2). Test section length ~220 mm.
- Step height effectively \(H/2\) in the contraction sense used in many setups; OpenFOAM tutorial geometries are close but not identical in every detail (ramp upstream is important for realistic inflow turbulence).
- Fluid: Air/propane mixture, \(\nu \approx 1 \times 10^{-5}\) m²/s.
- Velocities: Average inlet \(U_i \approx 6.65\) m/s; at step edge \(U_0 \approx 13.3\) m/s.
- Reynolds number: \(Re_H = U_0 H / \nu \approx 22{,}000\) (non-reacting and reacting cases were both measured; non-reacting is the usual CFD benchmark).
- Diagnostics: Laser Doppler anemometry (LDA) with alumina seeding. Mean and RMS velocities reported.
- Planes: Measurements at \(x/H = 0.5, 1, 2, 3, 4, 5, 6, 7\) (x = 0 at the step edge). Profiles are wall-normal (y).

**Reattachment**: Combustion shortens reattachment length by ~30% relative to non-reacting flow. Non-reacting reattachment is typically several step heights (exact value depends on the precise definition and geometry used; many CFD papers quote values around 6-8 step heights for similar configurations). Reacting and non-reacting profiles both exist in the literature.

### Digitized experimental data available
The experimental profiles used for validation (mean streamwise/transverse velocity and RMS components).

- Files (available locally under `pitz_daily_exp.zip`):
  - `UMean_plane0.csv`, `UMean_plane1.csv`, `UMean_plane2.csv`, `UMean_plane4.csv`, `UMean_plane5.csv`, `UMean_plane7.csv`
  - `VMean_plane1.csv`, `VMean_plane2.csv`, `VMean_plane5.csv`
  - `uRms_plane1.csv`, `uRms_plane2.csv`, `uRms_plane5.csv`
  - `vRms_plane1.csv` (and related)

Plane numbering corresponds to the measurement stations (plane 0 ≈ near step / \(x/H \approx 0\)–0.5, plane 1 ≈ \(x \approx 25\) mm, plane 2 ≈ 50 mm, plane 5 ≈ 125 mm, etc.). Data format is two columns per file (typically normalized \(U/U_0\) or \(u_\text{rms}/U_0\) vs. normalized y-coordinate spanning the channel height, including the recirculation region).

### How to use for your turbulence-model comparisons
1. Extract line profiles from your simulation at the corresponding \(x/H\) stations (normalize by \(U_0\) and \(H\)).
2. Overlay against the CSVs above (or the figures in the original 1983 AIAA paper / 1981 conference paper).
3. Key quantities of interest: reattachment length (zero-crossing of near-wall \(U\)), mean velocity profiles through the shear layer and recirculation zone, and RMS intensities (peak location and magnitude in the mixing layer).

**Primary references**:
- Pitz, R. W., & Daily, J. W. (1983). Combustion in a turbulent mixing layer formed at a rearward-facing step. *AIAA Journal*, 21(11), 1565–1570.
- Related earlier work: Pitz & Daily, AIAA Paper 81-0106 (1981) and the associated PhD thesis / NASA CR.

To run this case do the following:

- Unpack zip archives with mesh (polyMesh.zip), vtk mesh file (vtk.zip), and initial and boundary conditions (0.zip).  

- Edit namelist (.nml) file with simulation configuration.

- Execute 'run' script from command line.  

- Open solution files located in vtk folder with Paraview.  

Play with simulation case parameters (turbulence models, convection schemes, gradient approximations, under-relaxation parameters, number of SIMPLE iterations within timestep(maxit), etc.) to test different possibilities.

