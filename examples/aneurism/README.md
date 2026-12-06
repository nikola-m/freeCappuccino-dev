# Cerebral aneurysm: blood flow, WSS, TAWSS, OSI

Two set-ups on the same tetrahedral mesh (222 820 cells, lumen volume 5.8 ml):

1. `input-steady.nml`    - steady flow, Carreau-Yasuda blood,
2. `input-womersley.nml` - pulsatile flow with Womersley inlet profiles, restarted from the steady solution.

```
make                         # in the repository root
cd examples/aneurism
./run                        # prepare_case.py, steady run, pulsatile run   (CAP=/path/to/cappuccino to override)
./clean
```

`prepare_case.py` (standard library only) unpacks `polyMesh.zip` and `vtk.zip`, converts millimetres to metres,
repairs flat near-wall cells, sets the boundary types and writes `0/U`.

Run time, serial (about 1.3 s per outer iteration on the 2-core test machine): steady 600 iterations about 13 min;
pulsatile 3 cycles x 900 steps x up to 5 iterations about 4-5 h.

## Preview

Steady flow, INF1 and INF2 inlets, **smoke solution after 400 iterations on this mesh** (not a final result).

![streamlines](images/flow_streamlines.png)
![wall shear stress](images/wall_shear_stress.png)
![aneurysm close-up](images/aneurysm_closeup.png)

To redo them from a finished run: `python3 make_figures.py . 600 images` (needs numpy and pyvista).

## Which openings are inlets

| patch | eq. diameter [mm] | role (default) | basis |
|-------|------|--------|-------|
| INF2  | 4.8  | inlet  | proximal, 4-6 mm siphon-shaped vessel (internal carotid like), opens downwards at neck level |
| INF1  | 4.8  | inlet  | second proximal opening at neck level, narrow (2.3-2.5 mm) looping vessel (vertebrobasilar like) |
| PRO2  | 2.7  | outlet | distal branch |
| PRO1  | 1.5  | outlet | distal branch |
| PRO3  | 1.1  | outlet | distal branch |

**This is an anatomical judgement from the shape of the geometry, not a proof. Please check it against the source
images.** INF2 as inlet is the confident one. For INF1 the evidence is mixed: by Murray's law (sum of d^3) the
balance is clearly better if INF1 were an *outlet* (about 131 vs 110 mm^3) than with two inlets (218 vs 24 mm^3).
Two inlets would fit a model whose outflow branches are heavily trimmed or missing. The alternative is ready:

```
python3 prepare_case.py --inf1 outlet
../../bin/cappuccino input-steady-inf1outlet.nml monitor restart
```

It matters: in an 80 iteration (not converged) check the mean WSS in the sac was about 0.9 Pa, against about
0.4 Pa with two inlets. There is no pulsatile input for this variant; derive it from `input-womersley.nml`.

## Physics and boundary conditions

* Blood: density 1060 kg/m^3, Carreau-Yasuda: mu0 = 0.16, muinf = 0.0035 Pa s, lambda = 8.2 s, n = 0.2128,
  a = 0.64. Casson-Papanastasiou (yield stress 4 mPa, 3.5 mPa s, m = 100 s) is given as a commented line.
* Mean flow: INF2 4.1 ml/s (246 ml/min; mean velocity 0.23 m/s, Re 330), INF1 1.3 ml/s (78 ml/min; 0.073 m/s,
  Re 105), consistent with published internal carotid and vertebral flow rates (Ford et al. 2005; Hoi et al. 2010).
* Inlets: flow rate prescribed; Poiseuille profile (steady) or Womersley profile (pulsatile, 10 harmonics,
  period 0.9 s, Womersley number of the first harmonic about 3.5).
* Waveforms `waveform_ica.dat`, `waveform_va.dat` are **synthetic**, typical in shape, not patient data.
* Outlets: flow split by Murray's law (d^3): PRO1 14.9 %, PRO2 79.9 %, PRO3 5.2 %. This is an assumption; if
  outlet flows or pressures are known, use them.
* Walls: rigid, no slip.

## Output

* VTK (`vtk/*.vtm`, coordinates in metres). Wall patch: `WSS` (vector), `WSSmag`, and in unsteady runs `TAWSS`,
  `OSI`, `RRT`, accumulated for time > `wss_start` (1.8 s = third cycle).
* `wall_hemodynamics.dat`: area averaged and maximum WSS, low-WSS area fraction (< `wss_low`), TAWSS, OSI; for
  the whole wall and for the sphere `wss_roi_*` around the aneurysm sac.
* `openings.dat`: flow rate and mean pressure of every opening.
* `wss_accum`: time integrals, saved with the restart file so that averaging survives a restart.

Restart of the pulsatile run: keep `restart` and `wss_accum`, set `NUMSTEP` to the remaining steps.

## Numerics, and what to be careful about

* Block-coupled p-U solver, linearUpwind, BDF2, time step 1 ms.
* **Mesh repair.** Some interior nodes lie a few tens of micrometres off the wall. With the original positions the
  pulsatile run showed spurious WSS of 500-600 Pa in the sac and a high residual plateau. `mesh_smooth.py` moves
  45 interior nodes (surface and connectivity unchanged); the spikes disappear. A few very poor cells with all
  nodes on the surface cannot be repaired this way. A better mesh with prism layers is recommended.
* **`cpl_rcInteriorOnly = T` is required.** Without it both steady and pulsatile runs diverge, also on the repaired
  mesh. The lagged Rhie-Chow gradient term is dropped on faces of cells with boundary faces (22 % of inner
  faces). Price: the pressure smoothing there is first order. In the steady smoke solution the difference between
  face flux and interpolated velocity flux, sum|diff|/sum|flux|, is 8 % on these faces (median 1.3 mm/s, 99th
  percentile 37 mm/s), against 1.4 % on the others. Treat near-wall results as carrying a discretization
  uncertainty and check them on a better or finer mesh.
* `pRefCell = 183516` pins the pressure inside the sac. The default cell 1 lies in the 1 mm branch PRO3 and
  disturbs the flow there. If the mesh changes, choose a new cell.
* Look at WSS maxima with care on tetrahedra without prism layers; prefer area averages and percentiles.
* No grid or time step independence study has been done.

## Smoke test results (not converged solutions)

| run | result |
|-----|--------|
| steady, 400 iterations | L1 residuals about 5e-6 (u), 2e-5 (v), 5e-6 (w), 5e-5 (continuity) |
| steady, wall | WSS average about 2.5 Pa, max about 60 Pa, low-WSS area 26 % |
| steady, sac | WSS average about 0.40 Pa, max about 9 Pa, low-WSS area 74 % |
| pulsatile, first 45 steps | stable; sac max WSS about 6 Pa; restart and `wss_accum` reload work |
| Womersley inlets at t = 0.02 s | agree with an independent SciPy evaluation to round-off |
| INF1 outlet variant, Casson | start and converge over 80 iterations (steady) |

TAWSS and OSI are meaningful only after full cycles; the short smoke runs only check that they are produced.

## Sources

* Ford et al., Physiol. Meas. 26 (2005) 477 - flow rate waveforms of carotid and vertebral arteries.
* Hoi et al., Physiol. Meas. 31 (2010) 291 - carotid flow rate waveforms of older adults.
* J.R. Womersley, J. Physiol. 127 (1955) 553.
