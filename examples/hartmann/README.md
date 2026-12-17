### A case of magnetohydrodynamic flow of a liquid - Hartmann problem

Source for the case:
https://www.openfoam.com/documentation/tutorial-guide/2-incompressible-flow/2.3-magnetohydrodynamic-flow-of-a-liquid

Hartmann number for the case is 20.

To make the comparison we use the same mesh and initial/boundary data. Only change we make is to introduce periodic boundary conditions in the streamwise direction.

Note:
freeCappuccino simulates Hartmann MHD flow using Electric potential formulation.

We have included the diagram with results of the validation in the case folder.

### 2D Hartmann channel for tests (`mkhartmann2d.py`)

`python3 mkhartmann2d.py <dir> --Ha 10` writes a small case (a channel one cell deep, 800 cells, built with the channel case maker of
`examples/coupledPU`) with `calcEpot = T`, `B = (0, Ha/a, 0)`, viscosity 1, conductivity 1. After the run, `--check` compares
the velocity profile of the fully developed part with the analytic Hartmann profile (the Hartmann layer is thin: with 20 cells over
the height, the maximum difference is about 5e-2 in the wall cells and about 1% in the core). With `--Bz` the field is applied
across the thickness, the electric potential is not trivial and the case tests the Epot equation. The case runs in parallel
(`decomposeMesh N`, `mpirun -np N cappuccino-mpi input.nml monitor restart`): serial and parallel results agree to about 1e-12.
