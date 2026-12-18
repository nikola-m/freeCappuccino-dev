# Global (distributed) AMG for the parallel linear solvers

`src/linearSolvers/dist_amg.f90`: aggregation AMG with process-local aggregates, global Galerkin coarse operators (distributed
over the processes, with their own halos), exact solution of the gathered coarsest level, K-cycle, and a flexible CG / GMRES outside.
The iteration counts do not grow with the number of subdomains, unlike those of the block-local ICCG/ILU and of the AMG that is
built from the matrix of one subdomain only. Description and parameters: `doc/parallel_cappuccino.md`.

```
lSolverP = 'amgcg'                   ! pressure of SIMPLE/PISO (and any symmetric csrsolve equation); 'amggmres' for the others
cpl_amg = 'auto'                     ! block-coupled p-U: 'global' in a parallel run (default), 'local' = block_amg, 'global' also in serial
pamg_amg = 'auto'                    ! all-speeds SIMPLE, asimple_lSolverP = 'amg'
dam_smoother = 'ilu0'                ! stretched meshes (default 'gs')
dam_verbose = 1                      ! print the hierarchy
```

`scaling.sh [nx] ["1 2 4 8"] [steps]` runs a 3D lid-driven cavity at several numbers of subdomains and prints the mean number of
linear iterations per solve. Result (40^3 = 64000 cells, 8 SIMPLE steps / outer iterations, two cores, oversubscribed):

| mean iterations per solve | 1 | 2 | 4 | 8 subdomains |
|---|---|---|---|---|
| SIMPLE pressure, ICCG (block local), tolRel 1e-6 | 79.0 | 95.6 | 95.9 | 95.6 |
| SIMPLE pressure, AMG-CG (global AMG), tolRel 1e-6 | 12.3 | 12.3 | 12.3 | 12.4 |
| block-coupled p-U, FGMRES with the AMG of a subdomain, tolRel 1e-3 | 3.9 | 8.8 | 10.1 | 12.0 |
| block-coupled p-U, FGMRES with the global AMG, tolRel 1e-3 | 3.9 | 3.9 | 3.9 | 3.9 |

Other checks: serial and parallel solutions agree to 1e-9 (tight tolerances, 7 and 12 subdomains
included), 2.6e-12 for the coupled solver; stretched sheared 2D mesh (200^2, tanh stretching 3, shear 0.3): AMG-CG 29/34/27/27
iterations on 1/2/4/8 subdomains with Gauss-Seidel, 19.5 on 1 and 4 with ILU(0) smoother; coupled solver with the global AMG
4.7/4.7/5.0/5.2 against 5.1/8.1/11.2/13.9 for the AMG of a subdomain.
