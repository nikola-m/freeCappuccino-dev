#!/usr/bin/env python3
"""
mkairfoil_dbns.py - NACA 00xx airfoil case for dbns, built with the generator of the coupled p-U examples
(examples/coupledPU/mkairfoil.py), so that dbns and the pressure-based solvers run on the same mesh.

    python3 mkairfoil_dbns.py <case> [--grid o --nt 121 --nr 56 --M 0.1 --Re 5000 --alpha 0 --R 20 --y1 1e-3]
                                     [--flux ausm+up --lowmach-fix --no-precond --cfl 0.7 --maxit 60000 --tol 1e-6]
                                     [--unsteady DT --tunsteady T]

What it does on top of mkairfoil.py:
  * the far-field patches keep the types of mkairfoil.py, 'far-in' = inlet (U, T prescribed) and 'far-out' = pressure
    (p prescribed), as in the pressure-based reference runs; --farfield makes both 'farfield' (characteristic
    Riemann-invariant condition). Note: 'farfield' uses the acoustic (unpreconditioned) characteristics and diverged
    with preconditioning at M = 0.02 (it works at M = 0.1); use the default at low Mach numbers.
  * polyMesh/cells (VTK hexahedra) is added for the .vtu output (cell connectivity from coupledPU/vtkmesh.py),
  * dbns.nml: Navier-Stokes, mu and the free stream of info.txt, steady pseudo-time iterations with low-Mach
    preconditioning (mach_floor = M), AUSM+-up flux (Roe + --lowmach-fix gives odd-even oscillations of Cp/Cf in the
    thick aft boundary layer), Venkatakrishnan limiter (the O-grid's fan of
    rays behind the trailing edge, non-orthogonality 60 deg, aspect ratio 400, makes unlimited linear reconstruction
    diverge), sampling of the 'wall' patch.
The mkairfoil.py files for the pressure-based solvers (input-incomp.nml, input-allspeeds.nml) are kept, so the
incompressible reference can be computed on the same mesh with bin/cappuccino.
Forces: airfoil_forces.py.
--unsteady DT also writes dbns-unsteady.nml: dual time stepping (BDF2, step DT, unsteady_lref = 0) restarted from the steady
run's restart_dbns, the multigrid settings used with dbns-fmg-fas (5 levels, W(2,0), 25 cycles per step) and the wall sampled
every step, unlimited reconstruction; t_end = maxit + T, since the steady run counts its iterations as time.
Force history and time averages: airfoil_force_history.py.
"""
import argparse, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
CPU = os.path.join(HERE, '..', '..', 'coupledPU')
sys.path.insert(0, CPU)
import vtkmesh  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument('case')
ap.add_argument('--grid', default='o')
ap.add_argument('--nt', type=int, default=121)
ap.add_argument('--nr', type=int, default=56)
ap.add_argument('--M', type=float, default=0.1)
ap.add_argument('--Re', type=float, default=5000.0)
ap.add_argument('--alpha', type=float, default=0.0)
ap.add_argument('--R', type=float, default=20.0)
ap.add_argument('--y1', type=float, default=1e-3)
ap.add_argument('--farfield', action='store_true', help="characteristic 'farfield' patches instead of inlet/pressure")
ap.add_argument('--limiter', default='Venkatakrishnan', help='slope limiter (the O-grid needs one: unlimited linear reconstruction diverges)')
ap.add_argument('--flux', default='ausm+up')
ap.add_argument('--lowmach-fix', action='store_true', help='Thornber low-Mach fix (for roe/hllc)')
ap.add_argument('--no-precond', action='store_true')
ap.add_argument('--cfl', type=float, default=0.7, help='pseudo-time CFL (AUSM+-up diverged at 1.5 on the O-grid)')
ap.add_argument('--maxit', type=int, default=60000)
ap.add_argument('--tol', type=float, default=1e-6)
ap.add_argument('--unsteady', type=float, default=0.0, metavar='DT',
                help='> 0: also write dbns-unsteady.nml - dual time with this physical step [s], restarted from the steady '
                     'run, multigrid settings for dbns-fmg-fas, wall sampled every step')
ap.add_argument('--tunsteady', type=float, default=2.5, help='simulated time of the unsteady run [s]')
a = ap.parse_args()

cmd = [sys.executable, os.path.join(CPU, 'mkairfoil.py'), a.case, '--grid', a.grid, '--nt', str(a.nt), '--nr', str(a.nr),
       '--M', str(a.M), '--Re', str(a.Re), '--alpha', str(a.alpha), '--R', str(a.R), '--y1', str(a.y1)]
subprocess.run(cmd, check=True)

# far field -> 'farfield' (optional)
bfile = os.path.join(a.case, 'polyMesh', 'boundary')
lines = open(bfile).read().splitlines()
out = []
for l in lines:
    t = l.split()
    if a.farfield and t and not l.lstrip().startswith('#') and t[1] in ('inlet', 'pressure'):
        t[1] = 'farfield'
        l = ' '.join(t)
    out.append(l)
open(bfile, 'w').write('\n'.join(out) + '\n')

# polyMesh/cells for the VTU writer
pts, faces, owner, neigh, bnd = vtkmesh.read_polymesh(a.case)
cells = vtkmesh.cell_connectivity(pts, faces, owner, neigh)
with open(os.path.join(a.case, 'polyMesh', 'cells'), 'w') as f:
    for c in cells:
        f.write('12 %s\n' % ' '.join(str(k) for k in c))

info = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(a.case, 'info.txt'))}

nml = """&dbns_input
  title = 'NACA0012, M = {M:g}, Re = {Re:g}, alpha = {al:g}'
  gamma = 1.4
  Rgas = 287.058
  Prandtl = 0.72
  viscous = .true.
  mu_ref = {mu:.10g}
  flux_scheme = '{flux}'
  lowmach_fix = {fix}
  reconstruction = 'linear'
  gradient_scheme = 'gauss'
  slope_limiter = '{lim}'
  time_scheme = 'steady'
  pseudo_cfl = {cfl:g}
  local_dtau = .true.
  preconditioning = {pre}
  mach_floor = {M:g}
  max_steps = {maxit}
  steady_tolerance = {tol:g}
  monitor_interval = 500
  write_interval = 10000
  sample_patches = 'wall'
  sample_interval = 0
/
"""
with open(os.path.join(a.case, 'dbns.nml'), 'w') as f:
    f.write(nml.format(M=a.M, Re=a.Re, al=a.alpha, mu=info['mu'], flux=a.flux, lim=a.limiter,
                       fix='.true.' if a.lowmach_fix else '.false.', cfl=a.cfl,
                       pre='.false.' if a.no_precond else '.true.', maxit=a.maxit, tol=a.tol))
if a.unsteady > 0:
    # Dual time, continued from restart_dbns of a (partially converged) steady run. The steady run counts pseudo
    # iterations as time (dt = 1): t_end = maxit + tunsteady assumes it ran all maxit iterations (edit t_end if not).
    # Unlimited reconstruction: the limited start-up is only a smooth initial state (the limiter adds 7 % to Cd).
    # unsteady_lref = 0: the default domain-extent bound (40 chords) would switch the preconditioner off.
    unml = nml.format(M=a.M, Re=a.Re, al=a.alpha, mu=info['mu'], flux=a.flux, lim=a.limiter,
                      fix='.true.' if a.lowmach_fix else '.false.', cfl=a.cfl,
                      pre='.false.' if a.no_precond else '.true.', maxit=a.maxit, tol=a.tol)
    unml = unml.replace("time_scheme = 'steady'", "time_scheme = 'dual'")
    unml = unml.replace("slope_limiter = '%s'" % a.limiter, "slope_limiter = 'none'")
    unml = unml.replace('  max_steps = %d\n' % a.maxit, '  max_steps = 10000000\n')
    unml = unml.replace('  monitor_interval = 500\n', '  monitor_interval = 1\n')
    unml = unml.replace('  write_interval = 10000\n', '  write_interval = 50\n')
    unml = unml.replace('  sample_interval = 0\n', '  sample_interval = 1\n')
    unml = unml.replace('/\n', '''  restart = .true.
  dt_fixed = {dt:g}
  t_end = {te:g}
  inner_iterations = 25
  inner_tolerance = 1e-4
  unsteady_lref = 0.0
  mg_levels = 5
  mg_cycle = 'W'
  mg_pre = 2
  mg_smoother = 'line'
  mg_line_aniso = 8
  mg_line_cfl = 1.0
/
'''.format(dt=a.unsteady, te=a.maxit + a.tunsteady))
    with open(os.path.join(a.case, 'dbns-unsteady.nml'), 'w') as f:
        f.write(unml)
print('dbns airfoil case written to %s (%d cells)' % (a.case, len(cells)))
