#!/usr/bin/env python3
"""
mkplate.py - laminar flat-plate boundary layer (Blasius) for dbns, the viscous-wall check.

    python3 mkplate.py <case> [--Re 1e4 --M 0.1 --nx 100 --ny 48 --y1 5e-4 --flux ausm+up --cfl 0.7]

Domain x in [-0.25, 1], y in [0, 0.3], plate (no-slip, isothermal at the free-stream temperature) for x >= 0, symmetry ahead
of it. Inflow 'subsonicInlet' (U, T prescribed, p from the interior), top and outflow 'pressure'. Non-dimensional:
rho = U = R = 1, plate length 1, Re = 1/mu. Steady preconditioned run. Check with plate_check.py (Cf against 0.664/sqrt(Re_x)).
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
from hexmesh import HexMesh, write_field_files

ap = argparse.ArgumentParser()
ap.add_argument('case')
ap.add_argument('--Re', type=float, default=1.0e4)
ap.add_argument('--M', type=float, default=0.1)
ap.add_argument('--nx', type=int, default=100, help='cells along x (20 %% ahead of the plate)')
ap.add_argument('--ny', type=int, default=48)
ap.add_argument('--y1', type=float, default=5e-4, help='first cell height')
ap.add_argument('--flux', default='ausm+up')
ap.add_argument('--lowmach-fix', action='store_true')
ap.add_argument('--limiter', default='none')
ap.add_argument('--cfl', type=float, default=0.7)
ap.add_argument('--maxit', type=int, default=40000)
ap.add_argument('--tol', type=float, default=1e-6)
a = ap.parse_args()

x0, L, H = -0.25, 1.0, 0.3
nx0 = a.nx // 5
xs = np.concatenate([np.linspace(x0, 0.0, nx0 + 1)[:-1], np.linspace(0.0, L, a.nx - nx0 + 1)])
# geometric stretching in y with first cell y1
r = 1.0001
for _ in range(200):
    r = (1.0 + H * (r - 1.0) / a.y1) ** (1.0 / a.ny)
ys = np.concatenate([[0.0], a.y1 * np.cumsum(r ** np.arange(a.ny))])
ys *= H / ys[-1]
nxp, nyp = len(xs), len(ys)
dz = 0.01
pts = [(x, y, z) for z in (0.0, dz) for y in ys for x in xs]
nid = lambda i, j, k: i + nxp * (j + nyp * k)
hexes = [[nid(i, j, 0), nid(i + 1, j, 0), nid(i + 1, j + 1, 0), nid(i, j + 1, 0),
          nid(i, j, 1), nid(i + 1, j, 1), nid(i + 1, j + 1, 1), nid(i, j + 1, 1)]
         for j in range(nyp - 1) for i in range(nxp - 1)]

patches = [('plate', 'wall'), ('ahead', 'symmetry'), ('inflow', 'subsonicInlet'), ('top', 'pressure'),
           ('outflow', 'pressure'), ('frontBack', 'empty')]


def classify(c, nrm):
    if abs(nrm[2]) > 0.5:
        return 'frontBack'
    if nrm[1] < -0.5:
        return 'plate' if c[0] > 0.0 else 'ahead'
    if nrm[1] > 0.5:
        return 'top'
    return 'inflow' if nrm[0] < 0 else 'outflow'


info = HexMesh(pts, hexes).write(a.case, patches, classify)

gamma = 1.4
p0 = 1.0 / (gamma * a.M ** 2)
write_field_files(a.case, patches, (1.0, 0.0, 0.0), p0, p0,
                  bU={'plate': (0.0, 0.0, 0.0), 'inflow': (1.0, 0.0, 0.0)},
                  bp={'top': p0, 'outflow': p0},
                  bT={'plate': p0, 'inflow': p0})

nml = """&dbns_input
  title = 'Flat plate, Re_L = {Re:g}, M = {M:g}, {flux}'
  gamma = 1.4
  Rgas = 1.0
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
  preconditioning = .true.
  mach_floor = {M:g}
  max_steps = {maxit}
  steady_tolerance = {tol:g}
  monitor_interval = 500
  write_interval = 10000
/
"""
with open(os.path.join(a.case, 'dbns.nml'), 'w') as f:
    f.write(nml.format(Re=a.Re, M=a.M, flux=a.flux, mu=1.0 / a.Re, fix='.true.' if a.lowmach_fix else '.false.',
                       lim=a.limiter, cfl=a.cfl, maxit=a.maxit, tol=a.tol))
with open(os.path.join(a.case, 'case_info.txt'), 'w') as f:
    f.write('Re %g\nM %g\ny1 %g\n' % (a.Re, a.M, ys[1]))
print('flat plate written to %s: %d cells, Re_L = %g, M = %g, y1 = %.2e, stretching %.4f' % (a.case, info['ncells'], a.Re, a.M, ys[1], r))
