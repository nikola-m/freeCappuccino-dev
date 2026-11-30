#!/usr/bin/env python3
"""
mkcavity.py - lid-driven square cavity at low Mach number for dbns (2D: one layer of hexahedra, 'empty' front/back).

    python3 mkcavity.py <case> [--nx 64 --Re 100 --M 0.1 --flux ausm+up --lowmach-fix --no-precond --cfl 1.5]

Non-dimensional set-up: L = 1, lid velocity U = 1, den = 1, gamma = 1.4, Rgas = 1 (so T = p/den),
sound speed c = U/M, p = den c^2/gamma, mu = den U L/Re, Pr = 0.72, isothermal walls at the initial T
(with adiabatic walls the work of the lid heats the cavity for ever and there is no steady state).
Patches: lid (wall moving with U = (1,0,0)), walls (wall), frontBack (empty).
Steady pseudo-time iterations (time_scheme = 'steady') with local pseudo time step and, unless --no-precond,
low-Mach preconditioning with mach_floor = M. Writes dbns.nml.
Reference: Ghia, Ghia & Shin, J. Comput. Phys. 48 (1982) 387-411 (cavity_check.py).
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
from hexmesh import HexMesh, write_field_files

ap = argparse.ArgumentParser()
ap.add_argument('case')
ap.add_argument('--nx', type=int, default=64)
ap.add_argument('--Re', type=float, default=100.0)
ap.add_argument('--M', type=float, default=0.1, help='lid Mach number')
ap.add_argument('--flux', default='ausm+up')
ap.add_argument('--lowmach-fix', action='store_true', help='Thornber velocity-jump scaling (for roe/hllc)')
ap.add_argument('--no-precond', action='store_true')
ap.add_argument('--cfl', type=float, default=1.5, help='pseudo-time CFL')
ap.add_argument('--maxit', type=int, default=40000)
ap.add_argument('--tol', type=float, default=1e-7, help='steady_tolerance')
a = ap.parse_args()

n = a.nx
h = 1.0 / n
xs = np.linspace(0.0, 1.0, n + 1)
pts = [(x, y, z) for z in (0.0, h) for y in xs for x in xs]
nid = lambda i, j, k: i + (n + 1) * (j + (n + 1) * k)
hexes = [[nid(i, j, 0), nid(i + 1, j, 0), nid(i + 1, j + 1, 0), nid(i, j + 1, 0),
          nid(i, j, 1), nid(i + 1, j, 1), nid(i + 1, j + 1, 1), nid(i, j + 1, 1)]
         for j in range(n) for i in range(n)]

patches = [('lid', 'wall'), ('walls', 'wall'), ('frontBack', 'empty')]


def classify(c, nrm):
    if abs(nrm[2]) > 0.5:
        return 'frontBack'
    if nrm[1] > 0.5 and c[1] > 1.0 - 1e-9:
        return 'lid'
    return 'walls'


info = HexMesh(pts, hexes).write(a.case, patches, classify)

gamma = 1.4
c = 1.0 / a.M
p0 = c * c / gamma
write_field_files(a.case, patches, (0.0, 0.0, 0.0), p0, p0,
                  bU={'lid': (1.0, 0.0, 0.0), 'walls': (0.0, 0.0, 0.0)},
                  bT={'lid': p0, 'walls': p0})

nml = """&dbns_input
  title = 'Lid-driven cavity, Re = {Re:g}, M = {M:g}, {nx}x{nx}, {flux}'
  gamma = 1.4
  Rgas = 1.0
  Prandtl = 0.72
  viscous = .true.
  mu_ref = {mu:.10g}
  flux_scheme = '{flux}'
  lowmach_fix = {fix}
  reconstruction = 'linear'
  gradient_scheme = 'gauss'
  slope_limiter = 'none'
  time_scheme = 'steady'
  pseudo_cfl = {cfl:g}
  local_dtau = .true.
  preconditioning = {pre}
  mach_floor = {M:g}
  max_steps = {maxit}
  steady_tolerance = {tol:g}
  monitor_interval = 500
  write_interval = 5000
/
"""
with open(os.path.join(a.case, 'dbns.nml'), 'w') as f:
    f.write(nml.format(Re=a.Re, M=a.M, nx=n, flux=a.flux, mu=1.0 / a.Re, fix='.true.' if a.lowmach_fix else '.false.',
                       cfl=a.cfl, pre='.false.' if a.no_precond else '.true.', maxit=a.maxit, tol=a.tol))
print('cavity written to %s: %d cells, M = %g, Re = %g' % (a.case, info['ncells'], a.M, a.Re))
