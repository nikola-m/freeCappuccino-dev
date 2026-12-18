#!/usr/bin/env python3
"""
mkcontact.py - advection of a helium slab in air at uniform pressure and velocity (1D, one row of hexahedra).

    python3 mkcontact.py [case_dir] [--nx 200] [--u 100] [--p 1e5] [--T 300] [--tend 0.004]

The test of the quasi-conservative multifluid scheme: p and u are uniform, the composition jumps (helium for
0.2 < x < 0.4, air elsewhere). An exact scheme keeps p and u uniform; a scheme that advects the mixture gamma
conservatively (or reconstructs conservative variables) produces O(1) pressure and velocity oscillations at the interface
(Karni 1994; Abgrall 1996). 'check_contact.py' reports max |p - p0|/p0 and max |u - u0|/u0 of the result.
Writes polyMesh/, 0/U, 0/p, 0/T, 0/alpha and dbmf-<tag>.nml for several option sets.
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
from hexmesh import HexMesh, write_field_files

ap = argparse.ArgumentParser()
ap.add_argument('case', nargs='?', default='.')
ap.add_argument('--nx', type=int, default=200)
ap.add_argument('--u', type=float, default=100.0)
ap.add_argument('--p', type=float, default=1.0e5)
ap.add_argument('--T', type=float, default=300.0)
ap.add_argument('--tend', type=float, default=0.004)
args = ap.parse_args()

nx, L, h = args.nx, 1.0, 1.0 / args.nx
xs = np.linspace(0.0, L, nx + 1)
pts = [(x, y, z) for z in (0.0, h) for y in (0.0, h) for x in xs]
nid = lambda i, j, k: i + (nx + 1) * (j + 2 * k)
hexes = [[nid(i, 0, 0), nid(i + 1, 0, 0), nid(i + 1, 1, 0), nid(i, 1, 0),
          nid(i, 0, 1), nid(i + 1, 0, 1), nid(i + 1, 1, 1), nid(i, 1, 1)] for i in range(nx)]

patches = [('left', 'inlet'), ('right', 'transmissive'), ('sides', 'empty')]


def classify(c, n):
    if n[0] < -0.5:
        return 'left'
    if n[0] > 0.5:
        return 'right'
    return 'sides'


info = HexMesh(pts, hexes).write(args.case, patches, classify)

xc = 0.5 * (xs[:-1] + xs[1:])
alpha = np.where((xc > 0.2) & (xc < 0.4), 1.0, 0.0)
write_field_files(args.case, patches, (args.u, 0.0, 0.0), args.p, args.T,
                  bU={'left': (args.u, 0, 0)}, bp={'left': args.p}, bT={'left': args.T})
# 0/alpha: same format as the scalar fields (internal list, left patch Dirichlet = air)
with open(os.path.join(args.case, '0', 'alpha'), 'w') as f:
    f.write('internalField\n  nonuniform\n')
    for a in alpha:
        f.write('%.16g\n' % a)
    f.write('boundaryField\n')
    for name, _ in patches:
        f.write('%s\n' % name)
        if name == 'left':
            f.write('  Dirichlet\n    uniform\n      0.0\n')
        else:
            f.write('  Neumann\n    zeroGradient\n')

nml = """&dbmf_input
  title = 'helium slab advection, {tag}, nx = {nx}'
  flux_scheme = '{flux}'
  reconstruction = '{rec}'
  gradient_scheme = 'gauss'
  slope_limiter = '{lim}'
  interface_sharpening = '{sharp}'
  time_scheme = 'rk3'
  cfl = 0.4
  t_end = {tend}
  monitor_interval = 10
  write_times = {tend}
/
"""
opts = {'hllc': ('hllc', 'linear', 'Barth-Jespersen', 'none'),
        'hllc-venkat': ('hllc', 'linear', 'Venkatakrishnan', 'none'),
        'hllc-thinc': ('hllc', 'linear', 'Barth-Jespersen', 'thinc'),
        'hllc-first': ('hllc', 'constant', 'none', 'none'),
        'rusanov': ('rusanov', 'linear', 'Barth-Jespersen', 'none')}
for tag, (flux, rec, lim, sharp) in opts.items():
    with open(os.path.join(args.case, 'dbmf-%s.nml' % tag), 'w') as f:
        f.write(nml.format(tag=tag, nx=nx, flux=flux, rec=rec, lim=lim, sharp=sharp, tend=args.tend))
print('contact advection case written to %s: %d cells' % (args.case, info['ncells']))
