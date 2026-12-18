#!/usr/bin/env python3
"""
mktube.py - air / helium shock tube (1D, one row of hexahedra).

    python3 mktube.py [case_dir] [--nx 400] [--pL 2e5] [--pR 1e5] [--T 300] [--tend 3e-4]

Left half (x < 0.5): air (alpha = 0) at pL, right half: helium (alpha = 1) at pR, both at rest at the temperature T.
The Riemann problem has a shock running into the helium, a contact (material interface) and a rarefaction in the air.
'check_tube.py' compares the result with the exact solution of the Riemann problem for two perfect gases with
different gamma (Toro, ch. 4, with A_K, B_K of each gas). Both ends are 'transmissive'.
Writes polyMesh/, 0/U, 0/p, 0/T, 0/alpha and dbmf-<tag>.nml.
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
from hexmesh import HexMesh, write_field_files

ap = argparse.ArgumentParser()
ap.add_argument('case', nargs='?', default='.')
ap.add_argument('--nx', type=int, default=400)
ap.add_argument('--pL', type=float, default=2.0e5)
ap.add_argument('--pR', type=float, default=1.0e5)
ap.add_argument('--T', type=float, default=300.0)
ap.add_argument('--tend', type=float, default=3.0e-4)
args = ap.parse_args()

nx, L, h = args.nx, 1.0, 1.0 / args.nx
xs = np.linspace(0.0, L, nx + 1)
pts = [(x, y, z) for z in (0.0, h) for y in (0.0, h) for x in xs]
nid = lambda i, j, k: i + (nx + 1) * (j + 2 * k)
hexes = [[nid(i, 0, 0), nid(i + 1, 0, 0), nid(i + 1, 1, 0), nid(i, 1, 0),
          nid(i, 0, 1), nid(i + 1, 0, 1), nid(i + 1, 1, 1), nid(i, 1, 1)] for i in range(nx)]
patches = [('left', 'transmissive'), ('right', 'transmissive'), ('sides', 'empty')]


def classify(c, n):
    if n[0] < -0.5:
        return 'left'
    if n[0] > 0.5:
        return 'right'
    return 'sides'


info = HexMesh(pts, hexes).write(args.case, patches, classify)
xc = 0.5 * (xs[:-1] + xs[1:])
left = xc < 0.5
write_field_files(args.case, patches, (0.0, 0.0, 0.0), np.where(left, args.pL, args.pR), args.T)
with open(os.path.join(args.case, '0', 'alpha'), 'w') as f:
    f.write('internalField\n  nonuniform\n')
    for a in np.where(left, 0.0, 1.0):
        f.write('%.1f\n' % a)
    f.write('boundaryField\n')
    for name, _ in patches:
        f.write('%s\n  Neumann\n    zeroGradient\n' % name)

nml = """&dbmf_input
  title = 'air/helium shock tube, {tag}, nx = {nx}'
  flux_scheme = '{flux}'
  reconstruction = '{rec}'
  gradient_scheme = 'gauss'
  slope_limiter = '{lim}'
  interface_sharpening = '{sharp}'
  time_scheme = 'rk3'
  cfl = 0.4
  t_end = {tend}
  monitor_interval = 50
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
print('air/helium shock tube written to %s: %d cells' % (args.case, info['ncells']))
