#!/usr/bin/env python3
"""
mksod.py - Sod shock tube case for dbns (one row of hexahedra, 2D/1D 'empty' side planes).

    python3 mksod.py [case_dir] [--nx 200]

Non-dimensional Sod problem (Sod, J. Comput. Phys. 27 (1978) 1-31): gamma = 1.4, Rgas = 1, so T = p/den
    left  (x < 0.5): den = 1,     u = 0, p = 1    -> T = 1
    right (x > 0.5): den = 0.125, u = 0, p = 0.1  -> T = 0.8
End time t = 0.2. Both tube ends are 'farfield' patches with the left/right states as free stream.
Writes polyMesh/, 0/U, 0/p, 0/T and one input file per Riemann solver: dbns-roe.nml, dbns-hllc.nml, dbns-ausm.nml.
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
from hexmesh import HexMesh, write_field_files

ap = argparse.ArgumentParser()
ap.add_argument('case', nargs='?', default='.')
ap.add_argument('--nx', type=int, default=200)
args = ap.parse_args()

nx, L, h = args.nx, 1.0, 1.0 / args.nx
xs = np.linspace(0.0, L, nx + 1)
pts = [(x, y, z) for z in (0.0, h) for y in (0.0, h) for x in xs]
nid = lambda i, j, k: i + (nx + 1) * (j + 2 * k)
hexes = [[nid(i, 0, 0), nid(i + 1, 0, 0), nid(i + 1, 1, 0), nid(i, 1, 0),
          nid(i, 0, 1), nid(i + 1, 0, 1), nid(i + 1, 1, 1), nid(i, 1, 1)] for i in range(nx)]

patches = [('left', 'farfield'), ('right', 'farfield'), ('sides', 'empty')]


def classify(c, n):
    if n[0] < -0.5:
        return 'left'
    if n[0] > 0.5:
        return 'right'
    return 'sides'


info = HexMesh(pts, hexes).write(args.case, patches, classify)

xc = 0.5 * (xs[:-1] + xs[1:])
left = xc < 0.5
p = np.where(left, 1.0, 0.1)
T = np.where(left, 1.0, 0.8)
write_field_files(args.case, patches, (0.0, 0.0, 0.0), p, T,
                  bU={'left': (0, 0, 0), 'right': (0, 0, 0)},
                  bp={'left': 1.0, 'right': 0.1},
                  bT={'left': 1.0, 'right': 0.8})

nml = """&dbns_input
  title = 'Sod shock tube, {flux}, nx = {nx}'
  gamma = 1.4
  Rgas = 1.0
  flux_scheme = '{flux}'
  reconstruction = 'linear'
  gradient_scheme = 'gauss'
  slope_limiter = '{lim}'
  time_scheme = 'rk3'
  cfl = 0.5
  t_end = 0.2
  monitor_interval = 20
  write_times = 0.1, 0.2
/
"""
for tag, flux in (('roe', 'roe'), ('hllc', 'hllc'), ('ausm', 'ausm+')):
    with open(os.path.join(args.case, 'dbns-%s.nml' % tag), 'w') as f:
        f.write(nml.format(flux=flux, nx=nx, lim='Barth-Jespersen'))
print('Sod case written to %s: %d cells, %d inner faces' % (args.case, info['ncells'], info['n_inner']))
