#!/usr/bin/env python3
"""
plot_bubble.py - pictures of the shock / helium bubble interaction from the ASCII output of dbmf.

    python3 plot_bubble.py vtk/dbmf_000254.dat vtk/dbmf_000542.dat ... [--png bubble.png] [--field schlieren|density|alpha|p]

Reads the cell-centre files (x y z den u v w p T alpha Y) of a case made with mkbubble.py (structured hexahedra), takes the
plane z = smallest z (2D case: the only plane; 3D: the symmetry plane z = 0), mirrors it about the axis y = 0 and draws
numerical schlieren (exp(-k |grad den|/max), as in the experiments), or the chosen field, with the contour
alpha = 0.5 of the helium bubble. One panel per file, stacked.
"""
import argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('files', nargs='+')
ap.add_argument('--png', default='bubble.png')
ap.add_argument('--field', default='schlieren', choices=('schlieren', 'density', 'alpha', 'p'))
ap.add_argument('--xlim', type=float, nargs=2, default=None)
args = ap.parse_args()

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

fig, axes = plt.subplots(len(args.files), 1, figsize=(10, 2.3 * len(args.files)), squeeze=False)
for ax, fn in zip(axes[:, 0], args.files):
    with open(fn) as f:
        t = float(f.readline().split('=')[1].split()[0])
    d = np.loadtxt(fn)
    z0 = d[:, 2].min()
    d = d[np.isclose(d[:, 2], z0)]
    xs, ys = np.unique(np.round(d[:, 0], 12)), np.unique(np.round(d[:, 1], 12))
    nx, ny = len(xs), len(ys)
    ix = np.searchsorted(xs, np.round(d[:, 0], 12))
    iy = np.searchsorted(ys, np.round(d[:, 1], 12))
    F = {}
    for name, col in (('density', 3), ('p', 7), ('alpha', 9)):
        a = np.zeros((ny, nx))
        a[iy, ix] = d[:, col]
        F[name] = a
    gy, gx = np.gradient(F['density'], ys, xs)
    g = np.hypot(gx, gy)
    F['schlieren'] = np.exp(-12.0 * g / g.max())
    for k in F:                        # mirror about y = 0
        F[k] = np.vstack([F[k][::-1], F[k]])
    Y = np.concatenate([-ys[::-1], ys])
    cmap = 'gray' if args.field == 'schlieren' else 'viridis'
    ax.pcolormesh(xs, Y, F[args.field], cmap=cmap, shading='nearest', rasterized=True)
    ax.contour(xs, Y, F['alpha'], levels=[0.5], colors='r', linewidths=0.8)
    ax.set_aspect('equal')
    ax.set_title('t = %.1f us' % (t * 1e6), fontsize=8, loc='left')
    if args.xlim:
        ax.set_xlim(*args.xlim)
fig.tight_layout()
fig.savefig(args.png, dpi=110)
print('written', args.png)
