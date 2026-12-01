#!/usr/bin/env python3
"""
plot_agglomeration.py - the agglomerated multigrid levels of a dbns-fmg-fas run on a one-layer (2D) mesh.

    python3 plot_agglomeration.py <case> [file.vtu] [--levels 2 3 4] [--window x0 x1 y0 y1] [--png f.png]

Reads the 'agglomerate_L<l>' cell fields of a VTU file written by dbns-fmg-fas (mg_write_levels = T; default: the last
vtk/dbns_*.vtu) and draws, for the fine mesh and each requested level, the cells of the z = zmin plane coloured by the
agglomerate they belong to (agglomerate boundaries drawn in black).
"""
import argparse, glob, os, re
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('case')
ap.add_argument('vtu', nargs='?')
ap.add_argument('--levels', type=int, nargs='+', default=None)
ap.add_argument('--window', type=float, nargs=4, default=None, metavar=('X0', 'X1', 'Y0', 'Y1'))
ap.add_argument('--png', default='agglomeration.png')
a = ap.parse_args()

fn = a.vtu or sorted(glob.glob(os.path.join(a.case, 'vtk', 'dbns_*.vtu')))[-1]
txt = open(fn).read()
fields = {}
for m in re.finditer(r'<DataArray[^>]*Name="(agglomerate_L\d+)"[^>]*>(.*?)</DataArray>', txt, re.S):
    fields[int(m.group(1)[13:])] = np.array(m.group(2).split(), dtype=float).astype(int)
if not fields:
    raise SystemExit('no agglomerate_L<l> fields in %s (mg_write_levels = F or mg_levels = 1?)' % fn)
levels = a.levels or sorted(fields)

d = os.path.join(a.case, 'polyMesh')
P = np.loadtxt(os.path.join(d, 'points'))
faces = [[int(t) - 1 for t in l.split()[1:]] for l in open(os.path.join(d, 'faces')) if l.strip()]
own = np.loadtxt(os.path.join(d, 'owner'), dtype=int) - 1
nei = np.loadtxt(os.path.join(d, 'neighbour'), dtype=int) - 1
bnd = [l.split() for l in open(os.path.join(d, 'boundary')) if l.strip() and not l.startswith('#')]
emp = [b for b in bnd if b[1] == 'empty']
if not emp:
    raise SystemExit('no empty patch: not a one-layer 2D mesh')
nf, sf = int(emp[0][2]), int(emp[0][3])
zmin = P[:, 2].min()
poly = {}
for f in range(sf, sf + nf):
    pts = P[faces[f]]
    if np.all(np.abs(pts[:, 2] - zmin) < 1e-9 * max(1.0, np.abs(P).max())):
        poly[own[f]] = pts[:, :2]
cells = sorted(poly)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection

def agg_edges(ids):
    # inner faces between cells of different agglomerates, drawn as the edge in the z = zmin plane
    seg = []
    for f in range(len(nei)):
        i, j = own[f], nei[f]
        if ids is not None and ids[i] == ids[j]:
            continue
        pts = P[faces[f]]
        lo = pts[np.abs(pts[:, 2] - zmin) < 1e-12 + 1e-9 * np.abs(P).max()]
        if len(lo) == 2:
            seg.append(lo[:, :2])
    return seg

n = len(levels) + 1
fig, axs = plt.subplots(1, n, figsize=(4.2 * n, 4.2), squeeze=False)
cmap = plt.get_cmap('tab20')
for k, ax in enumerate(axs[0]):
    if k == 0:
        ids = None; title = 'level 1 (%d cells)' % len(cells)
        cols = ['0.92'] * len(cells)
    else:
        lv = levels[k - 1]; ids = fields[lv]
        title = 'level %d (%d agglomerates)' % (lv, len(np.unique(ids)))
        cols = [cmap((ids[c] * 2654435761 % 4294967296) % 20) for c in cells]
    ax.add_collection(PolyCollection([poly[c] for c in cells], facecolors=cols, edgecolors='none'))
    ax.add_collection(LineCollection(agg_edges(None), colors='0.6', linewidths=0.2))
    if ids is not None:
        ax.add_collection(LineCollection(agg_edges(ids), colors='k', linewidths=0.6))
    if a.window:
        ax.set_xlim(a.window[0], a.window[1]); ax.set_ylim(a.window[2], a.window[3])
    else:
        ax.autoscale_view()
    ax.set_aspect('equal'); ax.set_title(title, fontsize=10); ax.set_xticks([]); ax.set_yticks([])
fig.tight_layout(); fig.savefig(a.png, dpi=130)
print('written', a.png)
