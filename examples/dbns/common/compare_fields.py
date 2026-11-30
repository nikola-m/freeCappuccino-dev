#!/usr/bin/env python3
"""
compare_fields.py - differences between two dbns cell-data files (vtk/dbns_NNNNNN.dat) on the same mesh.

    python3 compare_fields.py <reference.dat> <file.dat> [more files ...] [--uref 1.0]

Prints, for every file, the time and the RMS and max differences of u, v (scaled by --uref) and of
p - mean(p) (scaled by den U^2) with respect to the reference file.
"""
import argparse
import numpy as np


def load(fn):
    with open(fn) as f:
        t = float(f.readline().split('=')[1].split()[0])
    a = np.loadtxt(fn)
    o = np.lexsort((a[:, 0], a[:, 1], a[:, 2]))
    return t, a[o]


ap = argparse.ArgumentParser()
ap.add_argument('ref')
ap.add_argument('files', nargs='+')
ap.add_argument('--uref', type=float, default=1.0)
a = ap.parse_args()

tr, r = load(a.ref)
q = r[:, 3].mean() * a.uref ** 2
print('reference %s  t = %.6g' % (a.ref, tr))
for fn in a.files:
    t, d = load(fn)
    du = np.hypot(d[:, 4] - r[:, 4], d[:, 5] - r[:, 5]) / a.uref
    dp = ((d[:, 7] - d[:, 7].mean()) - (r[:, 7] - r[:, 7].mean())) / q
    print('%-34s t = %-8.4g  |dU| rms %.3e  max %.3e   dp rms %.3e  max %.3e'
          % (fn, t, np.sqrt((du ** 2).mean()), du.max(), np.sqrt((dp ** 2).mean()), np.abs(dp).max()))
