#!/usr/bin/env python3
"""
ghia_check.py - compare the solution of a 2D lid-driven cavity at Re = 100 (unit square, lid on top, 'restart' file of the
solver and native polyMesh) with the centreline velocities of Ghia, Ghia & Shin (1982), on any mesh, also adapted ones.

  ghia_check.py <case dir> [<case dir> ...]

The cell centre is the mean of the points of the cell (exact for the rectangles of the meshes here), the velocity on
the centrelines is the linear interpolation between cell centres (scipy griddata). Prints the number of cells and the
maximum and the rms difference at the 15 tabulated points of the two centrelines.
"""
import sys, os, struct
import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator

GY = np.array([.0547, .0625, .0703, .1016, .1719, .2813, .4531, .5, .6172, .7344, .8516, .9531, .9609, .9688, .9766])
GU = np.array([-.03717, -.04192, -.04775, -.06434, -.10150, -.15662, -.21090, -.20581, -.13641, .00332, .23151,
               .68717, .73722, .78871, .84123])
GX = np.array([.0625, .0703, .0781, .0938, .1563, .2266, .2344, .5, .8047, .8594, .9063, .9453, .9531, .9609, .9688])
GV = np.array([.09233, .10091, .1089, .12317, .16077, .17507, .17527, .05454, -.24533, -.22445, -.16914, -.10313,
               -.08864, -.07391, -.05906])


def records(fn):
    b = open(fn, 'rb').read(); o = 0; out = []
    while o < len(b):
        n = struct.unpack('<i', b[o:o + 4])[0]; out.append(b[o + 4:o + 4 + n]); o += 8 + n
    return out


def load(case):
    pm = os.path.join(case, 'polyMesh')
    nn, nc, ni, nb, nf = [int(x) for x in open(os.path.join(pm, 'size')).read().split()]
    pts = np.loadtxt(os.path.join(pm, 'points'))
    faces = [list(map(int, l.split()))[1:] for l in open(os.path.join(pm, 'faces'))]
    own = np.loadtxt(os.path.join(pm, 'owner'), dtype=int)
    nbr = np.loadtxt(os.path.join(pm, 'neighbour'), dtype=int)
    cp = [set() for _ in range(nc)]
    for f, fn in enumerate(faces):
        cp[own[f] - 1].update(fn)
        if f < ni:
            cp[nbr[f] - 1].update(fn)
    xc = np.array([pts[np.array(sorted(s)) - 1].mean(axis=0) for s in cp])
    rec = records(os.path.join(case, 'restart'))
    kf = [k for k, r in enumerate(rec) if len(r) == 8 * nf][0]
    u = np.frombuffer(rec[kf + 1], dtype='<f8')[:nc]
    v = np.frombuffer(rec[kf + 2], dtype='<f8')[:nc]
    return xc, u, v


def check(case):
    xc, u, v = load(case)
    P = xc[:, :2]
    fu = LinearNDInterpolator(P, u, fill_value=np.nan)
    fv = LinearNDInterpolator(P, v, fill_value=np.nan)
    nu = NearestNDInterpolator(P, u)
    nv = NearestNDInterpolator(P, v)
    pu = np.array([fu(0.5, y) for y in GY]).ravel()
    pv = np.array([fv(x, 0.5) for x in GX]).ravel()
    pu = np.where(np.isnan(pu), [nu(0.5, y) for y in GY], pu)
    pv = np.where(np.isnan(pv), [nv(x, 0.5) for x in GX], pv)
    eu, ev = pu - GU, pv - GV
    e = np.concatenate([eu, ev])
    print('%-28s cells %6d   max |dU| %.4f  max |dV| %.4f   rms %.4f' % (case, len(u), abs(eu).max(), abs(ev).max(),
                                                                         np.sqrt((e ** 2).mean())))
    return len(u), abs(e).max()


if __name__ == '__main__':
    for c in sys.argv[1:]:
        check(c)
