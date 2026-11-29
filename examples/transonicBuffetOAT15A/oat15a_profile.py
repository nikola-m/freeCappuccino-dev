#!/usr/bin/env python3
"""
oat15a_profile.py - surface of the OAT15A-type supercritical airfoil for the buffet example.

The ONERA OAT15A coordinates are distributed by ONERA / the AIAA Drag Prediction Workshop (zip with an IGES file) and are not
part of this repository.  Two sources are supported:

  1. a coordinate file given by the user ('--coords OAT15A.dat'): two columns x/c y/c in Selig order (upper trailing edge ->
     leading edge -> lower trailing edge) or the reverse; blank / text lines are skipped.  Use this for the real OAT15A.
  2. the built-in STAND-IN: a smooth supercritical-type section (CST, Kulfan, order 7) fitted to a hand-made table of a
     12.3 % thick section with a flat upper surface and aft camber.  It is NOT the ONERA OAT15A: it has the same thickness
     and the same kind of flat-roof / aft-loaded shape, but shock position, onset angle of attack and buffet frequency
     of the real airfoil are not reproduced by it.  Everything written by the example says so.

Both are closed with a SHARP trailing edge (the real OAT15A has a 0.5 % blunt base; the C-grid generator needs a sharp edge).
"""
import numpy as np

# hand-made supercritical-type table (x/c, y_upper, y_lower), sharp trailing edge, thickness scaled afterwards
_TAB = np.array([
    [0.0000, 0.0000, 0.0000], [0.0050, 0.0105, -0.0098], [0.0125, 0.0165, -0.0150], [0.0250, 0.0225, -0.0200],
    [0.0500, 0.0305, -0.0262], [0.1000, 0.0410, -0.0335], [0.2000, 0.0525, -0.0405], [0.3000, 0.0585, -0.0430],
    [0.4000, 0.0605, -0.0425], [0.5000, 0.0600, -0.0395], [0.6000, 0.0570, -0.0340], [0.7000, 0.0510, -0.0275],
    [0.8000, 0.0415, -0.0205], [0.9000, 0.0275, -0.0120], [0.9500, 0.0185, -0.0075], [1.0000, 0.0000, 0.0000]])


def _bern(n, x):
    from math import comb
    return np.array([comb(n, i) * x**i * (1 - x)**(n - i) for i in range(n + 1)]).T


def _cst_fit(x, y, order=7):
    cls = np.sqrt(np.clip(x, 1e-12, 1)) * (1 - x)
    B = _bern(order, x) * cls[:, None]
    m = (x > 0) & (x < 1)
    c, *_ = np.linalg.lstsq(B[m], y[m], rcond=None)
    return c


def _cst_eval(c, x):
    x = np.clip(x, 0.0, 1.0)
    return np.sqrt(x) * (1 - x) * (_bern(len(c) - 1, x) @ c)


def standin(thickness=0.123, camber=0.0):
    x = _TAB[:, 0]
    cu, cl = _cst_fit(x, _TAB[:, 1]), _cst_fit(x, _TAB[:, 2])
    xx = np.linspace(0, 1, 2001)
    t = _cst_eval(cu, xx) - _cst_eval(cl, xx)
    s = thickness / t.max()
    # extra aft-loaded camber line  m(x) = camber * 6.75 x^2 (1 - x)  (maximum 'camber' at x = 2/3) added to both surfaces
    m = lambda xq: camber * 6.75 * np.clip(xq, 0, 1) ** 2 * (1 - np.clip(xq, 0, 1))
    return (lambda xq: s * _cst_eval(cu, xq) + m(xq)), (lambda xq: s * _cst_eval(cl, xq) + m(xq))


def from_file(path):
    rows = []
    for ln in open(path):
        p = ln.replace(',', ' ').split()
        try:
            rows.append((float(p[0]), float(p[1])))
        except (ValueError, IndexError):
            continue
    P = np.array(rows)
    i = int(np.argmin(P[:, 0]))               # leading edge splits the two branches
    br1, br2 = P[:i + 1], P[i:]
    up, lo = (br1, br2) if br1[:, 1].mean() > br2[:, 1].mean() else (br2, br1)
    up = up[np.argsort(up[:, 0])]; lo = lo[np.argsort(lo[:, 0])]
    c = max(up[:, 0].max(), lo[:, 0].max()); le = min(up[:, 0].min(), lo[:, 0].min())
    up = (up - [le, 0]) / (c - le); lo = (lo - [le, 0]) / (c - le)
    from scipy.interpolate import PchipInterpolator
    # parametrise by sqrt(x) to resolve the leading-edge radius
    fu = PchipInterpolator(np.sqrt(np.clip(up[:, 0], 0, 1)), up[:, 1])
    fl = PchipInterpolator(np.sqrt(np.clip(lo[:, 0], 0, 1)), lo[:, 1])
    te = 0.5 * (fu(1.0) + fl(1.0))
    # sharp closure: remove the base linearly over the whole chord
    return (lambda xq: fu(np.sqrt(np.clip(xq, 0, 1))) - te * np.clip(xq, 0, 1) - (fu(1.0) - fl(1.0)) * 0.5 * np.clip(xq, 0, 1)), \
           (lambda xq: fl(np.sqrt(np.clip(xq, 0, 1))) - te * np.clip(xq, 0, 1) + (fu(1.0) - fl(1.0)) * 0.5 * np.clip(xq, 0, 1))


def surface_nodes(x, upper_flag, fu, fl):
    """y on the nodes: x given in ring order, upper_flag True for the upper surface."""
    return np.where(upper_flag, fu(x), fl(x))


if __name__ == '__main__':
    import sys
    fu, fl = from_file(sys.argv[1]) if len(sys.argv) > 1 else standin()
    xx = np.linspace(0, 1, 11)
    print('thickness max %.4f at x = %.3f' % ((fu(np.linspace(0, 1, 2001)) - fl(np.linspace(0, 1, 2001))).max(),
          np.linspace(0, 1, 2001)[np.argmax(fu(np.linspace(0, 1, 2001)) - fl(np.linspace(0, 1, 2001)))]))
    for x in xx:
        print('%.2f %.5f %.5f' % (x, fu(x), fl(x)))
