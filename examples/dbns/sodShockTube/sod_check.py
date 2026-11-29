#!/usr/bin/env python3
"""
sod_check.py - compare dbns results of the Sod problem with the exact Riemann solution.

    python3 sod_check.py <vtk/dbns_NNNNNN.dat[:label]> [more files ...]
                         [--png sod.png]

Prints L1 errors of density, velocity and pressure (cell average of |num - exact|) for every file and,
with --png, plots all of them over the exact solution.
Exact solution: Toro, Riemann Solvers and Numerical Methods for Fluid Dynamics, ch. 4 (Newton iteration for p*).
"""
import argparse, os
import numpy as np

G = 1.4


def exact_riemann(x, t, WL=(1.0, 0.0, 1.0), WR=(0.125, 0.0, 0.1), x0=0.5, g=G):
    dL, uL, pL = WL
    dR, uR, pR = WR
    cL, cR = np.sqrt(g * pL / dL), np.sqrt(g * pR / dR)

    def fk(p, dk, pk, ck):
        if p > pk:
            A, B = 2 / ((g + 1) * dk), (g - 1) / (g + 1) * pk
            f = (p - pk) * np.sqrt(A / (p + B))
            df = np.sqrt(A / (B + p)) * (1 - (p - pk) / (2 * (B + p)))
        else:
            f = 2 * ck / (g - 1) * ((p / pk) ** ((g - 1) / (2 * g)) - 1)
            df = 1 / (dk * ck) * (p / pk) ** (-(g + 1) / (2 * g))
        return f, df

    p = 0.5 * (pL + pR)
    for _ in range(100):
        f1, d1 = fk(p, dL, pL, cL)
        f2, d2 = fk(p, dR, pR, cR)
        dp = (f1 + f2 + uR - uL) / (d1 + d2)
        p = max(p - dp, 1e-12)
        if abs(dp) < 1e-14 * p:
            break
    ps = p
    us = 0.5 * (uL + uR) + 0.5 * (fk(ps, dR, pR, cR)[0] - fk(ps, dL, pL, cL)[0])

    out = np.zeros((len(x), 3))
    for i, xi in enumerate(x):
        s = (xi - x0) / t
        if s <= us:   # left of contact
            if ps > pL:  # left shock
                dsL = dL * ((ps / pL + (g - 1) / (g + 1)) / ((g - 1) / (g + 1) * ps / pL + 1))
                SL = uL - cL * np.sqrt((g + 1) / (2 * g) * ps / pL + (g - 1) / (2 * g))
                out[i] = (dL, uL, pL) if s < SL else (dsL, us, ps)
            else:        # left rarefaction
                dsL = dL * (ps / pL) ** (1 / g)
                csL = cL * (ps / pL) ** ((g - 1) / (2 * g))
                SHL, STL = uL - cL, us - csL
                if s < SHL:
                    out[i] = (dL, uL, pL)
                elif s > STL:
                    out[i] = (dsL, us, ps)
                else:
                    c = 2 / (g + 1) * (cL + (g - 1) / 2 * (uL - s))
                    u = 2 / (g + 1) * (cL + (g - 1) / 2 * uL + s)
                    d = dL * (c / cL) ** (2 / (g - 1))
                    out[i] = (d, u, pL * (c / cL) ** (2 * g / (g - 1)))
        else:         # right of contact
            if ps > pR:  # right shock
                dsR = dR * ((ps / pR + (g - 1) / (g + 1)) / ((g - 1) / (g + 1) * ps / pR + 1))
                SR = uR + cR * np.sqrt((g + 1) / (2 * g) * ps / pR + (g - 1) / (2 * g))
                out[i] = (dR, uR, pR) if s > SR else (dsR, us, ps)
            else:
                dsR = dR * (ps / pR) ** (1 / g)
                csR = cR * (ps / pR) ** ((g - 1) / (2 * g))
                SHR, STR = uR + cR, us + csR
                if s > SHR:
                    out[i] = (dR, uR, pR)
                elif s < STR:
                    out[i] = (dsR, us, ps)
                else:
                    c = 2 / (g + 1) * (cR - (g - 1) / 2 * (uR - s))
                    u = 2 / (g + 1) * (-cR + (g - 1) / 2 * uR + s)
                    d = dR * (c / cR) ** (2 / (g - 1))
                    out[i] = (d, u, pR * (c / cR) ** (2 * g / (g - 1)))
    return out, ps, us


def read_dat(fn):
    with open(fn) as f:
        t = float(f.readline().split()[3])
    a = np.loadtxt(fn, comments='#')
    a = a[np.argsort(a[:, 0])]
    return t, a


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+', help='dat files, optionally file:label')
    ap.add_argument('--png', default=None)
    args = ap.parse_args()

    runs = []
    for item in args.files:
        fn, _, lab = item.partition(':')
        t, a = read_dat(fn)
        ex, ps, us = exact_riemann(a[:, 0], t)
        err = np.mean(np.abs(a[:, [3, 4, 7]] - ex), axis=0)
        runs.append((lab or fn, t, a, err))
        print('%-28s t = %.4f  N = %4d  L1 err: den %.4e  u %.4e  p %.4e' % (lab or fn, t, len(a), *err))
    print('exact: p* = %.6f  u* = %.6f' % (ps, us))

    if args.png:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        xe = np.linspace(0, 1, 2001)
        ex, _, _ = exact_riemann(xe, runs[0][1])
        fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
        for k, (col, name) in enumerate(((3, 'density'), (4, 'velocity'), (7, 'pressure'))):
            ax[k].plot(xe, ex[:, k], 'k-', lw=1.2, label='exact')
            for (lab, t, a, err), mk in zip(runs, ('o', 's', '^', 'v', 'd')):
                ax[k].plot(a[:, 0], a[:, col], mk, ms=2.5, mfc='none', label=lab)
            ax[k].set_xlabel('x'); ax[k].set_title(name)
        ax[0].legend(fontsize=8)
        fig.suptitle('Sod shock tube, t = %.2f' % runs[0][1])
        fig.tight_layout()
        fig.savefig(args.png, dpi=130)
        print('plot written to', args.png)
