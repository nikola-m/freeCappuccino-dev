#!/usr/bin/env python3
"""
check_tube.py - L1 errors of the air/helium shock tube against the exact Riemann solution.

    python3 check_tube.py vtk/dbmf_000xxx.dat:label [more.dat:label ...] [--pL 2e5 --pR 1e5 --T 300] [--png file.png]

Exact solution: Riemann problem for two perfect gases with different gamma (left: air, gamma 1.4, R 287.058;
right: helium, gamma 1.6667, R 2077.1) following Toro, 'Riemann solvers and numerical methods for fluid dynamics', ch. 4
(pressure function with A_K = 2/((gamma_K+1) den_K), B_K = (gamma_K-1)/(gamma_K+1) p_K, Newton iteration, sampling).
Prints L1 errors of density, velocity and pressure and the exact p*, u*.
"""
import argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('files', nargs='+')
ap.add_argument('--pL', type=float, default=2.0e5)
ap.add_argument('--pR', type=float, default=1.0e5)
ap.add_argument('--T', type=float, default=300.0)
ap.add_argument('--gL', type=float, default=1.4)
ap.add_argument('--gR', type=float, default=1.6667)
ap.add_argument('--RL', type=float, default=287.058)
ap.add_argument('--RR', type=float, default=2077.1)
ap.add_argument('--png', default=None)
args = ap.parse_args()

gL, gR = args.gL, args.gR
rL, rR = args.pL / (args.RL * args.T), args.pR / (args.RR * args.T)
pL, pR = args.pL, args.pR
cL, cR = np.sqrt(gL * pL / rL), np.sqrt(gR * pR / rR)


def fK(p, rk, pk, gk, ck):
    if p > pk:
        A, B = 2.0 / ((gk + 1) * rk), (gk - 1) / (gk + 1) * pk
        f = (p - pk) * np.sqrt(A / (p + B))
        df = np.sqrt(A / (B + p)) * (1 - 0.5 * (p - pk) / (B + p))
    else:
        f = 2 * ck / (gk - 1) * ((p / pk) ** ((gk - 1) / (2 * gk)) - 1)
        df = (1 / (rk * ck)) * (p / pk) ** (-(gk + 1) / (2 * gk))
    return f, df


ps = 0.5 * (pL + pR)
for _ in range(100):
    fl, dfl = fK(ps, rL, pL, gL, cL)
    fr, dfr = fK(ps, rR, pR, gR, cR)
    dp = (fl + fr) / (dfl + dfr)
    ps -= dp
    if abs(dp) < 1e-12 * ps:
        break
us = 0.5 * (fr - fl)


def exact(xi):
    """state (rho, u, p, alpha) at the similarity coordinate xi = (x-x0)/t; gas at rest on both sides."""
    if xi <= us:                       # left of the contact: air
        if ps > pL:                    # left shock
            SL = -cL * np.sqrt((gL + 1) / (2 * gL) * ps / pL + (gL - 1) / (2 * gL))
            if xi < SL:
                return rL, 0.0, pL, 0.0
            return rL * (ps / pL + (gL - 1) / (gL + 1)) / ((gL - 1) / (gL + 1) * ps / pL + 1), us, ps, 0.0
        cs = cL * (ps / pL) ** ((gL - 1) / (2 * gL))
        if xi < -cL:                   # left rarefaction
            return rL, 0.0, pL, 0.0
        if xi > us - cs:
            return rL * (ps / pL) ** (1 / gL), us, ps, 0.0
        c = 2 / (gL + 1) * (cL - (gL - 1) / 2 * xi)
        return rL * (c / cL) ** (2 / (gL - 1)), 2 / (gL + 1) * (cL + xi), pL * (c / cL) ** (2 * gL / (gL - 1)), 0.0
    if ps > pR:                        # right of the contact: helium, right shock
        SR = cR * np.sqrt((gR + 1) / (2 * gR) * ps / pR + (gR - 1) / (2 * gR))
        if xi > SR:
            return rR, 0.0, pR, 1.0
        return rR * (ps / pR + (gR - 1) / (gR + 1)) / ((gR - 1) / (gR + 1) * ps / pR + 1), us, ps, 1.0
    cs = cR * (ps / pR) ** ((gR - 1) / (2 * gR))
    if xi > cR:                        # right rarefaction
        return rR, 0.0, pR, 1.0
    if xi < us + cs:
        return rR * (ps / pR) ** (1 / gR), us, ps, 1.0
    c = 2 / (gR + 1) * (cR + (gR - 1) / 2 * xi)
    return rR * (c / cR) ** (2 / (gR - 1)), 2 / (gR + 1) * (-cR + xi), pR * (c / cR) ** (2 * gR / (gR - 1)), 1.0


print('exact: p* = %.6g Pa, u* = %.6g m/s' % (ps, us))
results = []
for spec in args.files:
    fn, _, label = spec.partition(':')
    label = label or fn
    with open(fn) as f:
        t = float(f.readline().split('=')[1].split()[0])
    d = np.loadtxt(fn)
    x, rho, u, p, a = d[:, 0], d[:, 3], d[:, 4], d[:, 7], d[:, 9]
    h = 1.0 / len(x)
    ex = np.array([exact((xi - 0.5) / t) for xi in x])
    e_rho = np.sum(np.abs(rho - ex[:, 0])) / np.sum(np.abs(ex[:, 0]))
    e_u = np.sum(np.abs(u - ex[:, 1])) / np.sum(np.abs(ex[:, 1]))
    e_p = np.sum(np.abs(p - ex[:, 2])) / np.sum(np.abs(ex[:, 2]))
    print('%-10s t = %.4g   L1 (relative): den %.3e   u %.3e   p %.3e' % (label, t, e_rho, e_u, e_p))
    results.append((label, x, rho, u, p, a, ex))

if args.png:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(4, 1, figsize=(7, 9), sharex=True)
    for k, (name, idx) in enumerate((('density', 2), ('u', 3), ('p', 4), ('alpha', 5))):
        for label, x, rho, u, p, a, ex in results:
            y = {2: rho, 3: u, 4: p, 5: a}[idx]
            ax[k].plot(x, y, '.', ms=3, label=label)
        ax[k].plot(results[0][1], results[0][6][:, {2: 0, 3: 1, 4: 2, 5: 3}[idx]], 'k-', lw=0.8, label='exact')
        ax[k].set_ylabel(name)
    ax[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(args.png, dpi=110)
