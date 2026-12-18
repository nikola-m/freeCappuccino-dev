#!/usr/bin/env python3
"""
check_contact.py - pressure/velocity equilibrium and interface width of the advected helium slab.

    python3 check_contact.py vtk/dbmf_002239.dat [--p 1e5] [--u 100] [--png file.png]

The .dat file (x y z den u v w p T alpha Y) comes from dbmf. Prints max |p-p0|/p0, max |u-u0|/u0, the temperature
deviation, the extremes of alpha and Y, the number of cells of the two interfaces with 0.01 < alpha < 0.99, and the
L1 error of alpha against the exactly translated slab (cell averages of the exact slab).
"""
import argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('dat')
ap.add_argument('--p', type=float, default=1.0e5)
ap.add_argument('--u', type=float, default=100.0)
ap.add_argument('--T', type=float, default=300.0)
ap.add_argument('--png', default=None)
args = ap.parse_args()

t = None
with open(args.dat) as f:
    first = f.readline()
    t = float(first.split('=')[1].split()[0])
d = np.loadtxt(args.dat)
x, rho, u, p, T, a, Y = d[:, 0], d[:, 3], d[:, 4], d[:, 7], d[:, 8], d[:, 9], d[:, 10]
nx = len(x)
h = 1.0 / nx
shift = args.u * t
lo, hi = 0.2 + shift, 0.4 + shift
xl, xr = x - 0.5 * h, x + 0.5 * h
exact = np.clip((np.minimum(xr, hi) - np.maximum(xl, lo)) / h, 0.0, 1.0)

print('t = %.6g   cells = %d   slab at [%.4f, %.4f]' % (t, nx, lo, hi))
print('max |p-p0|/p0     = %.3e' % np.max(np.abs(p - args.p) / args.p))
print('max |u-u0|/u0     = %.3e' % np.max(np.abs(u - args.u) / args.u))
print('max |T-T0|/T0     = %.3e' % np.max(np.abs(T - args.T) / args.T))
print('alpha in [%.4f, %.4f],  Y in [%.4f, %.4f]' % (a.min(), a.max(), Y.min(), Y.max()))
print('interface cells (0.01<alpha<0.99) = %d' % np.sum((a > 0.01) & (a < 0.99)))
print('L1(alpha) error   = %.4e' % (np.sum(np.abs(a - exact)) * h))

if args.png:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(7, 7), sharex=True)
    ax[0].plot(x, exact, 'k-', lw=0.8, label='exact')
    ax[0].plot(x, a, 'r.-', ms=3, label='alpha')
    ax[0].legend(); ax[0].set_ylabel('alpha')
    ax[1].plot(x, rho, 'b.-', ms=3); ax[1].set_ylabel('density')
    ax[2].plot(x, (p - args.p) / args.p, 'g.-', ms=3, label='(p-p0)/p0')
    ax[2].plot(x, (u - args.u) / args.u, 'm.-', ms=3, label='(u-u0)/u0')
    ax[2].legend(); ax[2].set_xlabel('x')
    fig.tight_layout(); fig.savefig(args.png, dpi=110)
