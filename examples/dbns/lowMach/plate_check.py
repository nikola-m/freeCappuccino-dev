#!/usr/bin/env python3
"""
plate_check.py - skin friction of a dbns flat-plate solution (mkplate.py) against Blasius, Cf = 0.664/sqrt(Re_x).

    python3 plate_check.py <case> [file.dat] [--png cf.png]

Wall shear from the wall-adjacent cells, tau = mu u_P / y_P (rho = U = 1, Cf = 2 tau). Reports the mean and maximum
relative error for 0.1 <= x <= 0.9 (leading-edge singularity and outflow excluded) and the drag coefficient of one
side, Cd = integral of Cf dx, against the Blasius 1.328/sqrt(Re_L).
"""
import argparse, glob, os
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('case')
ap.add_argument('dat', nargs='?')
ap.add_argument('--png')
a = ap.parse_args()

info = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(a.case, 'case_info.txt'))}
Re = info['Re']
fn = a.dat or sorted(glob.glob(os.path.join(a.case, 'vtk', 'dbns_*.dat')))[-1]
d = np.loadtxt(fn)
ymin = d[:, 1].min()
w = d[np.abs(d[:, 1] - ymin) < 1e-12]
w = w[np.argsort(w[:, 0])]
x, yP, u = w[:, 0], w[:, 1], w[:, 4]
cf = 2.0 * (1.0 / Re) * u / yP
on = x > 0
xb, cfb = x[on], cf[on]
blas = 0.664 / np.sqrt(Re * xb)
m = (xb >= 0.1) & (xb <= 0.9)
err = (cfb[m] - blas[m]) / blas[m]
dx = np.diff(np.concatenate([[0.0], 0.5 * (xb[1:] + xb[:-1]), [1.0]]))
cd = np.sum(cfb * dx)
print('%s: Cf error (0.1 <= x <= 0.9): mean %+.2f %%, max |.| %.2f %%;  Cd(one side) = %.5f, Blasius %.5f (%+.2f %%)'
      % (fn, 100 * err.mean(), 100 * np.abs(err).max(), cd, 1.328 / np.sqrt(Re), 100 * (cd * np.sqrt(Re) / 1.328 - 1)))
if a.png:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.loglog(xb * Re, cfb, 'o', ms=3, label='dbns')
    ax.loglog(xb * Re, blas, '-', label='Blasius 0.664/sqrt(Re_x)')
    ax.set_xlabel('Re_x'); ax.set_ylabel('Cf'); ax.legend()
    fig.tight_layout(); fig.savefig(a.png, dpi=120)
    print('written', a.png)
