#!/usr/bin/env python3
"""
plot_fields.py - contour plots of the dbns annulus results at the output times (layout of Volkov's figures).

    python3 plot_fields.py <case_dir> [--var den|p|Umag|Mach] [--png fields.png]

Reads <case>/vtk/dbns_*.dat (written by dbns at the 'write_times') and <case>/case_info.txt.
Pressure is shown in bar, velocity magnitude in m/s, density in kg/m^3, as in Volkov (2025).
"""
import argparse, glob, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri


def read_info(case):
    info = {}
    with open(os.path.join(case, 'case_info.txt')) as f:
        for line in f:
            t = line.split()
            for k in range(0, len(t) - 1, 2):
                try:
                    info[t[k]] = float(t[k + 1])
                except ValueError:
                    info[t[k]] = t[k + 1]
    return info


def read_dat(fn):
    with open(fn) as f:
        t = float(f.readline().split()[3])
    return t, np.loadtxt(fn, comments='#')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('--var', default='den', choices=['den', 'p', 'Umag', 'Mach'])
    ap.add_argument('--png', default=None)
    ap.add_argument('--max', type=int, default=8, help='max number of panels')
    a = ap.parse_args()

    info = read_info(a.case)
    Ri, Ro = info['Ri'], info['Ro']
    files = sorted(glob.glob(os.path.join(a.case, 'vtk', 'dbns_*.dat')))
    data = [read_dat(f) for f in files]
    data = [d for d in data if d[0] > 0][:a.max]
    if not data:
        raise SystemExit('no output files with t > 0')

    xy = data[0][1][:, :2]
    tri = mtri.Triangulation(xy[:, 0], xy[:, 1])
    xm = xy[tri.triangles].mean(axis=1)
    rm = np.hypot(xm[:, 0], xm[:, 1])
    tri.set_mask((rm < Ri + 0.2 * (Ro - Ri) / 100) | (rm > Ro))

    lab = {'den': r'$\rho$, kg/m$^3$', 'p': 'p, bar', 'Umag': '|U|, m/s', 'Mach': 'Mach'}[a.var]
    ncol = 4
    nrow = (len(data) + ncol - 1) // ncol
    fig, axs = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 3.5 * nrow), squeeze=False)
    for k, (t, d) in enumerate(data):
        ax = axs[k // ncol][k % ncol]
        if a.var == 'den':
            f = d[:, 3]
        elif a.var == 'p':
            f = d[:, 7] / 1e5
        elif a.var == 'Umag':
            f = np.sqrt(d[:, 4] ** 2 + d[:, 5] ** 2)
        else:
            f = d[:, 9]
        cs = ax.tricontourf(tri, f, levels=40, cmap='jet')
        ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlim(0, Ro); ax.set_ylim(0, Ro)
        ax.set_title('t = %.4f ms' % (t * 1e3), fontsize=9)
        fig.colorbar(cs, ax=ax, orientation='horizontal', fraction=0.05, pad=0.03, label=lab)
    for k in range(len(data), nrow * ncol):
        axs[k // ncol][k % ncol].axis('off')
    fig.suptitle('dbns: option %s (M0 = %.1f), %s' % (info['option'], info['M0'], a.var))
    fig.tight_layout()
    out = a.png or os.path.join(a.case, 'fields_%s.png' % a.var)
    fig.savefig(out, dpi=110)
    print('written', out)
