#!/usr/bin/env python3
"""
cavity_check.py - compares dbns lid-driven cavity results (Re = 100) with Ghia, Ghia & Shin (1982).

    python3 cavity_check.py <file.dat[:label]> ... [--png fig.png]

<file.dat> is a vtk/dbns_NNNNNN.dat of a uniform square mesh. Prints max |u - u_Ghia| along the vertical centreline
and max |v - v_Ghia| along the horizontal centreline (interior Ghia points), and the pressure range scaled by den U^2.
"""
import argparse
import numpy as np

GY = np.array([0, .0547, .0625, .0703, .1016, .1719, .2813, .4531, .5, .6172, .7344, .8516, .9531, .9609, .9688, .9766, 1])
GU = np.array([0, -.03717, -.04192, -.04775, -.06434, -.10150, -.15662, -.21090, -.20581, -.13641, .00332, .23151,
               .68717, .73722, .78871, .84123, 1])
GX = np.array([0, .0625, .0703, .0781, .0938, .1563, .2266, .2344, .5, .8047, .8594, .9063, .9453, .9531, .9609, .9688, 1])
GV = np.array([0, .09233, .10091, .10890, .12317, .16077, .17507, .17527, .05454, -.24533, -.22445, -.16914, -.10313,
               -.08864, -.07391, -.05906, 0])


def centrelines(fn):
    a = np.loadtxt(fn)
    n = int(round(np.sqrt(len(a))))
    order = np.lexsort((a[:, 0], a[:, 1]))          # y slowest, x fastest
    a = a[order]
    x = a[:n, 0]
    y = a[::n, 1]
    U = a[:, 4].reshape(n, n)
    V = a[:, 5].reshape(n, n)
    P = a[:, 7].reshape(n, n)
    D = a[:, 3].reshape(n, n)
    if n % 2 == 0:
        ucl = 0.5 * (U[:, n // 2 - 1] + U[:, n // 2])
        vcl = 0.5 * (V[n // 2 - 1, :] + V[n // 2, :])
    else:
        ucl, vcl = U[:, n // 2], V[n // 2, :]
    ucl = np.concatenate(([0.0], ucl, [1.0]))
    vcl = np.concatenate(([0.0], vcl, [0.0]))
    yy = np.concatenate(([0.0], y, [1.0]))
    xx = np.concatenate(([0.0], x, [1.0]))
    return xx, yy, ucl, vcl, P, D, n


ap = argparse.ArgumentParser()
ap.add_argument('files', nargs='+')
ap.add_argument('--png')
a = ap.parse_args()

res = []
for spec in a.files:
    fn, lab = (spec.split(':', 1) + [spec])[:2]
    xx, yy, ucl, vcl, P, D, n = centrelines(fn)
    eu = np.abs(np.interp(GY, yy, ucl) - GU)[1:-1].max()
    ev = np.abs(np.interp(GX, xx, vcl) - GV)[1:-1].max()
    dp = (P.max() - P.min()) / D.mean()
    drho = (D.max() - D.min()) / D.mean()
    print('%-28s n = %4d   max|u-Ghia| = %.4f   max|v-Ghia| = %.4f   (pmax-pmin)/(den U^2) = %.3f   drho/rho = %.2e'
          % (lab, n, eu, ev, dp, drho))
    res.append((lab, xx, yy, ucl, vcl))

if a.png:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    for lab, xx, yy, ucl, vcl in res:
        ax[0].plot(ucl, yy, label=lab)
        ax[1].plot(xx, vcl, label=lab)
    ax[0].plot(GU, GY, 'ko', mfc='none', label='Ghia et al.')
    ax[1].plot(GX, GV, 'ko', mfc='none', label='Ghia et al.')
    ax[0].set_xlabel('u'); ax[0].set_ylabel('y'); ax[0].set_title('u on x = 0.5')
    ax[1].set_xlabel('x'); ax[1].set_ylabel('v'); ax[1].set_title('v on y = 0.5')
    ax[0].legend(frameon=False, fontsize=8)
    fig.suptitle('Lid-driven cavity, Re = 100 (dbns)')
    fig.tight_layout()
    fig.savefig(a.png, dpi=120)
    print('written', a.png)
