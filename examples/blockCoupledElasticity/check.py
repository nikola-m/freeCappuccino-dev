#!/usr/bin/env python3
"""
check.py - compares the results of the 'elasticity' application with the closed-form solutions.

    python3 check.py patch      CASE...      patch test: max |u - u_exact| / max |u_exact| from the log file 'log'
    python3 check.py cantilever CASE...      tip deflection against D = P L^3 / (3 E/(1-nu^2) I) = 0.01456 m (Cardiff et al. Eq. 25)
    python3 check.py column     CASE...      u_z = rho g/(2mu+lambda) (z^2/2 - H z), lateral displacement = 0
    python3 check.py cylinder   CASE...      Lame solution: u_r, sigma_r, sigma_theta, sigma_z = nu (sigma_r + sigma_theta)

Every CASE directory must contain 'log' (stdout of the run) and vtk/elasticity.dat (and sample_right.dat for the cantilever).
With several cases the observed order of convergence between consecutive cases is printed (ordered as given, coarse to fine,
using 1/h ~ cells^(1/2) (cantilever, cylinder: one mesh direction pair) or ~ cells (the 2 x 2 x nz column).
Exit status 1 if a patch test is not passed (error > 1e-8) - used by run_validation.sh.
"""
import re, sys
import numpy as np

E, NU = 200.0e9, 0.3
MU = E / (2 * (1 + NU))
LAM = NU * E / ((1 + NU) * (1 - 2 * NU))


def log_value(case, key):
    for line in open('%s/log' % case):
        if key in line:
            return line
    raise RuntimeError('%s: "%s" not found in log' % (case, key))


def iterations(case):
    return int(re.search(r'iterations = *(\d+)', log_value(case, 'iterations =')).group(1))


def ncells(case):
    return int(open('%s/polyMesh/size' % case).read().split()[1])


def order(h, e):
    return ['   -  '] + ['%5.2f' % (np.log(e[i - 1] / e[i]) / np.log(h[i] / h[i - 1])) if e[i] > 0 and e[i - 1] > 0 else '   -  '
                          for i in range(1, len(e))]


def patch(cases):
    ok = True
    print('%-22s %8s %6s %14s %14s' % ('case', 'cells', 'its', 'max|u-ue|/max', 'max|s-se|/max'))
    for c in cases:
        eu = float(re.search(r'= *([0-9.E+-]+)\s*$', log_value(c, 'max |u - u_exact|')).group(1))
        es = float(re.search(r'= *([0-9.E+-]+)\s*$', log_value(c, 'max |sigma - sigma_exact|')).group(1))
        flag = 'PASS' if max(eu, es) < 1e-8 else 'FAIL'
        ok = ok and flag == 'PASS'
        print('%-22s %8d %6d %14.3e %14.3e  %s' % (c, ncells(c), iterations(c), eu, es, flag))
    return ok


def cantilever(cases):
    P, L, h = 0.1e6, 2.0, 0.1
    exact = P * L ** 3 / (3.0 * E / (1 - NU ** 2) * h ** 3 / 12.0)
    print('analytical tip deflection %.6f m' % exact)
    hh, ee = [], []
    rows = []
    for c in cases:
        d = np.loadtxt('%s/sample_right.dat' % c)
        tip = d[:, 4].mean()
        hh.append(np.sqrt(ncells(c))); ee.append(abs(tip - exact) / exact)
        rows.append((c, ncells(c), iterations(c), tip))
    for r, e, o in zip(rows, ee, order(hh, ee)):
        print('%-22s %8d cells  its %5d  tip %.6f m  error %8.4f %%  order %s' % (r[0], r[1], r[2], r[3], 100 * e, o))


def column(cases):
    H, rho_g = 1.0, 7850.0 * 9.81
    M = 2 * MU + LAM
    hh, ee = [], []
    for c in cases:
        d = np.loadtxt('%s/vtk/elasticity.dat' % c)
        ue = rho_g / M * (d[:, 2] ** 2 / 2 - H * d[:, 2])
        hh.append(float(ncells(c))); ee.append(np.abs(d[:, 5] - ue).max() / np.abs(ue).max())   # 2 x 2 x nz cells: 1/h ~ cells
        print('%-22s %8d cells  its %5d  max|uz-ue|/max|ue| = %.3e  max lateral |u| = %.1e' %
              (c, ncells(c), iterations(c), ee[-1], np.abs(d[:, 3:5]).max()))
    print('orders:', ' '.join(order(hh, ee)))


def cylinder(cases):
    ri, ro, pi_, po = 0.5, 1.0, 100.0e6, 0.0
    A = (pi_ * ri ** 2 - po * ro ** 2) / (ro ** 2 - ri ** 2)
    B = (pi_ - po) * ri ** 2 * ro ** 2 / (ro ** 2 - ri ** 2)
    hh, ee = [], []
    for c in cases:
        d = np.loadtxt('%s/vtk/elasticity.dat' % c)
        x, y = d[:, 0], d[:, 1]
        r = np.hypot(x, y)
        ur = (1 + NU) / E * ((1 - 2 * NU) * A * r + B / r)
        urn = (d[:, 3] * x + d[:, 4] * y) / r
        sr, st = A - B / r ** 2, A + B / r ** 2
        srn = (d[:, 6] * x * x + d[:, 7] * y * y + 2 * d[:, 9] * x * y) / r ** 2
        stn = (d[:, 6] * y * y + d[:, 7] * x * x - 2 * d[:, 9] * x * y) / r ** 2
        l2 = np.sqrt(np.mean((urn - ur) ** 2)) / np.sqrt(np.mean(ur ** 2))
        hh.append(np.sqrt(ncells(c))); ee.append(l2)
        print('%-22s %8d cells  its %5d  L2(u_r) %.3e  |s_r|max %.2e  |s_t|max %.2e  |s_z|max %.2e  (relative to p_i)' %
              (c, ncells(c), iterations(c), l2, np.abs(srn - sr).max() / pi_, np.abs(stn - st).max() / pi_,
               np.abs(d[:, 8] - NU * (sr + st)).max() / pi_))
    print('orders of L2(u_r):', ' '.join(order(hh, ee)))


if __name__ == '__main__':
    if len(sys.argv) < 3 or sys.argv[1] not in ('patch', 'cantilever', 'column', 'cylinder'):
        print(__doc__); sys.exit(2)
    res = dict(patch=patch, cantilever=cantilever, column=column, cylinder=cylinder)[sys.argv[1]](sys.argv[2:])
    sys.exit(0 if res in (None, True) else 1)
