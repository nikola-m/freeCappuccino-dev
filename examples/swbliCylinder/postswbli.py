#!/usr/bin/env python3
"""
postswbli.py - comparison quantities of the Mach 7.2 cylinder / flat plate SWBLI case.

    python3 postswbli.py <case> [--step N] [--png prefix]

Reads vtk/dbns_<step>.dat, vtk/wall_<step>.dat and case_info.txt (latest step by default) and reports
  * delta99 at x = 245.1 mm on the centreline (u_e = median u over y = 8-11.7 mm),
  * centreline wall pressure; separation onset = first 10 % rise above p at x - xc = -80 mm;
    first sign change of the streamwise wall shear (primary separation of the symmetry line),
  * heat flux on the stagnation line of the cylinder at mid-height, with the Fay-Riddell value,
  * 2D plate runs: delta99, Cf and q_w at a few stations.
Writes centreline_wall.csv and cyl_stagnation.csv into the case directory.
"""
import argparse
import glob
import io
import os
import re
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('case')
ap.add_argument('--step', type=int)
ap.add_argument('--png')
a = ap.parse_args()
info = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(a.case, 'case_info.txt'))}
files = sorted(glob.glob(os.path.join(a.case, 'vtk', 'wall_*.dat')), key=lambda f: int(re.findall(r'\d+', f)[-1]))
if not files:
    raise SystemExit('no vtk/wall_*.dat in ' + a.case)
step = a.step if a.step is not None else int(re.findall(r'\d+', files[-1])[-1])
wf = os.path.join(a.case, 'vtk', 'wall_%06d.dat' % step)
df = os.path.join(a.case, 'vtk', 'dbns_%06d.dat' % step)

wall = {}
with open(wf) as f:
    for line in f:
        if line.startswith('#'):
            continue
        s = line.split()
        wall.setdefault(s[0], []).append([float(v) for v in s[1:]])
wall = {k: np.array(v) for k, v in wall.items()}     # x y z area p qw taux tauy tauz y+
# values below 1e-99 written by older binaries lack the 'E' (1.5-119): repair before reading
with open(df) as f:
    txt = re.sub(r'(\d)([-+]\d{3})\b', r'\1E\2', f.read())
vol = np.loadtxt(io.StringIO(txt), comments='#')     # x y z den u v w p T Mach
print('step %d of %s' % (step, a.case))

M, pinf, Tinf, U, rho = (info[k] for k in ('M', 'p', 'T', 'U', 'rho'))
xc, D, H, Tw = (info[k] for k in ('xc', 'D', 'H', 'Tw'))
plate2d = int(info['plate2d'])


def delta99(xst):
    x, y, z = vol[:, 0], vol[:, 1], vol[:, 2]
    near = np.abs(x - xst) < 0.01
    col = near & (z <= z[near].min() * 1.001 + 1e-12)
    xs = np.unique(np.round(x[col], 9))
    prof = []
    for xx in xs[np.argsort(np.abs(xs - xst))[:2]]:
        m = col & (np.abs(x - xx) < 1e-8)
        o = np.argsort(y[m])
        Y, u = y[m][o], vol[m, 4][o]
        ue = np.median(u[(Y >= 0.008) & (Y <= 0.0117)])
        i = int(np.argmax(u >= 0.99 * ue))
        prof.append((xx, np.interp(0.99 * ue, u[i - 1:i + 1], Y[i - 1:i + 1]), ue))
    prof.sort()
    return (np.interp(xst, [p[0] for p in prof], [p[1] for p in prof]),
            np.interp(xst, [p[0] for p in prof], [p[2] for p in prof]))


def centreline(patch):
    w = wall[patch]
    # the faces next to the symmetry plane: the first row of the block upstream of the cylinder
    z0 = w[w[:, 0] < info['xc'] - 0.03, 2].min() if not plate2d else w[:, 2].min()
    xs = w[:, 0]
    m = w[:, 2] <= z0 * 1.05 + 1e-12
    o = np.argsort(xs[m])
    return w[m][o]


d99, ue = delta99(0.2451)
print('delta99(x = 245.1 mm) = %.3f mm (target 6.9), u_e = %.1f m/s' % (d99 * 1e3, ue))
cl = centreline('plate')
print('max y+ on the plate: %.2f' % wall['plate'][wall['plate'][:, 0] > 0, 9].max())
q = 0.5 * rho * U * U

if plate2d:
    for xs in (0.0, 0.1, 0.2, 0.2451, 0.3201, 0.38):
        print('  x = %6.1f mm: Cf = %.3e, qw = %.2f kW/m2, delta99 = %.2f mm'
              % (xs * 1e3, np.interp(xs, cl[:, 0], cl[:, 6]) / q, np.interp(xs, cl[:, 0], cl[:, 5]) / 1e3,
                 delta99(xs)[0] * 1e3))
else:
    up = cl[cl[:, 0] < xc - 0.5 * D]
    rel = up[:, 0] - xc
    p80 = np.interp(-0.080, rel, up[:, 4])
    sel = np.where((rel > -0.080) & (up[:, 4] > 1.1 * p80))[0]
    if len(sel):
        i = sel[0]
        xo = np.interp(1.1 * p80, up[i - 1:i + 1, 4], rel[i - 1:i + 1])
        print('p at x - xc = -80 mm: %.1f Pa; onset (10 %% rise): x - xc = %.1f mm' % (p80, xo * 1e3))
    else:
        print('p at x - xc = -80 mm: %.1f Pa; no 10 %% rise found' % p80)
    neg = np.where((rel > -0.080) & (up[:, 6] < 0))[0]
    if len(neg):
        print('first reversed wall shear on the centreline: x - xc = %.1f mm' % (rel[neg[0]] * 1e3))
    np.savetxt(os.path.join(a.case, 'centreline_wall.csv'),
               np.c_[rel * 1e3, up[:, 4], up[:, 4] / pinf, up[:, 5], up[:, 6]], delimiter=',',
               header='x-xc[mm],p[Pa],p/pinf,qw[W/m2],tau_x[Pa]', comments='')
    # stagnation line: the faces of the cylinder side with the smallest azimuth from the upstream direction
    w = wall['cylSide']
    th = np.arctan2(w[:, 2], -(w[:, 0] - xc))
    m = th < th.min() * 1.01 + 1e-9
    o = np.argsort(w[m, 1])
    line = w[m][o]
    qmid = np.interp(0.5 * H, line[:, 1], line[:, 5])
    np.savetxt(os.path.join(a.case, 'cyl_stagnation.csv'), np.c_[line[:, 1] * 1e3, line[:, 4], line[:, 5]],
               delimiter=',', header='y[mm],p[Pa],qw[W/m2]', comments='')
    print('stagnation line, mid-height: p = %.0f Pa, qw = %.1f kW/m2, max y+ on the cylinder %.2f'
          % (np.interp(0.5 * H, line[:, 1], line[:, 4]), qmid / 1e3, w[:, 9].max()))

# Fay-Riddell for a cylinder (laminar stagnation line, perfect gas)
g, R, Pr = 1.4, 287.058, 0.72
cp = g * R / (g - 1)


def mu(T):
    return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)


T0 = Tinf * (1 + 0.5 * (g - 1) * M * M)
pe = pinf * ((g + 1) ** 2 * M * M / (4 * g * M * M - 2 * (g - 1))) ** (g / (g - 1)) \
    * (1 - g + 2 * g * M * M) / (g + 1)
re, rw = pe / (R * T0), pe / (R * Tw)
dudx = np.sqrt(2 * (pe - pinf) / re) / (0.5 * D)
qfr = 0.57 * Pr ** -0.6 * (re * mu(T0)) ** 0.4 * (rw * mu(Tw)) ** 0.1 * np.sqrt(dudx) * cp * (T0 - Tw)
print('Fay-Riddell (cylinder): pitot pressure %.0f Pa, du/dx = %.3g 1/s, q = %.1f kW/m2' % (pe, dudx, qfr / 1e3))

if a.png:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    x = (cl[:, 0] - xc) * 1e3
    ax[0].plot(x, cl[:, 4] / pinf)
    ax[0].set_ylabel('p_w / p_inf')
    ax[1].plot(x, cl[:, 6] / q)
    ax[1].set_ylabel('C_f')
    ax[1].set_xlabel('x - x_c [mm]')
    ax[0].set_xlim(-100, 80 if plate2d else 0)
    ax[1].set_ylim(-3e-3, 4e-3)
    fig.tight_layout()
    fig.savefig(a.png + '_centreline.png', dpi=130)
