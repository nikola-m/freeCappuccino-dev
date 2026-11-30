#!/usr/bin/env python3
"""
airfoil_forces.py - drag and lift coefficients, Cp and Cf of a dbns airfoil solution (case from mkairfoil_dbns.py).

    python3 airfoil_forces.py <case> [vtk/dbns_NNNNNN.dat] [--cp cp.dat] [--png cp.png]

Same formula as examples/coupledPU/postairfoil.py, with the owner-cell pressure as wall pressure (in dbns the
wall ghost state mirrors the owner, so the face pressure of the Riemann problem is p_P):
  F = sum_wall (p_P - p_inf) S + mu |S| U_t,P / d_n,   Cd, Cl = F.(drag, lift direction) / (1/2 den_inf U_inf^2 c b).
Default solution file: the last vtk/dbns_*.dat.
"""
import argparse, glob, math, os
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('case')
ap.add_argument('dat', nargs='?')
ap.add_argument('--cp')
ap.add_argument('--png')
a = ap.parse_args()

d = os.path.join(a.case, 'polyMesh')
info = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(a.case, 'info.txt'))}
P = np.loadtxt(os.path.join(d, 'points'))
faces = [[int(t) - 1 for t in l.split()[1:]] for l in open(os.path.join(d, 'faces')) if l.strip()]
own = np.loadtxt(os.path.join(d, 'owner'), dtype=int) - 1
bnd = [l.split() for l in open(os.path.join(d, 'boundary')) if l.strip() and not l.startswith('#')]
wall = [b for b in bnd if b[1] == 'wall'][0]
nw, sw = int(wall[2]), int(wall[3])

fn = a.dat or sorted(glob.glob(os.path.join(a.case, 'vtk', 'dbns_*.dat')))[-1]
S_ = np.loadtxt(fn)                       # cell order: x y z den u v w p T Mach
mu = info['mu']
q = 0.5 * info['rhoinf'] * info['Uinf'] ** 2
span = info['thickness_z']

F = np.zeros(3); Fv = np.zeros(3); rows = []
for k in range(nw):
    f = sw + k
    pts = P[faces[f]]; c = pts.mean(0); S = np.zeros(3)
    for i in range(len(pts)):
        S += np.cross(pts[i] - c, pts[(i + 1) % len(pts)] - c) / 2
    ip = own[f]
    area = np.linalg.norm(S); n = S / area
    dn = np.dot(c - S_[ip, 0:3], n)
    Up = S_[ip, 4:7]
    Ut = Up - np.dot(Up, n) * n
    Fp = (S_[ip, 7] - info['pinf']) * S
    Ff = mu * area * Ut / dn
    F += Fp + Ff; Fv += Ff
    rows.append((c[0], c[1], (S_[ip, 7] - info['pinf']) / q, mu * np.linalg.norm(Ut) / dn / q * np.sign(Ut[0] + 1e-300)))

al = math.radians(info['alpha'])
D = np.array([math.cos(al), math.sin(al), 0]); L = np.array([-math.sin(al), math.cos(al), 0])
cd = np.dot(F, D) / (q * span); cl = np.dot(F, L) / (q * span); cdv = np.dot(Fv, D) / (q * span)
print('%s: Cd = %.5f (pressure %.5f, viscous %.5f)   Cl = %.5f' % (fn, cd, cd - cdv, cdv, cl))

R = np.array(rows)
R = R[np.argsort(R[:, 0])]
if a.cp:
    np.savetxt(a.cp, R, header='x y Cp Cf(signed by u_t,x)')
if a.png:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    up = R[R[:, 1] >= 0]
    ax[0].plot(up[:, 0], -up[:, 2], '-'); ax[0].set_xlabel('x/c'); ax[0].set_ylabel('-Cp (upper surface)')
    ax[1].plot(up[:, 0], up[:, 3], '-'); ax[1].set_xlabel('x/c'); ax[1].set_ylabel('Cf (upper surface)')
    fig.tight_layout(); fig.savefig(a.png, dpi=120)
    print('written', a.png)
