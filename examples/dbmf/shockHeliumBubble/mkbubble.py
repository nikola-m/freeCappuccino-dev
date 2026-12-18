#!/usr/bin/env python3
"""
mkbubble.py - shock-wave / helium-bubble interaction (Richtmyer-Meshkov instability), 2D cylinder or 3D sphere.

    python3 mkbubble.py [case_dir] [--dim 2|3] [--h 1e-3] [--Ms 1.22] [options]

Set-up after Haas & Sturtevant (J. Fluid Mech. 181 (1987) 41-76) and the numerical studies of Quirk & Karni
(J. Fluid Mech. 318 (1996) 129-163): a planar shock of Mach number Ms (default 1.22) in air runs in +x into a helium bubble of
radius R = 25 mm (default) at rest at p1 = 101325 Pa, T1 = 300 K. The post-shock air is initialised for x < xs with the
Rankine-Hugoniot jump conditions and enters the domain through the left boundary ('inlet' with the post-shock state).

Domain: x in [0, Lx = 0.325], symmetry about the bubble axis -> y in [0, Ly = 0.0445] (2D: one cell thick in z, 'empty'
front/back planes, the cylinder axis is z) or a quarter of the domain y, z in [0, Ly] (3D, sphere), with symmetry planes
at y = 0, z = 0 and slip walls (symmetry) at y = Ly, z = Ly. The bubble centre is at (xb = 0.15, 0, 0), the initial shock
at xs = 0.10. alpha (helium volume fraction) is the exact cell average of the sharp bubble (sub-sampled, nsub^dim
points per cell) times alpha_in (default 1: pure helium; Haas & Sturtevant's bubbles contained about 28 % air by mass).

Writes polyMesh/, 0/U, 0/p, 0/T, 0/alpha and the input files dbmf.nml (default scheme), dbmf-thinc.nml (THINC alpha),
dbmf-first.nml (first order), dbmf-viscous.nml (Navier-Stokes with Sutherland/Wilke transport).
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
from hexmesh import HexMesh, write_field_files

ap = argparse.ArgumentParser()
ap.add_argument('case', nargs='?', default='.')
ap.add_argument('--dim', type=int, default=2, choices=(2, 3))
ap.add_argument('--h', type=float, default=1.0e-3, help='cell size [m] (uniform)')
ap.add_argument('--Ms', type=float, default=1.22, help='shock Mach number')
ap.add_argument('--radius', type=float, default=0.025)
ap.add_argument('--Lx', type=float, default=0.325)
ap.add_argument('--Ly', type=float, default=0.0445)
ap.add_argument('--xb', type=float, default=0.15, help='bubble centre')
ap.add_argument('--xs', type=float, default=0.10, help='initial shock position')
ap.add_argument('--alpha_in', type=float, default=1.0, help='helium volume fraction inside the bubble')
ap.add_argument('--p1', type=float, default=101325.0)
ap.add_argument('--T1', type=float, default=300.0)
ap.add_argument('--tend', type=float, default=7.0e-4)
ap.add_argument('--dt_out', type=float, default=5.0e-5)
ap.add_argument('--nsub', type=int, default=6, help='sub-samples per direction for the cell-averaged alpha')
args = ap.parse_args()

g2, R2, R1 = 1.4, 287.058, 2077.1          # air gamma, gas constants of air and helium
p1, T1, Ms = args.p1, args.T1, args.Ms
rho1 = p1 / (R2 * T1)
c1 = np.sqrt(g2 * R2 * T1)
# Rankine-Hugoniot, shock moving into the air at rest
p2 = p1 * (1 + 2 * g2 / (g2 + 1) * (Ms ** 2 - 1))
rho2 = rho1 * (g2 + 1) * Ms ** 2 / ((g2 - 1) * Ms ** 2 + 2)
u2 = 2 * c1 / (g2 + 1) * (Ms - 1 / Ms)
T2 = p2 / (rho2 * R2)
print('post-shock air: p2 = %.1f Pa, rho2 = %.4f, u2 = %.2f m/s, T2 = %.2f K (shock speed %.1f m/s)' %
      (p2, rho2, u2, T2, Ms * c1))

dim, h = args.dim, args.h
nx = int(round(args.Lx / h))
ny = int(round(args.Ly / h))
nz = ny if dim == 3 else 1
hx = args.Lx / nx
hy = args.Ly / ny
hz = hy if dim == 3 else hy      # 2D: one cell of the thickness hy in z
xs = np.linspace(0.0, args.Lx, nx + 1)
ys = np.linspace(0.0, args.Ly, ny + 1)
zs = np.linspace(0.0, hz * nz, nz + 1)
pts = [(x, y, z) for z in zs for y in ys for x in xs]
nid = lambda i, j, k: i + (nx + 1) * (j + (ny + 1) * k)
hexes = []
for k in range(nz):
    for j in range(ny):
        for i in range(nx):
            hexes.append([nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                          nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)])

if dim == 2:
    patches = [('inlet', 'inlet'), ('outlet', 'transmissive'), ('axis', 'symmetry'), ('top', 'symmetry'),
               ('frontback', 'empty')]
else:
    patches = [('inlet', 'inlet'), ('outlet', 'transmissive'), ('symY0', 'symmetry'), ('symZ0', 'symmetry'),
               ('topY', 'symmetry'), ('topZ', 'symmetry')]


def classify(c, n):
    if dim == 2:
        if abs(n[2]) > 0.5:
            return 'frontback'
        if n[0] < -0.5:
            return 'inlet'
        if n[0] > 0.5:
            return 'outlet'
        return 'axis' if n[1] < 0 else 'top'
    if n[0] < -0.5:
        return 'inlet'
    if n[0] > 0.5:
        return 'outlet'
    if n[1] < -0.5:
        return 'symY0'
    if n[1] > 0.5:
        return 'topY'
    return 'symZ0' if n[2] < 0 else 'topZ'


info = HexMesh(pts, hexes).write(args.case, patches, classify)

# cell centres in the order of 'hexes' (i fastest, then j, then k)
xc = 0.5 * (xs[:-1] + xs[1:])
yc = 0.5 * (ys[:-1] + ys[1:])
zc = 0.5 * (zs[:-1] + zs[1:])
X, Y, Z = np.meshgrid(xc, yc, zc, indexing='ij')
X, Y, Z = [a.transpose(2, 1, 0).ravel() for a in (X, Y, Z)]          # -> order k, j, i (i fastest)

# alpha: exact cell average of the sharp bubble by sub-sampling
ns = args.nsub
off = (np.arange(ns) + 0.5) / ns - 0.5
alpha = np.zeros(len(X))
for ox in off:
    for oy in off:
        for oz in (off if dim == 3 else [0.0]):
            r2 = (X + ox * hx - args.xb) ** 2 + (Y + oy * hy) ** 2 + ((Z + oz * hz) ** 2 if dim == 3 else 0.0)
            alpha += (r2 < args.radius ** 2)
alpha = alpha / (ns ** dim) * args.alpha_in

# initial state: post-shock air for x < xs (cell-wise), quiescent ambient state elsewhere (bubble in equilibrium p1, T1)
post = X < args.xs
U = np.zeros((len(X), 3))
U[post, 0] = u2
p = np.where(post, p2, p1)
T = np.where(post, T2, T1)
write_field_files(args.case, patches, U, p, T,
                  bU={'inlet': (u2, 0, 0)}, bp={'inlet': p2}, bT={'inlet': T2})
with open(os.path.join(args.case, '0', 'alpha'), 'w') as f:
    f.write('internalField\n  nonuniform\n')
    for a in alpha:
        f.write('%.10g\n' % a)
    f.write('boundaryField\n')
    for name, _ in patches:
        f.write('%s\n' % name)
        if name == 'inlet':
            f.write('  Dirichlet\n    uniform\n      0.0\n')
        else:
            f.write('  Neumann\n    zeroGradient\n')

nml = """&dbmf_input
  title = 'shock - helium bubble, Ms = {Ms}, {dim}D, h = {h} m, {tag}'
  ! fluid 1 = helium (alpha = volume fraction), fluid 2 = air
  gamma1 = 1.6667, Rgas1 = 2077.1, molmass1 = 0.004003
  gamma2 = 1.4,    Rgas2 = 287.058, molmass2 = 0.02897
  viscous = {visc}
  flux_scheme = '{flux}'
  reconstruction = '{rec}'
  gradient_scheme = 'gauss'
  slope_limiter = '{lim}'
  interface_sharpening = '{sharp}'
  time_scheme = 'rk3'
  cfl = 0.4
  t_end = {tend}
  monitor_interval = 20
  write_dt = {dt_out}
/
"""
opts = {'': ('hllc', 'linear', 'Venkatakrishnan', 'none', '.false.'),
        '-thinc': ('hllc', 'linear', 'Venkatakrishnan', 'thinc', '.false.'),
        '-first': ('hllc', 'constant', 'none', 'none', '.false.'),
        '-viscous': ('hllc', 'linear', 'Venkatakrishnan', 'none', '.true.')}
for tag, (flux, rec, lim, sharp, visc) in opts.items():
    with open(os.path.join(args.case, 'dbmf%s.nml' % tag), 'w') as f:
        f.write(nml.format(tag=tag or 'default', Ms=Ms, dim=dim, h=h, flux=flux, rec=rec, lim=lim, sharp=sharp,
                           visc=visc, tend=args.tend, dt_out=args.dt_out))
print('shock-bubble case written to %s: %d cells (%d x %d x %d), %d inner faces' %
      (args.case, info['ncells'], nx, ny, nz, info['n_inner']))
