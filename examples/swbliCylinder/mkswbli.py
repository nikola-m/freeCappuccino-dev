#!/usr/bin/env python3
"""
mkswbli.py - case generator: shock-wave / boundary-layer interaction of a finite-height cylinder on a flat
plate at Mach 7.2 (half span), for dbns-fmg-fas with the k-omega SST model.

    python3 mkswbli.py case3d  --level medium              # 3D half domain with the cylinder
    python3 mkswbli.py plate   --plate2d --level medium    # 2D flat plate (incoming boundary layer, delta99)
    python3 mkswbli.py case3d  --level medium --count      # cell count and spacings only, nothing written

Coordinates [m]: x = 0 at the PHYSICAL leading edge, plate wall from the virtual leading edge x = --xle
(-125 mm, calibrated: fully turbulent from there instead of modelling the trips at x = 100 mm), y wall normal,
z span (symmetry plane z = 0 through the cylinder axis x = 320.1 mm).

Mesh: one plan-view (x-z) multiblock quad mesh extruded in y. Around the cylinder a half O-grid from the
circle to a square box |x-xc| <= a, z <= a; the disk itself is a half butterfly whose cells exist only
above the cylinder top. All cells are hexahedra and the mesh is conformal.

--level sets the spacing factor (coarse 2.0, medium 1.0, fine 0.7, xfine 0.5); every spacing and the
wall-normal first cells can be overridden.
"""
import argparse
import os
import sys
import numpy as np

LEVELS = {'tiny': 3.0, 'coarse': 2.0, 'medium': 1.0, 'fine': 0.7, 'xfine': 0.5}

ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
ap.add_argument('case')
ap.add_argument('--level', choices=LEVELS, default='coarse')
ap.add_argument('--scale', type=float, help='spacing factor (overrides --level)')
ap.add_argument('--plate2d', action='store_true', help='2D flat plate without cylinder (one cell in z)')
ap.add_argument('--count', action='store_true', help='report sizes only')
g = ap.add_argument_group('geometry [m]')
ap.add_argument('--flux', help='flux_scheme of the nml files (default: slau2 cylinder, ausm+up plate)')
ap.add_argument('--limiter', help='slope_limiter (default: Barth-Jespersen cylinder, Venkatakrishnan plate)')
ap.add_argument('--pdamp', type=int, choices=[0, 1], help='pressure damping of the limiter (default: 1 cylinder, 0 plate)')
ap.add_argument('--xle', type=float, default=-0.125, help='virtual leading edge (calibrated for delta99 = 6.9 mm)')
ap.add_argument('--xin', type=float, default=None, help='inflow plane (default xle - 4 mm)')
ap.add_argument('--xc', type=float, default=0.3201)
ap.add_argument('--D', type=float, default=0.0127)
ap.add_argument('--H', type=float, default=0.0508)
ap.add_argument('--xout', type=float, default=0.400)
ap.add_argument('--width', type=float, default=0.100)
ap.add_argument('--top', type=float, default=0.127)
ap.add_argument('--box', type=float, default=0.016, help='half size of the O-grid box')
g = ap.add_argument_group('resolution [m] (values at level medium, multiplied by the level factor)')
ap.add_argument('--y1', type=float, default=3.0e-5, help='first cell height on the plate')
ap.add_argument('--r1', type=float, default=5.0e-6, help='first cell on the cylinder side')
ap.add_argument('--t1', type=float, default=5.0e-5, help='first cell on the cylinder top')
ap.add_argument('--growth', type=float, default=1.15, help='geometric growth rate off the walls (level medium)')
ap.add_argument('--hbl', type=float, default=3.5e-4, help='dy in the boundary layer / separated region')
ap.add_argument('--hx', type=float, default=8.0e-4, help='dx,dz in the interaction region')
ap.add_argument('--hdev', type=float, default=4.0e-3, help='dx in the developing boundary layer')
ap.add_argument('--hfar', type=float, default=5.0e-3, help='largest spacing')
ap.add_argument('--hr', type=float, default=3.5e-4, help='largest radial spacing near the bow shock')
g = ap.add_argument_group('flow and solver')
ap.add_argument('--Tw', type=float, default=294.0)
ap.add_argument('--cfl', type=float, default=0.6)
ap.add_argument('--maxit', type=int, default=20000)
ap.add_argument('--mg', type=int, default=None, help='multigrid levels (default: 3 for the plate, 1 with the cylinder)')
a = ap.parse_args()

fac = a.scale if a.scale else LEVELS[a.level]
R = 0.5 * a.D
xin = a.xin if a.xin is not None else a.xle - 0.004
# wall spacings are refined/coarsened with the square root of the level factor: y+ stays of order one
wfac = np.sqrt(fac)
y1, r1, t1 = a.y1 * wfac, a.r1 * wfac, a.t1 * wfac
growth = 1.0 + (a.growth - 1.0) * min(fac, 2.0)
slope = growth - 1.0
hbl, hx, hdev, hfar, hr = (v * fac for v in (a.hbl, a.hx, a.hdev, a.hfar, a.hr))


def distribute(x0, x1, regions, s=None):
    """Nodes on [x0, x1] following the size function h(x) = min_k [h_k + s_k dist(x, [a_k, b_k])]."""
    t = [np.linspace(x0, x1, 20001)]
    for r in regions:                       # resolve the small spacings in the integration
        for e in r[:2]:
            d = np.concatenate([[0.0], np.geomspace(1e-7, x1 - x0, 1500)])
            t.append(e + d)
            t.append(e - d)
    t = np.unique(np.clip(np.concatenate(t), x0, x1))
    h = np.full_like(t, np.inf)
    for r in regions:
        ra, rb, hk = r[:3]
        sk = r[3] if len(r) > 3 else (s if s is not None else slope)
        h = np.minimum(h, hk + sk * np.maximum(0.0, np.maximum(ra - t, t - rb)))
    N = np.concatenate([[0.0], np.cumsum(0.5 * (1 / h[1:] + 1 / h[:-1]) * np.diff(t))])
    n = max(int(round(N[-1])), 1)
    xs = np.interp(np.linspace(0, N[-1], n + 1), N, t)
    xs[0], xs[-1] = x0, x1
    return xs


def join(*parts):
    out = parts[0]
    for p in parts[1:]:
        out = np.concatenate([out, p[1:]])
    return out


# ---- wall-normal distribution ---------------------------------------------------------------------------
yreg = [(0.0, 0.0, y1), (0.0, 0.012, hbl, 0.08), (0.0, 0.025, 3 * hbl, 0.08), (0.0, a.top, hfar)]
if a.plate2d:
    ys = distribute(0.0, a.top, yreg)
else:
    yreg += [(a.H, a.H, t1), (a.H - 0.004, a.H + 0.004, 3 * hbl, 0.1), (0.02, a.H, 2.5e-3 * fac, 0.1)]
    ys = join(distribute(0.0, a.H, yreg), distribute(a.H, a.top, yreg))

# ---- streamwise distribution ----------------------------------------------------------------------------
xreg = [(a.xle, a.xle, 0.25e-3 * fac, 0.08), (xin, a.xout, hdev),
        (a.xc - 0.075, a.xc - 0.060, 2.0 * hx, 0.05), (a.xc - 0.060, a.xc + 0.016, hx, 0.05),
        (a.xc + 0.016, a.xout, hfar, 0.12)]
box = a.box
if a.plate2d:
    xs = join(distribute(xin, a.xle, xreg), distribute(a.xle, a.xout, xreg))
else:
    ns = max(int(round(box / hx / 2) * 2), 6)         # cells on the box sides (z = 0..a), and on 45 deg of arc
    nt = 2 * ns
    xup = join(distribute(xin, a.xle, xreg), distribute(a.xle, a.xc - box, xreg))
    xbox = np.linspace(a.xc - box, a.xc + box, nt + 1)
    xdn = distribute(a.xc + box, a.xout, xreg)
    zin = np.linspace(0.0, box, ns + 1)
    zout = distribute(box, a.width, [(box, box, box / ns, 0.1), (box, a.width, hfar)])


# ---- plan-view blocks (node arrays [i, j, (x,z)]) -------------------------------------------------------
def tensor(xv, zv):
    X, Z = np.meshgrid(xv, zv, indexing='ij')
    return np.stack([X, Z], axis=-1)


def ray_distribution(L, n, d1, g):
    """n cells on [0, L], first size d1, growth g, capped at a uniform size hm found by bisection."""
    i = np.arange(n)
    geo = d1 * g ** i
    if geo.sum() <= L:                       # too few cells for the cap: stronger growth
        lo, hi = g, 3.0
        for _ in range(60):
            m = 0.5 * (lo + hi)
            lo, hi = (m, hi) if (d1 * m ** i).sum() < L else (lo, m)
        h = d1 * lo ** i
    else:
        lo, hi = d1, geo[-1]
        for _ in range(80):
            m = 0.5 * (lo + hi)
            lo, hi = (m, hi) if np.minimum(geo, m).sum() < L else (lo, m)
        h = np.minimum(geo, lo)
    s = np.concatenate([[0.0], np.cumsum(h)])
    return s / s[-1]


def ring_block(outer, inner, n, d1, g, wall_at_inner):
    """Radial block between two node lines of equal length; first cell d1 at the circle."""
    P = np.zeros((len(outer), n + 1, 2))
    for k, (po, pi) in enumerate(zip(outer, inner)):
        wall, other = (pi, po) if wall_at_inner else (po, pi)
        s = ray_distribution(np.linalg.norm(other - wall), n, d1, g)
        P[k] = wall + s[:, None] * (other - wall)
    return P


blocks = []          # (nodes, inside_disk)
if a.plate2d:
    dz = 0.002
    blocks.append((tensor(xs, np.array([0.0, dz])), False))
    xline = xs
else:
    blocks += [(tensor(xup, zin), False), (tensor(xup, zout), False), (tensor(xbox, zout), False),
               (tensor(xdn, zin), False), (tensor(xdn, zout), False)]
    c = np.array([a.xc, 0.0])

    def arc(th0, th1, n):
        th = np.radians(np.linspace(th0, th1, n + 1))
        return c + R * np.stack([np.cos(th), np.sin(th)], axis=-1)

    arcs = [arc(180, 135, ns), arc(135, 45, nt), arc(45, 0, ns)]
    for pts in arcs:                         # snap the symmetry plane exactly
        pts[np.abs(pts[:, 1]) < 1e-12, 1] = 0.0
    edges = [np.stack([np.full(ns + 1, a.xc - box), zin], axis=-1),
             np.stack([xbox, np.full(nt + 1, box)], axis=-1),
             np.stack([np.full(ns + 1, a.xc + box), zin[::-1]], axis=-1)]
    # radial cell number from the front ray
    gr = 1.0 + 0.2 * min(wfac * wfac, 1.6)
    L0 = box - R
    nr = 1
    while np.minimum(r1 * gr ** np.arange(nr), hr).sum() < L0:
        nr += 1
    nr = int(nr * 1.1) + 1
    for e, s in zip(edges, arcs):
        blocks.append((ring_block(e, s, nr, r1, gr, True), False))
    # disk (cells exist above the cylinder top only): core rectangle + ring
    b = 0.5 * R
    cx = np.linspace(a.xc - b, a.xc + b, nt + 1)
    cz = np.linspace(0.0, b, ns + 1)
    core = [np.stack([np.full(ns + 1, a.xc - b), cz], axis=-1),
            np.stack([cx, np.full(nt + 1, b)], axis=-1),
            np.stack([np.full(ns + 1, a.xc + b), cz[::-1]], axis=-1)]
    ncr = max(int(round(30 / wfac)), 12) # no. of cells along a ring ray; above top
    for e, s in zip(core, arcs):
        blocks.append((ring_block(s, e, ncr, r1 * 4, 1.45, False), True))
    blocks.append((tensor(cx, cz), True))

# ---- merge plan-view nodes, build quads -----------------------------------------------------------------
allp = np.concatenate([B.reshape(-1, 2) for B, _ in blocks])
key = np.round(allp / 1e-9).astype(np.int64)
_, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
inv = inv.ravel()
plan = allp[first]
quads, indisk, off = [], [], 0
for B, disk in blocks:
    ni, nj = B.shape[:2]
    ids = inv[off:off + ni * nj].reshape(ni, nj)
    off += ni * nj
    q = np.stack([ids[:-1, :-1], ids[1:, :-1], ids[1:, 1:], ids[:-1, 1:]], axis=-1).reshape(-1, 4)
    quads.append(q)
    indisk.append(np.full(len(q), disk))
quads = np.concatenate(quads)
indisk = np.concatenate(indisk)
X, Z = plan[quads, 0], plan[quads, 1]
area = 0.5 * np.sum(X * np.roll(Z, -1, 1) - np.roll(X, -1, 1) * Z, axis=1)
quads[area > 0] = quads[area > 0][:, ::-1]      # VTK hexahedron: bottom face normal towards +y
assert np.all(np.abs(area) > 0)

npl, ny = len(plan), len(ys) - 1
ncell = len(quads) * ny - (0 if a.plate2d else indisk.sum() * np.searchsorted(ys, a.H - 1e-9))
print('plan quads %d, y layers %d, cells %d' % (len(quads), ny, ncell))
print('first cells: plate %.2e, cylinder side %.2e, top %.2e m; growth %.3f' % (y1, r1, t1, growth))
if not a.plate2d:
    print('interaction region: dx = %.2e, dz = %.2e (to %.2e at the side), dy(BL) = %.2e'
          % (hx, box / ns, np.diff(zout).max(), hbl))
mem = ncell * 1.35e-6
print('solver memory estimate %.1f GB (single grid, SST)' % mem)
if a.count:
    sys.exit(0)

# ---- extrusion -------------------------------------------------------------------------------------------
nyn = len(ys)
points = np.empty((npl * nyn, 3))
for k, yv in enumerate(ys):
    s = slice(k * npl, (k + 1) * npl)
    points[s, 0], points[s, 1], points[s, 2] = plan[:, 0], yv, plan[:, 1]
hexes = []
for k in range(ny):
    keep = np.ones(len(quads), bool)
    if 0.5 * (ys[k] + ys[k + 1]) < a.H and not a.plate2d:
        keep = ~indisk
    q = quads[keep]
    hexes.append(np.concatenate([q + k * npl, q + (k + 1) * npl], axis=1))
hexes = np.concatenate(hexes)
used = np.zeros(len(points), bool)
used[hexes] = True
renum = np.cumsum(used) - 1
points, hexes = points[used], renum[hexes]
nc = len(hexes)

LF = np.array([(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)])
faces = hexes[:, LF].reshape(-1, 4)
cell = np.repeat(np.arange(nc), 6)
k4 = np.sort(faces, axis=1)
order = np.lexsort((cell, k4[:, 3], k4[:, 2], k4[:, 1], k4[:, 0]))
ks = k4[order]
same = np.all(ks[1:] == ks[:-1], axis=1)
i0 = order[:-1][same]
i1 = order[1:][same]
isb = np.ones(len(faces), bool)
isb[i0] = False
isb[i1] = False
own, nei, fin = cell[i0], cell[i1], faces[i0]
o = np.lexsort((nei, own))
own, nei, fin = own[o], nei[o], fin[o]
del k4, ks, order, same
bf, bo = faces[isb], cell[isb]
del faces


def area_centre(f):
    p = points[f]
    s1 = 0.5 * np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    s2 = 0.5 * np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0])
    a1, a2 = np.linalg.norm(s1, axis=1), np.linalg.norm(s2, axis=1)
    cc = (a1[:, None] * (p[:, 0] + p[:, 1] + p[:, 2]) + a2[:, None] * (p[:, 0] + p[:, 2] + p[:, 3])) \
        / (3 * (a1 + a2))[:, None]
    return s1 + s2, cc


S, C = area_centre(bf)
n = S / np.linalg.norm(S, axis=1)[:, None]
patch = np.full(len(bf), -1)
eps = 1e-8
if a.plate2d:
    PATCHES = [('plate', 'wall'), ('ahead', 'symmetry'), ('inflow', 'inlet'), ('top', 'farfield'),
               ('outflow', 'transmissive'), ('frontBack', 'empty')]
else:
    PATCHES = [('plate', 'wall'), ('cylSide', 'wall'), ('cylTop', 'wall'), ('ahead', 'symmetry'),
               ('inflow', 'inlet'), ('top', 'farfield'), ('outflow', 'transmissive'), ('side', 'transmissive'),
               ('symm', 'symmetry')]
pid = {name: i for i, (name, _) in enumerate(PATCHES)}


def setp(mask, name):
    patch[mask & (patch < 0)] = pid[name]


bottom = (np.abs(C[:, 1]) < eps) & (n[:, 1] < -0.9)
setp(bottom & (C[:, 0] > a.xle), 'plate')
setp(bottom, 'ahead')
setp((np.abs(C[:, 0] - xin) < eps) & (n[:, 0] < -0.9), 'inflow')
setp((np.abs(C[:, 0] - a.xout) < eps) & (n[:, 0] > 0.9), 'outflow')
setp((np.abs(C[:, 1] - a.top) < eps) & (n[:, 1] > 0.9), 'top')
if a.plate2d:
    setp(np.abs(n[:, 2]) > 0.9, 'frontBack')
else:
    rr = np.hypot(C[:, 0] - a.xc, C[:, 2])
    setp((np.abs(C[:, 1] - a.H) < eps) & (n[:, 1] < -0.9) & (rr < R), 'cylTop')
    radial = (n[:, 0] * (C[:, 0] - a.xc) + n[:, 2] * C[:, 2]) / np.maximum(rr, 1e-30)
    setp((C[:, 1] < a.H) & (np.abs(rr - R) < 0.01 * R) & (radial < -0.99) & (np.abs(n[:, 1]) < 1e-6), 'cylSide')
    setp((np.abs(C[:, 2]) < eps) & (n[:, 2] < -0.9), 'symm')
    setp((np.abs(C[:, 2] - a.width) < eps) & (n[:, 2] > 0.9), 'side')
if np.any(patch < 0):
    i = np.where(patch < 0)[0]
    raise SystemExit('%d unclassified boundary faces, e.g. centre %s normal %s' % (len(i), C[i[0]], n[i[0]]))
o = np.lexsort((bo, patch))
bf, bo, patch = bf[o], bo[o], patch[o]

faces = np.concatenate([fin, bf])
owner = np.concatenate([own, bo])
ni_ = len(fin)
S, C = area_centre(faces)
vol = np.bincount(owner, np.einsum('ij,ij->i', C, S) / 3, nc) \
    - np.bincount(nei, np.einsum('ij,ij->i', C[:ni_], S[:ni_]) / 3, nc)
closure = np.zeros(nc)
for d in range(3):
    closure += (np.bincount(owner, S[:, d], nc) - np.bincount(nei, S[:ni_, d], nc)) ** 2
assert vol.min() > 0, 'negative cell volume'
assert np.max(np.sqrt(closure) / vol ** (2 / 3)) < 1e-6, 'open cell'
# quality: non-orthogonality of the inner faces
cc = np.zeros((nc, 3))
for h in range(8):
    cc += points[hexes[:, h]] / 8
d = cc[nei] - cc[own]
cosang = np.einsum('ij,ij->i', d, S[:ni_]) / (np.linalg.norm(d, axis=1) * np.linalg.norm(S[:ni_], axis=1))
ang = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
print('mesh check: closed cells, min volume %.2e; non-orthogonality mean %.1f, max %.1f deg, faces > 60 deg: %d'
      % (vol.min(), ang.mean(), ang.max(), np.sum(ang > 60)))


def dump(path, arr, fmt, head=''):
    with open(path, 'w') as f:
        f.write(head)
        for i in range(0, len(arr), 200000):
            blk = np.atleast_2d(arr[i:i + 200000])
            f.write((fmt + '\n') * len(blk) % tuple(blk.ravel().tolist()))


pm = os.path.join(a.case, 'polyMesh')
os.makedirs(pm, exist_ok=True)
os.makedirs(os.path.join(a.case, '0'), exist_ok=True)
dump(pm + '/points', points, '%.15g %.15g %.15g')
dump(pm + '/faces', faces + 1, '4 %d %d %d %d')
dump(pm + '/owner', (owner + 1)[:, None], '%d')
dump(pm + '/neighbour', (nei + 1)[:, None], '%d')
dump(pm + '/cells', hexes, '12 %d %d %d %d %d %d %d %d')
start = ni_
with open(pm + '/boundary', 'w') as f:
    f.write('# bcName bcType nFaces startFace\n')
    for i, (name, typ) in enumerate(PATCHES):
        m = int(np.sum(patch == i))
        f.write('%s %s %d %d\n' % (name, typ, m, start))
        start += m
with open(pm + '/size', 'w') as f:
    f.write('%d\n%d\n%d\n%d\n%d\n' % (len(points), nc, ni_, len(bf), len(faces)))

# ---- flow conditions -------------------------------------------------------------------------------------
gam, Rg = 1.4, 287.058
Minf, pinf, Tinf = 7.2, 414.8, 58.08
Uinf = Minf * np.sqrt(gam * Rg * Tinf)
mu_inf = 1.716e-5 * (Tinf / 273.15) ** 1.5 * (273.15 + 110.4) / (Tinf + 110.4)
rho = pinf / (Rg * Tinf)
walls = [name for name, t in PATCHES if t == 'wall']


def field(name, internal, bvals):
    with open(os.path.join(a.case, '0', name), 'w') as f:
        f.write('internalField\n  uniform\n    %s\nboundaryField\n' % internal)
        for pn, _ in PATCHES:
            if pn in bvals:
                f.write('%s\n  Dirichlet\n    uniform\n      %s\n' % (pn, bvals[pn]))
            else:
                f.write('%s\n  Neumann\n    zeroGradient\n' % pn)


U = '%.10g 0 0' % Uinf
freep = ['inflow', 'top']
field('U', U, dict({w: '0 0 0' for w in walls}, **{p: U for p in freep}))
field('p', '%.10g' % pinf, {p: '%.10g' % pinf for p in freep})
field('T', '%.10g' % Tinf, dict({w: '%.10g' % a.Tw for w in walls}, **{p: '%.10g' % Tinf for p in freep}))

# cylinder: SLAU2 + pressure-damped Barth-Jespersen (strong bow shock); plate: AUSM+-up + Venkatakrishnan
a.flux = a.flux or ('ausm+up' if a.plate2d else 'slau2')
a.limiter = a.limiter or ('Venkatakrishnan' if a.plate2d else 'Barth-Jespersen')
if a.pdamp is None:
    a.pdamp = 0 if a.plate2d else 1

common = """  title = 'SWBLI M 7.2 {what}, level {level}'
  gamma = 1.4
  Rgas = 287.058
  Prandtl = 0.72
  viscous = .true.
  viscosity_law = 'sutherland'
  mu_ref = 1.716e-5
  T_ref = 273.15
  S_suth = 110.4
  Pr_t = 0.9
  turbulence_model = 'sst'
  turb_production = 'vorticity'
  turb_limiter = 'strain'
  turb_a1 = 0.31
  turb_Tu = 2.0e-3
  turb_mut_ratio = 0.1
  flux_scheme = '{flux}'
  mach_floor = 1.0
  reconstruction = 'linear'
  gradient_scheme = 'gauss'
  slope_limiter = '{limiter}'
  limiter_pressure_damping = {pdamp}
  venkat_K = 0.05
""".format(what='flat plate (2D)' if a.plate2d else 'cylinder on a flat plate', level=a.level, flux=a.flux,
           limiter=a.limiter, pdamp='.true.' if a.pdamp else '.false.')


def nml(name, body):
    with open(os.path.join(a.case, name), 'w') as f:
        f.write('&dbns_input\n' + common + body + '/\n')


steady = """  time_scheme = 'steady'
  pseudo_cfl = {cfl}
  local_dtau = .true.
  max_steps = {maxit}
  steady_tolerance = 1.0e-6
  mg_levels = {mg}
  mg_cycle = 'V'
  mg_post = 1
  mg_smoother = 'point'
  mg_correction_factor = 0.7
  monitor_interval = 50
  write_interval = 1000
"""
# multigrid pays on the plate (3-4 x), but its coarse corrections drive the cells just ahead of the strong bow
# shock of the cylinder to near vacuum: single grid there
mg = a.mg if a.mg else (3 if a.plate2d else 1)
# stage 1: first-order start from the uniform stream; stage 2: second order from its restart
nml('dbns-start.nml', steady.format(cfl=a.cfl, mg=mg, maxit=max(a.maxit // 10, 3000)))
s = open(os.path.join(a.case, 'dbns-start.nml')).read().replace("reconstruction = 'linear'", "reconstruction = 'constant'")
open(os.path.join(a.case, 'dbns-start.nml'), 'w').write(s)
nml('dbns-steady.nml', steady.format(cfl=a.cfl, mg=mg, maxit=a.maxit) + '  restart = .true.\n')
# dual time stepping from the steady restart; 1 flow time over the interaction (0.1 m) ~ 90 us
nml('dbns-dual.nml', """  time_scheme = 'dual'
  dt_fixed = 1.0e-6
  t_end = 1.0e-3
  restart_reset = .true.
  bdf_order = 2
  inner_iterations = 40
  inner_tolerance = 1.0e-2
  pseudo_cfl = {cfl}
  local_dtau = .true.
  mg_levels = {mg}
  mg_cycle = 'V'
  mg_post = 1
  mg_smoother = 'point'
  mg_correction_factor = 0.7
  unsteady_lref = 0.0
  restart = .true.
  monitor_interval = 10
  write_interval = 100
  sample_patches = 'plate', 'cylSide'
  sample_interval = 5
""".format(cfl=a.cfl, mg=mg))

with open(os.path.join(a.case, 'case_info.txt'), 'w') as f:
    for k, v in [('M', Minf), ('p', pinf), ('T', Tinf), ('U', Uinf), ('rho', rho), ('mu', mu_inf),
                 ('Re_per_m', rho * Uinf / mu_inf), ('T0', Tinf * (1 + 0.2 * Minf ** 2)),
                 ('p0', pinf * (1 + 0.2 * Minf ** 2) ** 3.5), ('Tw', a.Tw), ('xle', a.xle), ('xc', a.xc),
                 ('D', a.D), ('H', a.H), ('y1', y1), ('r1', r1), ('plate2d', int(a.plate2d)), ('cells', nc)]:
        f.write('%s %.10g\n' % (k, v))
print('written %s: %d cells, %d points, U = %.1f m/s, Re/m = %.3g' % (a.case, nc, len(points), Uinf, rho * Uinf / mu_inf))
