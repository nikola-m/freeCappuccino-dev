#!/usr/bin/env python3
"""
mkcase.py - generates a complete test case for the 'elasticity' application (polyMesh/ + elasticity.nml).

    python3 mkcase.py patch      CASE [--n 4] [--seed 1] [--perturb 0.3]
    python3 mkcase.py cantilever CASE [--ny 10] [--tets]
    python3 mkcase.py column     CASE [--nz 20] [--tets]
    python3 mkcase.py cylinder   CASE [--nr 10] [--nt 20]

patch      unit cube of randomly perturbed tetrahedra (non-orthogonal, skewed), prescribed linear displacement field on
           'dispPatches' (Dirichlet) and the exact traction on the other three faces. The discrete solution must equal the
           field to round-off (Cardiff et al. 2016, Section 3.4: boundary values must be consistent with the linear field).
cantilever slender 2 x 0.1 m plane-strain beam (Cardiff et al. 2016, Section 4.1): clamped at x = 0, tip traction (0, 1) MPa,
           analytical tip deflection 0.01456 m; nx = 20 ny hexahedra (--tets: 6 tetrahedra per hexahedron).
column     1-D confined column under gravity, closed form: u_z = rho g / (2mu+lambda) (z^2/2 - H z).
cylinder   thick-walled cylinder in plane strain (quarter, symmetry planes) under internal and external pressure,
           closed-form Lame solution (benchmark family of Demirdzic et al., cf. Cardiff et al. 2016, Section 4).
Material is always E = 200 GPa, nu = 0.3 unless stated.
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'common'))
from fcmesh import Mesh, kuhn_tets, orient_tets

E, NU = 200.0e9, 0.3


def box_mesh(nx, ny, nz, lx, ly, lz, tets, perturb=0.0, seed=1):
    """Structured nx x ny x nz box; hexahedra or Kuhn tetrahedra; boundary nodes are only perturbed in the boundary plane."""
    xs, ys, zs = (np.linspace(0, l, n + 1) for l, n in ((lx, nx), (ly, ny), (lz, nz)))
    nid = lambda i, j, k: i + (nx + 1) * (j + (ny + 1) * k)
    pts = np.array([(x, y, z) for z in zs for y in ys for x in xs])
    if perturb > 0.0:
        rng = np.random.RandomState(seed)
        h = np.array([lx / nx, ly / ny, lz / nz])
        for k in range(nz + 1):
            for j in range(ny + 1):
                for i in range(nx + 1):
                    p = nid(i, j, k)
                    d = (rng.rand(3) - 0.5) * 2.0 * perturb * h
                    if i in (0, nx): d[0] = 0.0
                    if j in (0, ny): d[1] = 0.0
                    if k in (0, nz): d[2] = 0.0
                    pts[p] += d
    cells = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                if tets:
                    cells += orient_tets(pts, kuhn_tets(nid, i, j, k))
                else:
                    cells.append((12, [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                                       nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]))
    return pts, cells


def box_classify(names):
    """names: dict with keys xmin,xmax,ymin,ymax,zmin,zmax -> patch name."""
    def classify(c, n):
        a = np.argmax(np.abs(n))
        return names[('x', 'y', 'z')[a] + ('min' if n[a] < 0 else 'max')]
    return classify


def nml(path, title, bcs, extra='', **kw):
    """bcs: list of (patch, type, value or None, linear)"""
    lines = ['&elasticity_input', "  title = '%s'" % title, '  E_young = %.6g' % kw.get('E', E),
             '  nu_poisson = %.6g' % kw.get('nu', NU)]
    for i, (patch, typ, val, lin) in enumerate(bcs, 1):
        lines.append("  bc_patch(%d) = '%s'  bc_type(%d) = '%s'" % (i, patch, i, typ))
        if val is not None:
            lines.append('  bc_value(1:3,%d) = %s' % (i, ', '.join('%.16g' % v for v in val)))
        if lin:
            lines.append('  bc_linear(%d) = .true.' % i)
    if extra:
        lines.append(extra.rstrip('\n'))
    lines += ['  linear_solver = \'%s\'' % kw.get('solver', 'bicgstab'), "  preconditioner = 'ilu0'",
              '  solver_tol = %.3g' % kw.get('tol', 1e-12), '  solver_maxit = %d' % kw.get('maxit', 5000), '/']
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')


def case_patch(a):
    n = a.n
    pts, cells = box_mesh(n, n, n, 1.0, 1.0, 1.0, True, a.perturb, a.seed)
    names = {k: k for k in ('xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'zmax')}
    patches = [(k, 'wall') for k in names]
    info = Mesh(pts, cells).write(a.case, patches, box_classify(names))
    # an arbitrary non-symmetric displacement gradient, so that every term of the traction operator is exercised
    G = [1.0e-3, 2.0e-3, -1.5e-3,
         -0.5e-3, 1.5e-3, 0.8e-3,
         0.7e-3, -1.2e-3, 2.5e-3]
    bcs = [('xmin', 'displacement', None, True), ('ymin', 'displacement', None, True), ('zmin', 'displacement', None, True),
           ('xmax', 'traction', None, True), ('ymax', 'traction', None, True), ('zmax', 'traction', None, True)]
    extra = '  linear_u0 = 1e-4, -2e-4, 3e-4\n  linear_G = %s\n  check_linear_field = .true.' % ', '.join('%.6g' % g for g in G)
    nml(os.path.join(a.case, 'elasticity.nml'), 'patch test, %d^3 perturbed tetrahedra' % n, bcs, extra)
    return info


def case_cantilever(a):
    ny = a.ny
    a.nz = a.nz or 1
    nx = 20 * ny
    pts, cells = box_mesh(nx, ny, a.nz, 2.0, 0.1, 0.1, a.tets, a.perturb if a.skew else 0.0, a.seed)
    pts[:, 1] -= 0.05                                    # beam axis at y = 0
    names = dict(xmin='left', xmax='right', ymin='bottom', ymax='top', zmin='front', zmax='back')
    patches = [('left', 'wall'), ('right', 'wall'), ('bottom', 'wall'), ('top', 'wall'), ('front', 'empty'), ('back', 'empty')]
    info = Mesh(pts, cells).write(a.case, patches, box_classify(names))
    bcs = [('left', 'displacement', (0, 0, 0), False), ('right', 'traction', (0.0, 1.0e6, 0.0), False)]
    nml(os.path.join(a.case, 'elasticity.nml'), 'cantilever %dx%d%s' % (nx, ny, ' tets' if a.tets else ''), bcs,
        "  sample_patches(1) = 'right'", solver='amg', tol=1e-9)
    return info


def case_column(a):
    nz = a.nz or 20
    pts, cells = box_mesh(2, 2, nz, 0.2, 0.2, 1.0, a.tets, 0.0)
    names = dict(xmin='sx0', xmax='sx1', ymin='sy0', ymax='sy1', zmin='base', zmax='top')
    patches = [('sx0', 'symmetry'), ('sx1', 'symmetry'), ('sy0', 'symmetry'), ('sy1', 'symmetry'), ('base', 'wall'), ('top', 'wall')]
    info = Mesh(pts, cells).write(a.case, patches, box_classify(names))
    bcs = [('base', 'displacement', (0, 0, 0), False), ('top', 'free', None, False)]
    nml(os.path.join(a.case, 'elasticity.nml'), 'confined column under gravity, nz = %d' % nz, bcs,
        '  body_force = 0, 0, %.6g' % (-7850.0 * 9.81))
    return info


def case_cylinder(a):
    ri, ro, h = 0.5, 1.0, 0.1
    nr, nt = a.nr, a.nt
    rs = np.linspace(ri, ro, nr + 1)
    ts = np.linspace(0.0, 0.5 * np.pi, nt + 1)
    nid = lambda i, j, k: i + (nr + 1) * (j + (nt + 1) * k)
    pts = np.array([(r * np.cos(t), r * np.sin(t), z) for z in (0.0, h) for t in ts for r in rs])
    cells = [(12, [nid(i, j, 0), nid(i + 1, j, 0), nid(i + 1, j + 1, 0), nid(i, j + 1, 0),
                   nid(i, j, 1), nid(i + 1, j, 1), nid(i + 1, j + 1, 1), nid(i, j + 1, 1)])
             for j in range(nt) for i in range(nr)]
    def classify(c, n):
        if abs(n[2]) > 0.5: return 'front' if n[2] < 0 else 'back'
        if abs(c[1]) < 1e-12 and n[1] < -0.5: return 'symY'
        if abs(c[0]) < 1e-12 and n[0] < -0.5: return 'symX'
        return 'inner' if np.hypot(c[0], c[1]) < 0.5 * (ri + ro) else 'outer'
    patches = [('inner', 'wall'), ('outer', 'wall'), ('symX', 'symmetry'), ('symY', 'symmetry'), ('front', 'empty'), ('back', 'empty')]
    info = Mesh(pts, cells).write(a.case, patches, classify)
    bcs = [('inner', 'pressure', (100.0e6, 0, 0), False), ('outer', 'pressure', (0.0, 0, 0), False)]
    nml(os.path.join(a.case, 'elasticity.nml'), 'Lame cylinder %dx%d' % (nr, nt), bcs, "  sample_patches(1) = 'inner'")
    return info


ap = argparse.ArgumentParser()
ap.add_argument('kind', choices=['patch', 'cantilever', 'column', 'cylinder'])
ap.add_argument('case')
ap.add_argument('--n', type=int, default=4)
ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--perturb', type=float, default=0.15)
ap.add_argument('--ny', type=int, default=5)
ap.add_argument('--nz', type=int, default=None)
ap.add_argument('--nr', type=int, default=10)
ap.add_argument('--nt', type=int, default=20)
ap.add_argument('--tets', action='store_true')
ap.add_argument('--skew', action='store_true', help='cantilever: randomly perturb the interior nodes (--perturb, --seed)')
a = ap.parse_args()
os.makedirs(a.case, exist_ok=True)
info = dict(patch=case_patch, cantilever=case_cantilever, column=case_column, cylinder=case_cylinder)[a.kind](a)
print('%s: %d cells, %d inner faces, %d faces' % (a.kind, info['ncells'], info['n_inner'], info['nfaces']))
