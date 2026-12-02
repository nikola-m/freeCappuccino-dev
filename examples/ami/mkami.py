#!/usr/bin/env python3
"""
mkami.py - test cases for the Arbitrary Mesh Interface (AMI) of freeCappuccino.

Every case is a domain made of two hexahedral blocks, meshed separately, that touch over an interface:

    couette   plane Couette flow between two plates, interface parallel to the plates (and to the flow).
              Exact solution u = U y/H is linear, reproduced exactly by the discretization on any mesh.
    channel   laminar flow in a plane channel, interface normal to the flow (all the flux goes through the interface).
    annulus   axial laminar flow in an annulus, interface is a cylinder; the two blocks have different number of cells in
              the circumferential and axial direction, so the interface is curved and non-matching in both directions.
    taylor    Taylor-Couette flow, transient, sliding mesh: the inner cylinder (block A, wall) rotates with --omega, the outer cylinder
              is at rest; the interface is a cylinder at r = 0.75. Exact steady solution u_theta = A r + B/r.
    slide     axial flow in the annulus (as annulus), the block --side (default A; the tests use B) rotates over the interface with
              --omega while all walls are at rest: the flow must not change.

    python3 mkami.py <case> <dir> [--conforming] [--match] [--refine R] [--search front|brute] [--gradient lsq|gauss] [--ami_tol X]
                     [--verbose] [--numstep N] [--tol X]
                     [--dt T] [--omega W] [--side A|B] [--maxit N] [--nu NU]      (taylor, slide: sliding mesh, Gauss gradients)

    default       the blocks have different resolution; the interface is a pair of patches of type 'ami'
    --match       blocks with the same resolution, faces of the two sides coincide (the AMI must give the result of
                  the conforming mesh)
    --conforming  reference: same geometry, nodes at the interface are shared, interface faces are ordinary inner faces

Writes <dir>/polyMesh, <dir>/0/U, <dir>/input.nml and the ParaView templates in <dir>/vtk/mesh (module vtkmesh and the writers
of the native format are used from ../coupledPU). Run:  cd <dir>; cappuccino input.nml monitor restart
"""
import argparse
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'coupledPU'))
from mkcase import write_native, write_U, write_input, tanh_stretch   # noqa: E402
from vtkmesh import write_vtp                                          # noqa: E402

# Faces of a hexahedron (local nodes 0-3 at the lower k level, 4-7 above), outward orientation for a right-handed cell.
HEX_FACES = {'k-': (0, 3, 2, 1), 'k+': (4, 5, 6, 7), 'j-': (0, 1, 5, 4), 'j+': (3, 7, 6, 2), 'i-': (0, 4, 7, 3), 'i+': (1, 2, 6, 5)}


def box_block(x, y, z):
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')
    return np.stack([X, Y, Z], axis=-1)


def annulus_block(r, th, z):
    R, T, Z = np.meshgrid(r, th, z, indexing='ij')
    return np.stack([R * np.cos(T), R * np.sin(T), Z], axis=-1)


def build(blocks, classify, share_nodes):
    """blocks: list of point arrays P[i,j,k,:]. classify(center, normal, block) -> key of the boundary patch.
    Nodes with the same coordinates are merged inside a block (seam of an annulus); across the blocks only if share_nodes."""
    pts, ids, cells = [], {}, []

    def nid(b, p):
        key = (0 if share_nodes else b,) + tuple(np.round(p / 1e-9).astype(np.int64))
        if key not in ids:
            ids[key] = len(pts) + 1
            pts.append(tuple(p))
        return ids[key]

    for b, P in enumerate(blocks):
        ni, nj, nk = P.shape[0] - 1, P.shape[1] - 1, P.shape[2] - 1
        for k in range(nk):
            for j in range(nj):
                for i in range(ni):
                    loc = [(i, j, k), (i + 1, j, k), (i + 1, j + 1, k), (i, j + 1, k),
                           (i, j, k + 1), (i + 1, j, k + 1), (i + 1, j + 1, k + 1), (i, j + 1, k + 1)]
                    cells.append((b, [nid(b, P[l]) for l in loc]))

    P3 = np.array(pts)
    faces = {}
    for c, (b, nds) in enumerate(cells, 1):
        for name, f in HEX_FACES.items():
            fn = [nds[q] for q in f]
            faces.setdefault(tuple(sorted(fn)), []).append((c, fn, b))

    inner, bnd = [], {}
    for key, lst in faces.items():
        if len(lst) == 2:
            (c1, f1, _), (c2, f2, _) = sorted(lst, key=lambda t: t[0])
            inner.append((c1, c2, f1))
        elif len(lst) == 1:
            c, fn, b = lst[0]
            q = P3[np.array(fn) - 1]
            n = np.cross(q[1] - q[0], q[2] - q[0]) + np.cross(q[2] - q[0], q[3] - q[0])
            n /= np.linalg.norm(n)
            bnd.setdefault(classify(q.mean(axis=0), n, b), []).append((c, fn))
        else:
            raise SystemExit('mkami: a face shared by %d cells' % len(lst))
    inner.sort(key=lambda t: (t[0], t[1]))
    for k in bnd:
        bnd[k].sort(key=lambda t: t[0])

    # all cells must have a positive volume (right-handed blocks, outward orientation of the faces)
    vol = np.zeros(len(cells) + 1)
    for (c1, c2, f) in inner:
        q = P3[np.array(f) - 1]
        s = 0.5 * (np.cross(q[2] - q[0], q[3] - q[1]))
        vol[c1] += np.dot(q.mean(axis=0), s) / 3.0
        vol[c2] -= np.dot(q.mean(axis=0), s) / 3.0
    for lst in bnd.values():
        for (c, f) in lst:
            q = P3[np.array(f) - 1]
            vol[c] += np.dot(q.mean(axis=0), 0.5 * np.cross(q[2] - q[0], q[3] - q[1])) / 3.0
    if vol[1:].min() <= 0:
        raise SystemExit('mkami: non-positive cell volume %g' % vol[1:].min())
    return dict(pts=pts, inner=inner, bnd=bnd)


def stretched(a, b, n, s):
    return a + (b - a) * tanh_stretch(n, s)


def finish(args, mesh, patches, init, bcs, nu, kw, extra=''):
    """Writes the case. patches: [(name, type, key)], bcs: velocity of every patch (None: zero gradient)."""
    if args.conforming:
        patches = [p for p in patches if p[1] != 'ami']
    patches = [p for p in patches if p[2] in mesh['bnd']]
    info = write_native(args.dir, mesh, patches)
    # the faces of the AMI patches are replaced by the supermesh faces in the solver: empty templates for their VTK files
    pts = mesh['pts']
    for ib, (name, typ, key) in enumerate(patches, 1):
        if typ == 'ami':
            write_vtp(os.path.join(args.dir, 'vtk', 'mesh', 'mesh_%d_0.vtp' % ib), pts, [])
    write_U(args.dir, init, [(name, bcs.get(name)) for (name, typ, key) in patches])
    ami = '              gauss = F\n              lstsq = T\n' if args.gradient == 'lsq' else ''
    if getattr(args, 'slide', False):
        ami += slide_namelist(args, kw.pop('fixed', ''))
    if not args.conforming:
        ami += "          ami_search = '%s'\n" % args.search + ('         ami_verbose = T\n' if args.verbose else '')
        ami += '          ami_tol = %s\n' % args.ami_tol
    write_input(args.dir, 'input.nml', title='AMI ' + args.case + (' (conforming)' if args.conforming else ''),
                nu=nu, simple='T', numstep=args.numstep, extra=ami + extra, tol=args.tol, **kw)
    print(args.dir, info)


def slide_namelist(a, fixed):
    """Transient solution on the sliding mesh: the region on the side A of the interface rotates about the z axis."""
    s = ('         ltransient = T\n                bdf = T\n           TIMESTEP = %g\n            NUMSTEP = %d\n'
         '             NZAPIS = %d\n              MAXIT = %d\n          tolerance = %s\n'
         '        DynamicMesh = T\n          ami_slide = T\n     ami_slide_side = \'%s\'\n          mm_motion = \'rotate\'\n'
         '           mm_omega = %.15g\n          mm_center = 0, 0, 0\n            mm_axis = 0, 0, 1\n'
         % (a.dt, a.numstep, a.numstep, a.maxit, a.tol, a.side, a.omega))
    if fixed:
        s += "     mm_fixed_patch = '%s'\n" % fixed
    return s


def case_taylor(a):
    """Taylor-Couette flow: the inner cylinder (block A, the moving region) rotates, the outer one is at rest. The interface
    is a cylinder; the blocks have different numbers of cells. The ends are symmetry planes: the flow is azimuthal and 1D."""
    R1, Rm, R2, L = 0.5, 0.75, 1.0, 1.0
    r = a.refine
    nA = (4 * r, 16 * r, 2)
    nB = nA if a.match else (4 * r, 28 * r, 2)
    A = annulus_block(np.linspace(R1, Rm, nA[0] + 1), np.linspace(0, 2 * np.pi, nA[1] + 1), np.linspace(0, L, nA[2] + 1))
    B = annulus_block(np.linspace(Rm, R2, nB[0] + 1), np.linspace(0, 2 * np.pi, nB[1] + 1), np.linspace(0, L, nB[2] + 1))

    def classify(c, n, b):
        if abs(c[2]) < 1e-9 or abs(c[2] - L) < 1e-9: return 'endsA' if b == 0 else 'endsB'
        rr = math.hypot(c[0], c[1])
        near = min((R1, Rm) if b == 0 else (Rm, R2), key=lambda R: abs(rr - R))
        if near == R1: return 'inner'
        if near == R2: return 'outer'
        return 'amiA' if b == 0 else 'amiB'

    # every patch lies in one block (the moving region is a set of whole patches)
    mesh = build([A, B], classify, a.conforming)
    patches = [('inner', 'wall', 'inner'), ('outer', 'wall', 'outer'), ('endsA', 'symmetry', 'endsA'),
               ('endsB', 'symmetry', 'endsB'), ('amiA', 'ami', 'amiA'), ('amiB', 'ami', 'amiB')]
    finish(a, mesh, patches, (0, 0, 0), {'inner': (0, 0, 0), 'outer': (0, 0, 0)}, a.nu, dict(urfU=0.7, urfP=0.3))


def case_slide(a):
    """Axial flow in an annulus (the case annulus), the outer block B rotates about the axis with the walls at rest: the flow does
    not change, only the mesh slides over the interface."""
    R1, Rm, R2, L = 0.5, 0.75, 1.0, 4.0
    r = a.refine
    nA = (4 * r, 16 * r, 24 * r)
    nB = nA if a.match else (4 * r, 28 * r, 32 * r)
    A = annulus_block(np.linspace(R1, Rm, nA[0] + 1), np.linspace(0, 2 * np.pi, nA[1] + 1), np.linspace(0, L, nA[2] + 1))
    B = annulus_block(np.linspace(Rm, R2, nB[0] + 1), np.linspace(0, 2 * np.pi, nB[1] + 1), np.linspace(0, L, nB[2] + 1))

    def classify(c, n, b):
        s = 'A' if b == 0 else 'B'
        if abs(c[2]) < 1e-9: return 'inlet' + s
        if abs(c[2] - L) < 1e-9: return 'outlet' + s
        rr = math.hypot(c[0], c[1])
        near = min((R1, Rm) if b == 0 else (Rm, R2), key=lambda R: abs(rr - R))
        if near == R1: return 'inner'
        if near == R2: return 'outer'
        return 'amiA' if b == 0 else 'amiB'

    # every patch lies in one block (the moving region is a set of whole patches)
    mesh = build([A, B], classify, a.conforming)
    patches = [('inletA', 'inlet', 'inletA'), ('inletB', 'inlet', 'inletB'), ('outletA', 'pressure', 'outletA'),
               ('outletB', 'pressure', 'outletB'), ('inner', 'wall', 'inner'), ('outer', 'wall', 'outer'),
               ('amiA', 'ami', 'amiA'), ('amiB', 'ami', 'amiB')]
    finish(a, mesh, patches, (0, 0, 1), {'inletA': (0, 0, 1), 'inletB': (0, 0, 1), 'inner': (0, 0, 0), 'outer': (0, 0, 0)}, 0.1,
           dict(urfU=0.7, urfP=0.3, fixed='outer'))


def case_couette(a):
    L, H, W, U = 2.0, 1.0, 0.5, 1.0
    r = a.refine
    nA = (7 * r, 4 * r, 3 * r)
    nB = nA if a.match else (11 * r, 5 * r, 5 * r)
    xA = stretched(0, L, nA[0], 0.0 if a.match else 0.8)
    xB = stretched(0, L, nB[0], 0.0 if a.match else -0.6)
    A = box_block(xA, stretched(0, H / 2, nA[1], 0.0), np.linspace(0, W, nA[2] + 1))
    B = box_block(xB, stretched(H / 2, H, nB[1], 0.0), np.linspace(0, W, nB[2] + 1))

    def classify(c, n, b):
        if abs(c[0]) < 1e-9: return 'left'
        if abs(c[0] - L) < 1e-9: return 'right'
        if abs(c[1]) < 1e-9: return 'bottom'
        if abs(c[1] - H) < 1e-9: return 'top'
        if abs(c[2]) < 1e-9 or abs(c[2] - W) < 1e-9: return 'zsym'
        return 'amiA' if n[1] > 0 else 'amiB'

    mesh = build([A, B], classify, a.conforming)
    patches = [('bottom', 'wall', 'bottom'), ('top', 'wall', 'top'), ('left', 'pressure', 'left'), ('right', 'pressure', 'right'),
               ('zsym', 'symmetry', 'zsym'), ('amiA', 'ami', 'amiA'), ('amiB', 'ami', 'amiB')]
    finish(a, mesh, patches, (0, 0, 0), {'bottom': (0, 0, 0), 'top': (U, 0, 0)}, 0.1, dict(urfU=0.8, urfP=0.3))


def case_channel(a):
    L, H, W = 6.0, 1.0, 0.3
    r = a.refine
    nA = (10 * r, 8 * r, 3 * r)
    nB = nA if a.match else (14 * r, 11 * r, 4 * r)
    A = box_block(np.linspace(0, L / 2, nA[0] + 1), stretched(0, H, nA[1], 0.8), np.linspace(0, W, nA[2] + 1))
    B = box_block(np.linspace(L / 2, L, nB[0] + 1), stretched(0, H, nB[1], 0.8 if a.match else 0.0), np.linspace(0, W, nB[2] + 1))

    def classify(c, n, b):
        if abs(c[0]) < 1e-9: return 'inlet'
        if abs(c[0] - L) < 1e-9: return 'outlet'
        if abs(c[1]) < 1e-9 or abs(c[1] - H) < 1e-9: return 'walls'
        if abs(c[2]) < 1e-9 or abs(c[2] - W) < 1e-9: return 'zsym'
        return 'amiA' if n[0] > 0 else 'amiB'

    mesh = build([A, B], classify, a.conforming)
    patches = [('inlet', 'inlet', 'inlet'), ('outlet', 'pressure', 'outlet'), ('walls', 'wall', 'walls'),
               ('zsym', 'symmetry', 'zsym'), ('amiA', 'ami', 'amiA'), ('amiB', 'ami', 'amiB')]
    finish(a, mesh, patches, (1, 0, 0), {'inlet': (1, 0, 0), 'walls': (0, 0, 0)}, 0.02, dict(urfU=0.5, urfP=0.2))


def case_annulus(a):
    R1, Rm, R2, L = 0.5, 0.75, 1.0, 4.0
    r = a.refine
    nA = (4 * r, 16 * r, 24 * r)
    nB = nA if a.match else (4 * r, 28 * r, 32 * r)
    A = annulus_block(np.linspace(R1, Rm, nA[0] + 1), np.linspace(0, 2 * np.pi, nA[1] + 1), np.linspace(0, L, nA[2] + 1))
    B = annulus_block(np.linspace(Rm, R2, nB[0] + 1), np.linspace(0, 2 * np.pi, nB[1] + 1), np.linspace(0, L, nB[2] + 1))

    def classify(c, n, b):
        if abs(c[2]) < 1e-9: return 'inlet'
        if abs(c[2] - L) < 1e-9: return 'outlet'
        # face centres of a polygonal ring are slightly inside the nominal radius: take the nearest radius of the block
        rr = math.hypot(c[0], c[1])
        near = min((R1, Rm) if b == 0 else (Rm, R2), key=lambda R: abs(rr - R))
        if near == R1: return 'inner'
        if near == R2: return 'outer'
        return 'amiA' if b == 0 else 'amiB'

    mesh = build([A, B], classify, a.conforming)
    patches = [('inlet', 'inlet', 'inlet'), ('outlet', 'pressure', 'outlet'), ('inner', 'wall', 'inner'),
               ('outer', 'wall', 'outer'), ('amiA', 'ami', 'amiA'), ('amiB', 'ami', 'amiB')]
    finish(a, mesh, patches, (0, 0, 1), {'inlet': (0, 0, 1), 'inner': (0, 0, 0), 'outer': (0, 0, 0)}, 0.1,
           dict(urfU=0.7, urfP=0.3))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case', choices=['couette', 'channel', 'annulus', 'taylor', 'slide'])
    ap.add_argument('dir')
    ap.add_argument('--conforming', action='store_true')
    ap.add_argument('--match', action='store_true')
    ap.add_argument('--refine', type=int, default=1)
    ap.add_argument('--search', default='front', choices=['front', 'brute'])
    ap.add_argument('--verbose', action='store_true')
    ap.add_argument('--gradient', default=None, choices=['lsq', 'gauss'], help='default: lsq, gauss for the sliding cases')
    ap.add_argument('--numstep', type=int, default=None, help='default: 3000 (steady cases), 100 (sliding cases)')
    ap.add_argument('--dt', type=float, default=0.02, help='sliding cases: time step')
    ap.add_argument('--omega', type=float, default=1.0, help='sliding cases: angular velocity of the moving block A or B [rad/s]')
    ap.add_argument('--side', default='A', choices=['A', 'B'], help='sliding cases: the block that moves')
    ap.add_argument('--maxit', type=int, default=30, help='sliding cases: SIMPLE iterations per time step')
    ap.add_argument('--nu', type=float, default=1.0, help='taylor: kinematic viscosity')
    ap.add_argument('--tol', default='1e-11', help='convergence tolerance of the solver')
    ap.add_argument('--ami_tol', default='1e-2', help='ami_tol: allowed incomplete/excess coverage of the interface')
    a = ap.parse_args()
    a.slide = a.case in ('taylor', 'slide')
    if a.gradient is None:
        a.gradient = 'gauss' if a.slide else 'lsq'
    if a.numstep is None:
        a.numstep = 100 if a.slide else 3000
    if a.slide and a.tol == '1e-11':
        a.tol = '1e-9'
    if a.conforming:
        a.match = True
    os.makedirs(os.path.join(a.dir, 'vtk', 'mesh'), exist_ok=True)
    {'couette': case_couette, 'channel': case_channel, 'annulus': case_annulus, 'taylor': case_taylor, 'slide': case_slide}[a.case](a)


if __name__ == '__main__':
    main()
