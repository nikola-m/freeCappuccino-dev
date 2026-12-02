#!/usr/bin/env python3
"""
ami_tools.py - helpers for the AMI examples: reading a native case (mesh geometry computed as in src/mesh/geometry.f90,
restart file of the solver) and the checks of the results.

    python3 ami_tools.py <case dir>      prints the summary of the fields of a finished run
"""
import os
import struct
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'coupledPU'))
from vtkmesh import read_polymesh   # noqa: E402


def geometry(case):
    """Cell centroids and volumes, areas and centroids of all faces of the native mesh in <case>/polyMesh (same formulas as
    the solver: faces are split in triangles (1,k+1,k+2), cell data from Wang, AIAA J. 37 (1999))."""
    pts, faces, owner, neigh, bnd = read_polymesh(case)
    P = np.array(pts)
    nc = max(owner)
    nf = len(faces)
    S = np.zeros((nf, 3))
    C = np.zeros((nf, 3))
    vol = np.zeros(nc + 1)
    xc = np.zeros((nc + 1, 3))
    den = np.zeros(nc + 1)
    for f, nds in enumerate(faces):
        q = P[np.array(nds) - 1]
        a = np.zeros(3)
        c = np.zeros(3)
        asum = 0.0
        for k in range(1, len(nds) - 1):
            n = 0.5 * np.cross(q[k] - q[0], q[k + 1] - q[0])
            ct = (q[0] + q[k] + q[k + 1]) / 3.0
            ar = np.linalg.norm(n)
            a += n
            c += ar * ct
            asum += ar
            for cell, sg in ((owner[f], 1.0), (neigh[f] if f < len(neigh) else 0, -1.0)):
                if cell == 0:
                    continue
                rs = sg * np.dot(ct, n)
                vol[cell] += rs / 3.0
                xc[cell] += 0.75 * rs * ct
                den[cell] += rs
        S[f] = a
        C[f] = c / asum
    xc[1:] /= den[1:, None]
    return dict(P=P, faces=faces, owner=np.array(owner), neigh=np.array(neigh), bnd=bnd, S=S, C=C, vol=vol[1:], xc=xc[1:])


def read_restart(fn):
    """Records of the restart file (gfortran unformatted sequential) as float arrays; the first one (itime,time) is skipped."""
    b = open(fn, 'rb').read()
    o, recs = 0, []
    while o < len(b):
        n = struct.unpack('<i', b[o:o + 4])[0]
        recs.append(b[o + 4:o + 4 + n])
        o += 8 + n
    return [np.frombuffer(r, dtype='<f8') for r in recs[1:]]


def fields(case, restart='restart'):
    """u, v, w, p at the cell centres, flmass of all faces (with the supermesh faces for the AMI patches: see ami_tools)."""
    g = geometry(case)
    nc = len(g['vol'])
    nb_ami = sum(n for (name, typ, n, s) in g['bnd'] if typ == 'ami')
    nbf = len(g['faces']) - len(g['neigh']) - nb_ami
    ntot = nc + nbf
    recs = read_restart(os.path.join(case, restart))
    iu = [i for i, r in enumerate(recs) if len(r) == ntot]
    u, v, w, p = (recs[i] for i in iu[:4])
    flm = recs[iu[0] - 1]
    return g, dict(u=u[:nc], v=v[:nc], w=w[:nc], p=p[:nc], ub=u[nc:], pb=p[nc:], flmass=flm, ntot=ntot,
                   ninner=len(flm) - nbf)


def patch_ranges(g, ninner_new):
    """Index ranges of the boundary faces of every patch in the arrays of the solver (new numbering: no AMI faces)."""
    out, start = {}, ninner_new
    for (name, typ, n, s) in g['bnd']:
        n_new = 0 if typ == 'ami' else n
        out[name] = (start, start + n_new)
        start += n_new
    return out


def sliding_report(case):
    """Statistics of the sliding mesh from the monitor file: number of time steps, number of steps in which the set of
    overlapping cell pairs changed, largest cell closure at the interface, number of warnings, and the largest continuity error
    (average local) of the last iteration of a time step."""
    steps = changed = warn = 0
    closure = 0.0
    last = {}
    step = None
    for line in open(os.path.join(case, 'monitor')):
        if 'Sliding mesh: max node displacement' in line:
            steps += 1
            changed += 'pairs changed T' in line
            closure = max(closure, float(line.split('cell closure')[1].split()[0].rstrip(',')))
        elif 'Warning' in line:
            warn += 1
        elif line.strip().startswith('Timestep:'):
            step = int(line.split(':')[1].split(',')[0])
        elif 'continuity errors' in line and step is not None:
            last[step] = float(line.split('avg local =')[1].split(',')[0])
    return dict(steps=steps, changed=changed, closure=closure, warnings=warn, continuity=max(last.values()) if last else float('nan'))


def taylor_error(case, omega, t, R1=0.5, Rm=0.75, R2=1.0):
    """Taylor-Couette (inner cylinder rotating with omega, outer one at rest): error of the azimuthal velocity against the analytic
    solution u_theta = A r + B/r, normalized with omega*R1, and the largest radial velocity (same normalization). The cells of the
    moving region (r < Rm) have turned by omega*t since the mesh was read."""
    g, f = fields(case)
    xc = g['xc']
    r = np.hypot(xc[:, 0], xc[:, 1])
    th = np.arctan2(xc[:, 1], xc[:, 0]) + np.where(r < Rm, omega * t, 0.0)
    A = -omega * R1 ** 2 / (R2 ** 2 - R1 ** 2)
    B = omega * R1 ** 2 * R2 ** 2 / (R2 ** 2 - R1 ** 2)
    ut = -f['u'] * np.sin(th) + f['v'] * np.cos(th)
    ur = f['u'] * np.cos(th) + f['v'] * np.sin(th)
    return abs(ut - (A * r + B / r)).max() / (omega * R1), abs(ur).max() / (omega * R1)


def compare_turned(case_ref, case_slid, angle, Rm=0.75):
    """Differences between the fields of a run with a static interface (case_ref) and of a run in which the outer block turned by
    `angle` about the z axis, a multiple of the angular pitch of that block, so that the mesh is the same at the end of the
    run. The cells of the moving region (r > Rm) are mapped to the cells of the reference run by their turned positions.
    Returns the largest differences of u, v, w, p relative to the largest value of the field, and the largest mismatch of the
    positions."""
    from scipy.spatial import cKDTree
    g0, f0 = fields(case_ref)
    g1, f1 = fields(case_slid)
    x1 = g1['xc'].copy()
    zone = np.hypot(x1[:, 0], x1[:, 1]) > Rm
    c, s = np.cos(angle), np.sin(angle)
    xr = x1.copy()
    xr[zone, 0] = c * x1[zone, 0] - s * x1[zone, 1]
    xr[zone, 1] = s * x1[zone, 0] + c * x1[zone, 1]
    d, idx = cKDTree(g0['xc']).query(xr)
    out = {k: abs(f1[k] - f0[k][idx]).max() / abs(f0[k]).max() for k in ('u', 'v', 'w', 'p')}
    return out, d.max()


if __name__ == '__main__':
    g, f = fields(sys.argv[1])
    print('cells %d, u: [%g, %g], v: [%g, %g], w: [%g, %g], p: [%g, %g]' % (len(g['vol']), f['u'].min(), f['u'].max(), f['v'].min(),
          f['v'].max(), f['w'].min(), f['w'].max(), f['p'].min(), f['p'].max()))
