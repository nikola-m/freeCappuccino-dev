#!/usr/bin/env python3
"""
hexmesh.py - minimal writer of structured hexahedral meshes in the freeCappuccino native format.

    from hexmesh import HexMesh
    m = HexMesh(points, hexes)              # points: (N,3) array, hexes: list of 8 node ids (0-based, VTK order)
    m.write(case_dir, classify)             # classify(face_centre, face_unit_normal) -> patch name or None
                                            # (None means: not a boundary of interest -> error)
    patches = [('inlet','inlet'), ...]      # given to write() as an ordered list of (name, bctype)

Files written to <case>/polyMesh: points, faces, owner, neighbour, boundary, size, cells.
  * node, face and cell numbers are 1-based, except 'cells' which holds the VTK cell type (12) and 0-based
    node ids - this is what freeCappuccino's output module copies into .vtu files;
  * inner faces are sorted by (owner, neighbour) and oriented from owner to neighbour, boundary faces are
    oriented outwards and grouped by patch in the order of the patch list.
The mesh is checked: every cell must be closed (sum of its outward face area vectors = 0) and have positive volume.
"""
import os
import numpy as np

# Faces of a VTK hexahedron with outward orientation (right-hand rule)
HEX_FACES = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]


def face_area_centre(pts, nodes):
    """Area vector and centroid of a polygon (fan triangulation, as in geometry.f90)."""
    p0 = pts[nodes[0]]
    S = np.zeros(3)
    C = np.zeros(3)
    A = 0.0
    for i in range(1, len(nodes) - 1):
        p1, p2 = pts[nodes[i]], pts[nodes[i + 1]]
        s = 0.5 * np.cross(p1 - p0, p2 - p0)
        a = np.linalg.norm(s)
        S += s
        C += a * (p0 + p1 + p2) / 3.0
        A += a
    return S, C / A


class HexMesh:
    def __init__(self, points, hexes):
        self.pts = np.asarray(points, dtype=float)
        self.hexes = [list(h) for h in hexes]

    def write(self, case, patch_list, classify):
        """patch_list: ordered [(name, bctype)]; classify(centre, normal) -> patch name."""
        pts = self.pts
        face_map = {}          # sorted node tuple -> [owner, neighbour, nodes(owner orientation)]
        for c, h in enumerate(self.hexes):
            for lf in HEX_FACES:
                nodes = [h[k] for k in lf]
                key = tuple(sorted(nodes))
                if key in face_map:
                    if face_map[key][1] is not None:
                        raise RuntimeError('face shared by more than two cells')
                    face_map[key][1] = c
                else:
                    face_map[key] = [c, None, nodes]
        inner, bnd = [], {name: [] for name, _ in patch_list}
        for key, (o, n, nodes) in face_map.items():
            if n is not None:
                inner.append((o, n, nodes))
            else:
                S, C = face_area_centre(pts, nodes)
                name = classify(C, S / np.linalg.norm(S))
                if name not in bnd:
                    raise RuntimeError('boundary face at %s not classified (got %r)' % (C, name))
                bnd[name].append((o, nodes, C))
        inner.sort(key=lambda t: (t[0], t[1]))
        for name in bnd:          # deterministic order inside a patch: by owner
            bnd[name].sort(key=lambda t: (t[0], tuple(np.round(t[2], 12))))

        faces, owner, neigh = [], [], []
        for o, n, nodes in inner:
            faces.append(nodes); owner.append(o); neigh.append(n)
        n_inner = len(faces)
        blines = []
        for name, typ in patch_list:
            blines.append((name, typ, len(bnd[name]), len(faces)))
            for o, nodes, C in bnd[name]:
                faces.append(nodes); owner.append(o)

        self.check(faces, owner, neigh, n_inner)

        pm = os.path.join(case, 'polyMesh')
        os.makedirs(pm, exist_ok=True)
        with open(os.path.join(pm, 'points'), 'w') as f:
            for p in pts:
                f.write('%.16g %.16g %.16g\n' % tuple(p))
        with open(os.path.join(pm, 'faces'), 'w') as f:
            for nodes in faces:
                f.write('%d %s\n' % (len(nodes), ' '.join(str(k + 1) for k in nodes)))
        with open(os.path.join(pm, 'owner'), 'w') as f:
            f.write(''.join('%d\n' % (o + 1) for o in owner))
        with open(os.path.join(pm, 'neighbour'), 'w') as f:
            f.write(''.join('%d\n' % (n + 1) for n in neigh))
        with open(os.path.join(pm, 'boundary'), 'w') as f:
            f.write('# bcName bcType nFaces startFace\n')
            for b in blines:
                f.write('%s %s %d %d\n' % b)
        with open(os.path.join(pm, 'size'), 'w') as f:
            f.write('%d\n%d\n%d\n%d\n%d\n' % (len(pts), len(self.hexes), n_inner, len(faces) - n_inner, len(faces)))
        with open(os.path.join(pm, 'cells'), 'w') as f:
            for h in self.hexes:
                f.write('12 %s\n' % ' '.join(str(k) for k in h))
        return dict(ncells=len(self.hexes), n_inner=n_inner, nfaces=len(faces), boundary=blines)

    def check(self, faces, owner, neigh, n_inner):
        pts = self.pts
        nc = len(self.hexes)
        ssum = np.zeros((nc, 3))
        vol = np.zeros(nc)
        for i, nodes in enumerate(faces):
            S, C = face_area_centre(pts, nodes)
            o = owner[i]
            ssum[o] += S
            vol[o] += np.dot(C, S) / 3.0
            if i < n_inner:
                ssum[neigh[i]] -= S
                vol[neigh[i]] -= np.dot(C, S) / 3.0
        scale = np.abs(vol) ** (2.0 / 3.0)
        if np.max(np.linalg.norm(ssum, axis=1) / scale) > 1e-8:
            raise RuntimeError('mesh check: open cell (sum of face area vectors /= 0)')
        if np.min(vol) <= 0.0:
            raise RuntimeError('mesh check: non-positive cell volume')


def write_field_files(case, patch_list, U, p, T, bU=None, bp=None, bT=None):
    """
    Writes 0/U, 0/p, 0/T.
    U: (ncells,3) or 3-tuple (uniform), p,T: (ncells,) or scalar.
    bU, bp, bT: dict patch -> value (Dirichlet uniform); patches not listed get 'Neumann zeroGradient'.
    """
    os.makedirs(os.path.join(case, '0'), exist_ok=True)
    bU, bp, bT = bU or {}, bp or {}, bT or {}

    def internal(f, val, vec):
        a = np.asarray(val, dtype=float)
        if (vec and a.ndim == 1) or (not vec and a.ndim == 0):
            f.write('internalField\n  uniform\n')
            f.write('    %s\n' % (' '.join('%.16g' % x for x in np.atleast_1d(a))))
        else:
            f.write('internalField\n  nonuniform\n')
            for row in (a if vec else a[:, None]):
                f.write(' '.join('%.16g' % x for x in row) + '\n')

    def boundary(f, bvals):
        f.write('boundaryField\n')
        for name, _ in patch_list:
            f.write('%s\n' % name)
            if name in bvals:
                f.write('  Dirichlet\n    uniform\n      %s\n' %
                        ' '.join('%.16g' % x for x in np.atleast_1d(np.asarray(bvals[name], float))))
            else:
                f.write('  Neumann\n    zeroGradient\n')

    with open(os.path.join(case, '0', 'U'), 'w') as f:
        internal(f, U, True); boundary(f, bU)
    with open(os.path.join(case, '0', 'p'), 'w') as f:
        internal(f, p, False); boundary(f, bp)
    with open(os.path.join(case, '0', 'T'), 'w') as f:
        internal(f, T, False); boundary(f, bT)
