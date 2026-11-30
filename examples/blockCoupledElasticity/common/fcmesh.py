#!/usr/bin/env python3
"""
fcmesh.py - minimal writer of unstructured meshes (tetrahedra, hexahedra, prisms) in the freeCappuccino native format.

    from fcmesh import Mesh
    m = Mesh(points, cells)                 # points: (N,3) array, cells: list of (vtk_type, [node ids, 0-based, VTK order])
    m.write(case_dir, patch_list, classify) # patch_list: ordered [(name, bctype)]
                                            # classify(face_centre, face_unit_normal) -> patch name

Files written to <case>/polyMesh: points, faces, owner, neighbour, boundary, size, cells.
  * node, face and cell numbers are 1-based, except 'cells' which holds the VTK cell type and 0-based node ids -
    this is what freeCappuccino's output module copies into .vtu files;
  * inner faces are sorted by (owner, neighbour) and oriented from owner to neighbour, boundary faces are
    oriented outwards and grouped by patch in the order of the patch list;
  * the mesh is checked: every cell must be closed (sum of its outward face area vectors = 0), with positive volume.
Supported VTK cell types: 10 (tetra), 12 (hexahedron), 13 (wedge/prism).
"""
import os
import numpy as np

# Faces of VTK cells with outward orientation (right-hand rule)
CELL_FACES = {
    10: [(0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)],
    12: [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)],
    13: [(0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)],
}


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


class Mesh:
    def __init__(self, points, cells):
        self.pts = np.asarray(points, dtype=float)
        self.cells = [(int(t), list(n)) for t, n in cells]

    def write(self, case, patch_list, classify):
        pts = self.pts
        face_map = {}          # sorted node tuple -> [owner, neighbour, nodes(owner orientation)]
        for c, (typ, nd) in enumerate(self.cells):
            for lf in CELL_FACES[typ]:
                nodes = [nd[k] for k in lf]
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
        for name in bnd:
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
            f.write('%d\n%d\n%d\n%d\n%d\n' % (len(pts), len(self.cells), n_inner, len(faces) - n_inner, len(faces)))
        with open(os.path.join(pm, 'cells'), 'w') as f:
            for typ, nd in self.cells:
                f.write('%d %s\n' % (typ, ' '.join(str(k) for k in nd)))
        return dict(ncells=len(self.cells), n_inner=n_inner, nfaces=len(faces), boundary=blines)

    def check(self, faces, owner, neigh, n_inner):
        pts = self.pts
        nc = len(self.cells)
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
        # inner faces: the neighbour must lie on the other side of the face than the owner (no folded/overlapping cells)
        cen = np.array([np.mean(self.pts[sorted(set(nd))], axis=0) for _, nd in self.cells])
        for i in range(n_inner):
            S, C = face_area_centre(pts, faces[i])
            if np.dot(S, cen[owner[i]] - C) >= 0.0 or np.dot(S, cen[neigh[i]] - C) <= 0.0:
                raise RuntimeError('mesh check: folded cells %d and %d (perturbation too large?)' % (owner[i], neigh[i]))
        scale = np.abs(vol) ** (2.0 / 3.0)
        if np.max(np.linalg.norm(ssum, axis=1) / scale) > 1e-8:
            raise RuntimeError('mesh check: open cell (sum of face area vectors /= 0)')
        if np.min(vol) <= 0.0:
            raise RuntimeError('mesh check: non-positive cell volume')


def kuhn_tets(nid, i, j, k):
    """Six tetrahedra (Kuhn/Freudenthal split along the main diagonal) of the hexahedron (i,j,k): conforming across cells."""
    c = [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
         nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]
    paths = [(0, 1, 2, 6), (0, 1, 5, 6), (0, 3, 2, 6), (0, 3, 7, 6), (0, 4, 5, 6), (0, 4, 7, 6)]
    tets = []
    for p in paths:
        a, b, cc, d = (c[q] for q in p)
        tets.append((a, b, cc, d))
    return tets


def orient_tets(pts, tets):
    """Reorder nodes so that every tetrahedron has positive volume in the VTK sense."""
    out = []
    for t in tets:
        a, b, c, d = (pts[q] for q in t)
        if np.dot(np.cross(b - a, c - a), d - a) < 0.0:
            t = (t[0], t[2], t[1], t[3])
        out.append((10, list(t)))
    return out
