"""
mesh_smooth.py - quality driven smoothing of interior nodes of a tetrahedral mesh (standard library only).

A few interior nodes of the aneurysm mesh lie only some tens of micrometres off the wall. The resulting flat
boundary cells produce spurious wall shear stress spikes (several hundred Pa in the pulsatile run) and a high
residual plateau. Only interior nodes are moved, the surface and the connectivity are unchanged. A node moves only
if the smallest metric of the cells around it increases. The metric of a cell is its mean ratio quality (1 for
the regular tetrahedron), for cells with boundary faces also limited by the height over those faces.
"""
def vol6(a, b, c, d):
    x1, y1, z1 = b[0]-a[0], b[1]-a[1], b[2]-a[2]
    x2, y2, z2 = c[0]-a[0], c[1]-a[1], c[2]-a[2]
    x3, y3, z3 = d[0]-a[0], d[1]-a[1], d[2]-a[2]
    return x1*(y2*z3-z2*y3) - y1*(x2*z3-z2*x3) + z1*(x2*y3-y2*x3)

def quality(a, b, c, d):
    """Mean ratio: 1 for the regular tetrahedron, <= 0 for flat or inverted ones."""
    v = vol6(a, b, c, d)/6.0
    s = 0.0
    for p, q in ((a, b), (a, c), (a, d), (b, c), (b, d), (c, d)):
        s += (p[0]-q[0])**2 + (p[1]-q[1])**2 + (p[2]-q[2])**2
    return 12.0*(3.0*abs(v))**(2.0/3.0)/s * (1.0 if v > 0 else -1.0)

def smooth(pts, faces, owner, neighbour, target=0.35, sweeps=60):
    """pts is modified in place. Returns metric before and after (per cell) and the moved nodes."""
    ni = len(neighbour); nc = max(max(owner), max(neighbour))+1
    cn = [set() for _ in range(nc)]
    for f, nodes in enumerate(faces):
        cn[owner[f]].update(nodes)
        if f < ni: cn[neighbour[f]].update(nodes)
    tets = []
    for s in cn:
        t = sorted(s); assert len(t) == 4
        if vol6(*[pts[i] for i in t]) < 0: t[0], t[1] = t[1], t[0]
        tets.append(t)
    boundary = set()
    for f in faces[ni:]: boundary.update(f)
    star = {}
    for c, t in enumerate(tets):
        for i in t:
            if i not in boundary: star.setdefault(i, []).append(c)
    bf = [[] for _ in range(nc)]
    for f in range(ni, len(faces)): bf[owner[f]].append(faces[f])
    def qc(c):
        m = quality(*[pts[i] for i in tets[c]])
        v = abs(vol6(*[pts[i] for i in tets[c]]))/6.0
        for f in bf[c]:
            a, b, d = [pts[i] for i in f]
            u = [b[k]-a[k] for k in range(3)]; w = [d[k]-a[k] for k in range(3)]
            area = 0.5*((u[1]*w[2]-u[2]*w[1])**2+(u[2]*w[0]-u[0]*w[2])**2+(u[0]*w[1]-u[1]*w[0])**2)**0.5
            m = min(m, 3.0*v/area**1.5/1.24)
        return m
    q = [qc(c) for c in range(nc)]
    before = list(q)
    moved = {}
    dirs = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
    for sweep in range(sweeps):
        bad = sorted({i for c in range(nc) if q[c] < target for i in tets[c] if i in star})
        nm = 0
        for i in bad:
            cs = star[i]
            x0 = list(pts[i]); best = min(q[c] for c in cs)
            if best >= target: continue
            nb = {j for c in cs for j in tets[c] if j != i}
            cen = [sum(pts[j][k] for j in nb)/len(nb) for k in range(3)]
            h = min(sum((pts[j][k]-x0[k])**2 for k in range(3)) for j in nb)**0.5
            have = sum((pts[j][k]-x0[k])**2 for j in nb for k in range(3))/len(nb)
            h = max(h, 0.25*have**0.5)
            cand = [[x0[k]+w*(cen[k]-x0[k]) for k in range(3)] for w in (1.0, 0.5, 0.25, 0.1)]
            cand += [[x0[k]+s*h*d[k] for k in range(3)] for s in (0.4, 0.15, 0.05) for d in dirs]
            xb = x0
            for x in cand:
                pts[i] = x
                m = 1e30
                for c in cs:
                    m = min(m, qc(c))
                    if m <= best: break
                if m > best + 1e-4: best, xb = m, x
            pts[i] = xb
            if xb is not x0:
                nm += 1; moved[i] = True
                for c in cs: q[c] = qc(c)
        if nm == 0: break
    return before, q, sorted(moved)
