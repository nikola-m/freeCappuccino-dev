#!/usr/bin/env python3
"""
change_alpha.py - restart a case at a different angle of attack from the restart file of another one (same mesh).

  python3 change_alpha.py <new-case-dir> <old-restart> [--out restart]

<new-case-dir> was made by mkoat15a.py with the new --alpha (same mesh parameters as the old case).  The boundary-face values of
u, v (and uo, vo) of the far-field patches in the old restart file hold the OLD free-stream direction and would override
the new 0/U (the restart is read after the boundary files), so they are rewritten here: u = U_inf cos(alpha), v = U_inf sin(alpha).
The interior field is kept (it relaxes to the new angle during the run).
"""
import argparse, math, os, struct
import numpy as np


def records(fn):
    b = open(fn, 'rb').read(); o = 0; out = []
    while o < len(b):
        n = struct.unpack('<i', b[o:o + 4])[0]; out.append(b[o + 4:o + 4 + n]); o += 8 + n
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case'); ap.add_argument('old_restart'); ap.add_argument('--out', default='restart')
    a = ap.parse_args()
    info = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(a.case, 'info.txt')) if len(l.split()) == 2 and l.split()[0] not in ('model', 'geometry')}
    U, al = info['Uinf'], math.radians(info['alpha'])
    d = os.path.join(a.case, 'polyMesh')
    npts, nc, nI, nB, nF = [int(x) for x in open(os.path.join(d, 'size')).read().split()]
    bnd = [l.split() for l in open(os.path.join(d, 'boundary')) if not l.startswith('#')]
    recs = records(a.old_restart)
    for i in (2, 3, 11, 12):                 # u v uo vo
        arr = np.frombuffer(recs[i], dtype='<f8').copy()
        val = U * math.cos(al) if i in (2, 11) else U * math.sin(al)
        for b in bnd:
            if b[0].startswith('far'):
                n, s = int(b[2]), int(b[3])
                arr[nc + (s - nI):nc + (s - nI) + n] = val
        recs[i] = arr.tobytes()
    with open(os.path.join(a.case, a.out), 'wb') as f:
        for r in recs:
            f.write(struct.pack('<i', len(r))); f.write(r); f.write(struct.pack('<i', len(r)))
    print('wrote %s/%s: far-field u, v for alpha = %g deg' % (a.case, a.out, info['alpha']))


if __name__ == '__main__':
    main()
