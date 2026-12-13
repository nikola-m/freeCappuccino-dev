#!/usr/bin/env python3
"""
perturb_restart.py - add random velocity noise to the 'restart' file of a case, to trigger three-dimensional motion.

    python3 perturb_restart.py <case_dir> [--amp 0.05] [--seed 1] [--skip 8]

A hybrid run started from a steady, spanwise-uniform RANS solution stays exactly two-dimensional (w = 0 to round-off):
the discretisation preserves the symmetry.  The noise (uniform, amplitude --amp * U_b, all three components) is added to
u, v, w and to the old-time-level fields uo, vo, wo of the cells away from the walls (the first --skip cells in the
wall-normal direction at both walls are left unperturbed).  The pressure correction removes its divergence in the first
steps.  Needs grid.npz (nx, ny, nz) of the case.  The unformatted sequential restart layout is that of write_restart_files.
"""
import argparse, os, struct
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('case'); ap.add_argument('--amp', type=float, default=0.05); ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--skip', type=int, default=8)
a = ap.parse_args()
g = np.load(os.path.join(a.case, 'grid.npz'))
nx, ny = int(g['nx']), int(g['ny']); nz = int(g['nz']) if 'nz' in g.files else 1
ncell = nx * ny * nz
path = os.path.join(a.case, 'restart')
raw = open(path, 'rb').read()
recs, pos = [], 0
while pos < len(raw):
    n = struct.unpack('<i', raw[pos:pos + 4])[0]
    recs.append(raw[pos + 4:pos + 4 + n]); pos += 8 + n
# records: itime,time | gradpcmf (const_mflux) | flmass | u v w p te ed t vis visw uo vo wo teo edo to (the last 15)
names = ['u', 'v', 'w', 'p', 'te', 'ed', 't', 'vis', 'visw', 'uo', 'vo', 'wo', 'teo', 'edo', 'to']
idx = {n: len(recs) - len(names) + i for i, n in enumerate(names)}
rng = np.random.default_rng(a.seed)
j = (np.arange(ncell) // nx) % ny
mask = ((j >= a.skip) & (j < ny - a.skip)).astype(float)
noise = {c: a.amp * rng.uniform(-1.0, 1.0, ncell) * mask for c in 'uvw'}
for c in 'uvw':
    for name in (c, c + 'o'):
        arr = np.frombuffer(recs[idx[name]], dtype='<f8').copy()
        arr[:ncell] += noise[c]
        recs[idx[name]] = arr.tobytes()
with open(path, 'wb') as f:
    for r in recs:
        f.write(struct.pack('<i', len(r)) + r + struct.pack('<i', len(r)))
print('%s: noise amplitude %g added to %d cells (rms w = %.4f)' % (path, a.amp, int(mask.sum()), noise['w'].std()))
