#!/usr/bin/env python3
"""
airfoil_force_history.py - force history, time-averaged forces and shedding frequency of an unsteady dbns airfoil
run (dual time stepping with sample_patches = 'wall', sample_interval = 1; case from mkairfoil_dbns.py).

    python3 airfoil_force_history.py <case> [--tavg T0] [--t0 TSHIFT] [--out hist.dat] [--png hist.png]

Reads <case>/sample_wall.dat (owner-cell den u v w p of every wall face for every sampled time) and the wall-face
geometry from polyMesh, and evaluates for every sample
the same force formula as airfoil_forces.py (owner-cell centres = mean of the cell's nodes):
    F = sum_wall (p_P - p_inf) S + mu |S| U_t,P / d_n,   Cd, Cl = F.(drag, lift direction) / (1/2 den_inf U_inf^2 c b).
Averages (mean, standard deviation, min, max) are taken over the samples with t >= T0 (default: second half of the
run). The dominant frequency is that of the largest peak of the spectrum of Cl (Hann window, mean removed) in the
averaging window, St = f c / U_inf; the number of Cl mean crossings is printed as a check. TSHIFT is subtracted from
the times (e.g. the time of the steady start-up run that was restarted).
"""
import argparse, math, os
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('case')
ap.add_argument('--tavg', type=float, default=None, help='start of the averaging window (after the shift)')
ap.add_argument('--t0', type=float, default=0.0, help='time shift subtracted from the sample times')
ap.add_argument('--out')
ap.add_argument('--png')
a = ap.parse_args()

d = os.path.join(a.case, 'polyMesh')
info = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(a.case, 'info.txt'))}
P = np.loadtxt(os.path.join(d, 'points'))
faces = [[int(t) - 1 for t in l.split()[1:]] for l in open(os.path.join(d, 'faces')) if l.strip()]
own = np.loadtxt(os.path.join(d, 'owner'), dtype=int) - 1
bnd = [l.split() for l in open(os.path.join(d, 'boundary')) if l.strip() and not l.startswith('#')]
wall = [b for b in bnd if b[1] == 'wall'][0]
nw, sw = int(wall[2]), int(wall[3])
nei = np.loadtxt(os.path.join(d, 'neighbour'), dtype=int) - 1

# Owner-cell centres of the wall faces: mean of the cell's nodes (hexahedra / prisms of the generator)
wall_cells = set(own[sw:sw + nw])
cnodes = {c: set() for c in wall_cells}
for f, fn in enumerate(faces):
    for c in ((own[f],) if f >= len(nei) else (own[f], nei[f])):
        if c in cnodes:
            cnodes[c].update(fn)
cells = {c: P[sorted(v)].mean(0) for c, v in cnodes.items()}

# Wall-face geometry: area vector, unit normal, normal distance of the owner centre
S = np.zeros((nw, 3)); dn = np.zeros(nw)
for k in range(nw):
    f = sw + k
    pts = P[faces[f]]; c = pts.mean(0)
    for i in range(len(pts)):
        S[k] += np.cross(pts[i] - c, pts[(i + 1) % len(pts)] - c) / 2
    n = S[k] / np.linalg.norm(S[k])
    dn[k] = np.dot(c - cells[own[f]], n)
area = np.linalg.norm(S, axis=1)
nrm = S / area[:, None]

# Samples
times, blocks, cur = [], [], []
for line in open(os.path.join(a.case, 'sample_wall.dat')):
    if line.startswith('#'):
        if cur:
            blocks.append(cur)
        times.append(float(line.split('=')[1])); cur = []
    else:
        cur.append([float(t) for t in line.split()])
if cur:
    blocks.append(cur)
nt = min(len(times), len(blocks))
times = np.array(times[:nt]) - a.t0

mu = info['mu']; q = 0.5 * info['rhoinf'] * info['Uinf'] ** 2; span = info['thickness_z']
al = math.radians(info['alpha'])
D = np.array([math.cos(al), math.sin(al), 0.0]); L = np.array([-math.sin(al), math.cos(al), 0.0])
cd = np.zeros(nt); cl = np.zeros(nt); cdv = np.zeros(nt)
for it in range(nt):
    B = np.array(blocks[it])
    if B.shape[0] != nw:
        cd[it] = cl[it] = cdv[it] = np.nan
        continue
    U = B[:, 4:7]
    Ut = U - np.sum(U * nrm, axis=1)[:, None] * nrm
    Fp = ((B[:, 7] - info['pinf'])[:, None] * S).sum(0)
    Fv = (mu * area[:, None] * Ut / dn[:, None]).sum(0)
    F = Fp + Fv
    cd[it] = F @ D / (q * span); cl[it] = F @ L / (q * span); cdv[it] = Fv @ D / (q * span)

ok = np.isfinite(cd)
t0 = a.tavg if a.tavg is not None else 0.5 * (times[0] + times[-1])
w = ok & (times >= t0)
cu = info['chord'] / info['Uinf']
print('%s: %d samples, t = %.4f .. %.4f s (%.2f .. %.2f c/U)' % (a.case, nt, times[0], times[-1], times[0] / cu,
                                                                  times[-1] / cu))
print('averaging window t >= %.4f s: %d samples, %.2f c/U' % (t0, w.sum(), (times[w][-1] - times[w][0]) / cu))
for name, y in (('Cd', cd), ('Cd_p', cd - cdv), ('Cd_v', cdv), ('Cl', cl)):
    print('  %-5s mean %9.5f   std %8.5f   min %9.5f   max %9.5f' % (name, y[w].mean(), y[w].std(), y[w].min(),
                                                                     y[w].max()))
tw = times[w]; yw = cl[w] - cl[w].mean()
if len(tw) > 16:
    dt = np.median(np.diff(tw))
    spec = np.abs(np.fft.rfft(yw * np.hanning(len(yw))))
    fr = np.fft.rfftfreq(len(yw), dt)
    k = 1 + np.argmax(spec[1:])
    f = fr[k]
    ncross = int(np.sum(np.diff(np.sign(yw)) != 0))
    print('  dominant frequency of Cl: %.3f Hz (resolution %.3f Hz), St = f c/U = %.3f;  %d Cl mean crossings'
          % (f, fr[1], f * cu, ncross))
    if f > 0:
        print('  window = %.1f periods, %.0f time steps per period' % ((tw[-1] - tw[0]) * f, 1.0 / (f * dt)))

if a.out:
    np.savetxt(a.out, np.column_stack([times, cd, cd - cdv, cdv, cl]), header='t Cd Cd_p Cd_v Cl')
if a.png:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True)
    ax[0].plot(times / cu, cd, '-', lw=1)
    ax[0].axhline(cd[w].mean(), color='k', ls='--', lw=0.8)
    ax[0].axvline(t0 / cu, color='0.6', ls=':', lw=0.8)
    ax[0].set_ylabel('Cd')
    ax[1].plot(times / cu, cl, '-', lw=1)
    ax[1].axvline(t0 / cu, color='0.6', ls=':', lw=0.8)
    ax[1].set_ylabel('Cl'); ax[1].set_xlabel('t U / c')
    fig.tight_layout(); fig.savefig(a.png, dpi=120)
    print('written', a.png)
