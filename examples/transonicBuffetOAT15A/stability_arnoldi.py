#!/usr/bin/env python3
"""
stability_arnoldi.py - global linear stability (buffet onset) of the freeCappuccino RANS flow by a matrix-free
time-stepper Arnoldi method: the evolution operator is freeCappuccino's own dual-time step.

  python3 stability_arnoldi.py <case> --base <restart-of-base-flow> [--nsteps 20 --m 40 --eps 1e-3 --work arn --exe cappuccino]

Method (the 'exponential power / time-stepper' technique of Edwards et al. 1994, Tuckerman & Barkley 2000):
  A(q)  = state after NS time steps of the solver (BDF1 dual time, the input-unsteady.nml of the case, lread = T) started
          from the state q (all time levels of the restart file are set to q).
  Linearisation about the base flow q0:   A'(q0) v  ~=  [A(q0 + eps S v) - A(q0)] / eps     (S = physical scaling of each field)
  Krylov subspace  span{v, A'v, A'^2 v, ...}  with modified Gram-Schmidt (twice) in the volume-weighted scaled inner product.
  Ritz values mu_i of the Hessenberg matrix give the eigenvalues  lambda_i = ln(mu_i) / T,   T = NS dt (t* = t U_inf / c units):
  growth rate sigma = Re(lambda) (> 0 unstable), angular frequency omega = Im(lambda), Strouhal number St_c = omega / (2 pi).
State: u, v, p, T of the cells (4 fields; with --full also k and omega).  Scales: U_inf, U_inf, rho U_inf^2, U_inf^2/cp,
(k_0 + 1e-4, omega_0 + 1).  Default: the turbulence variables k, omega are SLAVED: reset to the base flow at every evaluation of A and
not part of the Krylov space (a quasi-steady turbulence model; the eddy viscosity does respond within the window T).
The base flow must be (close to) a steady state of the discrete solver: it is obtained by marching a case BELOW the onset until
Cl is constant.  ||A(q0) - q0|| / ||q0|| is reported as the measure of its unsteadiness; the same difference
is cancelled in the finite-difference quotient.  Needs numpy + scipy.  Output: <case>/<work>/ritz.txt, mode_wall_p.dat.
"""
import argparse, math, os, shutil, struct, subprocess, sys, time
import numpy as np


def records(fn):
    b = open(fn, 'rb').read(); o = 0; out = []
    while o < len(b):
        n = struct.unpack('<i', b[o:o + 4])[0]; out.append(b[o + 4:o + 4 + n]); o += 8 + n
    return out


def write_records(fn, recs):
    with open(fn, 'wb') as f:
        for r in recs:
            f.write(struct.pack('<i', len(r))); f.write(r); f.write(struct.pack('<i', len(r)))


class Mesh:
    def __init__(self, case):
        d = os.path.join(case, 'polyMesh')
        self.P = np.loadtxt(os.path.join(d, 'points'))
        npts, self.nc, self.nI, self.nB, self.nF = [int(x) for x in open(os.path.join(d, 'size')).read().split()]
        faces = [[int(t) - 1 for t in l.split()[1:]] for l in open(os.path.join(d, 'faces'))]
        own = np.loadtxt(os.path.join(d, 'owner'), dtype=int) - 1
        nb = np.loadtxt(os.path.join(d, 'neighbour'), dtype=int) - 1
        S = np.zeros((self.nF, 3)); C = np.zeros((self.nF, 3))
        for f, nodes in enumerate(faces):
            pts = self.P[nodes]; c = pts.mean(0); s = np.zeros(3)
            for i in range(len(nodes)):
                s += np.cross(pts[i] - c, pts[(i + 1) % len(nodes)] - c) / 2
            S[f] = s; C[f] = c
        vol = np.zeros(self.nc); cc = np.zeros((self.nc, 3)); cnt = np.zeros(self.nc)
        for f in range(self.nF):
            vol[own[f]] += C[f] @ S[f] / 3.0; cc[own[f]] += C[f]; cnt[own[f]] += 1
            if f < self.nI:
                vol[nb[f]] -= C[f] @ S[f] / 3.0; cc[nb[f]] += C[f]; cnt[nb[f]] += 1
        self.vol = vol; self.cc = cc / cnt[:, None]; self.own = own
        bnd = [l.split() for l in open(os.path.join(d, 'boundary')) if not l.startswith('#')]
        w = [b for b in bnd if b[1] == 'wall'][0]
        self.wall = (int(w[3]), int(w[2]))      # start face, number of faces


class Evolver:
    FIELDS = (2, 3, 5, 6, 7, 8)                # record indices of u v p te ed t ... see below
    # restart records: 0 (itime,time) 1 flmass 2 u 3 v 4 w 5 p 6 te 7 ed 8 t 9 vis 10 visw 11 uo 12 vo 13 wo 14 teo 15 edo 16 to

    def __init__(self, case, work, exe, base, nsteps, mesh, info, slaved=True, xmax=1.5):
        self.case, self.work, self.exe, self.ns, self.m = case, work, exe, nsteps, mesh
        os.makedirs(work, exist_ok=True)
        for n in ('polyMesh', '0'):
            dst = os.path.join(work, n)
            if os.path.exists(dst):
                shutil.rmtree(dst) if os.path.isdir(dst) and not os.path.islink(dst) else os.remove(dst)
            os.symlink(os.path.abspath(os.path.join(case, n)), dst) if n == 'polyMesh' else shutil.copytree(os.path.join(case, n), dst)
        txt = open(os.path.join(case, 'input-unsteady.nml')).read()
        import re
        txt = re.sub(r'NUMSTEP = \d+', 'NUMSTEP = %d' % nsteps, txt); txt = re.sub(r'NZAPIS = \d+', 'NZAPIS = %d' % nsteps, txt)
        open(os.path.join(work, 'input-arn.nml'), 'w').write(txt)
        m = re.search(r'TIMESTEP = ([0-9.eE+-]+)', txt); self.dt = float(m.group(1))
        self.recs0 = records(base)
        self.nT = mesh.nc + mesh.nB
        self.nc = mesh.nc
        arr = [None] + [np.frombuffer(r, dtype='<f8') for r in self.recs0[1:]]
        U, rho, cp = info['Uinf'], info['rhoinf'], 1006.0
        self.base = {i: arr[i][:self.nc].copy() for i in (2, 3, 5, 6, 7, 8)}     # u v p te ed t
        sc = [np.full(self.nc, U), np.full(self.nc, U), np.full(self.nc, rho * U * U), np.full(self.nc, U * U / cp),
              self.base[6] + 1e-4, self.base[7] + 1.0]
        self.order = (2, 3, 5, 8, 6, 7)       # u v p T k omega
        if slaved:                            # turbulence slaved: k, omega are NOT part of the Krylov state, reset to the base at each call
            self.order = self.order[:4]; sc = sc[:4]
        self.nf = len(self.order)
        self.scale = np.concatenate(sc)
        self.q0 = np.concatenate([self.base[i] for i in self.order])
        w = mesh.vol / mesh.vol.sum()
        self.w = np.tile(w, self.nf)
        self.mask = np.ones(self.nc * self.nf)
        if self.nf == 6:                       # turbulence in the state: far wake (x > xmax) is passive -> frozen at the base values
            self.mask[4 * self.nc:] = np.tile((mesh.cc[:, 0] < xmax).astype(float), 2)
        self.U = U

    def pack(self, recs):
        arr = [None] + [np.frombuffer(r, dtype='<f8') for r in recs[1:]]
        return np.concatenate([arr[i][:self.nc] for i in self.order])

    def run(self, q):
        """state vector (physical units, length 6 nc) -> state after nsteps."""
        recs = list(self.recs0)
        arr = {i: np.frombuffer(recs[i], dtype='<f8').copy() for i in (2, 3, 5, 6, 7, 8, 11, 12, 14, 15, 16)}
        if len(self.order) == 4:              # k, omega (and their old levels) = base values
            arr[6][:self.nc] = self.base[6]; arr[7][:self.nc] = self.base[7]
        for k, i in enumerate(self.order):
            arr[i][:self.nc] = q[k * self.nc:(k + 1) * self.nc]
        # old time levels = current state (fixed-point consistent start): uo vo teo edo to
        arr[11][:self.nc] = arr[2][:self.nc]; arr[12][:self.nc] = arr[3][:self.nc]
        arr[14][:self.nc] = arr[6][:self.nc]; arr[15][:self.nc] = arr[7][:self.nc]; arr[16][:self.nc] = arr[8][:self.nc]
        for i, a in arr.items():
            recs[i] = a.astype('<f8').tobytes()
        fn = os.path.join(self.work, 'restart')
        write_records(fn, recs)
        r = subprocess.run([self.exe, 'input-arn.nml', 'monitor', 'restart'], cwd=self.work, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        shutil.rmtree(os.path.join(self.work, 'vtk'), ignore_errors=True)
        out = records(fn)
        y = self.pack(out)
        if not np.all(np.isfinite(y)):
            raise RuntimeError('solver returned non-finite state (perturbation too large or run diverged)')
        return y

    def norm(self, v):
        return math.sqrt(float(np.sum(self.w * v * v)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case'); ap.add_argument('--base', required=True)
    ap.add_argument('--nsteps', type=int, default=20); ap.add_argument('--m', type=int, default=40)
    ap.add_argument('--eps', type=float, default=1e-3); ap.add_argument('--work', default='arn')
    ap.add_argument('--exe', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'bin', 'cappuccino'))
    ap.add_argument('--full', action='store_true', help='include k and omega in the Krylov state (default: turbulence slaved, reset to the base values at every evaluation)')
    ap.add_argument('--turb-xmax', type=float, default=1.5, help='with --full: k and omega are perturbed / followed only for x/c < this value (far wake frozen)')
    ap.add_argument('--maxrel', type=float, default=0.05, help='largest perturbation in any cell, in units of the local scale')
    ap.add_argument('--central', action='store_true', help='central differences (twice the cost)')
    ap.add_argument('--seed-x', type=float, default=0.55); ap.add_argument('--seed-r', type=float, default=0.15)
    a = ap.parse_args()
    case = os.path.abspath(a.case); work = os.path.join(case, a.work); exe = os.path.abspath(a.exe)
    info = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(case, 'info.txt')) if len(l.split()) == 2 and l.split()[0] not in ('model', 'geometry')}
    mesh = Mesh(case)
    ev = Evolver(case, work, exe, os.path.abspath(a.base), a.nsteps, mesh, info, slaved=not a.full, xmax=a.turb_xmax)
    T = a.nsteps * ev.dt * ev.U               # t* units
    n = len(ev.q0)
    print('turbulence %s;  cells %d, state %d, T = %d x %.3e s = %.3f t*' % (('in the state' if a.full else 'slaved (reset each call)'), mesh.nc, n, a.nsteps, ev.dt, T), flush=True)
    t0 = time.time()
    yb = ev.run(ev.q0)
    d = (yb - ev.q0) / ev.scale
    print('base flow drift over T: rms of ||A(q0)-q0|| per field in scaled units = %.3e   (%.1f s per evaluation)' %
          (math.sqrt(float(np.sum(ev.w * d * d)) / ev.nf), time.time() - t0), flush=True)

    def Alin(v):                              # v in scaled units, unit norm
        v = v * ev.mask
        # amplitude: eps, but never more than 'maxrel' of the local scale in any cell (Krylov vectors can be very peaked in the
        # thin wall cells, a unit-norm vector would then be an O(1) perturbation there)
        e = min(a.eps, a.maxrel / max(np.max(np.abs(v)), 1e-300))
        yp = ev.run(ev.q0 + e * ev.scale * v)
        if a.central:
            ym = ev.run(ev.q0 - e * ev.scale * v)
            return ev.mask * (yp - ym) / (2 * e * ev.scale)
        return ev.mask * (yp - yb) / (e * ev.scale)

    # seed: smooth bump (u, v, p, T) around the upper-surface shock region
    xc, yc = mesh.cc[:, 0], mesh.cc[:, 1]
    g = np.exp(-((xc - a.seed_x) ** 2 + (yc - 0.05) ** 2) / a.seed_r ** 2)
    rng = np.random.default_rng(1)
    nz = [0 * g] * (ev.nf - 4)
    v0 = np.concatenate([g, g, g, g] + nz)
    v0 += 0.05 * np.concatenate([rng.standard_normal(mesh.nc) * g for _ in range(4)] + nz)
    v0 /= ev.norm(v0)
    V = [v0]; H = np.zeros((a.m + 1, a.m))
    for j in range(a.m):
        t1 = time.time()
        w = Alin(V[j])
        for _ in range(2):                    # modified Gram-Schmidt, twice
            for i in range(j + 1):
                h = float(np.sum(ev.w * V[i] * w)); H[i, j] += h; w = w - h * V[i]
        hn = ev.norm(w); H[j + 1, j] = hn
        V.append(w / hn)
        mu, Y = np.linalg.eig(H[:j + 1, :j + 1])
        lam = np.log(mu.astype(complex)) / T
        o = np.argsort(-lam.real)
        res = np.abs(hn * Y[-1, :]) / np.linalg.norm(Y, axis=0)
        print('step %2d (%.1f s): h_{j+1,j} = %.3e   leading Ritz: ' % (j + 1, time.time() - t1, hn) +
              '  '.join('%.4f%+.4fi (r %.0e)' % (lam[k].real, lam[k].imag, res[k]) for k in o[:3]), flush=True)
    m = a.m
    mu, Y = np.linalg.eig(H[:m, :m])
    lam = np.log(mu.astype(complex)) / T
    res = np.abs(H[m, m - 1] * Y[-1, :]) / np.linalg.norm(Y, axis=0)
    o = np.argsort(-lam.real)
    with open(os.path.join(work, 'ritz.txt'), 'w') as f:
        f.write('# T = %g t*, nsteps %d, m %d, eps %g   lambda in units of U_inf/c\n# sigma  omega  St_c=omega/2pi  |mu|  residual\n' % (T, a.nsteps, m, a.eps))
        for k in o:
            f.write('%.6f %.6f %.6f %.6f %.3e\n' % (lam[k].real, lam[k].imag, lam[k].imag / (2 * math.pi), abs(mu[k]), res[k]))
    print('\nleading eigenvalues (sigma, omega [U/c], St_c, |mu|, residual):')
    for k in o[:8]:
        print('  %9.5f %+9.5f  St %.4f  |mu| %.4f  res %.1e' % (lam[k].real, lam[k].imag, lam[k].imag / (2 * math.pi), abs(mu[k]), res[k]))
    # leading mode: pressure on the wall-adjacent cells
    k = o[0]
    Vm = np.array(V[:m]).T
    mode = Vm @ Y[:, k]
    nrm2 = [float(np.sum(ev.w[b * mesh.nc:(b + 1) * mesh.nc] * np.abs(mode[b * mesh.nc:(b + 1) * mesh.nc]) ** 2)) for b in range(ev.nf)]
    tot = sum(nrm2)
    print('leading mode: energy fraction of ' + ' '.join(('u', 'v', 'p', 'T', 'k', 'omega')[:ev.nf]) + ' = ' + ' '.join('%.3f' % (x / tot) for x in nrm2))
    for b, nm in enumerate(('u', 'v', 'p', 'T', 'k', 'omega')[:ev.nf]):
        fb = np.abs(mode[b * mesh.nc:(b + 1) * mesh.nc]) * mesh.vol ** 0.5
        i = int(np.argmax(np.abs(mode[b * mesh.nc:(b + 1) * mesh.nc])))
        print('   max |%s| at x = %.4f y = %.4f (cell %d, vol %.2e)' % (nm, mesh.cc[i, 0], mesh.cc[i, 1], i, mesh.vol[i]))
    ps = mode[2 * mesh.nc:3 * mesh.nc] * ev.scale[2 * mesh.nc:3 * mesh.nc]
    sw, nw = mesh.wall
    ow = mesh.own[sw:sw + nw]
    xw = mesh.cc[ow, 0]
    ph = ps[ow]; ph = ph / np.max(np.abs(ph))
    o2 = np.argsort(xw)
    np.savetxt(os.path.join(work, 'mode_wall_p.dat'), np.column_stack([xw[o2], mesh.cc[ow, 1][o2], ph.real[o2], ph.imag[o2], np.abs(ph)[o2]]),
               header='x y Re(p\') Im(p\') |p\'|   (leading mode, wall-adjacent cells, normalised)')
    try:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        good = res < 0.1
        ax[0].scatter(lam.real[~good], lam.imag[~good], s=14, c='0.7', label='residual > 0.1')
        ax[0].scatter(lam.real[good], lam.imag[good], s=26, c='C3', label='residual < 0.1')
        ax[0].axvline(0, c='k', lw=0.8); ax[0].set(xlim=(-1.2, 0.2), ylim=(-3, 3), xlabel='sigma  [U/c]', ylabel='omega  [U/c]', title='Ritz values, T = %.2f t*, m = %d' % (T, m))
        ax[0].legend(loc='upper left')
        yw = mesh.cc[ow, 1]
        for sel, lab, col in ((yw > 0, 'upper', 'b'), (yw <= 0, 'lower', 'g')):
            oo = np.argsort(xw[sel]); ax[1].plot(xw[sel][oo], np.abs(ph)[sel][oo], col, label=lab)
        ax[1].legend(); ax[1].set(xlabel='x/c (wall-adjacent cells)', ylabel="|p'| normalised", title='leading mode: wall pressure')
        plt.tight_layout(); plt.savefig(os.path.join(work, 'ritz.png'), dpi=110)
    except Exception as e:
        print('(no plot:', e, ')')
    print('wrote', os.path.join(work, 'ritz.txt'), 'and mode_wall_p.dat')


if __name__ == '__main__':
    main()
