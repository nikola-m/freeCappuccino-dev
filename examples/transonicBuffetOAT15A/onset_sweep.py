#!/usr/bin/env python3
"""
onset_sweep.py - buffet onset by global stability analysis over the angle of attack.

  python3 onset_sweep.py <workdir> --alphas 3.0 3.5 4.0 4.5 [--nsteps-march 1500 --nsteps-arn 20 --m 40
                         --exe ../../bin/cappuccino  + the mesh/model options of mkoat15a.py: --coords --camber --nt --nw --nr --y1 ...]

For every angle of attack (in the order given; the first one is started from the pseudo-time steady solution, the next ones from
the previous base flow by change_alpha.py):
  1. mkoat15a.py <workdir>/a<alpha>          (same mesh, new free-stream direction)
  2. march the unsteady solver (BDF1 dual time) for --nsteps-march steps until the flow is steady (stable cases)
  3. stability_arnoldi.py on the final state -> leading eigenvalue lambda = sigma + i omega
and writes <workdir>/onset.txt  (alpha, Cl, drift, sigma, omega, St, shock position) and the critical angle by linear
extrapolation of sigma(alpha) to zero through the last two stable points (sigma < 0).
Use only angles below the onset for the marching (an unstable base flow is not steady); the first angle with sigma > 0 or
with a limit-cycle in Cl(t) marks the onset - then use postbuffet.py on that run.
"""
import argparse, math, os, re, shutil, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))


def sh(cmd, cwd=None, log=None):
    f = open(log, 'w') if log else subprocess.DEVNULL
    r = subprocess.run(cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise RuntimeError('command failed: %s' % ' '.join(cmd))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('work'); ap.add_argument('--alphas', type=float, nargs='+', required=True)
    ap.add_argument('--nsteps-march', type=int, default=1500); ap.add_argument('--nsteps-arn', type=int, default=20)
    ap.add_argument('--m', type=int, default=40)
    ap.add_argument('--exe', default=os.path.join(HERE, '..', '..', 'bin', 'cappuccino'))
    a, rest = ap.parse_known_args()
    exe = os.path.abspath(a.exe); os.makedirs(a.work, exist_ok=True)
    rows = []; prev = None
    for al in a.alphas:
        d = os.path.join(a.work, 'a%g' % al)
        sh([sys.executable, os.path.join(HERE, 'mkoat15a.py'), d, '--alpha', str(al), '--nsteps', str(a.nsteps_march)] + rest)
        if prev is None:
            sh([exe, 'input-steady.nml', 'monitor', 'restart'], cwd=d)
            for f in ('wall_force_wall.dat', 'wall_pressure_wall.dat'):
                if os.path.exists(os.path.join(d, f)): os.remove(os.path.join(d, f))
        else:
            sh([sys.executable, os.path.join(HERE, 'change_alpha.py'), d, os.path.join(prev, 'restart')])
        sh([exe, 'input-unsteady.nml', 'monitor_u', 'restart'], cwd=d)
        shutil.copy(os.path.join(d, 'restart'), os.path.join(d, 'base.restart'))
        sh([sys.executable, os.path.join(HERE, 'postbuffet.py'), d, '--tmin', '0'], log=os.path.join(d, 'post.log'))
        sh([sys.executable, os.path.join(HERE, 'stability_arnoldi.py'), d, '--base', os.path.join(d, 'base.restart'),
            '--nsteps', str(a.nsteps_arn), '--m', str(a.m), '--exe', exe], log=os.path.join(d, 'arnoldi.log'))
        R = np.loadtxt(os.path.join(d, 'arn', 'ritz.txt'))
        lead = R[0]
        C = np.loadtxt(os.path.join(d, 'coefficients.dat')); xs = np.loadtxt(os.path.join(d, 'shock_position.dat'))
        drift = [l for l in open(os.path.join(d, 'arnoldi.log')) if 'drift' in l][0].split('=')[1].split()[0]
        rows.append((al, C[-1, 1], float(drift), lead[0], abs(lead[1]), abs(lead[2]), xs[-1, 1]))
        np.savetxt(os.path.join(a.work, 'onset.txt'), np.array(rows), header='alpha  Cl  base_drift  sigma  omega  St_c  x_shock', fmt='%.6g')
        print('alpha %.2f: Cl %.4f  sigma %+.4f  omega %.4f  St %.4f  x_s %.3f' % (al, C[-1, 1], lead[0], abs(lead[1]), abs(lead[2]), xs[-1, 1]), flush=True)
        prev = d
    A = np.array(rows)
    st = A[A[:, 3] < 0]
    if len(st) >= 2:
        x, y = st[-2:, 0], st[-2:, 3]
        ac = x[1] - y[1] * (x[1] - x[0]) / (y[1] - y[0])
        print('critical angle (linear extrapolation of sigma through the last two stable points): alpha_c = %.3f deg' % ac)


if __name__ == '__main__':
    main()
