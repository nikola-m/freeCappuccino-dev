#!/usr/bin/env python3
"""
mkoat15a.py - transonic buffet on an OAT15A-type supercritical airfoil: mesh + case set-up for freeCappuccino.

  python3 mkoat15a.py <dir> [--coords OAT15A.dat] [--camber 0.01] [--M 0.73 --Re 3e6 --alpha 3.5 --nt 201 --nw 50 --nr 75
                           --R 50 --y1 5e-6 --model k_omega_sst --dt 2e-4 --nsteps 6000 --maxit 8 --scheme linearUpwind --bdf2]

Geometry : --coords <file> reads the real OAT15A (see oat15a_profile.py); without it a clearly labelled SUPERCRITICAL STAND-IN
           of 12.3 % thickness is used (not the ONERA section).  Sharp trailing edge.
Mesh     : C-grid of ../coupledPU/mkairfoil.py (wake cut, wall-normal first cell y1 -> y+ < 1 at Re = 3e6 for y1 = 5e-6).
Flow     : chord 1 m, p_inf = 101325 Pa, T_inf = 288.15 K, M, alpha as given, mu from Re_c (mu = rho U / Re).  This is a
           SCALED version of the wind-tunnel case: the same M, Re_c, alpha; time is in seconds of the chord-1 m flow,
           t* = t U_inf / c = t * U_inf.  Far field: characteristic ('riemann') on both patches.
Turbulence: TurbModel (default k_omega_sst; only two-scalar models are set up here), first-order convection and urf 0.5 for the
           turbulence scalars, constant viscosity (the Sutherland law would overwrite the eddy viscosity, see the documentation).
Writes   : polyMesh/, 0/{U,p,T,k,omega}, input-steady.nml (all-speeds SIMPLE, pseudo-time, steady), input-unsteady.nml
           (BDF1 dual time, BDF2 with --bdf2; lread = T: continues from the restart of the steady run), monitors, info.txt, case.txt.
"""
import argparse, os, re, sys, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'coupledPU')); sys.path.insert(0, HERE)
import numpy as np
import mkairfoil as mk
import oat15a_profile as prof


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('dir'); ap.add_argument('--coords', default=None)
    ap.add_argument('--M', type=float, default=0.73); ap.add_argument('--Re', type=float, default=3e6)
    ap.add_argument('--alpha', type=float, default=3.5)
    ap.add_argument('--camber', type=float, default=0.01, help='stand-in only: extra aft camber (fraction of chord)')
    ap.add_argument('--nt', type=int, default=201); ap.add_argument('--nw', type=int, default=50)
    ap.add_argument('--nr', type=int, default=75); ap.add_argument('--R', type=float, default=50.0)
    ap.add_argument('--y1', type=float, default=5e-6); ap.add_argument('--model', default='k_omega_sst')
    ap.add_argument('--Tu', type=float, default=0.1); ap.add_argument('--nutr', type=float, default=1.0)
    ap.add_argument('--dt', type=float, default=2e-4); ap.add_argument('--nsteps', type=int, default=6000)
    ap.add_argument('--maxit', type=int, default=8); ap.add_argument('--scheme', default='linearUpwind')
    ap.add_argument('--steady-iters', type=int, default=1500); ap.add_argument('--cfl', type=float, default=5.0)
    ap.add_argument('--bdf2', action='store_true', help='BDF2 instead of BDF1 (diverges with k_omega_sst, see README)')
    ap.add_argument('--ramp', type=int, default=300); ap.add_argument('--urfP', type=float, default=0.3)
    a = ap.parse_args()
    fu, fl = prof.from_file(a.coords) if a.coords else prof.standin(camber=a.camber)

    def nodes(N, t=0.12, lam=0.1):          # same x distribution as the NACA generator, OAT15A-type ordinates
        h = N // 2
        tau = np.arange(h + 1) / h
        xl = (1 - lam) * 0.5 * (1 + np.cos(math.pi * tau)) + lam * (1 - tau) ** 2
        x = np.concatenate([xl, xl[::-1][1:]])
        y = np.concatenate([fl(x[:h + 1]), fu(x[h + 1:])])
        y[0] = y[-1] = 0.0
        return np.column_stack([x, y])
    mk.airfoil_nodes_c = nodes

    argv = [a.dir, '--grid', 'c', '--nt', str(a.nt), '--nw', str(a.nw), '--nr', str(a.nr), '--R', str(a.R), '--y1', str(a.y1),
            '--Re', str(a.Re), '--M', str(a.M), '--alpha', str(a.alpha), '--farfield', 'riemann']
    sys.argv = ['mkairfoil.py'] + argv
    mk.main()
    info = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(a.dir, 'info.txt'))}
    U, mu, rho = info['Uinf'], info['mu'], info['rhoinf']; nu = mu / rho
    k = 1.5 * (U * a.Tu / 100.0) ** 2; om = k / (a.nutr * nu)

    def scalar(name, val, wall):
        t = ['internalField', '  uniform', '    %g' % val, 'boundaryField']
        for n in ('wall', 'far-in', 'far-out', 'front-back'):
            t.append(n)
            if n == 'wall': t += ['  Dirichlet', '    uniform', '      %g' % wall]
            elif n == 'front-back': t += ['  empty']
            else: t += ['  Dirichlet', '    uniform', '      %g' % val]
        open(os.path.join(a.dir, '0', name), 'w').write('\n'.join(t) + '\n')
    scalar('k', k, 1e-12); scalar('omega', om, om)

    txt = open(os.path.join(a.dir, 'input-allspeeds.nml')).read()
    txt = txt.replace("title = 'NACA0012", "title = '%s" % ('OAT15A' if a.coords else 'OAT15A-type STAND-IN'))
    txt = txt.replace('SIMPLE = F', 'SIMPLE = T').replace('COUPLED = T', 'COUPLED = F').replace('calcEn = F', 'calcEn = T')
    txt = re.sub(r"cpl_sutherland = \w", "cpl_sutherland = F", txt)
    txt = re.sub(r"TurbModel = '[^']*'", "TurbModel = '%s'" % a.model, txt)
    txt = txt.replace("'linearUpwind'", "'%s'" % a.scheme)
    extra = ''.join("          TurbModel%%Scalar(%d)%%urf = 0.5\n          TurbModel%%Scalar(%d)%%gds = 0.0\n" % (i, i) for i in (1, 2))
    txt = txt.replace("TurbModel = '%s'\n" % a.model, "TurbModel = '%s'\n%s" % (a.model, extra))
    txt = re.sub(r"tolerance = [0-9.e-]+", "tolerance = 1e-14", txt)
    txt = re.sub(r"urfU = [0-9., ]+", "urfU = 0.5, 0.5, 0.5", txt)
    common = "  ASIMPLE = T\n  ncorr = 1\n  npcor = 1\n  asimple_urfP = %g\n  asimple_beta = 0.0\n" % a.urfP
    steady = txt.replace('MAXIT = 1\n/', 'MAXIT = 1\n' + common + '  asimple_pseudoCFL = %g\n  asimple_cflRamp = %d\n/' % (a.cfl, a.ramp))
    steady = re.sub(r"NUMSTEP = \d+", "NUMSTEP = %d" % a.steady_iters, steady)
    steady = re.sub(r"NZAPIS = \d+", "NZAPIS = %d" % 500, steady)
    open(os.path.join(a.dir, 'input-steady.nml'), 'w').write(steady)
    uns = txt.replace('ltransient = F', 'ltransient = T').replace('lread = F', 'lread = T')
    uns = re.sub(r'\bbdf2 = F', 'bdf2 = T', uns) if a.bdf2 else re.sub(r'\bbdf = F', 'bdf = T', uns)
    uns = re.sub(r"TIMESTEP = [0-9.e-]+", "TIMESTEP = %g" % a.dt, uns)
    uns = re.sub(r"NUMSTEP = \d+", "NUMSTEP = %d" % a.nsteps, uns)
    uns = re.sub(r"NZAPIS = \d+", "NZAPIS = %d" % 500, uns)
    uns = re.sub(r"MAXIT = \d+", "MAXIT = %d" % a.maxit, uns)
    uns = uns.replace('MAXIT = %d\n/' % a.maxit, 'MAXIT = %d\n' % a.maxit + common + '  asimple_pseudoCFL = 0\n/')
    open(os.path.join(a.dir, 'input-unsteady.nml'), 'w').write(uns)
    open(os.path.join(a.dir, 'monitors'), 'w').write('2\nwall_force wall\nwall_pressure wall\n')
    with open(os.path.join(a.dir, 'case.txt'), 'w') as f:
        f.write('model %s\ngeometry %s\n' % (a.model, a.coords or 'STAND-IN (not OAT15A) camber %g' % a.camber))
    print('U_inf %.3f m/s  mu %.4e  nu %.4e  k %.3e omega %.3e  tflow = c/U = %.4e s' % (U, mu, nu, k, om, 1 / U))


if __name__ == '__main__':
    main()
