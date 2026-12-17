#!/usr/bin/env python3
"""
mkhartmann2d.py - 2D Hartmann channel (one cell deep) for the MHD solver, built from the channel case maker of
examples/coupledPU (nativeMesh, patches inlet, outlet, wall-t, wall-b, front-back).

  python3 mkhartmann2d.py <dir> [--Ha 10] [--nx 40 --ny 20 --Lx 8] [--Bz]      # writes the case
  python3 mkhartmann2d.py <dir> --check                                         # compares u(y) of <dir>/restart with theory

The channel has height 1 (half height a = 0.5), mean velocity 1, density 1, viscosity 1, conductivity sigma = 1, B0 = Ha/a.
By default B = (0, B0, 0): the potential gradient vanishes and the fully developed solution is the Hartmann profile
    u(y) = Umean / (1 - tanh(Ha)/Ha) * ( 1 - cosh(Ha y/a)/cosh(Ha) ).
With --Bz the field is B = (0, 0, B0) (across the thickness): then (u x B) has a non-zero divergence, the electric potential
is not trivial, and the case is a more demanding test of the Epot equation (e.g. serial vs parallel run).

Run (serial or after `decomposeMesh N`): cappuccino input.nml monitor restart
"""
import argparse, math, os, subprocess, sys

here = os.path.dirname(os.path.abspath(__file__))
mkcase = os.path.join(here, '..', 'coupledPU', 'mkcase.py')


def write_case(a):
    subprocess.check_call([sys.executable, mkcase, 'channel', a.dir, '--nx', str(a.nx), '--ny', str(a.ny),
                           '--Lx', str(a.Lx), '--outlet', 'outlet'], stdout=subprocess.DEVNULL)
    B0 = a.Ha / 0.5
    B = '0 0 %g' % B0 if a.Bz else '0 %g 0' % B0
    with open(os.path.join(a.dir, '0', 'B'), 'w') as f:
        f.write('internalField\n  uniform\n    %s\nboundaryField\n' % B)
        for name, bc in (('inlet', 'D'), ('outlet', 'N'), ('wall-t', 'D'), ('wall-b', 'D'), ('front-back', 'N')):
            if bc == 'D':
                f.write('%s\n  Dirichlet\n    uniform\n      %s\n' % (name, B))
            else:
                f.write('%s\n  Neumann\n    zeroGradient\n' % name)
    inp = open(os.path.join(a.dir, 'input-simple.nml')).read()
    inp = inp.replace('viscos = 0.01', 'viscos = 1.0').replace('NUMSTEP = 20000', 'NUMSTEP = 400')
    inp = inp.replace('tolerance = 1e-9', 'tolerance = 1e-12')
    inp = inp.replace('\n/', "\n calcEpot = T\n urfEpot = 0.8\n lSolverEpot = 'iccg'\n maxiterEpot = 200\n"
                      " tolAbsEpot = 1e-15\n tolRelEpot = 1e-8\n/", 1) if inp.rstrip().endswith('/') else inp
    open(os.path.join(a.dir, 'input.nml'), 'w').write(inp)
    print('case written to', a.dir, '(Ha = %g)' % a.Ha)


def check(a):
    import numpy as np
    sys.path.insert(0, os.path.join(here, '..', 'coupledPU'))
    from read_restart import load               # helper of the coupledPU examples
    nc = a.nx * a.ny
    big = [x for x in load(os.path.join(a.dir, 'restart'))[1] if len(x) >= nc]   # flmass, u, v, w, p, ...
    u = big[1][:nc].reshape(a.ny, a.nx)
    i = int(0.75*a.nx)
    y = (np.arange(a.ny) + 0.5)/a.ny - 0.5
    ua = (1.0/(1.0 - math.tanh(a.Ha)/a.Ha))*(1.0 - np.cosh(a.Ha*y/0.5)/math.cosh(a.Ha))
    print('column %d: centre u = %.4f (Hartmann %.4f), max |u - u_Hartmann| = %.3e' % (i, u[a.ny//2, i], ua[a.ny//2],
          abs(u[:, i] - ua).max()))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('dir')
    ap.add_argument('--Ha', type=float, default=10.0)
    ap.add_argument('--nx', type=int, default=40); ap.add_argument('--ny', type=int, default=20)
    ap.add_argument('--Lx', type=float, default=8.0)
    ap.add_argument('--Bz', action='store_true')
    ap.add_argument('--check', action='store_true')
    a = ap.parse_args()
    check(a) if a.check else write_case(a)
