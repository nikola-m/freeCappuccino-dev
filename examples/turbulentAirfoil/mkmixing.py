#!/usr/bin/env python3
"""
mkmixing.py - two-stream plane mixing layer (U_hi = 1, U_lo = 0.3, nu = 1e-5) between two distant walls, for hybrid RANS-LES
trigger tests (FS-DES, CA_DDES, DDES, SAS). The inlet is split at y = 0 into 'inlet-hi' and 'inlet-lo'; the free shear layer
forms downstream of the split, far from the walls. 2D, one cell thick ('empty' front/back), grid clustered at y = 0.

  python3 mkmixing.py <dir> [--model FS_DES_k_omega_sst] [--nx 120 --ny 80 --Lx 12 --H 5 --dt 0.02 --numstep 1500 --steady]

Run:  cappuccino input-turb.nml monitor restart .  Needs mkcase.py of ../coupledPU.
"""
import argparse, math, os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'coupledPU'))
from mkcase import build_mesh, write_native, write_input   # noqa: E402

UHI, ULO = 1.0, 0.3
PATCHES = ['inlet-hi', 'inlet-lo', 'outlet', 'wall-t', 'wall-b', 'front-back']


def field(root, name, val, inval, wall):
    t = ['internalField', '  uniform', '    %s' % val, 'boundaryField']
    for p in PATCHES:
        if p.startswith('inlet'):
            t += [p, '  Dirichlet', '    uniform', '      %s' % inval[p]]
        elif p == 'outlet':
            t += [p, '  Neumann', '    zeroGradient']
        elif p.startswith('wall'):
            t += [p, '  Dirichlet', '    uniform', '      %s' % wall]
        else:
            t += [p, '  empty']
    open(os.path.join(root, '0', name), 'w').write('\n'.join(t) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('dir'); ap.add_argument('--model', default='FS_DES_k_omega_sst')
    ap.add_argument('--nx', type=int, default=120); ap.add_argument('--ny', type=int, default=80)
    ap.add_argument('--Lx', type=float, default=12.0); ap.add_argument('--H', type=float, default=5.0)
    ap.add_argument('--dt', type=float, default=0.02); ap.add_argument('--numstep', type=int, default=1500)
    ap.add_argument('--steady', action='store_true')
    a = ap.parse_args()
    b = 2.0
    s = np.linspace(-1, 1, a.ny + 1)
    yn = 0.5 * a.H * np.sinh(b * s) / math.sinh(b)            # clustered at the splitter line y = 0
    xn = np.linspace(0, a.Lx, a.nx + 1)
    mesh = build_mesh(xn, yn)
    yc = 0.5 * (yn[1:] + yn[:-1])
    left = mesh['bnd']['left']                                 # ordered by j
    mesh['bnd']['left_hi'] = [f for j, f in enumerate(left) if yc[j] > 0]
    mesh['bnd']['left_lo'] = [f for j, f in enumerate(left) if yc[j] < 0]
    patches = [('inlet-hi', 'inlet', 'left_hi'), ('inlet-lo', 'inlet', 'left_lo'), ('outlet', 'outlet', 'right'),
               ('wall-t', 'wall', 'top'), ('wall-b', 'wall', 'bottom'), ('front-back', 'empty', 'frontback')]
    os.makedirs(a.dir, exist_ok=True)
    info = write_native(a.dir, mesh, patches)
    os.makedirs(os.path.join(a.dir, '0'), exist_ok=True); os.makedirs(os.path.join(a.dir, 'vtk'), exist_ok=True)
    um = 0.5 * (UHI + ULO)
    field(a.dir, 'U', '%g 0 0' % um, {'inlet-hi': '%g 0 0' % UHI, 'inlet-lo': '%g 0 0' % ULO}, '0 0 0')
    k0 = 1e-4; om0 = k0 / (10 * 1e-5)                         # inlet nu_t/nu = 10
    field(a.dir, 'k', k0, {'inlet-hi': k0, 'inlet-lo': k0}, 1e-10)
    field(a.dir, 'omega', om0, {'inlet-hi': om0, 'inlet-lo': om0}, om0)
    field(a.dir, 'epsilon', 0.09 * k0 * om0, {'inlet-hi': 0.09 * k0 * om0, 'inlet-lo': 0.09 * k0 * om0}, 0.09 * k0 * om0)
    write_input(a.dir, 'input-turb.nml', title='mixing layer', nu=1e-5, urfU=0.7 if not a.steady else 0.5,
                urfP=0.3 if not a.steady else 0.2, numstep=a.numstep, tol='1e-6')
    t = open(os.path.join(a.dir, 'input-turb.nml')).read()
    t = re.sub(r"TurbModel = '[^']*'", "TurbModel = '%s'" % a.model, t)
    if not a.steady:
        t = t.replace("ltransient = F", "ltransient = T\n               bdf2 = T")
        t = t.replace("TIMESTEP = 1.0", "TIMESTEP = %g" % a.dt).replace("MAXIT = 1", "MAXIT = 4")
    open(os.path.join(a.dir, 'input-turb.nml'), 'w').write(t)
    print(a.dir, info, a.model)


if __name__ == '__main__':
    main()
