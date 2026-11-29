#!/usr/bin/env python3
"""
mkpc.py - generates the phase change test cases in the native freeCappuccino mesh format (polyMesh/, vtk/mesh/, 0/U, 0/T,
input.nml, grid.json). Run the case with:   cd <dir> ; cappuccino input.nml monitor restart

  python3 mkpc.py stefan <dir> [--mode melt|solidify] [--nx 200] [--Lx 0.2] [--tend 1000] [--dt 1.0]
                               [--ks 1] [--kl 1] [--dT 0.0] [--bdf2] [--stretch 0]
  python3 mkpc.py cavity <dir> [--material gallium|tin] [--nx 80] [--ny 56] [--tend 280] [--dt 0.5]
                               [--stretch 0] [--Amush 1e8] [--eps 1e-3] [--scheme linearUpwind|muscl|...]

stefan   1D two-phase Stefan problem, exact (Neumann) solution is compared by postpc.py. Heat conduction only (calcU = F).
         melt:      solid at Ti = Tm - 50 K, wall at x = 0 held at Tw = Tm + 50 K (liquid near the wall, mean Stefan number 0.5)
         solidify:  liquid at Ti = Tm + 50 K, wall at x = 0 held at Tw = Tm - 50 K
         --dT > 0 turns the pure substance into a mushy one, Tsol = Tm - dT/2, Tliq = Tm + dT/2.
cavity   Melting in a differentially heated rectangular cavity, natural convection in the melt (Boussinesq).
         gallium  Brent, Voller & Reid (1988) / Hannoun, Alexiades & Mai (2003): 0.0889 x 0.0635 m, Th = 311 K (left), 
                  Tc = Ti = 301.3 K (right), Tm = 302.78 K, adiabatic top and bottom, Ra = 7e5, Pr = 0.0216, St = 0.046.
         tin      Hannoun et al. (2003) (Le Quere & Gobin test): 0.1 x 0.1 m, Th = 508 K, Tc = Ti = Tm = 505 K, 
                  Ra = 2.25e5, Pr = 0.04, St = 0.01.
"""
import argparse, os
import numpy as np
from pcutil import build_mesh, write_native, tanh_stretch, write_field, save_grid, write_input


MATERIALS = {
    # Hannoun et al. (2003), Table 1 (with the Brent et al. gallium data); gravity 10 m/s2
    'gallium': dict(W=0.0889, H=0.0635, Tm=302.78, Th=311.0, Tc=301.3, Ti=301.3, rho=6093.0, cp=381.5, k=32.0, mu=1.81e-3,
                    L=80160.0, beta=1.2e-4, g=10.0, tend=280.0),
    'tin':     dict(W=0.1, H=0.1, Tm=505.0, Th=508.0, Tc=505.0, Ti=505.0, rho=7500.0, cp=200.0, k=60.0, mu=6.0e-3,
                    L=6.0e5, beta=2.67e-4, g=10.0, tend=2500.0),
}


def stefan(a):
    rho, cp, L, Tm = 1000.0, 1000.0, 1.0e5, 300.0
    if a.mode == 'melt':
        Tw, Ti = Tm + 50.0, Tm - 50.0
    else:
        Tw, Ti = Tm - 50.0, Tm + 50.0
    xn = a.Lx * tanh_stretch(a.nx, a.stretch)
    yn = np.array([0.0, a.Lx / 20.0])
    mesh = build_mesh(xn, yn)
    patches = [('wall-x0', 'wall', 'left'), ('wall-x1', 'wall', 'right'), ('sym-b', 'symmetry', 'bottom'),
               ('sym-t', 'symmetry', 'top'), ('front-back', 'empty', 'frontback')]
    info = write_native(a.dir, mesh, patches)
    write_field(a.dir, 'U', (0, 0, 0), [('wall-x0', (0, 0, 0)), ('wall-x1', (0, 0, 0)), ('sym-b', None), ('sym-t', None),
                                         ('front-back', None)], vector=True)
    write_field(a.dir, 'T', Ti, [('wall-x0', Tw), ('wall-x1', None), ('sym-b', None), ('sym-t', None), ('front-back', None)])
    nstep = int(round(a.tend / a.dt))
    # Pure substance: Tsol = Tliq = Tm. Mushy: linear fl(T) between Tsol and Tliq
    p = dict(title='Stefan problem, %s, 1D' % a.mode, calcU='F', Tsol=Tm - 0.5 * a.dT, Tliq=Tm + 0.5 * a.dT, cp=cp, L=L,
             ks=a.ks, kl=a.kl, rho=rho, numstep=nstep, dt=a.dt, nzapis=nstep, maxit=1, bdf='F' if a.bdf2 else 'T',
             bdf2='T' if a.bdf2 else 'F', tol=1e-6)
    write_input(a.dir, p)
    save_grid(a.dir, xn, yn, kind='stefan', mode=a.mode, rho=rho, cp=cp, L=L, Tm=Tm, Tw=Tw, Ti=Ti, ks=a.ks, kl=a.kl,
              dT=a.dT, tend=a.tend, dt=a.dt)
    print(a.dir, info, 'steps', nstep)


def cavity(a):
    m = MATERIALS[a.material]
    if a.scheme is None:
        a.scheme = 'muscl' if a.material == 'tin' else 'linearUpwind'
    nx, ny = a.nx, a.ny
    xn = m['W'] * tanh_stretch(nx, a.stretch)
    yn = m['H'] * tanh_stretch(ny, a.stretch)
    mesh = build_mesh(xn, yn)
    patches = [('wall-hot', 'wall', 'left'), ('wall-cold', 'wall', 'right'), ('wall-bottom', 'wall', 'bottom'),
               ('wall-top', 'wall', 'top'), ('front-back', 'empty', 'frontback')]
    info = write_native(a.dir, mesh, patches)
    write_field(a.dir, 'U', (0, 0, 0), [('wall-hot', (0, 0, 0)), ('wall-cold', (0, 0, 0)), ('wall-bottom', (0, 0, 0)),
                                         ('wall-top', (0, 0, 0)), ('front-back', None)], vector=True)
    write_field(a.dir, 'T', m['Ti'], [('wall-hot', m['Th']), ('wall-cold', m['Tc']), ('wall-bottom', None),
                                      ('wall-top', None), ('front-back', None)])
    tend = a.tend if a.tend else m['tend']
    nstep = int(round(tend / a.dt))
    p = dict(title='Melting of %s in a side heated cavity' % a.material, calcU='T', Tsol=m['Tm'], Tliq=m['Tm'], cp=m['cp'],
             L=m['L'], ks=m['k'], kl=m['k'], Amush=a.Amush, eps=a.eps, rho=m['rho'], mu=m['mu'], beta=m['beta'],
             lbuoy='T', tref=m['Tm'], gravy=-m['g'], numstep=nstep, dt=a.dt, nzapis=a.nzapis or nstep, maxit=a.maxit,
             urfU=a.urfU, urfP=a.urfP, cSchemeU=a.scheme, cSchemeT=a.scheme, tol=a.tol,
             bdf='F' if a.bdf2 else 'T', bdf2='T' if a.bdf2 else 'F')
    write_input(a.dir, p)
    save_grid(a.dir, xn, yn, kind='cavity', material=a.material, tend=tend, dt=a.dt, **{k: v for k, v in m.items() if k != 'tend'})
    print(a.dir, info, 'steps', nstep)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='case', required=True)
    s = sub.add_parser('stefan'); s.add_argument('dir')
    s.add_argument('--mode', choices=['melt', 'solidify'], default='melt')
    s.add_argument('--nx', type=int, default=200); s.add_argument('--Lx', type=float, default=0.2)
    s.add_argument('--tend', type=float, default=1000.0); s.add_argument('--dt', type=float, default=1.0)
    s.add_argument('--ks', type=float, default=1.0); s.add_argument('--kl', type=float, default=1.0)
    s.add_argument('--dT', type=float, default=0.0); s.add_argument('--stretch', type=float, default=0.0)
    s.add_argument('--bdf2', action='store_true')
    c = sub.add_parser('cavity'); c.add_argument('dir')
    c.add_argument('--material', choices=list(MATERIALS), default='gallium')
    c.add_argument('--nx', type=int, default=80); c.add_argument('--ny', type=int, default=56)
    c.add_argument('--tend', type=float, default=0.0); c.add_argument('--dt', type=float, default=0.5)
    c.add_argument('--stretch', type=float, default=0.0)
    c.add_argument('--Amush', type=float, default=1.0e8); c.add_argument('--eps', type=float, default=1.0e-3)
    c.add_argument('--scheme', default=None, help='convection scheme for U and T; default linearUpwind (gallium), muscl (tin, linearUpwind overshoots the wall temperature there)')
    c.add_argument('--urfU', type=float, default=0.7); c.add_argument('--urfP', type=float, default=0.3)
    c.add_argument('--maxit', type=int, default=10); c.add_argument('--tol', type=float, default=1e-5)
    c.add_argument('--nzapis', type=int, default=0); c.add_argument('--bdf2', action='store_true')
    a = ap.parse_args()
    os.makedirs(os.path.join(a.dir, 'vtk', 'mesh'), exist_ok=True)
    stefan(a) if a.case == 'stefan' else cavity(a)


if __name__ == '__main__':
    main()
