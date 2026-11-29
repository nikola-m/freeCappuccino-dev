#!/usr/bin/env python3
"""
pcutil.py - helpers shared by mkpc.py (case generator) and postpc.py (post-processing) of the phase change examples.

  * native mesh + VTK templates: reuses build_mesh/write_native/tanh_stretch of examples/coupledPU/mkcase.py
  * 0/U, 0/T writers, input.nml writer
  * readers of the 'restart' file (gfortran unformatted sequential) and of 'phasechange.restart' (stream)
  * exact (Neumann) solution of the two-phase Stefan problem, for melting and for solidification
"""
import os, sys, math, struct, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'coupledPU'))
from mkcase import build_mesh, write_native, tanh_stretch   # noqa: E402


# ----------------------------------------------------------------------------------------------------------------------
#  Case files
# ----------------------------------------------------------------------------------------------------------------------
def write_field(root, name, init, patch_bc, vector=False):
    """0/<name>. patch_bc: [(patch, None | value)], None = zero gradient (Neumann), value = Dirichlet."""
    os.makedirs(os.path.join(root, '0'), exist_ok=True)
    fmt = (lambda v: '%g %g %g' % tuple(v)) if vector else (lambda v: '%.10g' % v)
    with open(os.path.join(root, '0', name), 'w') as f:
        f.write('internalField\n  uniform\n    %s\nboundaryField\n' % fmt(init))
        for patch, bc in patch_bc:
            if bc is None:
                f.write('%s\n  Neumann\n    zeroGradient\n' % patch)
            else:
                f.write('%s\n  Dirichlet\n    uniform\n      %s\n' % (patch, fmt(bc)))


def save_grid(root, xn, yn, **extra):
    d = dict(xn=list(map(float, xn)), yn=list(map(float, yn)), thickness=0.1)
    d.update(extra)
    with open(os.path.join(root, 'grid.json'), 'w') as f:
        json.dump(d, f, indent=1)


def load_grid(root):
    with open(os.path.join(root, 'grid.json')) as f:
        return json.load(f)


def write_input(root, p):
    """input.nml from the dictionary p, same layout and comments as the other examples."""
    txt = """&input_parameters
              title = '{title}'
        mesh_format = 'nativeMesh'
              lread = {lread}
              ltest = F
!
              calcU = {calcU}
               urfU = {urfU}, {urfU}, {urfU}
               gdsU = 1.0
           cSchemeU = '{cSchemeU}'
           dSchemeU = 'uncorrected'
            nrelaxU = 0
           lSolverU = 'bicgstab'
           maxiterU = 5
            tolAbsU = 1e-15
            tolRelU = 0.01
            pscheme = 'linear'
!
              calcP = {calcU}
               urfP = {urfP}
           lSolverP = 'iccg'
           maxiterP = 30
            tolAbsP = 1e-15
            tolRelP = 0.01
!
! Temperature: solved by the phase_change module because phaseChange = T. The convection scheme, the relaxation and the
! linear solver of the temperature equation are the usual cSchemeT, urfT, lSolverT ... 
!
              calcT = T
               urfT = 1.0
               gdsT = 1.0
           cSchemeT = '{cSchemeT}'
           dSchemeT = 'uncorrected'
            nrelaxT = 0
           lSolverT = 'bicgstab'
           maxiterT = 20
            tolAbsT = 1e-15
            tolRelT = 0.001
!
! Phase change: enthalpy-porosity method
!
        phaseChange = T
            pc_Tsol = {Tsol}       ! Solidus temperature [K]
            pc_Tliq = {Tliq}       ! Liquidus temperature [K], equal to pc_Tsol for a pure substance
              pc_cp = {cp}         ! Specific heat of both phases [J/(kg K)]
               pc_L = {L}          ! Latent heat of fusion [J/kg]
              pc_ks = {ks}         ! Thermal conductivity of the solid [W/(m K)]
              pc_kl = {kl}         ! Thermal conductivity of the liquid [W/(m K)]
          pc_Amush = {Amush}       ! Mushy zone constant C of the Darcy sink [kg/(m3 s)]
             pc_eps = {eps}         ! Small number in the Darcy sink
           pc_maxit = {pcmaxit}          ! Max. number of Newton iterations of the enthalpy equation
            pc_tolF = {tolF}      ! Tolerance on the change of the enthalpy (relative to Lc)
!
! Buoyancy
!
              lbuoy = {lbuoy}
         boussinesq = T
               tref = {tref}
              gravx = 0.0
              gravy = {gravy}
              gravz = 0.0
!
! Material properties of the liquid (density, viscosity, thermal expansion). 
! Prandtl number is viscos*pc_cp/pc_kl, here only for information.
!
             densit = {rho}
             viscos = {mu}
              pranl = {pr}
               beta = {beta}
!
! Unsteady simulation
!
         ltransient = T
                bdf = {bdf}
               bdf2 = {bdf2}
                 CN = F
              gauss = T
            limiter = 'no-limit'
             SIMPLE = T
              PISO = F
              ncorr = 1
              npcor = 1
           pRefCell = 1
          tolerance = {tol}
            NUMSTEP = {numstep}
           TIMESTEP = {dt}
             NZAPIS = {nzapis}
              MAXIT = {maxit}
/
"""
    d = dict(title='phase change', lread='F', calcU='T', urfU=0.7, urfP=0.3, cSchemeU='linearUpwind', cSchemeT='linearUpwind',
             Tsol=300.0, Tliq=300.0, cp=1000.0, L=1.0e5, ks=1.0, kl=1.0, Amush=1.0e8, eps=1.0e-3, pcmaxit=20,
             tolF=1e-6, lbuoy='F', tref=300.0, gravy=-9.81, rho=1000.0, mu=1.0e-3, pr=1.0, beta=1e-4,
             bdf='T', bdf2='F', tol=1e-6, numstep=100, dt=1.0, nzapis=100, maxit=1)
    d.update(p)
    d['pr'] = d['mu'] * d['cp'] / d['kl']
    with open(os.path.join(root, 'input.nml'), 'w') as f:
        f.write(txt.format(**d))


# ----------------------------------------------------------------------------------------------------------------------
#  Output readers
# ----------------------------------------------------------------------------------------------------------------------
def _records(fn):
    b = open(fn, 'rb').read(); o = 0; out = []
    while o < len(b):
        n = struct.unpack('<i', b[o:o + 4])[0]
        out.append(b[o + 4:o + 4 + n]); o += 8 + n
    return out


def read_restart(fn, ncells):
    """Fields of the first ncells cells from 'restart': dict with itime, time, u, v, w, p, T, flmass."""
    r = _records(fn)
    itime, time = struct.unpack('<id', r[0][:12])
    f = lambda k: np.frombuffer(r[k], dtype='<f8')
    return dict(itime=itime, time=time, flmass=f(1), u=f(2)[:ncells], v=f(3)[:ncells], w=f(4)[:ncells],
                p=f(5)[:ncells], T=f(8)[:ncells])


def read_fl(fn, ncells):
    b = np.fromfile(fn, dtype='<f8')
    return b[:ncells]


def read_history(fn):
    cols = ['time', 'itime', 'meltFraction', 'Vliquid', 'Tmin', 'Tmax', 'Umax', 'Qwall', 'dE', 'Ewall', 'imbalance',
            'dfmax', 'nsub']
    d = np.loadtxt(fn, comments='#')
    d = np.atleast_2d(d)
    return {c: d[:, i] for i, c in enumerate(cols)}


# ----------------------------------------------------------------------------------------------------------------------
#  Exact solution of the two-phase Stefan problem (Neumann) - semi-infinite domain, equal rho and cp of the phases
# ----------------------------------------------------------------------------------------------------------------------
def stefan_exact(rho, cp, L, Tm, Tw, Ti, k_near, k_far):
    """
    The phase next to the wall (x = 0, temperature Tw) has conductivity k_near, the far phase (initial temperature Ti)
    k_far. Melting: Tw > Tm > Ti, near = liquid. Solidification: Tw < Tm < Ti, near = solid.
    Interface s(t) = 2 lam sqrt(alpha_near t), lam from the Stefan condition
        k1 th1 exp(-lam^2) / (sqrt(pi a1) erf(lam)) - k2 th2 exp(-mu^2) / (sqrt(pi a2) erfc(mu)) = rho L lam sqrt(a1),
    th1 = |Tw-Tm|, th2 = |Ti-Tm|, mu = lam sqrt(a1/a2).
    Returns lam, s(t), T(x,t).
    """
    a1, a2 = k_near / (rho * cp), k_far / (rho * cp)
    th1, th2 = abs(Tw - Tm), abs(Ti - Tm)

    def F(lam):
        mu = lam * math.sqrt(a1 / a2)
        return (k_near * th1 * math.exp(-lam ** 2) / (math.sqrt(math.pi * a1) * math.erf(lam))
                - k_far * th2 * math.exp(-mu ** 2) / (math.sqrt(math.pi * a2) * math.erfc(mu))
                - rho * L * lam * math.sqrt(a1))

    lo, hi = 1e-9, 5.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if F(mid) > 0: lo = mid
        else: hi = mid
    lam = 0.5 * (lo + hi)
    mu = lam * math.sqrt(a1 / a2)

    def s(t):
        return 2.0 * lam * math.sqrt(a1 * t)

    def T(x, t):
        x = np.asarray(x, dtype=float)
        erf = np.vectorize(math.erf); erfc = np.vectorize(math.erfc)
        near = Tw + (Tm - Tw) * erf(x / (2 * math.sqrt(a1 * t))) / math.erf(lam)
        far = Ti + (Tm - Ti) * erfc(x / (2 * math.sqrt(a2 * t))) / math.erfc(mu)
        return np.where(x < s(t), near, far)

    return lam, s, T
