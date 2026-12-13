#!/usr/bin/env python3
"""
mkcase.py - ERCOFTAC case 81, flow over periodic hills at Re_h = 10595, as a freeCappuccino 'nativeMesh' case.

    python3 mkcase.py <dir> [--model k_omega_sst] [--nx 160 --ny 150 --d1 2.5e-4]
    python3 mkcase.py <dir> --model k_epsilon_std --wallfunction          (high-Re models: coarse wall mesh)
    python3 mkcase.py --list                                              (models that can be generated)

Writes polyMesh/ (one cell deep), vtk/mesh/, 0/{U,k,epsilon,omega,nutilda}, input.nml, monitors, run, grid.npz
and grid.png.  Units: hill height h = 1, bulk velocity over the crest U_b = 1, density 1, viscosity 1/Re.

Boundaries:  in (empty), out (periodic, coupled to 'in'), bottom (wall), top (wall), frontAndBack (empty).
The flow rate is held by the constant mass flux forcing; its target 'magUbar' is the VOLUME average of u, which is
smaller than U_b because the cross section behind the crest is larger than at the crest:
    magUbar = U_b (L_y - h) L_x / (area of the x-y domain).
"""
import argparse
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hillgrid                                                                      # noqa: E402


def _load_common():
    """Mesh topology and native-format writers of examples/coupledPU/mkcase.py."""
    path = os.path.join(HERE, '..', 'coupledPU', 'mkcase.py')
    spec = importlib.util.spec_from_file_location('coupled_mkcase', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


RE = 10595.0
DZ = 0.1
PATCHES = ('in', 'out', 'bottom', 'top', 'frontAndBack')   # 3D: front, back

# name: (fields in 0/, low-Re mesh?, scalar settings {slot: (urf, gds)}, omega definition)
MODELS = {
    'k_omega_sst':               (('k', 'omega'), True, {1: (0.7, 1.0), 2: (0.7, 1.0)}, 'sst'),
    'k_omega_earsm_wj':          (('k', 'omega'), True, {1: (0.6, 1.0), 2: (0.6, 1.0)}, 'sst'),
    'easm_rumsey_gatski_komega': (('k', 'omega'), True, {1: (0.6, 1.0), 2: (0.6, 1.0)}, 'eps/k'),
    'Spalart_Allmaras':          (('nutilda',), True, {1: (0.7, 1.0)}, None),
    'k_epsilon_zeta_f':          (('k', 'epsilon'), True, {1: (0.3, 0.0), 2: (0.3, 0.0), 3: (0.3, 0.0), 4: (0.5, 0.0)}, None),
    'k_epsilon_std_2lewt':       (('k', 'epsilon'), True, {1: (0.6, 1.0), 2: (0.6, 1.0)}, None),
    'k_epsilon_rlzb_2lewt':      (('k', 'epsilon'), True, {1: (0.6, 1.0), 2: (0.6, 1.0)}, None),
    'ebrsm':                     (('k', 'epsilon'), True,
                                  {**{i: (0.5, 1.0) for i in range(1, 8)}, 8: (1.0, 0.0)}, None),
    'k_epsilon_std':             (('k', 'epsilon'), False, {1: (0.6, 1.0), 2: (0.6, 1.0)}, None),
    'k_epsilon_rng':             (('k', 'epsilon'), False, {1: (0.6, 1.0), 2: (0.6, 1.0)}, None),
    'k_epsilon_rlzb':            (('k', 'epsilon'), False, {1: (0.6, 1.0), 2: (0.6, 1.0)}, None),
    'earsm_gatski_speziale':     (('k', 'epsilon'), False, {1: (0.5, 1.0), 2: (0.5, 1.0)}, None),
    'rsm_full':                  (('k', 'epsilon'), False, {i: (0.4, 1.0) for i in range(1, 8)}, None),
    'none':                      ((), True, {}, None),
}


# under-relaxation of velocity and pressure, where the default (0.7, 0.3) is not stable
URF_UP = {'k_epsilon_zeta_f': (0.5, 0.2)}
# default maximum number of iterations, where 20000 is not enough
NZ = 1
NUMSTEP = {'k_epsilon_zeta_f': 40000}


def build(case, nx, ny, d1, stretch):
    com = _load_common()
    X, Y, q = hillgrid.generate(nx, ny, d1, **stretch)
    if q['min_area'] <= 0.0:
        sys.exit('mkcase: the grid has inverted cells')
    # topology from the common structured writer, then the curvilinear node coordinates (same node ordering)
    mesh = com.build_mesh(np.arange(nx + 1.0), np.arange(ny + 1.0))
    mesh['pts'] = [(float(X[j, i]), float(Y[j, i]), DZ * k) for k in range(2) for j in range(ny + 1) for i in range(nx + 1)]
    patches = [('in', 'empty', 'left'), ('out', 'periodic', 'right'), ('bottom', 'wall', 'bottom'),
               ('top', 'wall', 'top'), ('frontAndBack', 'empty', 'frontback')]
    info = com.write_native(case, mesh, patches)
    # the periodic patch carries the start face of its twin as a fifth entry
    path = os.path.join(case, 'polyMesh', 'boundary')
    lines = open(path).read().split('\n')
    start_in = [l.split()[3] for l in lines if l.startswith('in ')][0]
    lines = [l + ' ' + start_in if l.startswith('out ') else l for l in lines]
    with open(path, 'w') as f:
        f.write('\n'.join(lines))
    return X, Y, q, info


def build3d(case, nx, ny, d1, stretch, nz, lz):
    """Spanwise-periodic 3D variant: nz layers of thickness lz/nz, patches in/out (x), bottom/top, front/back (z)."""
    com = _load_common()
    X, Y, q = hillgrid.generate(nx, ny, d1, **stretch)
    if q['min_area'] <= 0.0:
        sys.exit('mkcase: the grid has inverted cells')
    nid = lambda i, j, k: 1 + i + (nx + 1) * (j + (ny + 1) * k)
    cid = lambda i, j, k: 1 + i + nx * (j + ny * k)
    pts = [(float(X[j, i]), float(Y[j, i]), lz * k / nz) for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)]
    inner = []
    for k in range(nz):
        for j in range(ny):
            for i in range(1, nx):
                inner.append((cid(i - 1, j, k), cid(i, j, k), [nid(i, j, k), nid(i, j + 1, k), nid(i, j + 1, k + 1), nid(i, j, k + 1)]))
        for j in range(1, ny):
            for i in range(nx):
                inner.append((cid(i, j - 1, k), cid(i, j, k), [nid(i, j, k), nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j, k)]))
    for k in range(1, nz):
        for j in range(ny):
            for i in range(nx):
                inner.append((cid(i, j, k - 1), cid(i, j, k), [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k)]))
    inner.sort(key=lambda t: (t[0], t[1]))
    bnd = {'left': [], 'right': [], 'bottom': [], 'top': [], 'front': [], 'back': []}
    for k in range(nz):
        for j in range(ny):
            bnd['left'].append((cid(0, j, k), [nid(0, j, k), nid(0, j, k + 1), nid(0, j + 1, k + 1), nid(0, j + 1, k)]))
            bnd['right'].append((cid(nx - 1, j, k), [nid(nx, j, k), nid(nx, j + 1, k), nid(nx, j + 1, k + 1), nid(nx, j, k + 1)]))
    for k in range(nz):
        for i in range(nx):
            bnd['bottom'].append((cid(i, 0, k), [nid(i, 0, k), nid(i + 1, 0, k), nid(i + 1, 0, k + 1), nid(i, 0, k + 1)]))
            bnd['top'].append((cid(i, ny - 1, k), [nid(i, ny, k), nid(i, ny, k + 1), nid(i + 1, ny, k + 1), nid(i + 1, ny, k)]))
    for j in range(ny):
        for i in range(nx):
            bnd['front'].append((cid(i, j, 0), [nid(i, j, 0), nid(i, j + 1, 0), nid(i + 1, j + 1, 0), nid(i + 1, j, 0)]))
            bnd['back'].append((cid(i, j, nz - 1), [nid(i, j, nz), nid(i + 1, j, nz), nid(i + 1, j + 1, nz), nid(i, j + 1, nz)]))
    mesh = dict(nx=nx, ny=ny, pts=pts, inner=inner, bnd=bnd)
    patches = [('in', 'empty', 'left'), ('out', 'periodic', 'right'), ('bottom', 'wall', 'bottom'), ('top', 'wall', 'top'),
               ('front', 'empty', 'front'), ('back', 'periodic', 'back')]
    info = com.write_native(case, mesh, patches)
    path = os.path.join(case, 'polyMesh', 'boundary')
    lines = open(path).read().split('\n')
    twin = {'out': 'in', 'back': 'front'}
    start = {l.split()[0]: l.split()[3] for l in lines if l.strip() and not l.startswith('#')}
    lines = [l + ' ' + start[twin[l.split()[0]]] if l.strip() and l.split()[0] in twin else l for l in lines]
    with open(path, 'w') as f:
        f.write('\n'.join(lines))
    return X, Y, q, info


def write_field(case, name, internal, wall):
    """wall: None = zero gradient at the walls, otherwise the Dirichlet value."""
    with open(os.path.join(case, '0', name), 'w') as f:
        f.write('internalField\n  uniform\n    %.8g\nboundaryField\n' % internal)
        for patch in PATCHES:
            if wall is not None and patch in ('bottom', 'top'):
                f.write('%s\n  Dirichlet\n    uniform\n      %.8g\n' % (patch, wall))
            else:
                f.write('%s\n  Neumann\n    zeroGradient\n' % patch)


INPUT = """&input_parameters
              title = 'Periodic hill Re_h = {re:g}, {model}'
        mesh_format = 'nativeMesh'
              lread = F
              ltest = F
!
              calcU = T
               urfU = {urfU:g}, {urfU:g}, {urfU:g}
               gdsU = 1.0
           cSchemeU = 'linearUpwind'
           dSchemeU = 'skewness'
           lSolverU = 'bicgstab'
           maxiterU = 5
            tolAbsU = 1e-14
            tolRelU = 0.1
            pscheme = 'linear'
!
              calcP = T
               urfP = {urfP:g}
           lSolverP = 'iccg'
           maxiterP = 100
            tolAbsP = 1e-14
            tolRelP = 0.05
!
          TurbModel%name = '{model}'
{scalars}!
             densit = 1.0
             viscos = {nu:.10e}
              pranl = 1.0
!
         ltransient = F
              gauss = T
            limiter = 'no-limit'
!
             SIMPLE = T
              ncorr = 1
              npcor = 1
           pRefCell = 1
          tolerance = {tol:g}
            numstep = {numstep}
           timestep = 1.0
             nzapis = {nzapis}
              maxit = 1
!
        const_mflux = T
            magUbar = {magUbar:.10f}
/
"""


def write_case_files(case, model, X, Y, numstep, tol, wallfunction):
    com = _load_common()
    fields, lowre, scal, omega_def = MODELS[model]
    nx, ny = X.shape[1] - 1, X.shape[0] - 1
    nu = 1.0 / RE
    area = hillgrid.quality(X, Y)['area']
    magUbar = (hillgrid.LY - 1.0) * hillgrid.LX / area

    os.makedirs(os.path.join(case, '0'), exist_ok=True)
    com.write_U(case, (magUbar, 0.0, 0.0), [('in', None), ('out', None), ('bottom', (0, 0, 0)),
                                           ('top', (0, 0, 0))] + [(p_, None) for p_ in PATCHES[4:]])
    # initial turbulence: k = 0.01 U_b^2, nu_t/nu = 50
    k0, ratio = 0.01, 50.0
    eps0 = 0.09 * k0 ** 2 / (ratio * nu)
    om0 = eps0 / k0 if omega_def == 'eps/k' else k0 / (ratio * nu)
    write_field(case, 'k', k0, 0.0)
    write_field(case, 'epsilon', eps0, None)
    write_field(case, 'omega', om0, None)
    write_field(case, 'nutilda', 20.0 * nu, 0.0)

    urfU, urfP = URF_UP.get(model, (0.7, 0.3))
    if wallfunction:      # the wall function switching makes the iteration noisy with the default relaxation
        urfU, urfP = min(urfU, 0.5), min(urfP, 0.2)
        scal = {i: (min(u, 0.4), g) for i, (u, g) in scal.items()}
    scalars = ''
    for slot, (urf, gds) in sorted(scal.items()):
        scalars += '  TurbModel%%Scalar(%d)%%urf = %g\n  TurbModel%%Scalar(%d)%%gds = %g\n' % (slot, urf, slot, gds)
    with open(os.path.join(case, 'input.nml'), 'w') as f:
        f.write(INPUT.format(model=model, re=RE, nu=nu, scalars=scalars, numstep=numstep, nzapis=min(numstep, 2000),
                             tol=tol, magUbar=magUbar, urfU=urfU, urfP=urfP))
    with open(os.path.join(case, 'monitors'), 'w') as f:
        f.write("2\n'surf_avg_shear' 'bottom'\n'surf_avg_shear' 'top'\n")
    run = os.path.join(case, 'run')
    with open(run, 'w') as f:
        f.write('#!/bin/sh\n# CAPPUCCINO may hold the path of the executable\n'
                '${CAPPUCCINO:-cappuccino} input.nml monitor restart\n')
    os.chmod(run, 0o755)
    np.savez(os.path.join(case, 'grid.npz'), X=X, Y=Y, nx=nx, ny=ny, nu=nu, model=model, magUbar=magUbar, dz=DZ, nz=NZ)
    return magUbar


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('dir', nargs='?')
    ap.add_argument('--model', default='k_omega_sst', choices=sorted(MODELS))
    ap.add_argument('--nx', type=int, default=None, help='cells in x (even), default 160')
    ap.add_argument('--ny', type=int, default=None, help='cells in y, default 150 (wall functions: 44)')
    ap.add_argument('--d1', type=float, default=None, help='first cell height / h, default 2.5e-4 (wall functions: 0.08)')
    ap.add_argument('--wallfunction', action='store_true', help='coarse wall mesh for high-Re models')
    ap.add_argument('--numstep', type=int, default=None, help='maximum number of SIMPLE iterations, default 20000')
    ap.add_argument('--tol', type=float, default=5e-9, help='momentum residual (not normalised) at which the run stops')
    ap.add_argument('--nz', type=int, default=1, help='cells in the spanwise direction (>1: spanwise-periodic 3D case)')
    ap.add_argument('--lz', type=float, default=2.0, help='spanwise extent in h for --nz > 1')
    ap.add_argument('--stretch', default=None, help="wall-normal growth 'r_in,n_in,r_out' (default 1.08,12,1.15)")
    ap.add_argument('--list', action='store_true')
    a = ap.parse_args()
    if a.list:
        for m, v in MODELS.items():
            print('%-28s %s' % (m, 'low-Re mesh' if v[1] else 'wall functions (--wallfunction)'))
        return
    if not a.dir:
        ap.error('give the case directory')
    lowre = MODELS[a.model][1]
    if lowre == a.wallfunction and a.model != 'none':
        print('mkcase: WARNING: %s is %s model; the %s mesh was requested.'
              % (a.model, 'a low-Re' if lowre else 'a high-Re (wall function)',
                 'wall function' if a.wallfunction else 'wall resolved'))
    nx = a.nx or 160
    ny = a.ny or (44 if a.wallfunction else 150)
    d1 = a.d1 or (0.08 if a.wallfunction else 2.5e-4)
    stretch = dict(r_in=1.02, n_in=4, r_out=1.12) if a.wallfunction else {}
    if a.stretch:
        r_in, n_in, r_out = a.stretch.split(',')
        stretch = dict(r_in=float(r_in), n_in=int(n_in), r_out=float(r_out))

    os.makedirs(os.path.join(a.dir, 'vtk', 'mesh'), exist_ok=True)
    global PATCHES, NZ
    if a.nz > 1:
        PATCHES = ('in', 'out', 'bottom', 'top', 'front', 'back')
        NZ = a.nz
        X, Y, q, info = build3d(a.dir, nx, ny, d1, stretch, a.nz, a.lz)
    else:
        X, Y, q, info = build(a.dir, nx, ny, d1, stretch)
    magUbar = write_case_files(a.dir, a.model, X, Y, a.numstep or NUMSTEP.get(a.model, 20000), a.tol,
                               a.wallfunction)
    hillgrid.plot(X, Y, os.path.join(a.dir, 'grid.png'))
    print('%s: %d cells (%d x %d), model %s' % (a.dir, info['ncells'], nx, ny, a.model))
    print('  elliptic grid: %d iterations, non-orthogonality max %.1f / mean %.2f deg, first cell %.3g..%.3g h,'
          ' growth <= %.3f' % (q['iterations'], q['nonorth_max'], q['nonorth_mean'], q['d1_min'], q['d1_max'], q['growth_max']))
    if a.model == 'k_omega_earsm_wj':
        print('  WARNING: k_omega_earsm_wj does not converge on this case at present (see README.md)')
    print('  viscosity %.6e, magUbar (volume average for U_b = 1 over the crest) %.6f' % (1 / RE, magUbar))


if __name__ == '__main__':
    main()
