#!/usr/bin/env python3
"""
mkhybrid.py - unsteady (URANS / hybrid RANS-LES) run on the periodic-hill mesh, seeded from a converged steady case.

    python3 mkhybrid.py <steady_case_dir> <new_dir> --model FS_DES_k_omega_sst [--dt 0.02] [--tspin 40] [--tavg 100]
                        [--maxit 4] [--coupled] [--fsmode 2]

The steady case (made with mkcase.py, converged, with its 'restart' file) is copied (mesh, 0/, restart), and input.nml is
rewritten with ltransient = T, bdf2 = T, lread = T.  Statistics (resolved <u_i u_j>, <mueff>, <k_mod>, Uavg) are
accumulated after 'tspin' flow units; 'tavg' flow units of sampling follow.  One flow-through = L_x/U_b = 9 h/U_b.
Run the case with  ./run  ; environment variables FS_MODE / FS_DUMP / CA_DUMP are exported by the run script.
Models: k_omega_sst (URANS), DDES_k_omega_sst, IDDES_k_omega_sst, SAS_k_omega_sst, CA_DDES_k_omega_sst,
        CA_SAS_k_omega_sst, FS_DES_k_omega_sst.
"""
import argparse, os, re, shutil, stat

ap = argparse.ArgumentParser()
ap.add_argument('src'); ap.add_argument('dst')
ap.add_argument('--model', required=True)
ap.add_argument('--dt', type=float, default=0.02)
ap.add_argument('--tspin', type=float, default=40.0)
ap.add_argument('--tavg', type=float, default=100.0)
ap.add_argument('--maxit', type=int, default=4)
ap.add_argument('--nzapis', type=int, default=0)
ap.add_argument('--coupled', action='store_true')
ap.add_argument('--fsmode', type=int, default=1)
a = ap.parse_args()

os.makedirs(a.dst, exist_ok=True)
for item in ('polyMesh', '0', 'vtk', 'restart', 'monitors', 'grid.npz'):
    s = os.path.join(a.src, item); d = os.path.join(a.dst, item)
    if os.path.isdir(s) and not os.path.exists(d):
        shutil.copytree(s, d, ignore=shutil.ignore_patterns('solution_fields*'))
    elif os.path.isfile(s):
        shutil.copy(s, d)

txt = open(os.path.join(a.src, 'input.nml')).read()
nspin = int(round(a.tspin / a.dt)); nstep = nspin + int(round(a.tavg / a.dt))
nz = a.nzapis or max(500, nstep // 10)

def setkey(t, key, val):
    pat = re.compile(r'^(\s*)' + re.escape(key) + r'\s*=.*$', re.M)
    line = '%s = %s' % (key, val)
    if pat.search(t):
        return pat.sub(lambda m: m.group(1) + line, t, count=1)
    return t.replace('\n/', '\n  ' + line + '\n/', 1)

for k, v in (('lread', 'T'), ('ltransient', 'T'), ('bdf2', 'T'), ('timestep', a.dt), ('numstep', nstep),
             ('maxit', a.maxit), ('nzapis', nz), ('stats_start', nspin), ('tolerance', '1e-12')):
    txt = setkey(txt, k, v)
txt = re.sub(r"TurbModel%name\s*=\s*'[^']*'", "TurbModel%name = '" + a.model + "'", txt)
txt = re.sub(r"title\s*=\s*'[^']*'", "title = 'Periodic hill Re_h = 10595, %s'" % a.model, txt)
if a.coupled:
    for k, v in (('coupled', 'T'), ('cpl_tolRel', '0.001'), ('cpl_maxit', 30)):
        txt = setkey(txt, k, v)
    txt = re.sub(r'urfU\s*=.*', 'urfU = 0.8, 0.8, 0.8', txt)
open(os.path.join(a.dst, 'input.nml'), 'w').write(txt)

run = os.path.join(a.dst, 'run')
open(run, 'w').write('#!/bin/sh\nexport FS_MODE=%d\n${CAPPUCCINO:-cappuccino} input.nml monitor restart\n' % a.fsmode)
os.chmod(run, os.stat(run).st_mode | stat.S_IXUSR)
print('%s: %d steps (%d spin-up), dt=%g, flow-throughs total %.1f' % (a.dst, nstep, nspin, a.dt, nstep * a.dt / 9.0))
