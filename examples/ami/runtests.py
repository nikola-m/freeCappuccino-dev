#!/usr/bin/env python3
"""
runtests.py - verification of the Arbitrary Mesh Interface (AMI) of freeCappuccino.

    python3 runtests.py [--exe ../../bin/cappuccino] [--work runs] [test ...]

Tests (all of them if none is given):

    couette     AMI between blocks of different resolution; exact linear Couette profile reproduced to the solver tolerance.
    search      same case, brute force search of overlapping faces: the same solution as with the advancing front.
    matching    channel, blocks with coinciding faces: the solution with the AMI equals the solution of the conforming mesh.
    channel     channel, interface normal to the flow, non-matching blocks: the flux through the supermesh faces equals the
                flux at the inlet and the outlet (conservation); pressure drop compared with the conforming mesh.
    annulus     annular Poiseuille flow, cylindrical interface with different tessellations of the two blocks: velocity
                profile and pressure gradient compared with the analytic solution, and with the conforming mesh.

    taylor      Taylor-Couette flow with a sliding mesh (the inner block rotates, ami_slide): azimuthal velocity against the analytic
                solution on two meshes, and independence of the result of the angular velocity (from almost static to a new
                set of overlapping cells in every time step).
    slide       axial flow in an annulus, the outer block rotates over the interface with the walls at rest: after a turn by a
                whole number of cells of the outer block the solution equals that of the run with the static interface.

Every run uses the solver SIMPLE; the static tests use least squares gradients, taylor and slide (moving mesh) Gauss gradients. The results are printed as a table, exit status is the
number of failed checks.
"""
import argparse
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ami_tools as T   # noqa: E402

failed = []


def check(name, value, limit, text=''):
    ok = value <= limit
    print('  %-62s %10.3e  (limit %8.1e)  %s' % (name, value, limit, 'PASS' if ok else 'FAIL'), text)
    if not ok:
        failed.append(name)


def make(work, case, tag, *opts):
    d = os.path.join(work, tag)
    subprocess.run([sys.executable, os.path.join(HERE, 'mkami.py'), case, d] + list(opts), check=True, stdout=subprocess.DEVNULL)
    return d


def run(exe, d):
    for f in ('monitor', 'restart'):
        if os.path.exists(os.path.join(d, f)):
            os.remove(os.path.join(d, f))
    r = subprocess.run([os.path.abspath(exe), 'input.nml', 'monitor', 'restart'], cwd=d, stdout=subprocess.DEVNULL,
                       stderr=subprocess.PIPE, text=True)
    if r.returncode != 0 or not os.path.exists(os.path.join(d, 'restart')):
        sys.exit('run failed in %s: %s' % (d, r.stderr[-500:]))
    # steady state reached: the last residual line of the monitor
    return d


def setup_report(d, key):
    """Value printed by the AMI setup in the monitor file: the first number after the label."""
    for line in open(os.path.join(d, 'monitor')):
        if key in line:
            return line.split(key)[1].replace(',', ' ').split()[0]
    return None


def test_couette(exe, work):
    print('\ncouette: plane Couette flow, AMI parallel to the flow, blocks 7x4x3 and 11x5x5 cells')
    d = run(exe, make(work, 'couette', 'couette'))
    g, f = T.fields(d)
    y = g['xc'][:, 1]
    check('max |u - U y/H|', abs(f['u'] - y).max(), 1e-9)
    check('max |v|, |w|', max(abs(f['v']).max(), abs(f['w']).max()), 1e-9)
    check('max |p|', abs(f['p']).max(), 1e-9)
    check('cell closure at the interface (solver report)', float(setup_report(d, 'Cell closure, max over cells at the interface:')), 1e-13)
    return d


def test_search(exe, work, d_front):
    print('\nsearch: advancing front against the search of all pairs')
    db = run(exe, make(work, 'couette', 'couette_brute', '--search', 'brute'))
    g, f1 = T.fields(d_front)
    g, f2 = T.fields(db)
    check('max difference of u, p (round-off: faces are ordered differently)', max(abs(f1['u'] - f2['u']).max(), abs(f1['p'] - f2['p']).max()), 1e-10)
    n1 = setup_report(d_front, 'Supermesh faces (overlaps):')
    n2 = setup_report(db, 'Supermesh faces (overlaps):')
    check('difference of the number of overlaps', abs(int(n1) - int(n2)), 0)
    print('  pair tests: advancing front %s, brute force %s' %
          (setup_report(d_front, 'Advancing front: pair tests'), setup_report(db, 'over all pairs: pair tests')))


def test_matching(exe, work):
    print('\nmatching: channel, coinciding faces, AMI against the conforming mesh')
    da = run(exe, make(work, 'channel', 'channel_match_ami', '--match'))
    dc = run(exe, make(work, 'channel', 'channel_conforming', '--conforming'))
    ga, fa = T.fields(da)
    gc, fc = T.fields(dc)
    for k in ('u', 'v', 'w', 'p'):
        check('max |%s(AMI) - %s(conforming)|' % (k, k), abs(fa[k] - fc[k]).max(), 1e-8)
    check('max |u(AMI) - u(conforming)| / max|u|', abs(fa['u'] - fc['u']).max() / abs(fc['u']).max(), 1e-8)
    return dc, gc, fc


def flux_balance(g, f, name_in='inlet', name_out='outlet'):
    rng = T.patch_ranges(g, f['ninner'])
    fin = f['flmass'][rng[name_in][0]:rng[name_in][1]].sum()
    fout = f['flmass'][rng[name_out][0]:rng[name_out][1]].sum()
    return fin, fout


def test_channel(exe, work, conf):
    print('\nchannel: interface normal to the flow, blocks 10x8x3 and 14x11x4 cells')
    d = run(exe, make(work, 'channel', 'channel_ami', '--verbose'))
    g, f = T.fields(d)
    fin, fout = flux_balance(g, f)
    nold = len(g['neigh'])
    fint = f['flmass'][nold:f['ninner']]
    owner_lower = True
    qint = fint.sum()
    print('  inlet flux %.10f, outlet flux %.10f, flux through %d supermesh faces %.10f' % (fin, fout, len(fint), qint))
    check('|inlet + outlet| / |inlet|', abs(fin + fout) / abs(fin), 1e-9)
    check('|inlet + interface| / |inlet|', abs(fin + qint) / abs(fin), 1e-9)
    dc, gc, fc = conf
    # pressure drop: mean pressure of the first and of the last column of cells
    def dp(gg, ff):
        x = gg['xc'][:, 0]
        return ff['p'][x < 0.6].mean() - ff['p'][x > 5.4].mean()
    print('  pressure drop (first - last cells): AMI %.6f, conforming (single resolution) %.6f' % (dp(g, f), dp(gc, fc)))
    check('relative difference of the pressure drop to the conforming mesh', abs(dp(g, f) - dp(gc, fc)) / dp(gc, fc), 0.03)


def nold_f(g, f):
    return f['ninner'] - len(g['neigh'])


def annular(r, R1, R2, G, mu):
    return G / (4 * mu) * (R2 ** 2 - r ** 2 + (R2 ** 2 - R1 ** 2) / np.log(R2 / R1) * np.log(r / R2))


def test_annulus(exe, work):
    print('\nannulus: annular Poiseuille flow, cylindrical interface, blocks 4x16x24 and 4x28x32 cells')
    R1, R2, mu, Uin, L = 0.5, 1.0, 0.1, 1.0, 4.0
    G = 8 * mu * Uin * (R2 ** 2 - R1 ** 2) / (R2 ** 4 - R1 ** 4 - (R2 ** 2 - R1 ** 2) ** 2 / np.log(R2 / R1))
    res = {}
    for tag, opts in (('annulus_ami', ['--verbose', '--ami_tol', '0.05']), ('annulus_match', ['--match']), ('annulus_conforming', ['--conforming'])):
        d = run(exe, make(work, 'annulus', tag, *opts))
        g, f = T.fields(d)
        x, y, z = g['xc'].T
        r = np.hypot(x, y)
        m = (z > 2.0) & (z < 3.0)
        e_u = abs(f['w'][m] - annular(r[m], R1, R2, G, mu)).max() / Uin
        A = np.vstack([z[m], np.ones(m.sum())]).T
        slope = np.linalg.lstsq(A, f['p'][m], rcond=None)[0][0]
        res[tag] = (e_u, abs(-slope - G) / G, g, f)
        fin, fout = flux_balance(g, f)
        print('  %-20s max|u_z - exact|/U = %.3e, dp/dz error = %.3e, |in+out|/|in| = %.2e' %
              (tag, e_u, res[tag][1], abs(fin + fout) / abs(fin)))
        if tag == 'annulus_ami':
            cl = setup_report(d, 'Cell closure, max over cells at the interface:')
            cov = setup_report(d, 'Max. relative correction of the area vector of an overlap:')
            check('cell closure at the interface (solver report)', float(cl), 1e-13)
            print('  max relative correction of the area vectors of the overlaps: %s' % cov)
            check('|inlet + outlet| / |inlet|', abs(fin + fout) / abs(fin), 1e-9)
            nold = len(g['neigh'])
            qint = f['flmass'][nold:f['ninner']].sum()
            # block A (r < Rm) is closed by its inlet, outlet, inner wall and the interface: the flux A -> B is minus the inlet+outlet
            # flux of A (owner of the supermesh faces is the lower cell number: a cell of A)
            rng = T.patch_ranges(g, f['ninner'])
            qA = 0.0
            for (name, typ, n, s) in g['bnd']:
                if name in ('inlet', 'outlet'):
                    rr = np.hypot(g['C'][s:s + n, 0], g['C'][s:s + n, 1])
                    qA += f['flmass'][rng[name][0]:rng[name][1]][rr < 0.75].sum()
            print('  block A: inlet+outlet flux %.10f, flux through %d supermesh faces %.10f' % (qA, nold_f(g, f), qint))
            check('|(inlet+outlet of A) + interface flux| / |inlet|', abs(qA + qint) / abs(fin), 1e-9)
    # the interface should not make the solution worse than the coarser conforming mesh
    check('velocity error AMI / error of the matching AMI mesh', res['annulus_ami'][0] / res['annulus_match'][0], 1.5)
    check('velocity error of the matching AMI mesh vs conforming mesh (difference)',
          abs(res['annulus_match'][0] - res['annulus_conforming'][0]), 1e-6)


def require(name, ok, text=''):
    print('  %-62s %10s  %s' % (name, '', 'PASS' if ok else 'FAIL'), text)
    if not ok:
        failed.append(name)


def test_taylor(exe, work):
    print('\ntaylor: Taylor-Couette flow, sliding interface at r = 0.75, inner block rotates, 60 steps of 0.02 (t = 1.2)')
    res = {}
    for tag, refine, om in (('taylor_r1', 1, 1.0), ('taylor_r2', 2, 1.0), ('taylor_slow', 2, 0.01), ('taylor_fast', 2, 4.0)):
        d = run(exe, make(work, 'taylor', tag, '--refine', str(refine), '--numstep', '60', '--dt', '0.02', '--omega', str(om),
                          '--maxit', '30', '--ami_tol', '0.05'))
        e, ur = T.taylor_error(d, om, 1.2)
        st = T.sliding_report(d)
        res[tag] = (e, ur, st)
        print('  %-12s omega %5.2f: error of u_theta %.3e, max |u_r| %.3e (units omega R1); interface pairs changed in %d of %d steps'
              % (tag, om, e, ur, st['changed'], st['steps']))
    check('error of u_theta, finer mesh (omega R1 units)', res['taylor_r2'][0], 5e-2)
    check('1 / (error ratio coarse/fine), second order would give 0.25', res['taylor_r2'][0] / res['taylor_r1'][0], 0.5)
    check('error difference, fast against slow rotation (relative)', abs(res['taylor_fast'][0] - res['taylor_slow'][0]) / res['taylor_slow'][0], 0.1)
    check('max |u_r| (omega R1 units)', max(v[1] for v in res.values()), 5e-3)
    check('continuity error (average local), last iteration of a step', max(v[2]['continuity'] for v in res.values()), 1e-9)
    check('cell closure at the interface, worst step', max(v[2]['closure'] for v in res.values()), 1e-12)
    require('pairs of cells changed in every step of the fast run', res['taylor_fast'][2]['changed'] == res['taylor_fast'][2]['steps'])
    require('no warnings of the area vector correction', sum(v[2]['warnings'] for v in res.values()) == 0)


def test_slide(exe, work):
    print('\nslide: axial flow in the annulus, outer block B rotates over the interface, 160 steps of 0.02, 4 x 16 x 24 / 4 x 28 x 32 cells')
    om = 2 * np.pi * 4 / 28 / 3.2      # turn by 4 cells of the block B (2 pi/7) in t = 3.2
    kw = ['--refine', '1', '--side', 'B', '--numstep', '160', '--dt', '0.02', '--maxit', '30', '--ami_tol', '0.05']
    d0 = run(exe, make(work, 'slide', 'slide_static', *kw, '--omega', '0'))
    d1 = run(exe, make(work, 'slide', 'slide_turn', *kw, '--omega', repr(om)))
    diff, dpos = T.compare_turned(d0, d1, om * 3.2)
    st = T.sliding_report(d1)
    print('  interface pairs changed in %d of %d steps; mismatch of the cell positions after mapping %.1e' % (st['changed'], st['steps'], dpos))
    for k in ('u', 'v', 'w', 'p'):
        check('max |%s(turned) - %s(static)| / max|%s|' % (k, k, k), diff[k], 5e-3)
    check('continuity error (average local), last iteration of a step', st['continuity'], 1e-8)
    check('cell closure at the interface, worst step', st['closure'], 1e-12)
    require('the interface was rebuilt with new pairs', st['changed'] > 10)
    require('no warnings of the area vector correction', st['warnings'] == 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--exe', default=os.path.join(HERE, '..', '..', 'bin', 'cappuccino'))
    ap.add_argument('--work', default=os.path.join(HERE, 'runs'))
    ap.add_argument('tests', nargs='*')
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    sel = a.tests or ['couette', 'search', 'matching', 'channel', 'annulus', 'taylor', 'slide']
    dcou = conf = None
    if 'couette' in sel or 'search' in sel:
        dcou = test_couette(a.exe, a.work)
    if 'search' in sel:
        test_search(a.exe, a.work, dcou)
    if 'matching' in sel or 'channel' in sel:
        conf = test_matching(a.exe, a.work)
    if 'channel' in sel:
        test_channel(a.exe, a.work, conf)
    if 'annulus' in sel:
        test_annulus(a.exe, a.work)
    if 'taylor' in sel:
        test_taylor(a.exe, a.work)
    if 'slide' in sel:
        test_slide(a.exe, a.work)
    print('\n%d check(s) failed%s' % (len(failed), ': ' + ', '.join(failed) if failed else ''))
    sys.exit(len(failed))


if __name__ == '__main__':
    main()
