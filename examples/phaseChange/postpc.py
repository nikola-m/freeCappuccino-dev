#!/usr/bin/env python3
"""
postpc.py - post-processing of the phase change examples (run in or give the case directory made by mkpc.py).

  python3 postpc.py stefan <dir> [--plot]   front position s(t) and temperature profile against the exact Neumann solution, 
                                            energy balance from phasechange_history.dat
  python3 postpc.py cavity <dir> [--plot]   melt fraction, max. velocity, energy balance, interface position along mid-height,
                                            optional figure (fl, T, velocity vectors)

Reads: grid.json, phasechange_history.dat, restart (T, u, v), phasechange.restart (liquid fraction).
"""
import argparse, os, sys
import numpy as np
from pcutil import load_grid, read_restart, read_fl, read_history, stefan_exact


def stefan(a):
    g = load_grid(a.dir)
    xn = np.array(g['xn']); yn = np.array(g['yn'])
    nc = len(xn) - 1
    xc = 0.5 * (xn[:-1] + xn[1:]); dx = np.diff(xn)
    h = read_history(os.path.join(a.dir, 'phasechange_history.dat'))
    area = (yn[-1] - yn[0]) * g['thickness']
    volume = (xn[-1] - xn[0]) * area
    melt = g['mode'] == 'melt'
    k_near, k_far = (g['kl'], g['ks']) if melt else (g['ks'], g['kl'])
    lam, s_ex, T_ex = stefan_exact(g['rho'], g['cp'], g['L'], g['Tm'], g['Tw'], g['Ti'], k_near, k_far)
    s_num = (h['Vliquid'] if melt else volume - h['Vliquid']) / area
    t = h['time']
    sel = t >= 0.1 * t[-1]
    s_ref = np.array([s_ex(tt) for tt in t])
    err = (s_num - s_ref) / s_ref
    print('Stefan problem (%s): lambda = %.6f, s_exact(tend) = %.6e m, s_num(tend) = %.6e m' % (g['mode'], lam, s_ref[-1], s_num[-1]))
    print('  front position, relative error:  at tend %+.3e,  max over t >= 0.1 tend %.3e' % (err[-1], np.abs(err[sel]).max()))
    r = read_restart(os.path.join(a.dir, 'restart'), nc)
    fl = read_fl(os.path.join(a.dir, 'phasechange.restart'), nc)
    Te = T_ex(xc, r['time'])
    e = r['T'] - Te
    dmask = np.abs(xc - s_ex(r['time'])) > 3 * dx.max()      # away from the interface cells
    print('  temperature at t = %.1f s: L2 error %.3e K, Linf %.3e K (away from the front %.3e K)'
          % (r['time'], np.sqrt(np.mean(e ** 2)), np.abs(e).max(), np.abs(e[dmask]).max()))
    print('  energy balance: max |imbalance| = %.3e (E - E0 against heat through the walls)' % np.abs(h['imbalance']).max())
    print('  sub-iterations per step: mean %.1f, max %d' % (h['nsub'].mean(), h['nsub'].max()))
    if a.plot:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 3, figsize=(15, 4))
        ax[0].plot(t, s_ref * 1e3, 'k-', label='exact'); ax[0].plot(t, s_num * 1e3, 'r--', label='freeCappuccino')
        ax[0].set_xlabel('t [s]'); ax[0].set_ylabel('front position [mm]'); ax[0].legend()
        ax[1].plot(xc * 1e3, Te, 'k-', label='exact'); ax[1].plot(xc * 1e3, r['T'], 'r.', ms=3, label='freeCappuccino')
        ax[1].set_xlabel('x [mm]'); ax[1].set_ylabel('T [K]'); ax[1].set_xlim(0, 100); ax[1].legend()
        ax[2].semilogy(t, np.abs(err) + 1e-12); ax[2].set_xlabel('t [s]'); ax[2].set_ylabel('|rel. error of front position|')
        fig.tight_layout(); out = os.path.join(a.dir, 'stefan.png'); fig.savefig(out, dpi=110); print('  figure:', out)


def cavity(a):
    g = load_grid(a.dir)
    xn = np.array(g['xn']); yn = np.array(g['yn'])
    nx, ny = len(xn) - 1, len(yn) - 1
    nc = nx * ny
    xc = 0.5 * (xn[:-1] + xn[1:]); yc = 0.5 * (yn[:-1] + yn[1:])
    h = read_history(os.path.join(a.dir, 'phasechange_history.dat'))
    r = read_restart(os.path.join(a.dir, 'restart'), nc)
    fl = read_fl(os.path.join(a.dir, 'phasechange.restart'), nc).reshape(ny, nx)
    T = r['T'].reshape(ny, nx); u = r['u'].reshape(ny, nx); v = r['v'].reshape(ny, nx)
    W = xn[-1]
    dxc = np.diff(xn)
    # interface position of each row: integral of fl dx (melt region next to the hot wall); mid-height row
    xf_row = (fl * dxc[None, :]).sum(axis=1)
    jm = ny // 2
    print('Cavity %s, t = %.1f s (step %d), mesh %d x %d' % (g['material'], r['time'], r['itime'], nx, ny))
    print('  melt fraction (volume)         : %.5f' % h['meltFraction'][-1])
    print('  max |U|                        : %.4e m/s (history max %.4e)' % (np.sqrt(u ** 2 + v ** 2).max(), h['Umax'].max()))
    print('  interface x at mid height      : %.4f mm = %.4f W   (bottom %.2f, top %.2f mm)'
          % (xf_row[jm] * 1e3, xf_row[jm] / W, xf_row[0] * 1e3, xf_row[-1] * 1e3))
    print('  energy balance: max |imbalance| = %.3e, final %.3e' % (np.abs(h['imbalance'][5:]).max(), h['imbalance'][-1]))
    print('  sub-iterations per step: mean %.1f, max %d' % (h['nsub'].mean(), h['nsub'].max()))
    if a.plot:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        X, Y = np.meshgrid(xc, yc)
        fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
        im = ax[0].pcolormesh(xn * 1e3, yn * 1e3, fl, cmap='Blues', vmin=0, vmax=1, shading='flat')
        ax[0].contour(X * 1e3, Y * 1e3, fl, levels=[0.5], colors='k', linewidths=1.2)
        ax[0].set_title('liquid fraction'); fig.colorbar(im, ax=ax[0])
        im = ax[1].pcolormesh(xn * 1e3, yn * 1e3, T, cmap='inferno', shading='flat'); ax[1].set_title('T [K]'); fig.colorbar(im, ax=ax[1])
        st = max(1, nx // 30)
        sp = np.sqrt(u ** 2 + v ** 2)
        ax[2].pcolormesh(xn * 1e3, yn * 1e3, sp, cmap='viridis', shading='flat')
        ax[2].quiver(X[::st, ::st] * 1e3, Y[::st, ::st] * 1e3, u[::st, ::st], v[::st, ::st], color='w', scale=sp.max() * 25)
        ax[2].set_title('|U|, max %.2e m/s' % sp.max())
        for q in ax: q.set_aspect('equal'); q.set_xlabel('x [mm]')
        fig.suptitle('%s, t = %.0f s' % (g['material'], r['time']))
        fig.tight_layout(); out = os.path.join(a.dir, 'cavity_t%04d.png' % int(r['time'])); fig.savefig(out, dpi=100); print('  figure:', out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case', choices=['stefan', 'cavity']); ap.add_argument('dir'); ap.add_argument('--plot', action='store_true')
    a = ap.parse_args()
    stefan(a) if a.case == 'stefan' else cavity(a)
