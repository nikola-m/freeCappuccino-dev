#!/usr/bin/env python3
"""
Wall shock Mach number along the inner and outer walls of the annular channel
(Volkov, Fig. 12): Mw/M0 as a function of the non-dimensional path l = R*theta/(Ro-Ri).

Reads <case>/sample_innerWall.dat, <case>/sample_outerWall.dat and <case>/case_info.txt
written by dbns (sample_patches / sample_interval in dbns.nml).

The shock front on each wall is located as the largest angle theta at which the
wall pressure exceeds p1*(1+thr) (default thr = 0.2), with linear sub-cell
interpolation. theta_s(t) is differentiated with a moving local linear fit,
Mw = R dtheta_s/dt / c1.

Usage:
  python3 wall_mach.py <case> [--png fig.png] [--thr 0.2] [--win 25] [--csv out.csv]
"""
import argparse, math, os, sys
import numpy as np


def read_info(case):
    tok = open(os.path.join(case, 'case_info.txt')).read().split()
    info = {}
    for k, v in zip(tok[0::2], tok[1::2]):
        try:
            info[k] = float(v)
        except ValueError:
            info[k] = v
    return info


def read_samples(fname):
    times, blocks, cur = [], [], None
    for line in open(fname):
        if line.startswith('# t'):
            times.append(float(line.split('=')[1]))
            cur = []
            blocks.append(cur)
        elif line.strip():
            cur.append([float(s) for s in line.split()])
    return np.array(times), [np.array(b) for b in blocks]


def shock_track(times, blocks, p1, thr):
    """Return (t, theta_s, R) of the leading pressure front on one wall."""
    b0 = blocks[0]
    theta = np.arctan2(b0[:, 0], b0[:, 1])          # clockwise from +y
    order = np.argsort(theta)
    theta = theta[order]
    R = float(np.mean(np.hypot(b0[:, 0], b0[:, 1])))
    pthr = p1 * (1.0 + thr)
    ts, ths = [], []
    for t, b in zip(times, blocks):
        p = b[order, 7]
        idx = np.nonzero(p > pthr)[0]
        if len(idx) == 0:
            continue
        i = idx[-1]
        if i + 1 >= len(p):
            break                                   # front has left the domain
        # interpolate between i (above) and i+1 (below threshold)
        f = (p[i] - pthr) / max(p[i] - p[i + 1], 1e-30)
        ts.append(t)
        ths.append(theta[i] + f * (theta[i + 1] - theta[i]))
    return np.array(ts), np.array(ths), R


def local_slope(t, y, win):
    """Moving least-squares linear fit slope over 'win' points."""
    n = len(t)
    h = win // 2
    s = np.full(n, np.nan)
    for k in range(n):
        a, b = max(0, k - h), min(n, k + h + 1)
        if b - a < 3:
            continue
        s[k] = np.polyfit(t[a:b], y[a:b], 1)[0]
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('--thr', type=float, default=0.2)
    ap.add_argument('--win', type=int, default=25)
    ap.add_argument('--png')
    ap.add_argument('--csv')
    a = ap.parse_args()

    info = read_info(a.case)
    M0, c1, Ri, Ro = info['M0'], info['c1'], info['Ri'], info['Ro']
    H = Ro - Ri
    p1 = 1.0e5
    res = {}
    for wall in ('innerWall', 'outerWall'):
        times, blocks = read_samples(os.path.join(a.case, 'sample_%s.dat' % wall))
        t, th, R = shock_track(times, blocks, p1, a.thr)
        Mw = R * local_slope(t, th, a.win) / c1
        l = R * th / H
        ok = np.isfinite(Mw)
        # drop the start-up transient (shock still forming at the inlet)
        ok &= l > 0.1
        res[wall] = (l[ok], Mw[ok] / M0)
        lw, mw = res[wall]
        print('%-10s R=%.4f  samples=%d  l=[%.2f, %.2f]  Mw/M0: min %.3f  max %.3f  end %.3f'
              % (wall, R, len(lw), lw.min(), lw.max(), mw.min(), mw.max(), mw[-1]))
        # a few tabulated values
        for lq in np.arange(0.5, lw.max() + 1e-9, 0.5):
            j = np.argmin(abs(lw - lq))
            print('    l = %.2f  Mw/M0 = %.3f' % (lw[j], mw[j]))

    if a.csv:
        with open(a.csv, 'w') as f:
            f.write('wall,l,Mw_over_M0\n')
            for wall, (lw, mw) in res.items():
                for x, y in zip(lw, mw):
                    f.write('%s,%.5f,%.5f\n' % (wall, x, y))

    if a.png:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.plot(*res['outerWall'], '-', color='#c0392b', label='outer wall')
        ax.plot(*res['innerWall'], '-', color='#2c6fbb', label='inner wall')
        ax.axhline(1.0, color='0.6', lw=0.8, ls=':')
        ax.set_xlabel(r'$l = R\theta/(R_o-R_i)$')
        ax.set_ylabel(r'$M_w/M_0$')
        ax.set_title('dbns: option %s (M0 = %.2f), wall shock Mach number'
                     % (info.get('option', '?'), M0))
        ax.set_xlim(0, 1.05*max(res['outerWall'][0].max(), res['innerWall'][0].max()))
        ax.set_ylim(0.4, 1.6)
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(a.png, dpi=130)
        print('written', a.png)


if __name__ == '__main__':
    sys.exit(main())
