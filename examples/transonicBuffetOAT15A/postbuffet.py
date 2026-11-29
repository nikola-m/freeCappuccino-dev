#!/usr/bin/env python3
"""
postbuffet.py - buffet metrics from the logs written by the 'wall_force' and 'wall_pressure' monitors.

  python3 postbuffet.py <case> [--tmin 40] [--tmax 1e9] [--png buffet.png] [--fref 241/0.23]

Needs in <case>: info.txt, polyMesh, wall_force_wall.dat (time Fpx Fpy Fvx Fvy Mz), wall_pressure_wall.dat (time p_face...),
written when the case directory contains a file 'monitors' with the lines
        2
        wall_force wall
        wall_pressure wall
Times are converted to t* = t U_inf / c (c = 1 m).  Reported over t* in [tmin, tmax]:
  Cl, Cd, Cm (quarter chord): mean, rms of the fluctuation, peak-to-peak;
  buffet frequency (Welch PSD peak of Cl, and the mean period from the zero up-crossings), Strouhal number St_c = f c / U_inf;
  shock position x_s(t) on the upper surface = downstream end of the supersonic region (Cp = Cp* after the suction peak): mean, std,
  peak-to-peak, frequency; Cp mean / rms / min / max along both surfaces (cp_stats.dat);
  the damped / growing sinusoid fit  Cl(t) = C + A exp(sigma t*) cos(omega t* + phi)  over the window (growth rate sigma and
  frequency omega in units of U_inf/c) - useful for the transient before saturation or for the decay below the onset.
"""
import argparse, math, os, sys
import numpy as np


def case_M(case):
    for l in open(os.path.join(case, 'input-steady.nml')):
        if l.strip().startswith('title'):
            import re
            m = re.search(r'M=([0-9.]+)', l)
            if m: return float(m.group(1))
    return 0.73


def load_mesh_wall(case):
    d = os.path.join(case, 'polyMesh')
    P = np.loadtxt(os.path.join(d, 'points'))
    faces = [[int(t) - 1 for t in l.split()[1:]] for l in open(os.path.join(d, 'faces'))]
    bnd = [l.split() for l in open(os.path.join(d, 'boundary')) if not l.startswith('#')]
    wall = [b for b in bnd if b[1] == 'wall'][0]
    nw, sw = int(wall[2]), int(wall[3])
    C = np.array([P[faces[sw + k]].mean(0) for k in range(nw)])
    return C[:, 0], C[:, 1]


def fit_sinusoid(t, y, f_guess):
    """y = C + A exp(sigma t) cos(omega t + phi); returns sigma, omega, A, phi, C, residual rms."""
    from scipy.optimize import least_squares
    t0 = t[0]; tt = t - t0; y = np.asarray(y)
    best = None
    for sg in (-0.05, 0.0, 0.05):
        for ph in (0.0, 2.0, 4.0):
            p0 = [y.mean(), 0.5 * (y.max() - y.min()), sg, 2 * math.pi * f_guess, ph]
            r = least_squares(lambda p: p[0] + p[1] * np.exp(p[2] * tt) * np.cos(p[3] * tt + p[4]) - y, p0)
            if best is None or r.cost < best.cost:
                best = r
    C, A, sg, om, ph = best.x
    return sg, om, abs(A), ph, C, math.sqrt(2 * best.cost / len(t))


def welch_peak(t, y, fmin=0.0):
    from scipy.signal import welch
    dt = np.median(np.diff(t))
    y = y - y.mean()
    nper = min(len(y), max(256, len(y) // 2))
    f, S = welch(y, fs=1.0 / dt, nperseg=nper, window='hann', nfft=max(8 * nper, 8192), detrend='linear')
    m = f > fmin
    return f[m][np.argmax(S[m])], f, S


def period_mean(t, y):
    y = y - y.mean()
    idx = np.where((y[:-1] < 0) & (y[1:] >= 0))[0]
    if len(idx) < 2:
        return float('nan'), len(idx)
    tc = t[idx] - y[idx] * (t[idx + 1] - t[idx]) / (y[idx + 1] - y[idx])
    return float(np.mean(np.diff(tc))), len(idx)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case'); ap.add_argument('--tmin', type=float, default=0.0); ap.add_argument('--tmax', type=float, default=1e9)
    ap.add_argument('--png', default=None); ap.add_argument('--fref', default='241/0.23', help='U_exp/c_exp [m/s / m] for the Hz estimate')
    a = ap.parse_args()
    info = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(a.case, 'info.txt')) if len(l.split()) == 2 and l.split()[0] not in ('model', 'geometry')}
    U, rho, pinf, al, tz = info['Uinf'], info['rhoinf'], info['pinf'], math.radians(info['alpha']), info['thickness_z']
    q = 0.5 * rho * U * U
    F = np.loadtxt(os.path.join(a.case, 'wall_force_wall.dat'))
    t = F[:, 0]
    # drop the rows of a previous (steady) run: time must increase strictly; keep the last monotone segment
    k = np.where(np.diff(t) <= 0)[0]
    s0 = (k[-1] + 1) if len(k) else 0
    F = F[s0:]; t = F[:, 0]
    ts = (t - t[0]) * U                           # t* = t U / c
    Fx = F[:, 1] + F[:, 3]; Fy = F[:, 2] + F[:, 4]
    Cl = (Fy * math.cos(al) - Fx * math.sin(al)) / (q * tz); Cd = (Fx * math.cos(al) + Fy * math.sin(al)) / (q * tz)
    Cm = F[:, 5] / (q * tz)
    w = (ts >= a.tmin) & (ts <= a.tmax)
    out = {}
    print('%s: %d time levels, t* = %.1f .. %.1f, window [%.1f, %.1f]' % (a.case, len(ts), ts[0], ts[-1], a.tmin, min(a.tmax, ts[-1])))
    for nm, y in (('Cl', Cl), ('Cd', Cd), ('Cm', Cm)):
        yy = y[w]
        print('  %-2s mean %9.5f  rms(fluct) %.5f  peak-to-peak %.5f' % (nm, yy.mean(), yy.std(), yy.max() - yy.min()))
        out[nm] = (yy.mean(), yy.std(), yy.max() - yy.min())
    tw, clw = ts[w], Cl[w]
    f_psd, f, S = welch_peak(tw, clw, fmin=0.01)
    Tm, ncross = period_mean(tw, clw)
    print('  Cl frequency: PSD peak f* = %.4f (St_c), zero-crossing period %.2f t* (%d cycles) -> St_c = %.4f'
          % (f_psd, Tm, ncross, 1.0 / Tm if Tm == Tm else float('nan')))
    Uexp, cexp = [float(x) for x in a.fref.split('/')] if '/' in a.fref else (float(a.fref), 1.0)
    print('  at U_inf = %.0f m/s, c = %.3f m:  f = %.1f Hz' % (Uexp, cexp, f_psd * Uexp / cexp))
    try:
        sg, om, A, ph, C, rms = fit_sinusoid(tw, clw, f_psd if f_psd > 0 else 0.05)
        print('  sinusoid fit of Cl: sigma = %.4f /t*, omega = %.4f /t* (St = %.4f), amplitude %.4f, fit rms %.2e' % (sg, om, om / (2 * math.pi), A, rms))
    except Exception as e:
        print('  sinusoid fit failed:', e)

    # ---- wall pressure: shock position and Cp statistics
    fn = os.path.join(a.case, 'wall_pressure_wall.dat')
    xs_stats = None
    if os.path.exists(fn):
        Pw = np.loadtxt(fn)
        tp = Pw[:, 0]
        k = np.where(np.diff(tp) <= 0)[0]
        s1 = (k[-1] + 1) if len(k) else 0
        Pw = Pw[s1:]; tp = Pw[:, 0]; Pw = Pw[:, 1:]
        n = min(len(tp), len(ts)); Pw = Pw[:n]; tps = ts[:n]
        xw, yw = load_mesh_wall(a.case)
        up = np.where(yw > 0)[0]; up = up[np.argsort(xw[up])]
        lo = np.where(yw <= 0)[0]; lo = lo[np.argsort(xw[lo])]
        Cp = (Pw - pinf) / q
        wm = (tps >= a.tmin) & (tps <= a.tmax)
        xu = xw[up]
        # sonic pressure coefficient of the free stream: p* = p0 (2/(g+1))^(g/(g-1)),  p0 = p_inf (1 + (g-1)/2 M^2)^(g/(g-1))
        g_ = 1.4; Minf = info.get('M', 0.0) or float(case_M(a.case))
        p0 = pinf * (1 + 0.5 * (g_ - 1) * Minf ** 2) ** (g_ / (g_ - 1))
        cps = (p0 * (2 / (g_ + 1)) ** (g_ / (g_ - 1)) - pinf) / q
        # shock position: end of the supersonic region on the upper surface = first crossing of Cp = Cp* downstream of the
        # suction peak (linear interpolation); NaN while there is no supersonic region.
        xs = np.full(n, np.nan)
        for i in range(n):
            cpu = Cp[i, up]
            j0 = int(np.argmin(np.where((xu > 0.02) & (xu < 0.95), cpu, 1e9)))
            if cpu[j0] > cps:
                continue
            for j in range(j0, len(xu) - 1):
                if cpu[j + 1] > cps:
                    xs[i] = xu[j] + (cps - cpu[j]) / (cpu[j + 1] - cpu[j]) * (xu[j + 1] - xu[j]); break
        print('  (sonic Cp* = %.4f)' % cps)
        xsw = xs[wm]
        ok = np.isfinite(xsw)
        fx = welch_peak(tps[wm][ok], xsw[ok], fmin=0.01)[0] if ok.sum() > 16 else float('nan')
        xs_stats = (np.nanmean(xsw), np.nanstd(xsw), np.nanmax(xsw) - np.nanmin(xsw), np.nanmin(xsw), np.nanmax(xsw), fx)
        print('  shock position x_s/c (end of the supersonic region, Cp = Cp*, upper surface): mean %.4f  std %.4f  peak-to-peak %.4f (%.4f .. %.4f), f* = %.4f'
              % xs_stats)
        cm_, cr_, cmin, cmax = Cp[wm].mean(0), Cp[wm].std(0), Cp[wm].min(0), Cp[wm].max(0)
        o = np.argsort(xw)
        with open(os.path.join(a.case, 'cp_stats.dat'), 'w') as fo:
            fo.write('# x/c  y/c  Cp_mean  Cp_rms  Cp_min  Cp_max   (t* in [%g, %g])\n' % (a.tmin, a.tmax))
            for j in o:
                fo.write('%.6f %.6f %.6f %.6f %.6f %.6f\n' % (xw[j], yw[j], cm_[j], cr_[j], cmin[j], cmax[j]))
        iu = up[np.argmax(cr_[up])]
        print('  max Cp rms %.4f at x/c = %.3f (upper surface)' % (cr_[iu], xw[iu]))
        np.savetxt(os.path.join(a.case, 'shock_position.dat'), np.column_stack([tps, xs]), header='t*  x_shock/c')
    np.savetxt(os.path.join(a.case, 'coefficients.dat'), np.column_stack([ts, Cl, Cd, Cm]), header='t*  Cl  Cd  Cm(c/4)')

    if a.png:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 2, figsize=(11, 7))
        ax[0, 0].plot(ts, Cl, lw=0.8); ax[0, 0].set(xlabel='t* = t U/c', ylabel='Cl', title='lift'); ax[0, 0].axvline(a.tmin, c='k', ls=':')
        ax[0, 1].semilogy(f, S); ax[0, 1].set(xlabel='St_c', ylabel='PSD(Cl)', xlim=(0, 0.5), title='f* = %.4f' % f_psd)
        if xs_stats is not None:
            ax[1, 0].plot(tps, xs, lw=0.8); ax[1, 0].set(xlabel='t*', ylabel='x_shock / c', title='shock position')
            ax[1, 1].plot(xw[up], cm_[up], 'b', label='upper mean'); ax[1, 1].plot(xw[lo], cm_[lo], 'g', label='lower mean')
            ax[1, 1].fill_between(xw[up], cm_[up] - cr_[up], cm_[up] + cr_[up], alpha=.3)
            ax[1, 1].invert_yaxis(); ax[1, 1].set(xlabel='x/c', ylabel='Cp', title='mean Cp +- rms'); ax[1, 1].legend()
        plt.tight_layout(); plt.savefig(os.path.join(a.case, a.png), dpi=110)


if __name__ == '__main__':
    main()
