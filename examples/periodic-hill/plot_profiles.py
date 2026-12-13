#!/usr/bin/env python3
"""
plot_profiles.py - compare periodic-hill runs of freeCappuccino with the LES of Temmerman & Leschziner (data/).

    python3 plot_profiles.py runs/k_omega_sst runs/Spalart_Allmaras ...  [--out figures]
    python3 plot_profiles.py "SST fine=runs/sst_fine" "SST=runs/k_omega_sst"          (LABEL=case_dir)

Reads grid.npz (written by mkcase.py), the newest vtk/<step>/ output and the monitor file of every case. Writes

    profiles_<q>.png   profiles at x/h = 0.05, 0.5, 1 ... 8 drawn on the hill contour, q = U, V, uv, uu, vv, k
    stations_<q>.png   the same data, one panel per station
    wall.png           skin friction and y+ of the first cell along the lower wall
    streamlines.png    mean streamlines and the zero-streamline of the recirculation bubble
    summary.txt/.csv   separation, reattachment, driving pressure gradient, y+, RMS differences to the LES

Reynolds stresses of the models:  <u_i u_j> = 2/3 k delta_ij - 2 nu_t S_ij + k a_ij   (a_ij only for EASM/RSM).
Spalart-Allmaras carries no k: only the shear stress is shown for it.
"""
import argparse
import csv
import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                                                      # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from hillgrid import hill_height, LX, LY                                             # noqa: E402

# Mean separation and reattachment x/h of the wall-resolved LES at Re_h = 10595 (Froehlich et al., JFM 526, 2005).
LES_SEP, LES_REAT = (0.20, 0.22), (4.56, 4.72)

# quantity: (column in the data files, axis label, scale of the overlay plot in h per unit)
QUANT = {'U': (1, r'$U/U_b$', 0.8), 'V': (2, r'$V/U_b$', 4.0), 'uv': (5, r"$\overline{u'v'}/U_b^2$", 20.0),
         'uu': (3, r"$\overline{u'u'}/U_b^2$", 8.0), 'vv': (4, r"$\overline{v'v'}/U_b^2$", 16.0),
         'k': (6, r'$k/U_b^2$', 10.0)}

# Fixed colour per model (colour follows the model, not the order on the command line), line style as second cue.
STYLE = {'k_omega_sst': ('#257de0', '-'), 'Spalart_Allmaras': ('#f47230', '--'),
         'k_epsilon_zeta_f': ('#00b894', '-.'), 'easm_rumsey_gatski_komega': ('#f2a600', '-'),
         'ebrsm': ('#ee7fac', '--'), 'k_omega_earsm_wj': ('#008a17', '-.'),
         'k_epsilon_std_2lewt': ('#6a4ce2', '-'), 'k_epsilon_rlzb_2lewt': ('#ec4647', '--')}
# colours of the hybrid models, matched on the label ('LABEL=dir' on the command line)
LABEL_STYLE = {'SST': ('#257de0', '-'), 'DDES': ('#f47230', '--'), 'SAS': ('#00b894', '-.'), 'CA-DDES': ('#ee7fac', '--'),
               'CA-SAS': ('#008a17', '-.'), 'FS-DES m1': ('#ec4647', '-'), 'FS-DES m2': ('#6a4ce2', '-')}
SPARE = [('#257de0', ':'), ('#f47230', ':'), ('#00b894', ':'), ('#f2a600', ':'), ('#ee7fac', ':'), ('#008a17', ':'),
         ('#6a4ce2', ':'), ('#ec4647', ':')]


def read_les(folder):
    out = {}
    for path in sorted(glob.glob(os.path.join(folder, 'data-*.dat'))):
        x, rows = None, []
        with open(path) as f:
            for line in f:
                m = re.search(r'X/h\s*=\s*(\S+)', line)
                if m:
                    x = round(float(m.group(1)), 4)
                elif line.strip() and not line.startswith('#'):
                    rows.append([float(t) for t in line.split()])
        out[x] = np.array(rows)
    if not out:
        sys.exit('plot_profiles: no data-*.dat files in ' + folder)
    return out


def read_vtk_arrays(path, section='CellData'):
    text = open(path).read()
    body = text[text.index('<%s>' % section):text.index('</%s>' % section)]
    out = {}
    for m in re.finditer(r'<DataArray[^>]*Name="([^"]+)"[^>]*>(.*?)</DataArray>', body, re.S):
        out[m.group(1)] = np.array(m.group(2).split(), dtype=float)
    return out


class Case:
    def __init__(self, spec, index):
        label, _, path = spec.rpartition('=')
        self.dir = path.rstrip('/')
        g = np.load(os.path.join(self.dir, 'grid.npz'))
        self.model = str(g['model'])
        self.label = label or self.model
        self.color, self.ls = STYLE.get(self.model, SPARE[index % len(SPARE)])
        if label and label != self.model:
            self.ls = SPARE[index % len(SPARE)][1] if index else self.ls
        if label in LABEL_STYLE or label.split(' (')[0] in LABEL_STYLE:
            self.color, self.ls = LABEL_STYLE.get(label, LABEL_STYLE.get(label.split(' (')[0]))
        X, Y = g['X'], g['Y']
        self.nu = float(g['nu'])
        nx, ny = int(g['nx']), int(g['ny'])
        nz = int(g['nz']) if 'nz' in g.files else 1          # spanwise cells (3D case): fields are averaged over z
        steps = [int(d) for d in os.listdir(os.path.join(self.dir, 'vtk')) if d.isdigit()
                 and os.path.exists(os.path.join(self.dir, 'vtk', d, 'interior.vtu'))]
        if not steps:
            raise RuntimeError('%s: no vtk output yet' % self.dir)
        self.step = max(steps)
        vtk = os.path.join(self.dir, 'vtk', str(self.step))
        a = read_vtk_arrays(os.path.join(vtk, 'interior.vtu'))
        if nz > 1:       # cell index runs fastest in x, then y, then z
            a = {k_: v.reshape(nz, -1, *v.shape[1:]).mean(axis=0) for k_, v in a.items()}
        shape = (ny, nx)

        def cent(q):
            return 0.25 * (q[1:, 1:] + q[1:, :-1] + q[:-1, 1:] + q[:-1, :-1])

        def pad(q, lo, hi):                       # add the rows of wall values
            return np.vstack((lo, q, hi))
        xw = 0.5 * (X[:, 1:] + X[:, :-1])
        yw = 0.5 * (Y[:, 1:] + Y[:, :-1])
        self.x = pad(cent(X), xw[0], xw[-1])
        self.y = pad(cent(Y), yw[0], yw[-1])
        zero = np.zeros(nx)
        # unsteady (hybrid / URANS) runs: use the time-averaged fields written by the statistics module
        self.stat = 'uu_res' in a and 'Uavg' in a
        U = (a['Uavg'] if self.stat else a['U']).reshape(ny, nx, 3)
        self.f = {'U': pad(U[:, :, 0], zero, zero), 'V': pad(U[:, :, 1], zero, zero)}
        mkey = 'mueffavg' if self.stat else 'mueff'
        kkey = 'kmodavg' if self.stat else 'k'
        nut = (a[mkey].reshape(shape) if mkey in a else np.full(shape, self.nu)) - self.nu
        nut = pad(nut, zero, zero)
        has_k = kkey in a and self.model != 'Spalart_Allmaras'
        k = pad(a[kkey].reshape(shape), zero, zero) if has_k else np.zeros_like(nut)
        res = {c: pad(a[c + '_res'].reshape(shape), zero, zero) if self.stat else 0.0 for c in ('uu', 'vv', 'ww', 'uv')}
        aij = {c: pad(a['a_' + c].reshape(shape), zero, zero) if 'a_' + c in a else 0.0 for c in ('xx', 'xy', 'yy')}
        ux, uy = self.gradient(self.f['U'])
        vx, vy = self.gradient(self.f['V'])
        self.f['uv'] = -nut * (uy + vx) + k * aij['xy'] + res['uv']
        self.f['nut'] = nut
        if self.stat:
            self.f['uvres'] = res['uv']
        if has_k:
            self.f['uu'] = 2.0 / 3.0 * k - 2.0 * nut * ux + k * aij['xx'] + res['uu']
            self.f['vv'] = 2.0 / 3.0 * k - 2.0 * nut * vy + k * aij['yy'] + res['vv']
            if self.stat:
                self.f['k'] = k + 0.5 * (res['uu'] + res['vv'] + res['ww'])
                self.f['kres'] = 0.5 * (res['uu'] + res['vv'] + res['ww'])
                self.f['kmod'] = k
            else:
                self.f['k'] = k
        if self.model == 'none':
            del self.f['uv']

        # lower wall: shear stress from the wall-face viscosity and the tangential velocity of the first cell
        wall = read_vtk_arrays(os.path.join(vtk, 'boundary', 'bottom.vtp'))
        if nz > 1:       # boundary faces are ordered by z layer, then x
            wall = {k_: v.reshape(nz, -1, *v.shape[1:]).mean(axis=0) for k_, v in wall.items()}
        muw = wall.get('mueff', np.full(nx, self.nu))     # instantaneous wall-face viscosity (mean not stored)
        tx, ty = X[0, 1:] - X[0, :-1], Y[0, 1:] - Y[0, :-1]
        tx, ty = tx / np.hypot(tx, ty), ty / np.hypot(tx, ty)
        dist = (self.x[1:-1] - xw[0]) * (-ty) + (self.y[1:-1] - yw[0]) * tx      # normal distance from the wall
        ut = self.f['U'][1] * tx + self.f['V'][1] * ty
        self.xw = xw[0]
        self.tau = np.maximum(muw, self.nu) * ut / dist[0]
        utau = np.sqrt(np.abs(self.tau))
        self.yplus = dist[0] * utau / self.nu
        self.ncells25 = (dist * utau[None, :] / self.nu < 2.5).sum(axis=0)

        self.gradp, self.residual = np.nan, np.nan
        mon = os.path.join(self.dir, 'monitor')
        if os.path.exists(mon):
            text = open(mon, errors='replace').read()
            g_ = re.findall(r'pressure gradient =\s+(\S+)', text)
            r_ = re.findall(r'Solving for U, Initial residual =\s+([^,]+),', text)
            self.gradp = float(g_[-1]) if g_ else np.nan
            self.residual = float(r_[-1]) if r_ else np.nan

    def gradient(self, q):
        """d/dx, d/dy on the curvilinear, x-periodic array of cell centres (with the two rows of wall values)."""
        def dxi(a, period=0.0):
            e, w = np.roll(a, -1, axis=1), np.roll(a, 1, axis=1)
            e[:, -1] += period
            w[:, 0] -= period
            return 0.5 * (e - w)
        x_xi, y_xi, q_xi = dxi(self.x, LX), dxi(self.y), dxi(q)
        x_et, y_et, q_et = (np.gradient(a, axis=0) for a in (self.x, self.y, q))
        jac = x_xi * y_et - x_et * y_xi
        return (q_xi * y_et - q_et * y_xi) / jac, (q_et * x_xi - q_xi * x_et) / jac

    def profile(self, xs, name):
        """(y, value) of the quantity on the vertical line x = xs."""
        def at(a, period=0.0):
            out = np.empty(a.shape[0])
            for j in range(a.shape[0]):
                xr = self.x[j]
                xx = np.concatenate(([xr[-1] - LX], xr, [xr[0] + LX]))
                aa = np.concatenate(([a[j, -1] - period], a[j], [a[j, 0] + period]))
                out[j] = np.interp(xs, xx, aa)
            return out
        return at(self.y), at(self.f[name])

    def separation(self, gap=0.3):
        """Start and end (x/h) of the main region of reversed wall shear on the lower wall.  Patches of attached flow
        shorter than 'gap' hill heights (a secondary eddy under the bubble) do not split the region."""
        x, t = self.xw, self.tau
        regions, start = [], None
        for i in range(1, len(x)):
            if (t[i - 1] >= 0) == (t[i] >= 0):
                continue
            xc = x[i - 1] - t[i - 1] * (x[i] - x[i - 1]) / (t[i] - t[i - 1])
            if t[i] < 0:
                if regions and xc - regions[-1][1] < gap:
                    start = regions.pop()[0]
                else:
                    start = xc
            elif start is not None:
                regions.append((start, xc))
                start = None
        return max(regions, key=lambda r: r[1] - r[0]) if regions else (np.nan, np.nan)


def style_axes(ax):
    ax.grid(color='0.9', lw=0.6)
    ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)


def legend_handles(cases):
    h = [plt.Line2D([], [], ls='none', marker='o', mfc='none', mec='k', ms=4, label='LES (Temmerman & Leschziner)')]
    h += [plt.Line2D([], [], color=c.color, ls=c.ls, lw=1.8, label=c.label) for c in cases]
    return h


def hill_outline(ax):
    x = np.linspace(0, LX, 1000)
    ax.fill_between(x, 0, hill_height(x), color='0.85', lw=0)
    ax.plot(x, hill_height(x), color='k', lw=1.0)
    ax.axhline(LY, color='k', lw=1.0)


def overlay(name, cases, les, out):
    col, label, scale = QUANT[name]
    use = [c for c in cases if name in c.f]
    if not use:
        return
    fig, ax = plt.subplots(figsize=(13, 5.4))
    hill_outline(ax)
    for xs, d in les.items():
        ax.plot([xs, xs], [hill_height(xs), LY], color='0.6', lw=0.6, ls=(0, (4, 3)))
        ax.plot(xs + scale * d[::3, col], d[::3, 0], ls='none', marker='o', mfc='none', mec='k', ms=3.0, mew=0.7)
        for c in use:
            y, v = c.profile(xs, name)
            ax.plot(xs + scale * v, y, color=c.color, ls=c.ls, lw=1.5)
    ax.set_xlim(-0.5, 9.7)
    ax.set_ylim(0, LY + 0.02)
    ax.set_aspect('equal')
    ax.set_xlabel(r'$x/h \;+\; %g\,\times$ ' % scale + label)
    ax.set_ylabel(r'$y/h$')
    ax.set_xticks(range(10))
    ax.legend(handles=legend_handles(use), loc='lower center', bbox_to_anchor=(0.5, 1.01), ncol=4, frameon=False,
              fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'profiles_%s.png' % name), dpi=170, bbox_inches='tight')
    plt.close(fig)


def stations(name, cases, les, out):
    col, label, _ = QUANT[name]
    use = [c for c in cases if name in c.f]
    if not use:
        return
    n = len(les)
    ncol = (n + 1) // 2
    fig, axs = plt.subplots(2, ncol, figsize=(2.6 * ncol, 8), sharey=True, sharex=True, squeeze=False)
    for ax in axs.ravel()[n:]:
        ax.set_visible(False)
    for ax, (xs, d) in zip(axs.ravel(), les.items()):
        style_axes(ax)
        ax.axhspan(0, float(hill_height(xs)), color='0.85', lw=0)
        ax.plot(d[::3, col], d[::3, 0], ls='none', marker='o', mfc='none', mec='k', ms=3.0, mew=0.7)
        for c in use:
            y, v = c.profile(xs, name)
            ax.plot(v, y, color=c.color, ls=c.ls, lw=1.5)
        ax.set_title('x/h = %g' % xs, fontsize=10)
        ax.set_ylim(0, LY)
    for ax in axs[:, 0]:
        ax.set_ylabel(r'$y/h$')
    for ax in axs[-1]:
        ax.set_xlabel(label)
    fig.legend(handles=legend_handles(use), loc='upper center', ncol=4, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(out, 'stations_%s.png' % name), dpi=150)
    plt.close(fig)


def wall_plot(cases, out):
    fig, axs = plt.subplots(3, 1, figsize=(11, 8.5), sharex=True, gridspec_kw=dict(height_ratios=[2.2, 1, 0.7]))
    for ax in axs:
        style_axes(ax)
    for lo, hi in (LES_SEP, LES_REAT):
        axs[0].axvspan(lo, hi, color='0.8', lw=0)
    axs[0].axhline(0, color='k', lw=0.8)
    for c in cases:
        axs[0].plot(c.xw, 2 * c.tau, color=c.color, ls=c.ls, lw=1.5)
        axs[1].plot(c.xw, c.yplus, color=c.color, ls=c.ls, lw=1.5)
    axs[0].set_ylabel(r'$C_f = 2\tau_w/\rho U_b^2$')
    axs[0].set_title('lower wall (grey bands: LES separation and reattachment)', fontsize=10)
    axs[1].set_ylabel(r'$y^+$ of first cell')
    x = np.linspace(0, LX, 600)
    axs[2].fill_between(x, 0, hill_height(x), color='0.85', lw=0)
    axs[2].plot(x, hill_height(x), color='k', lw=1)
    axs[2].set_ylabel(r'$y/h$')
    axs[2].set_xlabel(r'$x/h$')
    axs[2].set_xlim(0, LX)
    h = legend_handles(cases)[1:]
    fig.legend(handles=h, loc='upper center', ncol=4, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(out, 'wall.png'), dpi=150)
    plt.close(fig)


def streamlines(cases, out):
    n = len(cases)
    ncol = 1 if n == 1 else 2
    nrow = (n + ncol - 1) // ncol
    fig, axs = plt.subplots(nrow, ncol, figsize=(7.5 * ncol, 2.9 * nrow), squeeze=False)
    for ax in axs.ravel()[n:]:
        ax.set_visible(False)
    xs = np.linspace(0, LX, 181)
    for ax, c in zip(axs.ravel(), cases):
        yy = np.empty((len(c.y), len(xs)))
        psi = np.empty_like(yy)
        for i, x in enumerate(xs):
            y, u = c.profile(x, 'U')
            yy[:, i] = y
            psi[:, i] = np.concatenate(([0.0], np.cumsum(0.5 * (u[1:] + u[:-1]) * np.diff(y))))
        xx = np.repeat(xs[None, :], len(c.y), axis=0)
        q = psi[-1].mean()
        ax.contour(xx, yy, psi / q, levels=np.linspace(0.04, 0.96, 14), colors='0.45', linewidths=0.7)
        ax.contour(xx, yy, psi / q, levels=[-0.02, -0.01, -0.004], colors=c.color, linewidths=0.9, linestyles='-')
        ax.contour(xx, yy, psi / q, levels=[2e-5], colors=c.color, linewidths=2.0)
        hill_outline(ax)
        s, r = c.separation()
        ax.set_title('%s:  separation %.2f, reattachment %.2f' % (c.label, s, r), fontsize=10)
        ax.set_xlim(0, LX)
        ax.set_ylim(0, LY)
        ax.set_aspect('equal')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'streamlines.png'), dpi=140)
    plt.close(fig)


def rms_error(case, les, name):
    if name not in case.f:
        return np.nan
    col = QUANT[name][0]
    e = []
    for xs, d in les.items():
        y, v = case.profile(xs, name)
        e.extend(np.interp(d[:, 0], y, v) - d[:, col])
    return float(np.sqrt(np.mean(np.square(e))))


def summary(cases, les, out):
    head = ['model', 'iterations', 'U residual', 'x_sep/h', 'x_reat/h', 'dp/dx', 'y+1 max', 'y+1 mean',
            'cells y+<2.5 (min/med)', 'rms U', 'rms uv', 'rms k']
    rows = [['LES', '', '', '%.2f-%.2f' % LES_SEP, '%.2f-%.2f' % LES_REAT] + [''] * 7]
    for c in cases:
        s, r = c.separation()
        rows.append([c.label, c.step, '%.1e' % c.residual, '%.2f' % s, '%.2f' % r, '%.5f' % c.gradp,
                     '%.2f' % c.yplus.max(), '%.2f' % c.yplus.mean(),
                     '%d/%d' % (c.ncells25.min(), np.median(c.ncells25))]
                    + ['%.4f' % rms_error(c, les, q) for q in ('U', 'uv', 'k')])
    with open(os.path.join(out, 'summary.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(head)
        w.writerows(rows)
    width = [max(len(str(r[i])) for r in [head] + rows) for i in range(len(head))]
    text = '\n'.join('  '.join(str(v).ljust(width[i]) for i, v in enumerate(r)) for r in [head] + rows)
    with open(os.path.join(out, 'summary.txt'), 'w') as f:
        f.write(text + '\n')
    print(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cases', nargs='+', help='case directory, or LABEL=directory')
    ap.add_argument('--data', default=os.path.join(HERE, 'data'), help='folder with the LES data-*.dat files')
    ap.add_argument('--out', default='figures')
    ap.add_argument('--quantities', default=','.join(QUANT), help='comma separated subset of ' + ','.join(QUANT))
    a = ap.parse_args()
    les = read_les(a.data)
    cases = []
    for i, spec in enumerate(a.cases):
        try:
            cases.append(Case(spec, i))
        except (OSError, RuntimeError, ValueError, KeyError) as e:
            print('plot_profiles: skipping %s (%s)' % (spec, e))
    if not cases:
        sys.exit('plot_profiles: nothing to plot')
    os.makedirs(a.out, exist_ok=True)
    for name in a.quantities.split(','):
        overlay(name, cases, les, a.out)
        stations(name, cases, les, a.out)
    wall_plot(cases, a.out)
    streamlines(cases, a.out)
    summary(cases, les, a.out)


if __name__ == '__main__':
    main()
