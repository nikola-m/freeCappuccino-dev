#!/usr/bin/env python3
"""
hillgrid.py - geometry of the ERCOFTAC periodic hills (case 81) and an elliptic grid generator for it.

All lengths are in hill heights h (h = 28 mm in the original specification).  Streamwise period 9h, channel height
3.036h, one hill crest at x = 0 (= 9h).

Grid generator (Thompson-Thames-Mastin / Winslow equations with control functions), periodic in xi:

    g22 (r_xixi + P r_xi) - 2 g12 r_xieta + g11 (r_etaeta + Q r_eta) = 0,        r = (x, y)

    P      from the wanted streamwise point distribution (denser around the crest),
    Q      from the wanted wall-normal distribution of each column, plus two wall corrections that are iterated until
           the height of the first cell is the prescribed one at every wall point (Steger-Sorenson / Hilgenstock idea),
    walls  the wall nodes slide along the wall until the grid lines meet it at right angles.

The nonlinear system is solved by Picard iteration with a sparse direct solve of the linearised 9-point operator.
The hill is symmetric about the crest, so the grid is symmetrised: the periodic 'faces' are plane, vertical and
mirror images of each other, which is what the periodic boundary of the solver assumes.

    python3 hillgrid.py [--nx 160 --ny 150 --plot grid.png]
"""
import argparse

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

HMM = 28.0                 # hill height [mm]
LX = 9.0                   # period / h
LY = 3.036                 # channel height / h
XHILL = 54.0 / HMM         # half width of a hill / h

# ERCOFTAC 'geom.dat': (upper end of the interval [mm], c0, c1, c2, c3).
_SEG = [(9.0, 2.800000000000E+01, 0.0, 6.775070969851E-03, -2.124527775800E-03),
        (14.0, 2.507355893131E+01, 9.754803562315E-01, -1.016116352781E-01, 1.889794677828E-03),
        (20.0, 2.579601052357E+01, 8.206693007457E-01, -9.055370274339E-02, 1.626510569859E-03),
        (30.0, 4.046435022819E+01, -1.379581654948E+00, 1.945884504128E-02, -2.070318932190E-04),
        (40.0, 1.792461334664E+01, 8.743920332081E-01, -5.567361123058E-02, 6.277731764683E-04),
        (54.0, 5.639011190988E+01, -2.010520359035E+00, 1.644919857549E-02, 2.674976141766E-05)]


def hill_height(x):
    """Height of the lower wall at streamwise position x (both in units of h); periodic in x with period 9."""
    x = np.mod(np.asarray(x, dtype=float), LX)
    s = np.minimum(x, LX - x) * HMM          # distance from the nearest crest [mm]
    y = np.zeros_like(s)
    lo = 0.0
    for hi, c0, c1, c2, c3 in _SEG:
        m = (s >= lo) & (s <= hi)
        y = np.where(m, c0 + s * (c1 + s * (c2 + s * c3)), y)
        lo = hi
    return np.clip(y, 0.0, HMM) / HMM


def _slope(x, d=1e-6):
    return (hill_height(x + d) - hill_height(x - d)) / (2 * d)


def streamwise_points(nx, a=1.0, sigma=1.3):
    """x(i), i = 0..nx: point density 1 + a exp(-(d/sigma)^2), d = distance to the nearest crest."""
    s = np.linspace(0.0, LX, 20001)
    d = np.minimum(s, LX - s)
    dens = 1.0 + a * np.exp(-(d / sigma) ** 2)
    c = np.concatenate(([0.0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(s))))
    x = np.interp(np.linspace(0.0, c[-1], nx + 1), c, s)
    return 0.5 * (x + LX - x[::-1])


def wall_normal_points(ny, height, d1, r_in=1.08, n_in=12, r_out=1.15):
    """Two-sided distribution y(j), j = 0..ny, over 'height': first spacing d1 at both ends, growth r_in for the first
    n_in cells, then r_out, smoothly saturating at the largest spacing needed to fill the height."""
    k = np.minimum(np.arange(ny), np.arange(ny)[::-1]).astype(float)
    g = d1 * r_in ** np.minimum(k, n_in) * r_out ** np.maximum(k - n_in, 0.0)

    def spacing(dmax):
        return (g ** -2 + dmax ** -2) ** -0.5 * (g[0] ** -2 + dmax ** -2) ** 0.5 * d1
    lo, hi = 1.001 * d1, 1e3
    if spacing(hi).sum() < height:
        raise ValueError('ny = %d is too small for first spacing %g: increase --ny' % (ny, d1))
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        lo, hi = (mid, hi) if spacing(mid).sum() < height else (lo, mid)
    d = spacing(hi)
    y = np.concatenate(([0.0], np.cumsum(d)))
    return y * (height / y[-1])


def _control(s):
    """Control function of a 1-D distribution s(k): -s''/s' at the interior points."""
    return -(s[2:] - 2 * s[1:-1] + s[:-2]) / (0.5 * (s[2:] - s[:-2]))


def _solve(x, y, P, Q):
    """One Picard step: x, y of shape (ny+1, nx) hold nodes i = 0..nx-1; boundary rows j = 0, ny are Dirichlet."""
    ny, nx = x.shape[0] - 1, x.shape[1]
    ip, im = np.roll(np.arange(nx), -1), np.roll(np.arange(nx), 1)
    shift = np.zeros(nx); shift[-1] = LX          # x(i = nx) = x(0) + LX
    shim = np.zeros(nx); shim[0] = -LX
    xe, xw = x[:, ip] + shift, x[:, im] + shim
    x_xi = 0.5 * (xe - xw)[1:-1]
    y_xi = 0.5 * (y[:, ip] - y[:, im])[1:-1]
    x_et = 0.5 * (x[2:] - x[:-2])
    y_et = 0.5 * (y[2:] - y[:-2])
    g11 = x_xi ** 2 + y_xi ** 2
    g22 = x_et ** 2 + y_et ** 2
    g12 = x_xi * x_et + y_xi * y_et

    n = (ny - 1) * nx
    J, I = np.meshgrid(np.arange(ny - 1), np.arange(nx), indexing='ij')
    row = (J * nx + I).ravel()
    rows, cols, vals = [], [], []
    bx, by = np.zeros(n), np.zeros(n)
    stencil = [(0, 0, -2 * (g22 + g11)),
               (0, 1, g22 * (1 + 0.5 * P)), (0, -1, g22 * (1 - 0.5 * P)),
               (1, 0, g11 * (1 + 0.5 * Q)), (-1, 0, g11 * (1 - 0.5 * Q)),
               (1, 1, -0.5 * g12), (-1, -1, -0.5 * g12), (1, -1, 0.5 * g12), (-1, 1, 0.5 * g12)]
    for dj, di, c in stencil:
        c = c.ravel()
        jj = (J + 1 + dj).ravel()                 # node row of the neighbour
        ii = (I + di).ravel()
        wrap = np.where(ii >= nx, LX, np.where(ii < 0, -LX, 0.0))
        ii = np.mod(ii, nx)
        inner = (jj >= 1) & (jj <= ny - 1)
        rows.append(row[inner]); cols.append(((jj - 1) * nx + ii)[inner]); vals.append(c[inner])
        np.add.at(bx, row, -c * wrap)
        bnd = ~inner
        np.add.at(bx, row[bnd], -c[bnd] * x[jj[bnd], ii[bnd]])
        np.add.at(by, row[bnd], -c[bnd] * y[jj[bnd], ii[bnd]])
    A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    lu = splu(A)
    return lu.solve(bx).reshape(ny - 1, nx), lu.solve(by).reshape(ny - 1, nx)


def _foot_on_wall(xp, yp, xw):
    """x of the foot of the normal from (xp, yp) onto the lower wall, Newton/secant from the current wall points xw."""
    def f(x):
        return (xp - x) + (yp - hill_height(x)) * _slope(x)
    x0, x1 = xw.copy(), xw + 1e-4
    f0, f1 = f(x0), f(x1)
    for _ in range(40):
        den = np.where(np.abs(f1 - f0) < 1e-14, 1.0, f1 - f0)
        step = np.where(np.abs(f1 - f0) < 1e-14, 0.0, -f1 * (x1 - x0) / den)
        step = np.clip(step, -0.05, 0.05)
        x0, f0 = x1, f1
        x1 = x1 + step
        f1 = f(x1)
    return x1


def generate(nx=160, ny=150, d1=2.5e-4, max_iter=1000, tol=1e-6, relax=0.8, verbose=False, **stretch):
    """Returns x, y of shape (ny+1, nx+1) (index [j, i]) and a dictionary with quality numbers."""
    if nx % 2:
        raise ValueError('nx must be even (the grid is symmetric about the middle of the channel)')
    xd = streamwise_points(nx)
    x1d = xd[:-1]
    xb, xt = x1d.copy(), x1d.copy()
    eta = np.array([wall_normal_points(ny, LY - h, d1, **stretch) for h in hill_height(x1d)]).T   # (ny+1, nx)
    x = np.repeat(x1d[None, :], ny + 1, axis=0)
    y = hill_height(x1d)[None, :] + eta
    xp = np.concatenate(([xd[-2] - LX], xd))
    P = np.repeat(_control(xp)[None, :], ny - 1, axis=0)
    qb, qt = np.zeros(nx), np.zeros(nx)
    j = np.arange(1, ny)[:, None]
    Ldec = 25.0

    # wall-distance level used to measure the direction of a grid line at a wall
    mref = int(np.argmin(np.abs(wall_normal_points(ny, LY, d1, **stretch) - 0.06)))
    mirror = np.mod(-np.arange(nx), nx)
    # control function of the column distributions, tabulated against the local channel height
    htab = np.linspace(LY - 1.0, LY, 81)
    qtab = np.array([_control(wall_normal_points(ny, h, d1, **stretch)) for h in htab])     # (81, ny-1)

    for it in range(max_iter):
        # control function Q from the column distributions of the current wall positions
        t = np.clip((LY - hill_height(xb) - htab[0]) / (htab[1] - htab[0]), 0.0, len(htab) - 1.000001)
        k = t.astype(int)
        w2 = (t - k)[:, None]
        Q1 = ((1 - w2) * qtab[k] + w2 * qtab[k + 1]).T
        Q = Q1 + qb[None, :] * np.exp(-(j - 1) / Ldec) + qt[None, :] * np.exp(-(ny - 1 - j) / Ldec)

        x[0], y[0] = xb, hill_height(xb)
        x[ny], y[ny] = xt, LY
        xn, yn = _solve(x, y, P, Q)
        change = max(np.abs(xn - x[1:-1]).max(), np.abs(yn - y[1:-1]).max())
        x[1:-1] = xn
        y[1:-1] = yn

        # symmetry about the crest and about the middle of the channel
        x = 0.5 * (x + np.where(np.arange(nx) == 0, -x[:, mirror], LX - x[:, mirror]))
        y = 0.5 * (y + y[:, mirror])

        # wall-spacing control
        db = np.hypot(x[1] - x[0], y[1] - y[0])
        dt = np.hypot(x[ny] - x[ny - 1], y[ny] - y[ny - 1])
        err = max(np.abs(db / d1 - 1).max(), np.abs(dt / d1 - 1).max())
        if it >= 3:
            qb -= 0.5 * np.log(db / d1) / Ldec
            qt += 0.5 * np.log(dt / d1) / Ldec          # opposite sign: eta runs towards this wall

        # orthogonality: slide the wall nodes
        xbn = _foot_on_wall(x[mref], y[mref], xb)
        xtn = x[ny - mref].copy()
        move = max(np.abs(xbn - xb).max(), np.abs(xtn - xt).max())
        w = relax
        xb = (1 - w) * xb + w * xbn
        xt = (1 - w) * xt + w * xtn
        xb = 0.5 * (xb + np.where(np.arange(nx) == 0, -xb[mirror], LX - xb[mirror]))
        xt = 0.5 * (xt + np.where(np.arange(nx) == 0, -xt[mirror], LX - xt[mirror]))

        if verbose and it % 20 == 0:
            print('  elliptic it %4d  change %.2e  wall slide %.2e  first-cell error %.2e' % (it, change, move, err))
        if it > 10 and change < tol * 20 and move < tol * 50 and err < 5e-3:
            break

    x[0], y[0] = xb, hill_height(xb)
    x[ny], y[ny] = xt, LY
    X = np.hstack((x, x[:, :1] + LX))
    Y = np.hstack((y, y[:, :1]))
    q = quality(X, Y)
    q.update(iterations=it + 1, change=change, first_error=err)
    return X, Y, q


def quality(X, Y):
    """Cell areas, non-orthogonality of the inner faces, wall angles, first-cell heights, spacing ratios."""
    ax, ay = X[1:, 1:] - X[:-1, :-1], Y[1:, 1:] - Y[:-1, :-1]
    bx, by = X[1:, :-1] - X[:-1, 1:], Y[1:, :-1] - Y[:-1, 1:]
    area = 0.5 * (ax * by - ay * bx)

    def cent(a):
        return 0.25 * (a[1:, 1:] + a[1:, :-1] + a[:-1, 1:] + a[:-1, :-1])
    cx, cy = cent(X), cent(Y)

    def angle(dx, dy, sx, sy):
        c = np.abs(dx * sx + dy * sy) / (np.hypot(dx, dy) * np.hypot(sx, sy))
        return np.degrees(np.arccos(np.clip(c, 0, 1)))
    # i-faces (between columns), periodic faces included
    cxp = np.hstack((cx[:, -1:] - LX, cx))
    cyp = np.hstack((cy[:, -1:], cy))
    ang_i = angle(cxp[:, 1:] - cxp[:, :-1], cyp[:, 1:] - cyp[:, :-1],
                  (Y[1:] - Y[:-1])[:, :-1], -(X[1:] - X[:-1])[:, :-1])
    ang_j = angle(cx[1:] - cx[:-1], cy[1:] - cy[:-1], -(Y[:, 1:] - Y[:, :-1])[1:-1], (X[:, 1:] - X[:, :-1])[1:-1])
    nonorth = np.concatenate((ang_i.ravel(), ang_j.ravel()))

    def walldev(j0, j1):
        tx = np.roll(X[j0, :-1], -1) - np.roll(X[j0, :-1], 1)
        tx[0] += LX; tx[-1] += LX
        ty = np.roll(Y[j0, :-1], -1) - np.roll(Y[j0, :-1], 1)
        dx, dy = X[j1, :-1] - X[j0, :-1], Y[j1, :-1] - Y[j0, :-1]
        return np.degrees(np.arcsin(np.abs(dx * tx + dy * ty) / (np.hypot(dx, dy) * np.hypot(tx, ty)))).max()
    mw = max(1, X.shape[0] // 25)
    d1b = np.hypot(X[1] - X[0], Y[1] - Y[0])
    d1t = np.hypot(X[-1] - X[-2], Y[-1] - Y[-2])
    dj = np.hypot(np.diff(X, axis=0), np.diff(Y, axis=0))
    gr = dj[1:] / dj[:-1]
    return dict(min_area=area.min(), area=area.sum(), nonorth_max=nonorth.max(), nonorth_mean=nonorth.mean(),
                wall_angle_dev=max(walldev(0, mw), walldev(-1, -1 - mw)),
                d1_min=min(d1b.min(), d1t.min()), d1_max=max(d1b.max(), d1t.max()),
                growth_max=max(gr.max(), (1.0 / gr).max()))


def plot(X, Y, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(3, 1, figsize=(11, 12), gridspec_kw=dict(height_ratios=[1.3, 1, 1]))
    for ax, (xl, yl, ttl) in zip(axs, [((0, 9), (0, LY), 'grid (every 2nd wall-normal line)'),
                                       ((0, 2.5), (0, 1.35), 'lee side'),
                                       ((6.5, 9), (0, 1.35), 'windward side')]):
        ax.plot(X[::2].T, Y[::2].T, color='0.25', lw=0.3)
        ax.plot(X, Y, color='0.25', lw=0.3)
        ax.set_xlim(xl); ax.set_ylim(yl); ax.set_aspect('equal'); ax.set_title(ttl)
        ax.set_xlabel('x/h'); ax.set_ylabel('y/h')
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--nx', type=int, default=160)
    ap.add_argument('--ny', type=int, default=150)
    ap.add_argument('--d1', type=float, default=2.5e-4)
    ap.add_argument('--plot', default=None)
    a = ap.parse_args()
    X, Y, q = generate(a.nx, a.ny, a.d1, verbose=True)
    for k, v in q.items():
        print('%-16s %s' % (k, v))
    if a.plot:
        plot(X, Y, a.plot)
