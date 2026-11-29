#!/usr/bin/env python3
"""
mkannulus.py - shock propagation and diffraction in a 90-degree annular channel (K. Volkov,
"Shock Wave Propagation and Its Diffraction in an Annular Channel", Fluids 10 (2025) 295,
https://doi.org/10.3390/fluids10110295; experiments: Edwards, Fearnley & Nettleton, J. Fluid Mech. 132 (1983)).

    python3 mkannulus.py [case_dir] [--option 1B] [--nr 104] [--ntheta 0] [--cfl 0.6] [--flux hllc]

Geometry (x-y plane, one cell in z, 'empty' front/back):
    quarter annulus Ri < r < Ro, inlet at 12 o'clock (theta = 0, the line x = 0), outlet at 3 o'clock
    (theta = 90 deg, the line y = 0); theta is measured clockwise from the +y axis, so the shock runs clockwise.
    Channel 1: Ri = 48.9 mm, Ro = 101.1 mm.   Channel 2: Ri = 123.9 mm, Ro = 176.1 mm.
Initial state (state 1): air at rest, p1 = 1e5 Pa, T1 = 293 K.
Inlet ('inlet' patch, reservoir): post-shock state 2 of a shock of Mach M0 (Rankine-Hugoniot), flow along +x.
Outlet ('outlet'): static pressure p1.  Inner and outer walls: inviscid slip walls ('wall', Euler).

Options (Volkov, Table 1):  1A M0=1.7, 1B M0=2.1, 1C M0=2.7 (channel 1);  2A 1.2, 2B 1.9, 2C 2.9 (channel 2).
Output: VTU at the times of Volkov's figures, samples of the walls for the wall shock Mach numbers.
--ntheta 0 picks the azimuthal count that gives square cells on the mean radius.
"""
import argparse, math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
from hexmesh import HexMesh, write_field_files

OPTIONS = {'1A': (1, 1.7), '1B': (1, 2.1), '1C': (1, 2.7), '2A': (2, 1.2), '2B': (2, 1.9), '2C': (2, 2.9)}
CHANNEL = {1: (0.0489, 0.1011), 2: (0.1239, 0.1761)}
# Times of the contour plots in Volkov (2025), Figs. 6-11 and 13-18 [ms]
FIG_TIMES = {'1A': [0.0432, 0.0648, 0.0864, 0.1081, 0.1302, 0.1512, 0.1731, 0.1940],
             '1B': [0.0354, 0.0531, 0.0708, 0.0885, 0.1062, 0.1241, 0.1422, 0.1592],
             '2A': [0.1332, 0.1984, 0.2642, 0.3311, 0.3973, 0.4631, 0.5290, 0.5951],
             '2B': [0.0812, 0.1214, 0.1621, 0.2023, 0.2424, 0.2820, 0.3231, 0.3642]}

GAMMA, RGAS = 1.4, 287.058
P1, T1 = 1.0e5, 293.0


def post_shock(M0, g=GAMMA):
    """State behind a normal shock of Mach M0 moving into air at rest (p1, T1)."""
    c1 = math.sqrt(g * RGAS * T1)
    pr = 1.0 + 2.0 * g / (g + 1.0) * (M0 ** 2 - 1.0)
    dr = (g + 1.0) * M0 ** 2 / ((g - 1.0) * M0 ** 2 + 2.0)
    Vs = M0 * c1
    u2 = Vs * (1.0 - 1.0 / dr)
    p2 = pr * P1
    T2 = T1 * pr / dr
    return dict(c1=c1, Vs=Vs, u2=u2, p2=p2, T2=T2, pr=pr, dr=dr, den1=P1 / (RGAS * T1), den2=p2 / (RGAS * T2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case', nargs='?', default='.')
    ap.add_argument('--option', default='1B', choices=sorted(OPTIONS))
    ap.add_argument('--nr', type=int, default=104)
    ap.add_argument('--ntheta', type=int, default=0)
    ap.add_argument('--cfl', type=float, default=0.6)
    ap.add_argument('--flux', default='hllc')
    ap.add_argument('--limiter', default='Venkatakrishnan')
    ap.add_argument('--tend', type=float, default=0.0, help='end time [ms] (default: shock leaves the channel)')
    ap.add_argument('--sample', type=int, default=2, help='wall sampling interval in steps')
    a = ap.parse_args()

    ch, M0 = OPTIONS[a.option]
    Ri, Ro = CHANNEL[ch]
    nr = a.nr
    nt = a.ntheta or int(round(0.5 * math.pi * 0.5 * (Ri + Ro) / ((Ro - Ri) / nr)))
    dz = (Ro - Ri) / nr

    r = np.linspace(Ri, Ro, nr + 1)
    th = np.linspace(0.0, 0.5 * math.pi, nt + 1)      # clockwise from +y
    nid = lambda i, j, k: i + (nr + 1) * (j + (nt + 1) * k)
    pts = []
    for k in range(2):
        for j in range(nt + 1):
            for i in range(nr + 1):
                pts.append((r[i] * math.sin(th[j]), r[i] * math.cos(th[j]), k * dz))
    pts = np.array(pts)
    hexes = []
    for j in range(nt):
        for i in range(nr):
            b = [nid(i, j, 0), nid(i + 1, j, 0), nid(i + 1, j + 1, 0), nid(i, j + 1, 0)]
            # VTK order needs a counter-clockwise bottom face seen from +z
            p0, p1, p3 = pts[b[0]], pts[b[1]], pts[b[3]]
            if np.cross(p1 - p0, p3 - p0)[2] < 0:
                b = [b[0], b[3], b[2], b[1]]
            hexes.append(b + [n + (nr + 1) * (nt + 1) for n in b])

    patches = [('inlet', 'inlet'), ('outlet', 'outlet'), ('innerWall', 'wall'),
               ('outerWall', 'wall'), ('frontBack', 'empty')]

    def classify(c, n):
        if abs(n[2]) > 0.5:
            return 'frontBack'
        if abs(c[0]) < 1e-9 and n[0] < 0:
            return 'inlet'
        if abs(c[1]) < 1e-9 and n[1] < 0:
            return 'outlet'
        rc = math.hypot(c[0], c[1])
        return 'innerWall' if rc < 0.5 * (Ri + Ro) else 'outerWall'

    info = HexMesh(pts, hexes).write(a.case, patches, classify)

    s = post_shock(M0)
    write_field_files(a.case, patches, (0.0, 0.0, 0.0), P1, T1,
                      bU={'inlet': (s['u2'], 0.0, 0.0), 'innerWall': (0, 0, 0), 'outerWall': (0, 0, 0)},
                      bp={'inlet': s['p2'], 'outlet': P1},
                      bT={'inlet': s['T2']})

    # End time: the slowest (inner-wall) shock leaves the channel, assuming Mw >= 0.55 M0 there
    tend = a.tend * 1e-3 if a.tend > 0 else 0.5 * math.pi * Ri / (0.55 * s['Vs'])
    times = [t * 1e-3 for t in FIG_TIMES.get(a.option, []) if t * 1e-3 < tend]
    nml = f"""&dbns_input
  title = 'Volkov annular channel, option {a.option}: M0 = {M0}, channel {ch}, {nr} x {nt} cells, {a.flux}'
  gamma = {GAMMA}
  Rgas = {RGAS}
  viscous = .false.
  flux_scheme = '{a.flux}'
  reconstruction = 'linear'
  gradient_scheme = 'gauss'
  slope_limiter = '{a.limiter}'
  time_scheme = 'rk3'
  cfl = {a.cfl}
  t_end = {tend:.6e}
  monitor_interval = 50
  write_times = {', '.join('%.6e' % t for t in times) if times else '-1.0'}
  sample_patches = 'innerWall', 'outerWall'
  sample_interval = {a.sample}
/
"""
    with open(os.path.join(a.case, 'dbns.nml'), 'w') as f:
        f.write(nml)
    with open(os.path.join(a.case, 'case_info.txt'), 'w') as f:
        f.write('option %s channel %d M0 %.4f Ri %.6f Ro %.6f nr %d ntheta %d\n' % (a.option, ch, M0, Ri, Ro, nr, nt))
        f.write('c1 %.6f Vs %.6f u2 %.6f p2 %.6f T2 %.6f den1 %.6f den2 %.6f\n' %
                (s['c1'], s['Vs'], s['u2'], s['p2'], s['T2'], s['den1'], s['den2']))
    print('option %s: M0 = %.2f, p2/p1 = %.4f, den2/den1 = %.4f, u2 = %.2f m/s, T2 = %.2f K, M2 = %.3f'
          % (a.option, M0, s['pr'], s['dr'], s['u2'], s['T2'], s['u2'] / math.sqrt(GAMMA * RGAS * s['T2'])))
    print('mesh: %d x %d = %d cells, t_end = %.4f ms, written to %s' % (nr, nt, info['ncells'], tend * 1e3, a.case))


if __name__ == '__main__':
    main()
