#!/usr/bin/env python3
"""
hill_diag.py - shear-layer diagnostics of hybrid runs on the periodic hill: how much of the turbulence is modelled.

    python3 hill_diag.py "LABEL=case_dir" ... --ref steady_case_dir [--out diag.txt]

For every case the quantities are averaged over the separated shear layer, the region 1 < x/h < 7 and
y_crest - 0.3 < y/h < y_crest + 0.7 (y_crest = 1), and over the whole domain:
    nut/nut_ref   time-averaged eddy viscosity relative to the steady RANS solution of the reference case
    res/tot (uv)  resolved fraction of the shear stress   <u'v'>_res / <u'v'>_total
    res/tot (k)   resolved fraction of the turbulent kinetic energy
    |uv| / LES    peak total shear stress of the layer relative to the LES maximum at the same stations
"""
import argparse, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import plot_profiles as pp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cases', nargs='+'); ap.add_argument('--ref', required=True); ap.add_argument('--out', default=None)
    ap.add_argument('--data', default=os.path.join(HERE, 'data'))
    a = ap.parse_args()
    les = pp.read_les(a.data)
    ref = pp.Case(a.ref, 0)
    mask = (ref.x > 1.0) & (ref.x < 7.0) & (ref.y > 0.7) & (ref.y < 1.7)
    lines = ['%-14s %10s %10s %10s %12s %10s' % ('model', 'nut/nut_ref', 'uv res/tot', 'k res/tot', 'max|uv|/LES', 'sep..reat')]
    for i, spec in enumerate(a.cases):
        c = pp.Case(spec, i + 1)
        if not c.stat:
            continue
        nut = c.f['nut'] / np.maximum(ref.f['nut'], 1e-12)
        uvres = np.abs(c.f['uvres']); uvtot = np.abs(c.f['uv'])
        kres = c.f['kres']; ktot = c.f['k']
        # peak |uv| at the LES stations 1..7
        pk, pl = [], []
        for xs, d in les.items():
            if 1.0 <= xs <= 7.0:
                y, v = c.profile(xs, 'uv'); pk.append(np.abs(v).max()); pl.append(np.abs(d[:, 5]).max())
        s_, r_ = c.separation()
        lines.append('%-14s %10.3f %10.3f %10.3f %12.3f %5.2f..%.2f' % (
            c.label, np.mean(nut[mask]), uvres[mask].sum() / uvtot[mask].sum(), kres[mask].sum() / ktot[mask].sum(),
            np.mean(np.array(pk) / np.array(pl)), s_, r_))
    text = '\n'.join(lines)
    print(text)
    if a.out:
        open(a.out, 'w').write(text + '\n')


if __name__ == '__main__':
    main()
