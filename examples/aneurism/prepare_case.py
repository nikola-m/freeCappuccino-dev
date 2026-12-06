#!/usr/bin/env python3
"""
prepare_case.py - creates polyMesh/, 0/U and vtk/ of the aneurysm case from the archives in this directory.

  python3 prepare_case.py                 INF1 and INF2 are inlets, PRO1-3 outlets (default)
  python3 prepare_case.py --inf1 outlet   INF2 is the only inlet (use input-steady-inf1outlet.nml)
  python3 prepare_case.py --no-smooth     keep the original mesh nodes (not recommended, see mesh_smooth.py)

The archived mesh is in millimetres; points of the mesh and of the ParaView templates are converted to metres.
Standard library only.
"""
import argparse, os, re, shutil, sys, zipfile

from mesh_smooth import smooth

SCALE = 1.0e-3
HERE = os.path.dirname(os.path.abspath(__file__))


def extract(archive, target):
    """Extract the files of 'archive' (which contains the folder 'target') into HERE/target."""
    dst = os.path.join(HERE, target)
    shutil.rmtree(dst, ignore_errors=True)
    with zipfile.ZipFile(os.path.join(HERE, archive)) as z:
        z.extractall(HERE)
    if not os.path.isdir(dst):
        sys.exit('archive %s does not contain %s/' % (archive, target))


def scale_points():
    path = os.path.join(HERE, 'polyMesh', 'points')
    with open(path) as f:
        pts = [[float(t) * SCALE for t in line.split()] for line in f if line.strip()]
    with open(path, 'w') as f:
        for p in pts:
            f.write('%.17g %.17g %.17g\n' % tuple(p))
    return len(pts)


def smooth_points():
    """Repair of flat cells near the wall, see mesh_smooth.py. Returns the new points."""
    d = os.path.join(HERE, 'polyMesh')
    def read(name):
        with open(os.path.join(d, name)) as f:
            return [line.split() for line in f if line.strip()]
    pts = [[float(t) for t in l] for l in read('points')]
    faces = [[int(t) - 1 for t in l[1:]] for l in read('faces')]
    owner = [int(l[0]) - 1 for l in read('owner')]
    neighbour = [int(l[0]) - 1 for l in read('neighbour')]
    before, after, moved = smooth(pts, faces, owner, neighbour)
    for lim in (0.1, 0.2, 0.3):
        print('  cells with metric < %.1f: %d -> %d' % (lim, sum(m < lim for m in before), sum(m < lim for m in after)))
    print('%d interior nodes moved' % len(moved))
    with open(os.path.join(d, 'points'), 'w') as f:
        for x in pts:
            f.write('%.17g %.17g %.17g\n' % tuple(x))
    return pts


def replace_template_points(path, pts):
    """Write the points 'pts' into the DataArray 'Points' of the volume template."""
    out, replacing, done = [], False, False
    with open(path) as f:
        for line in f:
            if replacing:
                s = line.strip()
                if not (s.startswith('<InformationKey') or s.startswith('</DataArray>')):
                    continue
                replacing = False
            out.append(line)
            if 'Name="Points"' in line:
                out.extend('          %.9g %.9g %.9g\n' % tuple(x) for x in pts)
                replacing = done = True
    if not done or replacing:
        sys.exit('no Points array in ' + path)
    with open(path, 'w') as f:
        f.writelines(out)


def scale_template(path):
    """Scale the numbers of the DataArray 'Points' of a ParaView template, line layout is preserved."""
    out, inside, skip = [], False, False
    with open(path) as f:
        for line in f:
            if 'Name="Points"' in line:
                inside = True
                line = re.sub(r'(Range(Min|Max))="([^"]*)"', lambda m: '%s="%.10g"' % (m.group(1), float(m.group(3)) * SCALE), line)
            elif inside:
                if '</DataArray>' in line:
                    inside = False
                elif '<InformationKey' in line:
                    skip = True
                elif '</InformationKey>' in line:
                    skip = False
                elif not skip and '<' not in line:
                    line = ' ' * 10 + ' '.join('%.9g' % (float(t) * SCALE) for t in line.split()) + '\n'
            out.append(line)
    with open(path, 'w') as f:
        f.writelines(out)


def boundary(inf1):
    path = os.path.join(HERE, 'polyMesh', 'boundary')
    types = {'PRO1': 'outlet', 'PRO2': 'outlet', 'PRO3': 'outlet', 'INF2': 'inlet', 'INF1': inf1, 'wall.3': 'wall'}
    names, lines = [], []
    with open(path) as f:
        for line in f:
            t = line.split()
            if t and not line.startswith('#'):
                names.append(t[0])
                t[1] = types[t[0]]
                line = ' '.join(t) + '\n'
            lines.append(line)
    with open(path, 'w') as f:
        f.writelines(lines)
    return [(n, types[n]) for n in names]


def write_U(patches):
    os.makedirs(os.path.join(HERE, '0'), exist_ok=True)
    with open(os.path.join(HERE, '0', 'U'), 'w') as f:
        f.write('internalField\n  uniform\n    0.0 0.0 0.0\nboundaryField\n')
        for name, typ in patches:
            if typ == 'outlet':
                f.write('%s\n  Neumann\n    zeroGradient\n' % name)
            else:   # walls: no slip; inlets: overwritten by the module hemodynamic_inflow
                f.write('%s\n  Dirichlet\n    uniform\n      0.0 0.0 0.0\n' % name)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--inf1', choices=['inlet', 'outlet'], default='inlet')
    ap.add_argument('--no-smooth', action='store_true', help='keep the original node positions')
    a = ap.parse_args()
    extract('polyMesh.zip', 'polyMesh')
    extract('vtk.zip', 'vtk')
    n = scale_points()
    patches = boundary(a.inf1)
    write_U(patches)
    tdir = os.path.join(HERE, 'vtk', 'mesh')
    for name in os.listdir(tdir):
        scale_template(os.path.join(tdir, name))
    if not a.no_smooth:
        pts = smooth_points()
        replace_template_points(os.path.join(tdir, 'mesh_0_0.vtu'), pts)
    print('%d points scaled to metres' % n)
    for p in patches:
        print('  %-8s %s' % p)


if __name__ == '__main__':
    main()
