#!/bin/bash
# run_validation.sh - runs the dbns test set.
#
#   ./run_validation.sh [path/to/dbns] [workdir] [--quick]
#
# 1. Sod shock tube (200 cells, t = 0.2) with Roe, HLLC and AUSM+: L1 errors against the exact solution
# 2. Shock diffraction in a 90-degree annular channel (Volkov), options 1A, 1B, 1C:
#    density/pressure snapshots (Volkov Figs 10/11) and wall shock Mach number Mw/M0 (Fig 12)
#    (about 1 min per option on one core; --quick runs 1B only)
# 3. Low Mach: steady lid-driven cavity Re 100, 32x32, M = 0.01, preconditioned AUSM+-up, against Ghia et al.;
#    restart check (explicit Sod, continued at t = 0.1, must be bitwise identical)
# 5. If bin/dbns-fmg-fas exists next to the dbns binary: the cavity with single grid, FAS V and W cycles
#    (the NACA 0012 and flat-plate cases of lowMach/ are not included: about 1.5 h and 7 min)
# 6. If bin/dbns-fmg-fas-mpi and bin/decomposeMesh exist: MPI runs (domain decomposition) - Sod (Roe) on 3 processes
#    against the serial run of 1. (same to round-off), the cavity with FAS V cycles on 2 processes against Ghia.
#    MPI launcher: $MPIRUN (default 'mpirun'; e.g. MPIRUN="mpirun --oversubscribe" on a machine with fewer cores)
# Python 3 with numpy and matplotlib is needed for the case generators and the post-processing.
set -e
BIN=$(realpath "${1:-$(dirname "$0")/../../bin/dbns}")   # absolute: the cases run in WORK
WORK=${2:-/tmp/dbns_validation}
OPTS="1A 1B 1C"
[ "$3" == "--quick" ] && OPTS="1B"
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$WORK"; cd "$WORK"

echo "== 1. Sod shock tube"
ARGS=""
for f in roe hllc ausm; do
  rm -rf sod-$f
  python3 "$HERE/sodShockTube/mksod.py" sod-$f --nx 200 > /dev/null
  ( cd sod-$f && $BIN dbns-$f.nml > log 2>&1 )
  ARGS="$ARGS sod-$f/vtk/$(ls sod-$f/vtk | grep '\.dat$' | sort | tail -n 1):$f"
done
python3 "$HERE/sodShockTube/sod_check.py" $ARGS --png sod.png

echo "== 2. Annular channel (Volkov)"
for o in $OPTS; do
  rm -rf ann$o
  python3 "$HERE/annularShock/mkannulus.py" ann$o --option $o > /dev/null
  ( cd ann$o && $BIN dbns.nml > log 2>&1 )
  echo "-- option $o"
  python3 "$HERE/annularShock/wall_mach.py" ann$o --png ann${o}_mach.png | grep -v '^    '
  python3 "$HERE/annularShock/plot_fields.py" ann$o --var den --png ann${o}_den.png > /dev/null
  python3 "$HERE/annularShock/plot_fields.py" ann$o --var p   --png ann${o}_p.png   > /dev/null
done
echo "== 3. Low Mach cavity (M = 0.01, Re 100)"
rm -rf cav
python3 "$HERE/lowMach/mkcavity.py" cav --nx 32 --M 0.01 > /dev/null
( cd cav && $BIN dbns.nml > log 2>&1 )
grep "steady state\|finished" cav/log || true
python3 "$HERE/lowMach/cavity_check.py" cav/vtk/$(ls cav/vtk | grep "\.dat$" | sort | tail -n 1):M0.01 --png cav.png

echo "== 4. Restart (Sod, Roe, restart at t = 0.1)"
rm -rf rst; python3 "$HERE/sodShockTube/mksod.py" rst --nx 200 > /dev/null
( cd rst && sed -i 's/^  write_times = .*/  write_times = 0.1, 0.2/' dbns-roe.nml && $BIN dbns-roe.nml > log1 2>&1 \
  && cp vtk/$(ls vtk | grep '\.dat$' | sort | tail -n 1) full.dat \
  && sed -i 's/^  t_end = .*/  t_end = 0.1/' dbns-roe.nml && rm -f restart_dbns && $BIN dbns-roe.nml > log2 2>&1 \
  && sed -i 's/^  t_end = .*/  t_end = 0.2/; s|^/$|  restart = .true.\n/|' dbns-roe.nml && $BIN dbns-roe.nml > log3 2>&1 \
  && cmp full.dat vtk/$(ls vtk | grep '\.dat$' | sort | tail -n 1) && echo "restart: identical" )
MGBIN=$(dirname "$BIN")/dbns-fmg-fas
if [ -x "$MGBIN" ]; then
  echo "== 5. dbns-fmg-fas: cavity 32x32, M = 0.01 - single grid against FAS V and W cycles (same solution)"
  for v in sg:1:V mgV:4:V mgW:4:W; do
    n=${v%%:*}; r=${v#*:}; lv=${r%%:*}; cy=${r#*:}
    rm -rf mg-$n; python3 "$HERE/lowMach/mkcavity.py" mg-$n --nx 32 --M 0.01 > /dev/null
    sed -i "s|^/$|  mg_levels = $lv\n  mg_cycle = '$cy'\n/|" mg-$n/dbns.nml
    ( cd mg-$n && $MGBIN dbns.nml > log 2>&1 )
    echo "-- $n: $(grep -o 'steps = *[0-9]*' mg-$n/log), $(grep 'CPU time' mg-$n/log | awk '{print $4" s"}')"
    python3 "$HERE/lowMach/cavity_check.py" mg-$n/vtk/$(ls mg-$n/vtk | grep "^dbns.*\.dat$" | sort | tail -n 1):$n | tail -n 1
  done
fi
PARBIN=$(dirname "$BIN")/dbns-fmg-fas-mpi
DECOMP=$(dirname "$BIN")/decomposeMesh
MPIRUN=${MPIRUN:-mpirun}
if [ -x "$PARBIN" ] && [ -x "$DECOMP" ] && [ -x "$MGBIN" ]; then
  echo "== 6. dbns-fmg-fas-mpi: domain decomposition"
  rm -rf par-sod; python3 "$HERE/sodShockTube/mksod.py" par-sod --nx 200 > /dev/null
  ( cd par-sod && $DECOMP 3 > log.decompose 2>&1 && $MPIRUN -np 3 $PARBIN dbns-roe.nml > log 2>&1 )
  rm -rf ser-sod; python3 "$HERE/sodShockTube/mksod.py" ser-sod --nx 200 > /dev/null
  ( cd ser-sod && $MGBIN dbns-roe.nml > log 2>&1 )
  python3 - <<PYEOF
import numpy as np, glob
a = np.loadtxt(sorted(glob.glob('ser-sod/vtk/dbns_*.dat'))[-1]); b = np.loadtxt(sorted(glob.glob('par-sod/vtk/dbns_*.dat'))[-1])
print('-- Sod, 3 processes: max |parallel - serial| = %.2e' % np.abs(a - b).max())
PYEOF
  rm -rf par-cav; python3 "$HERE/lowMach/mkcavity.py" par-cav --nx 32 --M 0.01 > /dev/null
  sed -i "s|^/$|  mg_levels = 4\n  mg_cycle = 'V'\n/|" par-cav/dbns.nml
  ( cd par-cav && $DECOMP 2 > log.decompose 2>&1 && $MPIRUN -np 2 $PARBIN dbns.nml > log 2>&1 )
  echo "-- cavity mgV, 2 processes: $(grep -o 'steps = *[0-9]*' par-cav/log), $(grep 'Wall time' par-cav/log | awk '{print $4" s"}')"
  python3 "$HERE/lowMach/cavity_check.py" par-cav/vtk/$(ls par-cav/vtk | grep "^dbns.*\.dat$" | sort | tail -n 1):mgV-np2 | tail -n 1
fi
echo "figures in $WORK"
