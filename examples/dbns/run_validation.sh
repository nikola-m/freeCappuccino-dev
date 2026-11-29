#!/bin/bash
# run_validation.sh - runs the dbns test set.
#
#   ./run_validation.sh [path/to/dbns] [workdir] [--quick]
#
# 1. Sod shock tube (200 cells, t = 0.2) with Roe, HLLC and AUSM+: L1 errors against the exact solution
# 2. Shock diffraction in a 90-degree annular channel (Volkov), options 1A, 1B, 1C:
#    density/pressure snapshots (Volkov Figs 10/11) and wall shock Mach number Mw/M0 (Fig 12)
#    (about 1 min per option on one core; --quick runs 1B only)
# Python 3 with numpy and matplotlib is needed for the case generators and the post-processing.
set -e
BIN=${1:-$(cd "$(dirname "$0")/../.." && pwd)/bin/dbns}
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
echo "figures in $WORK"
