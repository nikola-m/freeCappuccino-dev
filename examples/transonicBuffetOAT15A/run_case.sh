#!/bin/bash
# run_case.sh <case dir> [mkoat15a.py options]  - mesh, pseudo-time start-up, unsteady run, buffet post-processing.
#   EXE=/path/to/cappuccino (default ../../bin/cappuccino)   TMIN=<t* after which the statistics are taken, default 50>
# Example (real OAT15A coordinates, 6000 steps = 300 c/U):  ./run_case.sh oat --coords OAT15A.dat --alpha 3.5
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
EXE=${EXE:-$HERE/../../bin/cappuccino}
D=$1; shift
python3 "$HERE/mkoat15a.py" "$D" "$@"
cd "$D"
"$EXE" input-steady.nml monitor restart >/dev/null          # pseudo-time start-up (log: ./monitor)
rm -f wall_force_wall.dat wall_pressure_wall.dat            # drop the logs of the start-up
"$EXE" input-unsteady.nml monitor_u restart >/dev/null      # unsteady run (log: ./monitor_u), forces/pressures in wall_*.dat
python3 "$HERE/postbuffet.py" . --tmin "${TMIN:-50}" --png buffet.png
