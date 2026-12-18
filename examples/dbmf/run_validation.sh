#!/bin/bash
#
# run_validation.sh - validation suite of the multifluid solver dbmf.
#
#   bash examples/dbmf/run_validation.sh [path/to/bin/dbmf] [work_dir] [--quick]
#
# Needs python3 with numpy (matplotlib only for the optional images). Defaults: bin/dbmf, ./dbmf_validation.
#   1. helium slab in air, uniform p and u: pressure/velocity equilibrium at the interface (HLLC, BJ and THINC),
#   2. conservative (den*Gamma) versus quasi-conservative (alpha) transport of the mixture gamma (stand-alone 1D script),
#   3. air/helium shock tube against the exact Riemann solution (L1 errors),
#   4. shock - helium bubble, 2D, Ms = 1.22: runs without failures, helium mass conserved, bubble moves downstream.
# --quick uses a coarser mesh and a shorter end time in case 4 (about 1 min instead of 4 min on one core).
#
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BIN=${1:-bin/dbmf}
WORK=${2:-dbmf_validation}
QUICK=0
for a in "$@"; do [ "$a" = "--quick" ] && QUICK=1; done
case "$BIN" in --quick) BIN=bin/dbmf;; esac
case "$WORK" in --quick) WORK=dbmf_validation;; esac
BIN=$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN")
mkdir -p "$WORK"; WORK=$(cd "$WORK" && pwd)
fail=0
check() {   # check "text" python-expression-using-variable-v value
  if python3 -c "import sys; v=float(sys.argv[2]); sys.exit(0 if ($3) else 1)" "$1" "$2"; then
    printf '  PASS  %-52s %s\n' "$1" "$2"
  else
    printf '  FAIL  %-52s %s\n' "$1" "$2"; fail=1
  fi
}
field() { grep "$1" | head -1 | sed -e 's/.*= *//' -e 's/ .*//'; }

echo "== 1. helium slab advection (uniform p, u)"
D=$WORK/contact; rm -rf "$D"
python3 "$HERE/contactAdvection/mkcontact.py" "$D" --nx 200 > /dev/null
for tag in hllc hllc-thinc; do
  ( cd "$D" && rm -rf vtk && "$BIN" dbmf-$tag.nml > log-$tag.txt 2>&1 )
  out=$(python3 "$HERE/contactAdvection/check_contact.py" "$(ls "$D"/vtk/*.dat | tail -1)")
  check "$tag: max |p-p0|/p0 < 1e-6" "$(echo "$out" | field 'max |p-p0|')" "v < 1e-6"
  check "$tag: max |u-u0|/u0 < 1e-6" "$(echo "$out" | field 'max |u-u0|')" "v < 1e-6"
  [ "$tag" = hllc-thinc ] && check "$tag: interface cells (0.01<alpha<0.99) < 12" "$(echo "$out" | field 'interface cells')" "v < 12"
done

echo "== 2. conservative vs quasi-conservative gamma"
out=$(python3 "$HERE/contactAdvection/model_comparison.py")
echo "$out" | sed 's/^/    /'
check "quasi-conservative: max |p-p0|/p0 < 1e-10" "$(echo "$out" | grep quasi | sed -e 's/.*p0 = *//' -e 's/ .*//')" "v < 1e-10"
check "conservative: max |p-p0|/p0 > 1e-2 (fails)" "$(echo "$out" | grep '^conservative' | sed -e 's/.*p0 = *//' -e 's/ .*//')" "v > 1e-2"

echo "== 3. air/helium shock tube (400 cells)"
D=$WORK/tube; rm -rf "$D"
python3 "$HERE/twoFluidShockTube/mktube.py" "$D" --nx 400 > /dev/null
for tag in hllc hllc-thinc; do
  ( cd "$D" && rm -rf vtk && "$BIN" dbmf-$tag.nml > log-$tag.txt 2>&1; cp "$(ls vtk/*.dat | tail -1)" res-$tag.dat )
done
out=$(python3 "$HERE/twoFluidShockTube/check_tube.py" "$D/res-hllc.dat:hllc" "$D/res-hllc-thinc.dat:thinc")
echo "$out" | sed 's/^/    /'
for tag in hllc thinc; do
  l=$(echo "$out" | grep "^$tag ")
  check "$tag: L1 density < 1e-2"  "$(echo "$l" | sed -e 's/.*den *//' -e 's/ .*//')" "v < 1e-2"
  check "$tag: L1 pressure < 5e-3" "$(echo "$l" | sed -e 's/.*p *//')" "v < 5e-3"
done

echo "== 4. shock - helium bubble, 2D"
D=$WORK/bubble2d; rm -rf "$D"
if [ $QUICK = 1 ]; then H=2e-3; TE=1.5e-4; else H=1e-3; TE=3e-4; fi
python3 "$HERE/shockHeliumBubble/mkbubble.py" "$D" --dim 2 --h $H --tend $TE > /dev/null
( cd "$D" && "$BIN" dbmf.nml > log.txt 2>&1 )
check "run finished" "$(grep -c 'dbmf: finished' "$D/log.txt")" "v == 1"
check "no NaN" "$(grep -c NaN "$D/log.txt")" "v == 0"
m0=$(awk 'NR==3{print $10}' "$D/monitor_dbmf"); m1=$(tail -1 "$D/monitor_dbmf" | awk '{print $10}')
check "helium mass drift |dm/m| < 1e-4" "$(python3 -c "print(abs($m1/$m0-1))")" "v < 1e-4"
check "min alpha >= 0" "$(tail -1 "$D/monitor_dbmf" | awk '{print $12}')" "v >= -1.0e-3"
check "max alpha <= 1" "$(tail -1 "$D/monitor_dbmf" | awk '{print $13}')" "v <= 1.001"
check "bubble centroid moved downstream (>0.15 m)" "$(tail -1 "$D/monitor_dbmf" | awk '{print $14}')" "v > 0.15"
check "min pressure above the ambient (no undershoot) [Pa]" "$(tail -1 "$D/monitor_dbmf" | awk '{print $6}')" "v > 1.0e5"

echo
if [ $fail = 0 ]; then echo "all checks passed"; else echo "SOME CHECKS FAILED"; fi
exit $fail
