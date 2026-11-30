#!/bin/bash
# run_validation.sh - runs the validation set of the 'elasticity' application.
#
#   ./run_validation.sh [path/to/elasticity] [workdir] [--quick]
#
# 1. Patch test: linear displacement field on randomly perturbed tetrahedra, displacement + traction patches (must be exact)
# 2. Slender cantilever (Cardiff et al. 2016, Sec. 4.1), plane strain: tip deflection against 0.01456 m
#    (FGMRES + 3x3 block algebraic multigrid; two cell layers across the thickness, see README.md)
# 3. Body-force column on hexahedra and tetrahedra (closed form)
# 4. Thick-walled cylinder under internal pressure (Lame), hexahedral O-grid, BiCGStab + ILU(0)
# --quick skips the two finest cantilever meshes and the finest cylinder mesh.
# Python 3 with numpy is needed for the case generators and the checks.
set -e
BIN=${1:-$(cd "$(dirname "$0")/../.." && pwd)/bin/elasticity}
BIN=$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN")
WORK=${2:-/tmp/elasticity_validation}
QUICK=0; [ "$3" == "--quick" ] && QUICK=1
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$WORK"; cd "$WORK"

run() { # case_dir [extra sed script for elasticity.nml]
  ( cd "$1" && $BIN elasticity.nml > log 2>&1 )
}

echo "== 1. Patch test (tetrahedra, perturbed nodes)"
CASES=""
for s in 1 2 3; do for n in 4 6; do
  c=patch-n$n-s$s; rm -rf $c
  python3 "$HERE/mkcase.py" patch $c --n $n --seed $s > /dev/null
  run $c; CASES="$CASES $c"
done; done
python3 "$HERE/check.py" patch $CASES

echo "== 2. Slender cantilever, plane strain (nx = 20 ny, nz = 2 cell layers), block AMG + FGMRES"
CASES=""
NYS="2 3 4 6 8 12"; [ $QUICK == 1 ] && NYS="2 3 4"
for ny in $NYS; do
  c=cantilever-ny$ny; rm -rf $c
  python3 "$HERE/mkcase.py" cantilever $c --ny $ny --nz 2 > /dev/null
  run $c; CASES="$CASES $c"
done
python3 "$HERE/check.py" cantilever $CASES

echo "== 3. Confined column under gravity (hexahedra, then tetrahedra)"
for t in "" "--tets"; do
  CASES=""
  for nz in 10 20 40; do
    c=column$t-nz$nz; rm -rf $c
    python3 "$HERE/mkcase.py" column $c --nz $nz $t > /dev/null
    run $c; CASES="$CASES $c"
  done
  python3 "$HERE/check.py" column $CASES
done

echo "== 4. Thick-walled cylinder (Lame), BiCGStab + ILU(0)"
CASES=""
NRS="5 10 20 40"; [ $QUICK == 1 ] && NRS="5 10 20"
for nr in $NRS; do
  c=cylinder-nr$nr; rm -rf $c
  python3 "$HERE/mkcase.py" cylinder $c --nr $nr --nt $((2*nr)) > /dev/null
  run $c; CASES="$CASES $c"
done
python3 "$HERE/check.py" cylinder $CASES
echo "cases and logs in $WORK"
