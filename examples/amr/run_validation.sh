#!/bin/bash
# run_validation.sh - validation of the adaptive mesh refinement (modules refinement_tree, mesh_cutter,
# candidates_hessian, amr and the application 'amr').
#
#   ./run_validation.sh [path/to/repository] [workdir] [--quick]
#
# 1. Mesh cutter: random bisections of cells of a hexahedral, a tetrahedral and a 2D mesh; closure of the cells,
#    volumes, orientation of faces, conservation of volume, write/read of the native mesh.
# 2. Adaptation cycle (test_amr_map): refinement and coarsening passes with a moving slab; the mesh returns to the
#    initial one; linear field exact, integral of a non linear field conserved, mass flux of a constant velocity exact.
# 3. Application 'amr' with the analytic indicator, three runs in a row (the state of the tree is read back, the
#    feature moves, so that cells are refined and coarsened).
# 4. Lid driven cavity Re = 100 (2D): 16x16 mesh, three times adapt (u,v indicator) and solve from the mapped
#    restart, compared with Ghia et al. (1982) and with uniform meshes. Needs bin/cappuccino.
# --quick skips the uniform meshes of 4. Python 3 with numpy and scipy is needed.
set -e
ROOT=${1:-$(cd "$(dirname "$0")/../.." && pwd)}
ROOT=$(cd "$ROOT" && pwd)
WORK=${2:-/tmp/amr_validation}
QUICK=0; [ "$3" == "--quick" ] && QUICK=1
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$WORK"; WORK=$(cd "$WORK" && pwd); cd "$WORK"
SRC=$ROOT/src

echo "== Build"
( cd "$ROOT" && make execut=bin/amr makefile_dir=applications/amr BUILD_DIR=build-amr > "$WORK/build_amr.log" 2>&1 )
if [ ! -x "$ROOT/bin/cappuccino" ]; then ( cd "$ROOT" && make execut=bin/cappuccino makefile_dir=src/cappuccino BUILD_DIR=build BIN_DIR=bin > "$WORK/build_cappuccino.log" 2>&1 ); fi
MODS="$SRC/cappuccino/types.f90 $SRC/cappuccino/parameters.f90 $SRC/misc/utils.f90 $SRC/misc/matrix.f90 $SRC/mesh/geometry.f90 \
      $SRC/mesh/refinement_tree.f90 $SRC/mesh/mesh_cutter.f90 $SRC/mesh/candidates_hessian.f90 $SRC/mesh/amr.f90"
mkdir -p tests && cd tests
gfortran -cpp -O1 -Wall -fcheck=all -g -fbacktrace -J. $MODS $HERE/test_mesh_cutter.f90 -o test_mesh_cutter 2> build_cutter.log
gfortran -cpp -O1 -Wall -fcheck=all -g -fbacktrace -J. $MODS $HERE/test_amr_map.f90 -o test_amr_map 2> build_map.log
cd "$WORK"

echo "== 1. and 2. Mesh cutter and adaptation cycle: hexahedra, tetrahedra, 2D"
python3 "$ROOT/examples/coupledPU/mkcase.py" cavity3d hex3d --nx 6 > /dev/null
python3 "$ROOT/examples/blockCoupledElasticity/mkcase.py" patch tets --n 6 --seed 1 > /dev/null
python3 "$ROOT/examples/coupledPU/mkcase.py" cavity quad2d --nx 16 --ny 16 > /dev/null
for c in hex3d tets quad2d; do
  echo "-- $c"
  ( cd $c && "$WORK/tests/test_mesh_cutter" 150 2>&1 | grep -E "mode [123]:|refused, reason|All tests passed|FAILED" )
  ( cd $c && "$WORK/tests/test_amr_map" 2>&1 | grep -E "^ +[0-9]+ +[0-9]+|cells at the end|max relative|All tests passed|FAILED|pass " )
done

echo "== 3. Application amr, analytic indicator, plane x = 0.3 and then x = 0.7"
rm -rf run3d && mkdir run3d && cp -r hex3d/polyMesh run3d/ && cd run3d
cat > amr.nml <<EOT
&amr_input
 indicator='analytic', analytic_kind='plane', analytic_center=0.3,0.5,0.5, analytic_normal=1,0,0, analytic_width=0.04
 eta_refine=0.01, max_level=3, out_dir='s1', nparts=4
/
EOT
$ROOT/bin/amr amr.nml | grep -E "cells:|selected|refused|new mesh|partition"
for s in 2 3 4; do
  cd "$WORK/run3d/s$((s-1))"
  c=0.3; [ $s -ge 3 ] && c=0.7
  sed "s/out_dir='s1'/out_dir='..\/s$s'/; s/analytic_center=0.3/analytic_center=$c/" ../amr.nml > amr.nml
  echo "-- step $s (feature at x = $c)"
  $ROOT/bin/amr amr.nml | grep -E "state of|cells:|selected|refused|new mesh"
done
cd "$WORK"

echo "== 4. Lid driven cavity Re = 100, adapt (u, v) and solve, three times"
rm -rf cav && mkdir cav && cd cav
python3 "$ROOT/examples/coupledPU/mkcase.py" cavity p0 --nx 16 --ny 16 > /dev/null
( cd p0 && $ROOT/bin/cappuccino input-simple.nml monitor restart > log 2>&1 )
prev=p0
for p in 1 2 3; do
  cat > $prev/amr.nml <<EOT
&amr_input
 indicator='restart', fields='u','v', frac_refine=0.35, eta_coarsen=0.0, max_level=3, out_dir='../p$p'
/
EOT
  ( cd $prev && $ROOT/bin/amr amr.nml | grep -E "cells:|integral of u|relative change" )
  cp -r $prev/0 p$p/; cp $prev/input-simple.nml p$p/; sed -i 's/lread = F/lread = T/' p$p/input-simple.nml
  ( cd p$p && $ROOT/bin/cappuccino input-simple.nml monitor restart > log 2>&1 )
  prev=p$p
done
CASES="p0 p1 p2 p3"
if [ $QUICK == 0 ]; then
  for n in 20 24 32; do
    python3 "$ROOT/examples/coupledPU/mkcase.py" cavity u$n --nx $n --ny $n > /dev/null
    ( cd u$n && $ROOT/bin/cappuccino input-simple.nml monitor restart > log 2>&1 )
    CASES="$CASES u$n"
  done
fi
python3 "$HERE/ghia_check.py" $CASES
echo "== done, results in $WORK"
