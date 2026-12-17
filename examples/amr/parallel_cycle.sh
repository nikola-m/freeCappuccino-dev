#!/bin/sh
#
# One adaptation cycle of a parallel run: the restart files of the subdomains are put together, the mesh and the restart
# file are adapted by the application amr, and the adapted case is decomposed again (with the partition by the refinement
# tree and the mapped restart file).
#
#   sh parallel_cycle.sh <case dir> <nparts> [amr.nml]
#
# The case directory has polyMesh/ (the undecomposed mesh), 0/, input.nml, and processor0 ... processor<n-1> with the restart
# files of the parallel run. The adapted case is <case dir>/amr_out (out_dir of amr.nml, default amr_out) with its
# processor directories: continue there with  mpirun -np <nparts> cappuccino-mpi input.nml monitor restart  (lread = T).
# amr.nml has to ask for nparts = <nparts> (amr/partition).
#
set -e
case=$1; n=$2; nml=${3:-amr.nml}
here=$(cd "$(dirname "$0")/../.." && pwd)
bin=$here/bin
cd "$case"
out=$(sed -n "s/^ *out_dir *= *'\(.*\)'.*/\1/p" "$nml"); out=${out:-amr_out}
"$bin/decomposeMesh" reconstruct "$n" restart
"$bin/amr" "$nml"
cp -r 0 "$out/" 2>/dev/null || true
cp input.nml "$out/"
[ -d vtk ] && mkdir -p "$out/vtk" && cp -r vtk/. "$out/vtk/" 2>/dev/null || true
cd "$out"
"$bin/decomposeMesh" "$n" file=amr/partition restart
echo "adapted case: $case/$out, run it with mpirun -np $n $bin/cappuccino-mpi input.nml monitor restart"
