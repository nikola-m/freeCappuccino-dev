#!/bin/bash
#
# Iteration counts of the linear solvers against the number of subdomains: lid-driven 3D cavity, SIMPLE pressure equation
# (block local ICCG, global AMG-CG) and the block-coupled p-U solver (AMG of a subdomain, global AMG).
#
#   sh examples/parallelAMG/scaling.sh [nx=40] ["1 2 4 8"] [steps=10]
#
# Needs bin/cappuccino, bin/cappuccino-mpi, bin/decomposeMesh (Allmake) and mpirun. Case in ./scaling_run.
#
NX=${1:-40}; RANKS=${2:-"1 2 4 8"}; STEPS=${3:-10}
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/../.." && pwd)
RUN=scaling_run; rm -rf $RUN; mkdir -p $RUN
python3 $ROOT/examples/coupledPU/mkcase.py cavity3d $RUN/case --nx $NX > /dev/null

# $1 = label, $2 = np, $3 = input file template, $4 = sed expression, $5 = pattern of the iteration line, $6 = field with the count (0: the last one)
run() {
  D=$RUN/$1_$2; rm -rf $D; mkdir -p $D; cp -r $RUN/case/polyMesh $RUN/case/0 $D/; mkdir -p $D/vtk/mesh
  sed -e "s/NUMSTEP = 20000/NUMSTEP = $STEPS/" -e "$4" $RUN/case/$3 > $D/input.nml
  ( cd $D
    if [ $2 -eq 1 ]; then LOG=monitor; $ROOT/bin/cappuccino input.nml monitor restart > out.log 2>&1
    else LOG=processor0/monitor; $ROOT/bin/decomposeMesh $2 metis > dec.log 2>&1
         mpirun --allow-run-as-root --oversubscribe -np $2 $ROOT/bin/cappuccino-mpi input.nml monitor restart > out.log 2>&1; fi
    grep "$5" $LOG | awk -v f=$6 '{n++; s+=(f==0 ? $NF : $f)} END {if (n) printf "%8.2f", s/n; else printf "     n/a"}' )
}

printf "\n3D cavity %d^3 = %d cells, %d steps. Mean linear iterations per solve (tolerance as stated)\n\n" $NX $((NX*NX*NX)) $STEPS
printf "%-48s" "ranks:"; for np in $RANKS; do printf "%8d" $np; done; echo
printf "%-48s" "SIMPLE p, ICCG (block local), tolRel 1e-6:"
for np in $RANKS; do run iccg $np input-simple.nml "s/lSolverP *= *'[a-z]*'/lSolverP = 'iccg'/;s/maxiterP *= *[0-9]*/maxiterP = 300/;s/tolRelP *= *[0-9.e-]*/tolRelP = 1e-6/" "Solving for p," 0; done; echo
printf "%-48s" "SIMPLE p, AMG-CG (global AMG), tolRel 1e-6:"
for np in $RANKS; do run amgcg $np input-simple.nml "s/lSolverP *= *'[a-z]*'/lSolverP = 'amgcg'/;s/maxiterP *= *[0-9]*/maxiterP = 300/;s/tolRelP *= *[0-9.e-]*/tolRelP = 1e-6/" "Solving for p," 0; done; echo
for A in local global; do
  printf "%-48s" "coupled p-U, FGMRES its, AMG $A, tolRel 1e-3:"
  sed -i '/^\/$/d' $RUN/case/input-coupled.nml; printf " cpl_amg = '$A'\n cpl_tolRel = 1e-3\n/\n" >> $RUN/case/input-coupled.nml
  for np in $RANKS; do run cpl_$A $np input-coupled.nml "s/ *//" "FGMRES(AMG) iterations" 6; done; echo
  sed -i "/cpl_amg\|cpl_tolRel/d" $RUN/case/input-coupled.nml
done
echo
