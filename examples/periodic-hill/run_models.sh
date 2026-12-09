#!/bin/sh
# Generate, run and compare several turbulence models on the periodic hill.
#   sh run_models.sh [model ...]            default: the low-Re models that converge on this case
#   CAPPUCCINO=/path/to/cappuccino  NJOBS=2  RUNS=runs
set -e
here=$(cd "$(dirname "$0")" && pwd)
CAPPUCCINO=${CAPPUCCINO:-$here/../../bin/cappuccino}
NJOBS=${NJOBS:-2}
RUNS=${RUNS:-runs}
[ $# -gt 0 ] || set -- k_omega_sst Spalart_Allmaras k_epsilon_std_2lewt k_epsilon_rlzb_2lewt easm_rumsey_gatski_komega
export CAPPUCCINO

for m in "$@"; do
  flag=""
  case $m in
    k_epsilon_std|k_epsilon_rng|k_epsilon_rlzb|earsm_gatski_speziale|rsm_full) flag=--wallfunction ;;
  esac
  python3 "$here/mkcase.py" "$RUNS/$m" --model "$m" $flag
done

printf '%s\n' "$@" | xargs -P "$NJOBS" -I{} sh -c "cd '$RUNS/{}' && ./run > stdout.txt 2>&1 || echo '{} failed'"

dirs=""
for m in "$@"; do dirs="$dirs $RUNS/$m"; done
python3 "$here/plot_profiles.py" $dirs --out "$RUNS/figures"
