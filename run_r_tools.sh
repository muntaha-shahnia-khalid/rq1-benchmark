#!/usr/bin/env bash
# CopyKAT or SCEVAN on 1,000-cell mixtures: settings A and B, original depth and 3,000 reads (80 mixtures each).
#   bash run_r_tools.sh copykat|scevan [python] [Rscript] [order...]
# Every finished mixture is saved, so running the same command again continues where it stopped.
H="$(cd "$(dirname "$0")" && pwd)"; T=$1; PY=${2:-python}; RS=${3:-Rscript}; shift; shift; shift
RUNS=${@:-A_full B_full A_3k B_3k}; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
D=$(for i in 1 14 15 16 18 2 20 21; do printf "HBCA_Donor_$i,"; done)
for r in $RUNS; do
  X=""; [[ $r == B_* ]] && X="--luminal-reference 150"; [[ $r == *_3k ]] && X="$X --downsample-to 3000"
  mkdir -p "$H/results/${T}_rerun/$r"
  for k in 1 2 3; do
      "$PY" "$H/scripts/run_rq1.py" --input "$H/data/reed2024_selected_30533.h5ad" --donors ${D%,} --tools $T --seed 0 \
      --max-luminal 600 --max-reference 300 --max-other 100 --per-condition 3 --n-cores 1 --rscript "$RS" $X \
      --out "$H/results/${T}_rerun/$r" > "$H/results/${T}_rerun/$r.console.log" 2>&1 && break
    echo "$T $r stopped (try $k); finished mixtures are kept"
  done
done
