#!/usr/bin/env bash
# bash run_all.sh <input.h5ad> <out_folder> [python]
set -e; H="$(cd "$(dirname "$0")" && pwd)"; I=$1; O=$2; PY=${3:-python}; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
D=$(for i in 1 14 15 16 18 2 20 21; do printf "HBCA_Donor_$i,"; done); C="--input $I --donors ${D%,} --tools signal_threshold,infercnvpy_cluster"
R="$PY $H/scripts/run_rq1.py $C"
$R --out $O/A_full > /dev/null 2>&1 & $R --out $O/A_3k --downsample-to 3000 > /dev/null 2>&1 & wait
$R --out $O/B_full --luminal-reference 300 > /dev/null 2>&1 & $R --out $O/B_3k --luminal-reference 300 --downsample-to 3000 > /dev/null 2>&1 & wait
