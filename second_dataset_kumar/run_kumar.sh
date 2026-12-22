#!/usr/bin/env bash
# run_kumar.sh <tools> <out_root> <run...>  Same arguments as run_r_tools.sh / the 1,000-cell infercnvpy runs; only input and donors differ.
H=/home/claude/rq1-benchmark; K=/home/claude/kumar; T=$1; O=$2; shift 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
D=P101,P105,P106,P108,P110,P111,P112,P97,P99
for r in "$@"; do
  X=""; [[ $r == B_* ]] && X="--luminal-reference 150"; [[ $r == *_3k ]] && X="$X --downsample-to 3000"
  mkdir -p $K/results/$O/$r; ok=0
  for k in 1 2; do
    [ -e $K/STOP ] && exit 1
    /home/claude/r1/bin/python $H/scripts/run_rq1.py --input $K/kumar2023_selected.h5ad --donors $D --tools $T --seed 0 \
      --max-luminal 600 --max-reference 300 --max-other 100 --per-condition 3 --n-cores 1 --rscript /home/claude/mm/root/envs/r/bin/Rscript $X \
      --out $K/results/$O/$r > $K/results/$O/$r.console.log 2>&1 && { ok=1; break; }
    echo "$(date '+%F %T') $T $r failed (try $k)" >> $K/status.log
  done
  [ $ok = 1 ] || { echo "$(date '+%F %T') $T $r FAILED TWICE, stopping" >> $K/status.log; touch $K/STOP; exit 1; }
  echo "$(date '+%F %T') $T $r done" >> $K/status.log
done
