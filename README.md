# RQ1 benchmark

How often do four copy-number callers label healthy breast luminal cells malignant?

## Main result

With an immune and stromal reference, infercnvpy-based callers falsely called 13–24% of healthy luminal cells malignant at full depth, falling to 0–6% after thinning to 3,000 reads. CopyKAT and SCEVAN falsely called 82–95% regardless of depth.

## Set up
1. Python 3.13: `pip install -r requirements.txt`
2. R 4.4.3 from conda: `micromamba create -n r --file environment_r.txt` (exact builds, Linux x86-64)
3. R tools, from source with `R CMD INSTALL --no-test-load`:
   - github.com/miccec/yaGST at 56227df3ae183070c9d156af11c306ee799435e6
   - github.com/AntonioDeFalco/SCEVAN at 5a49b88ac9445eeffcebb95404e3190992faac04 (1.0.3)
   - github.com/navinlabcode/copykat at 01924c0999bb660064da8d3e1561615ac6efb76f (1.2.5)
4. Data: download the CELLxGENE file named in `scripts/make_reed_rq1.py`, then run that script into `data/` (30,533 cells)

## Run
- Signal threshold and infercnvpy clusters, 2,500-cell mixtures: `bash run_all.sh data/reed2024_selected_30533.h5ad results`
- CopyKAT and SCEVAN, 1,000-cell mixtures: `bash run_r_tools.sh copykat python Rscript` and the same with `scevan`

The last two run settings A and B, at original depth and at 3,000 reads, 80 mixtures each. Each finished mixture is saved;
run the same command again to continue. Allow about 5 GB of memory per tool. On one core, CopyKAT took about 45 seconds per
mixture and SCEVAN 20.

## Seeds
Base seed 0; donor i (order 1, 14, 15, 16, 18, 2, 20, 21) uses seed i; thinning uses seed 0; R uses seed 1234 before each
tool, which then sets its own fixed seeds. All four callers see the same fake cells on the 1,000-cell mixtures.

## Faster R helpers
`rq1/r/fast.c` and `rq1/r/common.R` replace slow helper steps of CopyKAT and SCEVAN and skip their plots and text output.
`scripts/check_fast_r.py` compares them with the untouched packages: no call differed (`results/fast_check.csv`).
Set `RQ1_ORIGINAL=1` to use the untouched packages.

## Results
- `results/copykat_rerun`, `results/scevan_rerun`: this run
- `results/four_callers`: all four callers on the same mixtures, and old against new
- `results/nov25_original`: the rates printed in report v3.2; that run cannot be reproduced
