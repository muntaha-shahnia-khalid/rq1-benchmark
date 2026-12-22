# RQ1 profile inspection: plan

Muntaha Shahnia Khalid · December 22, 2026

This test asks whether the false malignant calls of CopyKAT and SCEVAN on healthy luminal cells look like typical breast cancer changes (1q gain, 16q loss) or like changes on random arms. The plan was written before any profile was saved or read. No caller has been run for it.

## Why it is needed

A reader may think that false copy-number calls can be spotted because their profiles look odd. If the false calls look random, a careful user might reject them. If they look like typical breast cancer, they cannot be recognised by eye, which makes the warning stronger.

## A complication fixed in advance

The typical breast cancer arms are also the commonest changes in healthy breast cells. Lin et al. (2024) found gains of 1q and losses of 10q, 16q and 22q in rare aneuploid luminal cells of healthy women (median 3.19% of epithelial cells per woman). Williams et al. (2024) also reported 1q gain and losses of 7q, 10q, 16q and 22q. So a 1q gain or 16q loss in a "false" call may be a real healthy change, not one made up by the caller. Two rules below deal with this: a prevalence rule, and a sensitivity analysis that leaves these arms out of the comparison.

**Healthy-type arms (H):** 1q gain; 7q, 10q, 16q and 22q loss.

## Sample

Mixtures are re-run from the saved 1,000-cell mixtures of report 1 (8 Reed and 9 Kumar donors), with the same seeds, settings and code. The only change is that each caller's copy-number profile is also saved.

| Part | Mixtures per caller | Runs (CopyKAT + SCEVAN) |
| --- | --- | --- |
| Main: settings A and B, original depth, 2 of the 10 mixtures per donor (the same two in A and B) | 68 | 136 |
| Extra: setting A thinned to 3,000 reads, the same two mixtures | 34 | 68 |
| Positive control: 6 ER+ tumour mixtures (below) | 6 | 12 |
| Total | 108 | 216 |

The two mixtures per donor are drawn from the ten at random (numpy, seed 0), donor by donor in the order of report 1. Each scored cell also gets its read-depth quarter within its mixture (original counts), so no extra runs are needed for depth.

**Positive control.** From the same-laboratory test (LAB_AND_PATIENT_TEST_PLAN.md, test 1, 30% tumour cells), 3 mixtures with ER+ tumour 12 and 3 with ER+ tumour 13, drawn at random from the 15 per tumour (seed 0).

## Reproducibility check

Each re-run must reproduce at least 99% of the saved calls of that mixture. A mixture that does not is left out and reported. If more than 10% of mixtures fail, the test stops and nothing is interpreted. If saving the profile of either caller cannot be done without changing its calls, the test stops for that caller.

## Scoring

1. **Profile per arm.** For each cell and each autosomal arm in the arm columns (arm_*) of report 1's saved cell files, the mean of the caller's own copy-number value (CopyKAT: its CNA matrix; SCEVAN: its CNA matrix) over the genes on that arm. Arms with fewer than 10 genes in the caller's output are left out.
2. **Held-out reference cells set the cut-offs.** In each mixture, 300 immune and stromal cells form the reference group. 210 of them (70%) are given to the callers as known normals; the other **90 (30%) are held out**: never given as normals, but profiled by the callers. Only these 90 immune and stromal cells set the cut-offs, in setting A and B alike. The 45 held-out luminal cells of setting B are not used, because luminal cells can carry real aneuploidy.
3. **Gain and loss.** An arm is gained in a cell if its value is above the 99th percentile of the 90 held-out cells for that arm and mixture, and lost if below the 1st percentile (numpy linear interpolation). Sensitivity: 97.5th and 2.5th percentiles.
4. **Cells scored.** Main and extra parts: real luminal cells of the healthy donor that the caller called malignant ("false calls"), compared with luminal cells it called normal. Positive control: the added tumour cells.

## Measures

- **Event share:** the share of false-call cells with 1q gain, and with 16q loss.
- **Enrichment:** the event share of 1q gain divided by the mean gain share of the other arms; for 16q loss, the same with losses.
- **Sensitivity analysis:** the same, with all healthy-type arms (H) left out of the denominator.
- 95% intervals by bootstrap over donors (2,000 resamples), separately for each caller, dataset, setting and depth.

## Rules for the result (each caller separately)

| Verdict | Rule |
| --- | --- |
| Cancer-like | Lower 95% limit of enrichment above 2 for 1q gain or 16q loss |
| Random-like | Upper 95% limit below 1.5 for both |
| Unclear | Anything else |

The main verdict uses settings A and B at original depth together; thinned A and the sensitivity analysis are reported beside it.

**Prevalence rule.** If a verdict is "cancer-like", the share of all scored luminal cells (called or not) with 1q gain or 16q loss is compared with a fixed cut-off of 31.9%, ten times Lin et al.'s median share of aneuploid cells (3.19%). The cut-off is a judgement chosen in advance, not taken from data. If the share is above 31.9% in a donor, real healthy aneuploidy is very unlikely to explain it, and the result is reported as made by the caller. If it is at or below 31.9%, real healthy changes cannot be ruled out, and the result is reported as "cancer-like, possibly real".

## Positive control rule (fixed before running)

The scoring is judged to work for a caller only if both hold:

1. **Clonal changes are found:** in at least 5 of the 6 tumour mixtures, at least one arm is gained or lost in at least 50% of the added tumour cells.
2. **1q or 16q can be seen:** in at least one of the two ER+ tumours, at least 30% of the added tumour cells show 1q gain or 16q loss, with enrichment above 2 (mean of its 3 mixtures).

| Outcome | Consequence |
| --- | --- |
| 1 and 2 hold | Main result is interpretable |
| 1 holds, 2 fails | The scoring works, but neither tumour shows 1q or 16q changes, or the caller cannot see them. The 1q and 16q part of the main result is uninterpretable; only other-arm results are reported |
| 1 fails | **The whole main profile result is uninterpretable** for that caller and is reported only as such |

## Order of work

1. This plan is published on GitHub, and its commit is recorded.
2. The author gives a separate go-ahead to run.
3. Code to save profiles is written and checked on 2 mixtures for the reproducibility rule, without reading any profile.
4. All runs finish; then the results are read.

All results are reported, whatever the outcome. Any change is written down with its date and reason. No independent expert has reviewed this plan.

## Cost

About 30 minutes to write and check the code, and about 3 hours of running on two cores (216 runs).

## What it cannot show

- Arm-level averages miss partial-arm and focal changes.
- With 90 held-out cells, the 99th percentile rests on about one cell, so cut-offs are coarse.
- Real healthy aneuploidy and caller-made changes share the same arms; the prevalence rule separates them only when the share is high.

## Sources

- Lin Y, et al. (2024). Normal breast tissues harbour rare populations of aneuploid epithelial cells. Nature 636, 663–670. doi:10.1038/s41586-024-08129-x
- Williams MJ, et al. (2024). Luminal breast epithelial cells of BRCA1 or BRCA2 mutation carriers and noncarriers harbor common breast cancer copy number alterations. Nature Genetics 56, 2753–2762. doi:10.1038/s41588-024-01988-0
- RQ1 code and earlier plans: https://github.com/muntaha-shahnia-khalid/rq1-benchmark
