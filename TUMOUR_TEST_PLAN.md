# RQ1 tumour test: plan

Muntaha Shahnia Khalid · December 18, 2026

This test asks whether false calls on healthy luminal cells fall when real tumour cells are present in the same sample. This version was written after the tumour data was downloaded and its labels checked, but before any copy-number tool was run on it.

## Why it is needed

CopyKAT and SCEVAN are built for samples that contain a tumour. The CopyKAT authors warn that the tool may call changes wrongly when a sample has no tumour cells ([Gao et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8122019)). Both RQ1 datasets had no tumour cells.

## Design

Start with two of the ten existing 1,000-cell mixtures from each of the 17 healthy women (8 Reed, 9 Kumar), drawn at random (seed 0). Keep every cell in them and add more cells:

| Arm | What is added | Share of the final mixture | Mixtures per tool |
| --- | --- | --- | --- |
| No addition | Nothing, but re-run on the genes shared with the tumour dataset | 0% | 34 |
| Tumour, main | Tumour cells from 3 patients, one patient at a time | 30% | 102 |
| Control, main | Luminal cells from 3 of the 4 healthy women in the tumour dataset, one woman at a time, drawn at random (seed 0) | 30% | 102 |
| Tumour, extra | As above, first starting mixture only | 10% and 50% | 102 |
| Control, extra | Luminal cells from one of the 4 healthy women, first starting mixture only | 10% and 50% | 34 |

This is 374 mixtures per tool. The largest mixture has 2,000 cells.

The control matters. Adding tumour cells also makes the mixture larger and brings in another person and laboratory. The control does the same without a tumour, so the difference between the two arms shows the effect of the tumour itself.

All three arms use only the genes found in every dataset being mixed: 30,177 of 33,604 genes for Reed and 32,374 of 32,383 for Kumar. This is why the mixtures with no addition must be run again.

- **Tools:** the same four, with the same settings and code.
- **Reference and depth:** reference A (immune and stromal cells) at original depth only.
- **Scored cells:** only the healthy luminal cells in the original mixture. Added cells are never counted as false calls.

## Tumour cells

The dataset is Regner et al. (2025), GSE243526: untreated primary tumours and healthy breast tissue from one study, all 10x 3' v3. Tumours were chosen from the sample information and the authors’ cell labels:

1. One triple-negative and two ER+ tumours, from three women.
2. At least 1,000 cells with the authors’ cancer label in each tumour.
3. Only one triple-negative and two ER+ patients pass, so no random draw is needed.

| Person | Role | Usable cells |
| --- | --- | --- |
| Patient 6 | Triple-negative tumour | 2,453 cancer |
| Patient 12 | ER+ tumour | 6,399 cancer |
| Patient 13 | ER+ tumour | 2,250 cancer |
| Patient 1 | Healthy control | 1,791 luminal |
| Patient 2 | Healthy control | 4,496 luminal |
| Patient 3 | Healthy control | 1,072 luminal |
| Patient 4 | Healthy control | 2,297 luminal |

Patient 5 also has enough cancer cells (4,595) but is ER−/PR+, so she fits neither type and is kept as a spare.

We do not use a copy-number tool, or the inferCNV ratings in the authors’ table, to choose tumours or cells, because that would be circular.

## Rules for the result

Main measure: false calls on healthy luminal cells at a 30% tumour share, for CopyKAT and SCEVAN separately. Each woman’s result is the average of her six tumour mixtures (two starting mixtures, three tumours), set against the average of her six control mixtures. The 95% interval is taken across the 17 women. Reed and Kumar are also shown separately.

“Fall” means the control rate minus the tumour rate.

| Result | Rule |
| --- | --- |
| Fixed | The upper limit of the false-call rate is 5% or below for each of the three tumours |
| Partly fixed | Not fixed, but the whole 95% interval of the fall is above 10 points |
| Not fixed | The lower limit of the false-call rate is above 5%, and the whole 95% interval of the fall is below 10 points |
| Unclear | Anything else |

- If a tool finds fewer than half of the added tumour cells, its result is reported as not informative.
- The gap between the share of tumour cells called and the share of healthy luminal cells called is always reported. A tool that calls almost everything tumour will find the tumour cells without telling the two apart.
- If Reed and Kumar point in opposite directions, the report says so next to the result.
- The 10% and 50% shares and the two infercnvpy-based tools are reported as extra results. They do not decide the outcome.

## Why these values

The values are based on the RQ1 report (v4.6) and on the cell counts in the tumour dataset. The 10-point line is a judgement.

| Value | Reason |
| --- | --- |
| 5% line | The report already uses 5% in its own checks. About 3.19% of healthy breast epithelial cells carry real chromosome changes (Lin et al., 2024), so a good tool may still call about 3% |
| 10-point fall | SCEVAN fell by a clear 5.1 points in Kumar after thinning and still called 90.0%. A clear fall can be too small to matter |
| 30% main share | Cancer cells make up 1.4% to 75.4% of the 12 tumour samples in the dataset (median 10.7%), and 33.7% to 75.4% of the three chosen here. 30% is a cautious value for these three |
| 50% upper share | CopyKAT needed more than 5 GB of memory for 2,500 cells. At 50%, a mixture has 2,000 cells |
| Two starting mixtures, three controls | The same woman can give very different results: CopyKAT ranged from 0% to 98.6% across ten mixtures of donor P110 |
| Original depth | Tumour cells (median 9,308 to 15,246 reads) and control cells (10,123 to 11,258) are similar in depth |

A check that resampled the saved report results, without running any tool, gave these error rates for the main comparison. It assumes that mixtures with a tumour vary as much as the ones already run.

| Check | CopyKAT | SCEVAN |
| --- | --- | --- |
| Width of the 95% interval, with one mixture and one control | ± 8.3 points | ± 4.8 points |
| Width of the 95% interval, this plan | ± 4.2 points | ± 2.5 points |
| True fall of 0: chance of “Not fixed” | 96% | 99.8% |
| True fall of 20 points: chance of “Partly fixed” | 94% | 99.9% |
| True fall of 10 points: chance of “Unclear” | about 85% | about 89% |

## What it cannot show

- Tumour and healthy cells come from different women and laboratories, which may make them easier to separate than in a real tumour sample.
- Three tumours cannot represent all breast cancers. None is HER2+, and only one is triple-negative.
- The authors labelled cells by group, not one by one, so some cells labelled as tumour may be normal and the tumour detection rate is approximate. The false-call rate is not affected.

## Before running

- [x] Confirm the chemistry, cell labels and cell IDs of GSE243526.
- [ ] Plan saved to GitHub with its date.
- [ ] Memory test on one 2,000-cell mixture, without reading its calls. If it does not fit, the 50% share becomes 40% (1,667 cells).

No independent expert has reviewed this plan. All results are reported, whatever the outcome. Any change to this plan is written down with its date and reason.

## Sources

- [Gao et al. (2021)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8122019), CopyKAT
- [Regner et al. (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11872555/), tumour dataset
- [RQ1 code](https://github.com/muntaha-shahnia-khalid/rq1-benchmark)
