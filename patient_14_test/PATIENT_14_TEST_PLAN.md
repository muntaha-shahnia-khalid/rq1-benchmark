# RQ1 same-patient test, second patient (patient 14): plan

Muntaha Shahnia Khalid · December 18, 2026

This test repeats the same-patient test in a second patient. It asks whether CopyKAT and SCEVAN still call healthy luminal cells tumour when healthy and tumour cells come from the same patient. The plan was written before her gene data were downloaded and before any copy-number tool was run on them.

## What was already known

- Patient 9 passed the same test for both callers (0.03% false calls at 30% tumour cells).
- The cell counts below, from Table S2A of Regner et al. (2025).

## Why patient 14

The rules of LAB_AND_PATIENT_TEST_PLAN.md need at least 200 checked healthy luminal cells and 300 cancer cells (30% of 1,000). From the authors' labels, only patients 9 and 14 can meet this in GSE243526. Patient 14 is ER+/PR+/HER2-negative and has two tissue samples.

| | Sample 14-1 (43E7BL) | Sample 14-2 (43E7CL) |
| --- | --- | --- |
| Cells labelled healthy luminal | 793 | 618 |
| Of these, rated "low" by the authors' inferCNV | 465 | 598 |
| Of these, rated "high" | 16 | 0 |
| Cells labelled cancer | 531 | 691 |
| Of these, rated "high" | 486 | 222 |
| Immune and stromal cells | 6,374 | 3,859 |

In sample 14-2, only 222 of 691 cancer cells are rated "high", so some of them may not be cancer. The share of tumour cells found is therefore less certain there. Its healthy luminal cells are almost all luminal progenitors (613 of 618).

## What is done

Each sample is tested alone; cells of the two samples are never mixed. Everything else is the same as the same-patient test (test 2) in LAB_AND_PATIENT_TEST_PLAN.md:

- the two checks of the healthy cells, with at least 200 cells passing both;
- mixtures of 1,000 cells with 150 healthy luminal cells and the sample's own immune and stromal cells;
- 20 mixtures each for checked healthy cells at 30% (main), 0%, 10% and 50% tumour cells, for unfiltered healthy cells at 30%, and for luminal cells of the 4 healthy women at 30%: 120 mixtures per tool and sample;
- callers, settings, code, reference A, original depth and seed 0.

If a sample has fewer than 200 checked cells, or the gene-profile check is not valid, that sample gives no verdict. The rules are not loosened.

## Pass or fail

For each sample, only the main arm (30%) decides, for CopyKAT and SCEVAN separately:

| Verdict | Rule for false calls on checked healthy cells |
| --- | --- |
| Pass | Upper 95% limit is 5% or below, and at least 18 of 20 mixtures are at 5% or below |
| Fail | Lower 95% limit is above 5% |
| Unclear | Anything else |
| Not informative | The tool finds fewer than half of the tumour cells |

For the patient: **pass** if both samples pass, **fail** if at least one fails, and **unclear** otherwise. If only one sample gives a verdict, that verdict counts and this is stated. Patient 14 counts as one patient, not two.

## Order of work

The results are read only after this plan is public on GitHub and all main mixtures are finished. All results are reported, whatever the outcome. Any change is written down with its date and reason. No independent expert has reviewed this plan.

## What it cannot show

With patient 9, this gives two patients, both ER+ and from one study. It cannot cover triple-negative or HER2+ tumours. A pass is weaker evidence than a fail, because the "low" rating comes from a copy-number tool and the patients were chosen for having enough such cells.
