# RQ1 paper outline

Draft, 22 Dec 2026. Built only from this repository and report v4.11. No new results or claims. Every number below is in a repo file or in report v4.11.

## 1. Title options

1. Copy-number callers label healthy breast luminal cells malignant: a benchmark in two single-cell atlases
2. False malignant calls by RNA copy-number callers in healthy breast tissue, with and without tumour cells
3. How often do inferCNV-type callers, CopyKAT and SCEVAN call healthy breast luminal cells malignant?

## 2. Abstract outline (one bullet per sentence)

**Background**
- Single-cell RNA-seq studies of breast cancer usually find malignant cells by inferring copy-number alterations (CNAs) from gene expression.
- Single-cell DNA studies found rare aneuploid luminal cells, with cancer-like changes such as 1q gain and 16q loss, in healthy breast tissue (Lin et al., 2024; Williams et al., 2024).
- False calls in tissue without a tumour are known for CopyKAT, but no false-call rate has been reported for several callers in luminal cells from healthy breast tissue, with the caller, reference and read depth tested together.

**Question**
- How often do four callers (signal threshold, infercnvpy clusters, CopyKAT, SCEVAN) label healthy breast luminal cells malignant, how does this depend on the reference and read depth, and does it stop when tumour cells are present?

**Methods**
- Luminal cells from 17 healthy donors (breast reduction surgery) in two atlases: Reed et al. (2024), 8 donors, and Kumar et al. (2023), 9 donors.
- All four callers ran on the same 1,000-cell mixtures with two references (A: immune and stromal; B: A plus the donor's own luminal cells) and two depths (original; thinned to 3,000 reads).
- Known count-level arm changes (healthy-type and cancer-like) were added to 3% of luminal cells to test detection.
- Tumour cells from Regner et al. (2025) were added at 10–50% in a mixed-donor test, a same-laboratory test and a same-patient test, judged by rules written before the runs.

**Main result** (standard RQ1 line, word for word)
- With an immune and stromal reference, infercnvpy-based callers falsely called 13–24% of healthy luminal cells malignant at full depth, falling to 0–6% after thinning to 3,000 reads.
- CopyKAT and SCEVAN falsely called 82–95% regardless of depth.

**Further results**
- Adding the donor's own luminal cells to the reference lowered false calls for the infercnvpy-based callers in both datasets, but not reliably for CopyKAT or SCEVAN.
- Thinning also hid cancer-like cells.
- With 30% tumour cells from the same patient, both callers fell to 0.03% in patient 9 but stayed at 97.8% (CopyKAT) and 24.8% (SCEVAN) in patient 14.

**Conclusion**
- CopyKAT and SCEVAN should not be used to look for malignant cells in healthy breast tissue.
- A tumour in the sample does not reliably correct this, so malignant calls need independent confirmation.

## 3. Sections

### Introduction
- Why calling malignant cells matters in breast scRNA-seq. Source: report v4.11 §1.1.
- Healthy breast carries cancer-like aneuploidy (Lin 2024, Williams 2024). Source: report §1.2 and its table.
- What earlier work tested (general benchmarks; Schmid, Dugo, Ancona, Song 2025; the CopyKAT authors' warning) and the gap: no false-call rate for several callers in healthy breast luminal cells, and no joint test of caller, reference and depth. Source: report §1.3.
- What this study adds. Source: report §1.4.
- The research question and hypothesis H1. Source: report §2.

### Methods
- **Data:** Reed (8 donors, 10x v3), Kumar (9 donors, 10x v3.1), Regner (tumours, 10x v3), with donor rules and exclusions. Source: report §3; `scripts/make_reed_rq1.py`; `second_dataset_kumar/select_donors.py`, `make_kumar.py`; `tumour_test/urls.txt`.
- **Fake cells and mixtures:** count-level arm changes, dosages, 3% fake cells. Source: report §4.2; `rq1/`.
- **Reference settings A and B, and thinning to 3,000 reads.** Source: report §4.3.
- **The four callers and their settings,** including that setting B gave 105 of 315 luminal reference cells to CopyKAT/SCEVAN. Source: report §4.4; `rq1/callers.py`; `rq1/r/`.
- **Statistics:** donor bootstrap CIs, equivalence, regression, within-donor changes. Source: report §4.5; `results/stats/`.
- **Checks and faster R helpers.** Source: report §4.6; `scripts/check_fast_r.py`; `results/fast_check.csv`.
- **Software, versions and seeds.** Source: report §4.7; `requirements.txt`; `environment_r.txt`; README.
- **Second dataset (pre-specified tests T1–T4).** Source: `second_dataset_kumar/TEST_PLAN.md`.
- **Tumour test, published before the run.** Source: `TUMOUR_TEST_PLAN.md` (commit 4929a5a).
- **Same-laboratory and same-patient tests.** Plans written before the runs but published after. Source: `lab_patient_tests/LAB_AND_PATIENT_TEST_PLAN.md`; `patient_14_test/PATIENT_14_TEST_PLAN.md`.

### Results
- **Spike-in worked.** Source: report §5.1.
- **Main result: false calls on real luminal cells, setting A.** Source: `results/four_callers/real_cells.csv`; `second_dataset_kumar/results/four_callers/real_cells.csv`; Figure 1.
- **All four settings (A/B × full/3k) with 95% CIs, both datasets.** Source: same two files; Table 2.
- **Effect of reference and thinning (within-donor changes).** Source: `results/four_callers/changes.csv`; `second_dataset_kumar/results/four_callers/changes.csv`.
- **Calls rise with read depth.** Source: `results/four_callers/calls_by_read_depth.csv`.
- **Healthy-type changes add little; H1 partly supported.** Source: `results/four_callers/fake_cells.csv`; `results/stats/equivalence.csv`, `odds_ratios.csv`.
- **Cancer-like cells are hard to detect in single cells.** Source: report §5.6; `results/four_callers/fake_cells.csv`.
- **Second dataset: the result partly repeats.** Source: `second_dataset_kumar/results/four_callers/verdict.txt`, `summary.txt`.
- **Tumour test, mixed donors.** Source: `tumour_test/results/summary.csv`, `verdict.json`.
- **Same laboratory and same patient (patients 9 and 14).** Source: `lab_patient_tests/results/`; `patient_14_test/results/`.
- **Exploratory: tumour strength.** Source: `patient_14_test/results/strength_exploratory.csv`. Label as exploratory.
- **Exploratory: which healthy cells get false calls (depth, genes).** Source: `cell_state_check/cellstate_effects.csv`. Label as exploratory.

### Discussion
- Principal findings: the caller matters most. Source: report §7.1.
- Why the caller, the reference and read depth matter. Source: report §7.2.
- Context: other studies of CopyKAT/inferCNV error. Source: report §7.3. Check every citation before submission (see Gaps).
- Practical advice. Source: report §7.4:
  - use a matched epithelial reference;
  - don't rely on a tumour being present;
  - analyse each patient alone;
  - repeat calls.
- Strengths. Source: report §7.5.
- Limitations. Source: report §8 (keep every item).

### Conclusion
- The standard RQ1 line, plus the tumour-cell result and the recommendation. Source: report §9.

### Data and code availability
- Accessions, repo link and commits. Source: report "Data and code availability"; README.

## 4. Figures and tables

| # | Item | Status | Source |
|---|---|---|---|
| Fig 1 | False calls in healthy luminal cells, setting A, Reed and Kumar | **Done:** `figures/rq1_false_calls_setting_A.png` / `.pdf` | the two `real_cells.csv` files |
| Fig 2 | Calls by read depth (quarters), setting A | **Exists in report v4.11 (fig2), not in repo `figures/`.** Needs adding | `results/four_callers/calls_by_read_depth.csv` |
| Fig 3 | Tumour test: false calls at 0/10/30/50% tumour vs healthy control | **Exists in report v4.11 (fig3), not in repo `figures/`.** Needs adding | `tumour_test/results/` |
| Fig 4 | Same-patient results, patients 9 and 14 | **Needs making** (tables only so far) | `lab_patient_tests/results/`, `patient_14_test/results/` |
| Fig S1 | All four settings (A/B × full/3k), first dataset | **Exists in report v4.11 (fig1), not in repo `figures/`** | `results/four_callers/real_cells.csv` |
| Table 1 | Datasets and donors | Exists in report §3 (text); **needs a table** | report §3 |
| Table 2 | False-call rates, all settings, both datasets, with 95% CIs | Exists (report §5.7 table) | the two `real_cells.csv` files |
| Table 3 | Within-donor changes from reference and thinning | Exists (report §5.5) | the two `changes.csv` files |
| Table 4 | Healthy-type vs unchanged: equivalence and odds ratios | Exists (report §5.3) | `results/stats/` |
| Table 5 | Tumour, same-laboratory and same-patient tests | Exists (report §5.8–5.10) | `tumour_test/`, `lab_patient_tests/`, `patient_14_test/` |
| Table S1 | Caller settings and software versions | Exists (report §4.4, §4.7) | `requirements.txt`, `environment_r.txt` |
| Table S2 | Exploratory: tumour strength; cell state | Exists (report §5.11, §5.12) | `strength_exploratory.csv`, `cellstate_effects.csv` |

## 5. Gaps a reviewer will raise

1. **No confidence intervals on Figure 1.** The 95% CIs are in the source files but not drawn. For CopyKAT and SCEVAN, the full vs thinned differences are within noise, and the figure alone can suggest otherwise.
2. **Report figures 1–3 are not in the repo,** so they cannot be checked or redrawn from it. They need scripts in `figures/`.
3. **Plans published after results** for the same-laboratory, same-patient and patient-14 tests. This is stated openly but weakens them. Only the tumour test plan (and the profile inspection plan, not yet run) was published first.
4. **Only two same-patient tumours, with opposite results.** Both are ER+ and from one study. No conclusion about when callers work can be drawn.
5. **Count-level spike-in only.** No allele imbalance or cell-state change. No allele-aware caller (for example Numbat) tested, although raw reads for both healthy datasets are open.
6. **"False" calls may include real aneuploid cells.** No matched DNA data. This matters most for the infercnvpy-based callers at 13–24%.
7. **Profile inspection not done.** Whether false calls look cancer-like (1q gain, 16q loss) is untested. The plan is locked (`PROFILE_INSPECTION_PLAN.md`, commit b5540e5) but not run.
8. **Only one thinning depth (3,000 reads).** Depth equalising and depth lowering cannot be separated. No dose-response across depths.
9. **CopyKAT/SCEVAN used outside their intended setting** (no tumour) and on small 1,000-cell mixtures. The 2,500-cell mixtures were run only for the infercnvpy-based callers and only in Reed.
10. **Small sample:** 17 donors, average-risk only. No high-risk donors, no other technologies. The two datasets differ in chemistry, laboratory, depth and reference make-up at once.
11. **Faster R helpers** were checked against the original packages on 9 mixtures only, none from Kumar.
12. **The 25 Nov 2026 run (report v3.2) cannot be reproduced.** It is kept in `results/nov25_original` and must be explained if a reviewer compares versions.
13. **Citations need checking before submission.** All references in report v4.11 should be checked against the papers. Two in particular:
    - the per-woman range of aneuploid cells (0.27–20.90%) attributed to Lin et al. (2024) in report §8;
    - the statement attributed to Gao et al. (2021) that false CNAs can be recognised by inspection.
    I could not confirm either in the sources read so far.
14. **No independent review.** No supervisor or external expert has reviewed the plans, code or report.
15. **Report v4.11 is not in the repo.** Only the README and results are. Decide whether the report goes in or stays separate.
