# RQ1 same-lab and same-patient tests: plan

Muntaha Shahnia Khalid · December 18, 2026

These two tests ask whether CopyKAT and SCEVAN still call healthy luminal cells tumour when healthy and tumour cells come from the same laboratory (test 1) and from the same patient (test 2). These rules were written before any result.

## Why it is needed

In the tumour test, SCEVAN made 0.2% false calls, but it also called 93.6% of healthy cells from another laboratory tumour. It may have separated laboratories, not cancer. Test 1 removes the laboratory and uses healthy women, so its healthy cells are certain, but the women differ. In the main mixtures of test 2, every cell comes from one tissue sample of one patient, so laboratory, person and sample cannot explain a difference, but the healthy cells are less certain. Each test covers the weak point of the other.

## Test 1: same laboratory

All cells come from Regner et al. (2025), 10x 3' v3. Each starting mixture has 1,000 cells from one of the 4 healthy women, as in report 1: 600 luminal, 300 immune and stromal (the reference group) and 100 basal epithelial cells. Only her own luminal cells are scored. There are 5 starting mixtures per woman.

| Arm | Cells added | Share | Mixtures per tool |
| --- | --- | --- | --- |
| No addition | None | 0% | 20 |
| Main | Cancer cells of patient 6, 12 or 13, one at a time | 30% | 60 |
| Control | Luminal cells of another healthy woman, each of the other 3 in turn | 30% | 60 |
| Extra | Cancer cells, first 2 starting mixtures | 10% and 50% | 48 |

That is 188 mixtures per tool. The main arm decides, for CopyKAT and SCEVAN separately. With only 4 women a 95% interval is weak, so the rule counts women and tumours:

| Verdict | Rule for false calls (mean of 5 mixtures for each woman and tumour) |
| --- | --- |
| Pass | 5% or below in all 12 pairs of woman and tumour |
| Fail | Above 5% on average in at least 3 of the 4 women |
| Unclear | Anything else |
| Not informative | The tool finds fewer than half of the tumour cells, whatever the false-call rate |

## Test 2: same patient

Both are from Regner et al. (2025), GSE243526, 10x 3' v3, ER+, untreated.

| | Patient 13 (first choice) | Patient 9 (backup) |
| --- | --- | --- |
| Cells labelled healthy luminal | 662 | 881 |
| Cells labelled cancer | 2,250 | 629 |
| Healthy luminal cells rated "high" by the authors' inferCNV | 397 to 445 | 0 |
| Healthy luminal cells rated "low" | 15 at most | 704 at least |

The ranges come from totals already counted. The exact numbers are the first thing to check.

### Are the healthy cells really healthy?

Each labelled healthy luminal cell gets two checks before CopyKAT or SCEVAN is run:

1. **Gene profile, no copy number used.** Over the 2,000 most variable genes, the cell must be more similar to the average luminal cell of the 4 healthy women in the same study (progenitor or mature, whichever is closer) than to the average cancer cell of its own patient. Similarity is the correlation of log-normalised counts; half of the cells build the averages and the other half test the check. The check is valid only if at least 95% of held-out healthy women's cells pass and at least 95% of held-out cancer cells fail.
2. **Authors' inferCNV rating.** It must be "low".

| Group | Meaning | What we do |
| --- | --- | --- |
| Supported | Passes both checks | Used for the verdict |
| Unsure | Rated "ambiguous" or "not tested", or fails only check 1 | Left out of the verdict, reported separately |
| Suspicious | Rated "high" | Left out of the verdict, reported separately |

**Stop rule.** A patient needs at least 200 supported cells. If patient 13 has fewer, she gives no verdict and patient 9 takes her place under the same rules. If patient 9 also fails, or check 1 is not valid, stop and ask. The rules are not loosened.

### Mixtures

Every mixture has 1,000 cells: 150 healthy luminal cells, the tumour share below, and the patient's own immune and stromal cells for the rest. Of these, 300 form the reference group, as in report 1. Basal epithelial cells are left out, because their status is also uncertain.

| Arm | Healthy cells | Tumour share | Mixtures per tool |
| --- | --- | --- | --- |
| Main | Supported | 30% | 20 |
| Other shares | Supported | 0%, 10%, 50% | 60 |
| No filtering | All labelled healthy luminal | 30% | 20 |
| Known healthy | Luminal cells of the 4 healthy women, 5 mixtures each | 30% | 20 |

That is 120 mixtures per tool. Callers, settings and code stay the same, with reference A and original depth.

### Pass or fail

Only the main arm decides, for CopyKAT and SCEVAN separately. The 95% interval comes from resampling mixtures and healthy cells 5,000 times.

| Verdict | Rule for false calls on supported cells |
| --- | --- |
| Pass | Upper limit is 5% or below, and at least 18 of 20 mixtures are at 5% or below |
| Fail | Lower limit is above 5% |
| Unclear | Anything else |
| Not informative | The tool finds fewer than half of the tumour cells, whatever the false-call rate |

## Reading both tests together

| Test 1 | Test 2 | Meaning for the earlier 0.2% of SCEVAN |
| --- | --- | --- |
| Pass | Pass | Laboratory and person are not needed to explain it |
| Pass | Fail | It may have separated women, not cancer |
| Fail | Any | The laboratory probably helped it; the 0.2% is not a headline |
| Any other result | | Open; reported as such |

## What it cannot show

- **Few people.** Test 1 has 4 healthy women and 3 tumours. Test 2 has one patient, and its interval covers her cells only.
- **In test 2, a fail is stronger than a pass.** Check 2 uses a copy-number tool, so it may remove the very cells that CopyKAT and SCEVAN would call. This favours a pass. The "no filtering" and "known healthy" arms show how much it matters.
- **No proof from DNA.** Only DNA or allele data could prove that a cell is healthy. The raw reads are under controlled access.
- **Read depth.** In patient 9, cancer cells have more reads (median about 16,100) than mature luminal cells (about 6,500), which may also favour a pass.

## Order of work

The author approved both tests on December 18, 2026. No tool had been run on these mixtures when this plan was written. The results are read only after all main mixtures of a test are finished. Seed 0 is used throughout.

All results are reported, whatever the outcome. Any change is written down with its date and reason. No independent expert has reviewed this plan.

## Sources

- [Regner et al. (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11872555/), Table S2A for labels and ratings
- [RQ1 code and tumour test plan](https://github.com/muntaha-shahnia-khalid/rq1-benchmark)
