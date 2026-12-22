# Copy-number callers label healthy breast luminal cells malignant: a benchmark in two single-cell atlases

Muntaha Shahnia Khalid · RQ1 one-page summary · 22 Dec 2026

**Question.** How often do copy-number callers wrongly call healthy breast luminal cells cancer?\
And does this stop when real tumour cells are present?

**What I did.**

- Used luminal cells from 17 healthy women in two public datasets: Reed et al. 2024 (8 donors) and Kumar et al. 2023 (9 donors).
- Four callers on the same mixtures: signal threshold, infercnvpy clusters, CopyKAT, SCEVAN.
- Reference A (immune and stromal cells) or B (A plus the donor's own luminal cells); full depth or thinned to 3,000 reads.
- Tumour tests: real tumour cells (Regner et al. 2025) added from other women, the same laboratory and the same patient.

**Main result.** With an immune and stromal reference, infercnvpy-based callers falsely called 13–24% of healthy luminal cells malignant at full depth, falling to 0–6% after thinning to 3,000 reads. CopyKAT and SCEVAN falsely called 82–95% regardless of depth.

<img src="figures/rq1_false_calls_setting_A.png" alt="Figure 1" width="560">

*Figure 1. Healthy luminal cells called malignant, setting A, in both datasets.*

**What is missing.**

- **More patient samples.** Only 2 same-patient tumours were tested so far, with opposite results: both callers worked in one patient and failed in the other.
- **Profile inspection not run.** Planned and locked on GitHub, not yet done.
- **No expert review yet.** No supervisor or specialist has checked the plans, code or report.

**What I am asking for.** Guidance, and a place in a lab to extend this work with more patient samples.

**Repo:** https://github.com/muntaha-shahnia-khalid/rq1-benchmark · **Report:** RQ1 report v4.11
