# Regner et al. 2025 (GSE243526): download log
2026-12-18 10:43 author approved this as the final dataset and the download of patients 6, 12, 13 and healthy women 1-4 only.
21 files downloaded, gzip test passed, sha256.txt saved. No copy-number tool run.
Healthy barcodes are blank in Table S2A. Matched on nCount_RNA, nFeature_RNA, percent.mt after dropping genes seen in <3 cells of the file
(this reproduces the table exactly). Tumours, where IDs exist: 100% agreement. Patient 4: 2 tied cells dropped.
Plan: https://claude.ai/artifact/Rkrs9HNU7xK9RPj35rt5wA. Waiting for approval before any run.
2026-12-18 values re-set from report 1 (scripts noise.py, final_check.py): 2 base mixtures, 3 controls, 10-point fall, per-tumour Fixed rule; 374 mixtures per tool. Planned supervisor approval step removed.
2026-12-18 11:23 PKT plan published (GitHub commit 4929a5a, byte-identical). 11:22 author approved the run.
Memory test passed (2,000 cells: CopyKAT 4.27 GB, SCEVAN 2.69 GB); 50% share kept. Full run started after that.
Details fixed before the run: "first starting mixture" = one of the two, drawn with seed 0; added cells are nested across shares; added cells have role luminal and are flagged, never scored as false calls.
2026-12-18 11:31 PKT author paused the run; all workers stopped. Finished mixtures kept, calls not read.
2026-12-18 11:33 PKT author resumed the run; resumed, no changes.
2026-12-18 13:09 PKT analyse_tumour.py written and tested on made-up calls before any real call was read; sha256 e6935da5e709edb9
2026-12-18 15:43 PKT author asked for the interim result; locked analysis applied (main 30% comparison complete; 338 of 374 CopyKAT done).
2026-12-18 16:06 PKT all 374 mixtures per tool finished, no tool failure. Locked analysis applied unchanged (sha256 e6935da5e709edb9).
Main result (30%): SCEVAN FIXED (0.2%, 0.1-0.2); CopyKAT UNCLEAR (54.5%, fall 15.5, 6.8-24.4).
Exploratory check added after reading results (extra_checks.py): in 41 of 102 control mixtures SCEVAN called >50% of the added healthy cells and <5% of the woman's own luminal cells.
CopyKAT interval was wider than the plan assumed (+-8.8 points instead of +-4.2).
2026-12-18 16:24 PKT author approved both tests (same lab + same patient; includes patient 9 download, asked for at 16:23). LAB_AND_PATIENT_TEST_PLAN.md sha256 df296f5e474c8ffc, replaces SAME_PATIENT_TEST_PLAN.md (never uploaded).
2026-12-18 cell check: patient 13 has 7 supported cells (410 high, 244 ambiguous, 8 low) -> stop rule, patient 9 used (856 supported of 881). analyse_labpatient.py written before any call; sha256 c69417b056a2e413
2026-12-18 19:38 PKT all 308 mixtures per tool done, 0 failures. Plan NOT on GitHub when results were first read (file sent to the author 16:25, sha256 df296f5e474c8ffc).
Verdicts (rules unchanged): same lab: SCEVAN UNCLEAR (11 of 12 pairs <=1.1%, woman 3 + tumour 12 = 72.5%), CopyKAT FAIL (51.0%). Same patient (patient 9): both PASS (0.03%, upper limit 0.2%).
Extra observations, after reading: CopyKAT called 36% of other healthy women's cells in patient 9's mixtures, 0.03% of her own. Patient 9's tumour is easier to detect (signal threshold finds 85% of its cells vs 27% on average for tumours 6, 12, 13).
2026-12-18 20:00 PKT public copy made: the word for the author was reworded to 'author' in logs; facts unchanged.
2026-12-18 21:14 PKT author asked for tests on more patients. Table S2A: only patients 9 and 14 can meet the rules. PATIENT_14_TEST_PLAN.md sha256 7b30cfaf71898bbb, written before download. Results stay unread until it is public.
2026-12-18 21:16 PKT author paused the work; patient 14 work stopped. No copy-number tool run on patient 14.
2026-12-21 18:23 PKT author said 'Run' (patient 14). Plan not yet public; results to stay unread until it is.
2026-12-21 cell check: sample 14-1 check 1 NOT valid (cancer fail 92.9% < 95%) -> no verdict, not run. Sample 14-2 valid (99.8%/98.8%), 462 supported -> run. Rules unchanged.
analyse_p14.py written before any call: sha256 10a7e6e44caddf55
2026-12-21 19:45:59 sample 14-2 run finished (120 per tool). Results NOT read; plan not yet public.
2026-12-21 19:48:24 last 2 CopyKAT mixtures finished after an early stop by my cleanup; 120/120 per tool. Results NOT read; plan not public.
2026-12-21 20:25 PKT author asked to read results before the plan was public. Read now with analyse_p14.py unchanged (sha256 10a7e6e44caddf55); plan file unchanged (sha256 7b30cfaf71898bbb).
2026-12-21 20:35 PKT checked Navin TNBC atlas docs (GitHub). Not suitable: malignant labels from CopyKAT; v2+v3; CELLxGENE blocked. Repo clone included ~300 MB reference .rds files (not approved); deleted unopened.
2026-12-21 22:44 PKT author: 'Conduct the tests' -> exploratory tumour-strength analysis on saved results (no download, no run). Written after all results were read.
