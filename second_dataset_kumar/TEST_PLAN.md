# RQ1 second dataset: test plan (frozen 2026-12-18 04:27 PKT, before any Kumar data was read)
Doc: https://claude.ai/artifact/SMxkLfvZ5AWbAJa9UWsqHA rev 1. Not yet agreed with the supervisor.
Same as first test: code (commit 050d860), caller settings, references A and B, original depth and 3,000 reads, 1,000-cell mixtures, statistics.
Allowed to change: only loading the file and matching cell-type names.
Donors (sample information only): 1 breast reduction only; 2 whole cells, not nuclei; 3 10x 3' v3 only, if <8 women then v3.1 only, never mix;
4 one processing time, the one with most qualifying women; 5 one sample per woman, most luminal cells; 6 >=1200 luminal and >=500 immune+stromal;
7 >12 qualify: draw 12 at random (seed 0); <8: stop and revise before running any caller.
Tests: T1 all four callers >5% with lower 95% limits >5% (A, original). T2 CopyKAT and SCEVAN each higher than both infercnvpy-based callers, CIs of differences exclude 0.
T3 luminal reference lowers signal threshold, infercnvpy clusters, CopyKAT, CIs exclude 0. T4 thinning lowers both infercnvpy-based callers, CIs exclude 0.
Repeats: all pass. Partly: T1 and T2 pass, T3 or T4 not. Does not repeat: T1 or T2 fails.
Median luminal reads <6000: T4 not informative. Lin et al. 2024 background 3.19% (0.27-20.90). All results reported; changes logged with date and reason.

## Log
2026-12-18 04:29 author approved download, donor selection, four tools. 04:30 author asked to run without waiting between steps; stop if <8 donors, a tool fails twice, or file corrupted; no setting changes.
04:28 An earlier download of the same file was started and stopped at 5%; no labels or results had been read.
2026-12-18 04:36 Donor selection from labels only. 10x v3: 39 reduction women, 8 pass the cell minimums, but only 5 share one digestion time (3 h) -> fewer than 8.
Plan fallback (v3.1 only): 9 women pass all rules at 3 h: P97 P99 P101 P105 P106 P108 P110 P111 P112.
STOPPED: the rules as summarised to the author said "v3 only" and left out the v3.1 fallback; the author's condition is to stop if fewer than 8 pass. Waiting for the author's choice. No expression data read, no caller run.
2026-12-18 04:36 Author approved Option 1: v3.1, 3 h digestion, 9 women, cap 2,500 luminal per donor. Report must state first dataset v3, second v3.1.
Note: correct total is 17,209 luminal cells; the 19,209 given earlier was an adding error.
2026-12-18 05:23 cloud environment restarted at about 05:13; both runs resumed from saved mixtures, same commands.
2026-12-18 06:12 second environment restart; runs resumed from saved mixtures.
2026-12-18 08:04 all 12 runs finished (1,080 mixtures), no tool failure. Result: T1 pass, T2 pass, T3 FAIL (CopyKAT reference effect -0.4, -6.2 to 6.1), T4 pass -> PARTLY REPEATS.
