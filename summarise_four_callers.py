#!/usr/bin/env python
"""All four callers on the same 1,000-cell mixtures, with 95% CIs across donors.
Usage: python scripts/summarise_four_callers.py <out_folder> <infercnvpy_root holding small_A small_A_3k small_B small_B_3k>"""
import pickle, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).resolve().parent))
from extra_stats import boot_diff, odds
from rq1.measure import _bootstrap_rates
R = Path(__file__).resolve().parents[1] / "results"; out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True); inf = Path(sys.argv[2])
SMALL = {"A_full": "small_A", "A_3k": "small_A_3k", "B_full": "small_B", "B_3k": "small_B_3k"}
real, fake, per, ref, dep = [], [], {}, {}, []
for t in ("signal_threshold", "infercnvpy_cluster", "copykat", "scevan"):
    for run in SMALL:
        p = (R / f"{t}_rerun" / run) if t in ("copykat", "scevan") else inf / SMALL[run]
        pk = [pickle.loads(x.read_bytes()) for x in sorted(p.glob("mixtures/*/result.pkl"))]; assert len(pk) == 80, (p, len(pk))
        x = pd.concat([k["real"] for k in pk]); x = x[x.tool == t]; f = pd.concat([k["fakes"] for k in pk], ignore_index=True)
        key = tuple(f.base_cell + "|" + f.scenario + "|" + f.dosage.astype(str)); assert ref.setdefault("k", key) == key, "fake cells differ"
        l = x[x.group == "real luminal"].groupby("donor")[["n", "called"]].sum(); h = x[x.group == "held-out reference"][["n", "called"]].sum()
        d = l.called / l.n; per[t, run] = d; rng = np.random.default_rng(0)
        b = [d.values[rng.integers(0, 8, 8)].mean() for _ in range(5000)]
        real.append({"caller": t, "run": run, "n_scored": int(l.n.sum()), "pct_not_scored": 100 * (1 - l.n.sum() / 46560), "pct_called": 100 * l.called.sum() / l.n.sum(),
                     "lo": 100 * np.percentile(b, 2.5), "hi": 100 * np.percentile(b, 97.5), "heldout_pct": 100 * h.called / h.n, **{k.replace("HBCA_", ""): 100 * v for k, v in d.items()}})
        r = _bootstrap_rates(f.assign(called=f[t]), ["kind"], 2000, 0).set_index("kind"); dd, bd = boot_diff(f, t)
        fake.append({"caller": t, "run": run, **{f"{k}{s}": 100 * r.loc[k, c] for k in ("control", "healthy", "cancer") for s, c in (("", "rate"), ("_lo", "ci_low"), ("_hi", "ci_high"))},
                     "healthy_minus_control": 100 * dd, "diff_lo": 100 * np.percentile(bd, 2.5), "diff_hi": 100 * np.percentile(bd, 97.5), "equivalent_within": 100 * np.abs(np.percentile(bd, [5, 95])).max(),
                     "burden_OR": odds(f, t, "burden", "burden"), "OR_per_10x_reads": odds(f, t, "burden", "reads")})
        q = pd.qcut(f.base_counts.rank(method="first"), 5, labels=False) + 1
        dep += [{"caller": t, "run": run, "depth_fifth": k, "pct_called": 100 * g[t].mean()} for k, g in f.groupby(q)]
chg = []
for t in ("signal_threshold", "infercnvpy_cluster", "copykat", "scevan"):
    for a, b, n in (("A_full", "A_3k", "thinning, setting A"), ("B_full", "B_3k", "thinning, setting B"), ("A_full", "B_full", "luminal reference, full depth")):
        e = (per[t, b] - per[t, a]).values * 100; rng = np.random.default_rng(0); bs = [e[rng.integers(0, 8, 8)].mean() for _ in range(5000)]
        chg.append({"caller": t, "change": n, "points": e.mean(), "lo": np.percentile(bs, 2.5), "hi": np.percentile(bs, 97.5), "donors_lower": int((e < 0).sum())})
for n, x in (("real_cells", real), ("fake_cells", fake), ("changes", chg), ("calls_by_read_depth", dep)): pd.DataFrame(x).to_csv(out / f"{n}.csv", index=False)
old = pd.read_csv(R / "nov25_original" / "reported_rates.csv"); new = pd.DataFrame(real); nf = pd.DataFrame(fake); rows = []
for _, o in old.iterrows():
    k = lambda d: d[(d.caller == o.caller) & (d.run == o.setting + "_full")].iloc[0]
    v = {"real luminal": lambda: k(new).pct_called, "held-out reference": lambda: k(new).heldout_pct, "unchanged copies": lambda: k(nf).control}[o.group]()
    rows.append({"caller": o.caller, "setting": o.setting, "cells": o.group, "nov25_pct": o.percent, "rerun_pct": v, "difference": v - o.percent})
pd.DataFrame(rows).to_csv(out / "old_vs_new.csv", index=False)
