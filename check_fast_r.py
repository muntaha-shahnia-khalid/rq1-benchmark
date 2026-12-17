#!/usr/bin/env python
"""Do the faster helpers in rq1/r give the same call for every cell as the untouched CopyKAT and SCEVAN code?
Usage: python scripts/check_fast_r.py <input.h5ad> <out.csv> <Rscript> [copykat|scevan] [cases such as 1:A_full,18:A_3k]"""
import os, subprocess, sys, tempfile, warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); warnings.filterwarnings("ignore")
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp
from rq1.callers import _write_mixture_for_r
from rq1.data import select_donors
from rq1.mixing import build_donor_mixtures
from rq1.scenarios import build_conditions, build_scenarios
inp, out, rs, tool, cases = sys.argv[1:6]; R = Path(__file__).resolve().parents[1] / "rq1" / "r"
order = ["1", "14", "15", "16", "18", "2", "20", "21"]; rows = []
for c in cases.split(","):
    d, run = c.split(":"); full = ad.read_h5ad(inp, backed="r"); a = full[(full.obs.donor_id == "HBCA_Donor_" + d).values].to_memory(); full.file.close()
    a = select_donors(a, donors=["HBCA_Donor_" + d])
    mix, _ = next(iter(build_donor_mixtures(a, build_conditions(build_scenarios(seed=0)), max_luminal=600, max_reference=300, max_other=100,
                                            per_condition=3, seed=order.index(d), luminal_reference=150 if run[0] == "B" else 0)))
    if run.endswith("3k"):  # as in callers.call_mixture
        X = sp.csr_matrix(mix.X).copy(); t = np.asarray(X.sum(1)).ravel()
        X.data = np.random.default_rng(0).binomial(X.data.astype(np.int64), np.repeat(np.minimum(1, 3000 / t), np.diff(X.indptr))).astype("float32"); X.eliminate_zeros(); mix.X = X
    ref = list(mix.obs_names[mix.obs.ref_split.isin(["train", "train_luminal"]).values]); res = {}
    for mode in ("fast", "original"):
        with tempfile.TemporaryDirectory() as w:
            _write_mixture_for_r(mix, ref, Path(w))
            subprocess.run([rs, str(R / f"run_{tool}.R"), w, "1"], check=True, capture_output=True, env={**os.environ, "RQ1_ORIGINAL": "1" if mode == "original" else "0"})
            res[mode] = pd.read_csv(Path(w) / f"{tool}_calls.tsv", sep="\t", index_col=0).iloc[:, 0]
    diff = int((res["fast"].reindex(res["original"].index) != res["original"]).sum())
    rows.append({"tool": tool, "donor": d, "run": run, "cells": len(res["original"]), "different_calls": diff, **res["fast"].value_counts().add_prefix("n_").to_dict()})
    print(rows[-1], flush=True); pd.DataFrame(rows).to_csv(out, index=False)
