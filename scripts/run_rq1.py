#!/usr/bin/env python
"""Run the RQ1 spike-in benchmark (Steps 1-8).

Example (real atlas, after scripts/download_atlas.py):
  python scripts/run_rq1.py --input data/reed2024_selected.h5ad --out results/rq1 \
      --n-donors 8 --tools signal_threshold,infercnvpy_cluster,copykat,scevan --n-cores 8

Each finished mixture is saved, so an interrupted run resumes where it stopped.
"""
from __future__ import annotations

import argparse
import json
import logging
import pickle
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rq1 import __version__  # noqa: E402
from rq1.callers import ALL_TOOLS, call_mixture  # noqa: E402
from rq1.checks import control_check, inference_check, simulator_check  # noqa: E402
from rq1.data import (DEFAULT_EXCLUDE_REGEX, DEFAULT_LUMINAL_REGEX,  # noqa: E402
                      DEFAULT_REFERENCE_REGEX, select_donors)
from rq1.genome import arm_order  # noqa: E402
from rq1.measure import logistic_models, long_table, rate_tables  # noqa: E402
from rq1.mixing import build_donor_mixtures  # noqa: E402
from rq1.report import depth_figure, depth_table, key_table, tool_figure, write_markdown  # noqa: E402
from rq1.scenarios import DEFAULT_DOSAGES, build_conditions, build_scenarios  # noqa: E402

log = logging.getLogger("rq1")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="h5ad with raw counts of healthy breast tissue")
    p.add_argument("--out", required=True)
    g = p.add_argument_group("Step 1: data")
    g.add_argument("--donor-key", default="donor_id")
    g.add_argument("--celltype-key", default="cell_type")
    g.add_argument("--assay-key", default="assay")
    g.add_argument("--assay", default=None, help="exact assay label; default = commonest 10x 3' assay")
    g.add_argument("--gene-col", default=None, help="var column with gene symbols (CELLxGENE: feature_name)")
    g.add_argument("--layer", default=None, help="layer with raw counts, if not .X/.raw")
    g.add_argument("--n-donors", type=int, default=8)
    g.add_argument("--donors", default=None, help="comma-separated donor ids (overrides --n-donors)")
    g.add_argument("--min-luminal", type=int, default=300)
    g.add_argument("--min-reference", type=int, default=200)
    g.add_argument("--luminal-regex", default=DEFAULT_LUMINAL_REGEX)
    g.add_argument("--reference-regex", default=DEFAULT_REFERENCE_REGEX)
    g.add_argument("--exclude-regex", default=DEFAULT_EXCLUDE_REGEX)
    g.add_argument("--no-prescreen", action="store_true", help="do not drop base cells that already look aneuploid")
    g = p.add_argument_group("Step 2: scenarios")
    g.add_argument("--n-combos", type=int, default=3, help="combinations per arm count")
    g.add_argument("--all-combos", action="store_true")
    g.add_argument("--dosages", default=",".join(str(d) for d in DEFAULT_DOSAGES))
    g = p.add_argument_group("Step 4: mixing")
    g.add_argument("--fake-fraction", type=float, default=0.03)
    g.add_argument("--per-condition", type=int, default=10, help="fake cells per condition per donor")
    g.add_argument("--max-luminal", type=int, default=1500)
    g.add_argument("--max-reference", type=int, default=600)
    g.add_argument("--max-other", type=int, default=400)
    g.add_argument("--luminal-reference", type=int, default=0,
                   help="add this many of each donor's own luminal cells to the reference (0 = immune + stromal only)")
    g.add_argument("--max-mixtures", type=int, default=None, help="cap per donor (for quick tests)")
    g = p.add_argument_group("Step 5: callers")
    g.add_argument("--tools", default=",".join(ALL_TOOLS))
    g.add_argument("--rscript", default="Rscript")
    g.add_argument("--n-cores", type=int, default=4)
    g.add_argument("--downsample-to", type=int, default=None,
                   help="depth matching: thin every cell to about this many reads before calling")
    g = p.add_argument_group("Step 6: statistics")
    g.add_argument("--bootstrap", type=int, default=2000)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--test-run", action="store_true", help="label outputs as a pipeline test, not results")
    return p.parse_args(argv)


def process_mixture(mix, fm, tools, args, mdir: Path):
    calls, arms = call_mixture(mix, tools=tools, workdir=mdir, rscript=args.rscript,
                               n_cores=args.n_cores, seed=args.seed, downsample_to=args.downsample_to)
    calls.index = mix.obs["orig_name"].values
    arms.index = mix.obs["orig_name"].values
    obs = mix.obs.set_index("orig_name")

    fakes = fm.set_index("orig_name").join(calls)
    # real cells: luminal and held-out reference
    real = []
    for grp, mask in (("real luminal", (~obs["is_fake"]) & (obs["role"] == "luminal")),
                      ("held-out reference", obs["ref_split"] == "heldout")):
        for t in tools:
            v = calls.loc[mask.values, t].dropna()
            real.append({"donor": fm["donor"].iat[0], "mixture": fm["mixture"].iat[0], "group": grp,
                         "tool": t, "n": len(v), "called": float(v.sum())})
    # arm shifts for Step 7
    real_lum = (~obs["is_fake"]) & (obs["role"] == "luminal")
    med = arms.loc[real_lum.values].median()
    shifts = []
    for cell, r in fakes.iterrows():
        ev = dict((a, d) for a, d, _ in (r["arm_ratios"] or [])) if isinstance(r["arm_ratios"], list) else {}
        for arm in arm_order():
            shifts.append({"cell": cell, "kind": r["kind"], "dosage": r["dosage"], "arm": arm,
                           "direction": ev.get(arm, "none"), "shift": arms.at[cell, arm] - med[arm]})
    return {"fakes": fakes.reset_index(), "real": pd.DataFrame(real), "shifts": pd.DataFrame(shifts)}


def main(argv=None):
    args = parse_args(argv)
    out = Path(args.out)
    for sub in ("mixtures", "tables", "figures", "checks"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.StreamHandler(), logging.FileHandler(out / "run.log")])
    tools = [t.strip() for t in args.tools.split(",") if t.strip()]
    bad = set(tools) - set(ALL_TOOLS)
    if bad:
        raise SystemExit(f"unknown tools: {bad}; choose from {ALL_TOOLS}")
    dosages = [float(x) for x in args.dosages.split(",")]
    t0 = time.time()

    # Step 1
    log.info("Step 1: reading %s", args.input)
    adata = ad.read_h5ad(args.input)
    adata = select_donors(adata, args.donor_key, args.celltype_key, args.assay_key, args.assay,
                          args.n_donors, args.min_luminal, args.min_reference,
                          args.luminal_regex, args.reference_regex, args.exclude_regex,
                          args.donors.split(",") if args.donors else None, args.gene_col, args.layer)
    donors = adata.uns["rq1_donors"]
    log.info("donors used (%d): %s", len(donors), donors)

    # Step 2
    scenarios = build_scenarios(n_combos=args.n_combos, all_combos=args.all_combos, seed=args.seed)
    conditions = build_conditions(scenarios, dosages)
    pd.DataFrame([{"scenario": s.scenario_id, "kind": s.kind, "n_arms": s.n_arms, "events": s.label}
                  for s in scenarios]).to_csv(out / "tables" / "scenarios.csv", index=False)
    log.info("Step 2: %d scenarios x %d dosages = %d conditions", len(scenarios), len(dosages), len(conditions))

    # Steps 3-5
    results = []
    for di, donor in enumerate(donors):
        log.info("Steps 3-5: donor %s (%d/%d)", donor, di + 1, len(donors))
        dad = adata[adata.obs["donor"] == donor].copy()
        gen = build_donor_mixtures(dad, conditions, args.fake_fraction, args.per_condition,
                                   args.max_luminal, args.max_reference, args.max_other,
                                   do_prescreen=not args.no_prescreen, seed=args.seed + di,
                                   max_mixtures=args.max_mixtures,
                                   luminal_reference=args.luminal_reference)
        for mix, fm in gen:
            m = int(fm["mixture"].iat[0])
            mdir = out / "mixtures" / f"{donor}_{m:03d}"
            done = mdir / "result.pkl"
            if done.exists():
                results.append(pickle.loads(done.read_bytes()))
                continue
            t1 = time.time()
            res = process_mixture(mix, fm, tools, args, mdir)
            done.write_bytes(pickle.dumps(res))
            results.append(res)
            log.info("    mixture %d: %d cells, %d fake, %.0fs", m, mix.n_obs, len(fm), time.time() - t1)

    fakes = pd.concat([r["fakes"] for r in results], ignore_index=True)
    real = pd.concat([r["real"] for r in results], ignore_index=True)
    shifts = pd.concat([r["shifts"] for r in results], ignore_index=True)
    fakes.drop(columns=["arm_ratios"]).to_csv(out / "tables" / "fake_cell_calls.csv.gz", index=False)

    # Step 6
    log.info("Step 6: rates, bootstrap (B=%d), logistic regression", args.bootstrap)
    long = long_table(fakes, tools)
    tabs = rate_tables(long, B=args.bootstrap, seed=args.seed)
    for k, v in tabs.items():
        v.to_csv(out / "tables" / f"rates_{k}.csv", index=False)
    models = logistic_models(long)
    models.to_csv(out / "tables" / "logistic_regression.csv", index=False)
    real_rates = real.groupby(["tool", "group"])[["n", "called"]].sum().reset_index()
    real_rates["rate"] = real_rates["called"] / real_rates["n"].where(real_rates["n"] > 0)
    real_rates.to_csv(out / "tables" / "real_cell_rates.csv", index=False)
    filt = long.groupby("tool")["called"].apply(lambda s: s.isna().mean()).rename("share_not_called_by_tool")
    filt.to_csv(out / "tables" / "share_filtered_by_tool.csv")

    # Step 7
    log.info("Step 7: checks")
    sim = simulator_check(fakes)
    sim.to_csv(out / "checks" / "simulator_count_ratios.csv", index=False)
    inf_tab, inf_sum = inference_check(shifts)
    inf_tab.to_csv(out / "checks" / "inferred_arm_shift.csv", index=False)
    ctl = control_check(tabs["control"], real_rates)
    ctl.to_csv(out / "checks" / "control_copies.csv", index=False)
    checks = {"simulator: all ratios within 0.1 of expected": bool(sim["pass"].all()) if len(sim) else None,
              **inf_sum,
              "controls: all tools pass": bool(ctl["PASS"].all()) if len(ctl) else None}
    (out / "checks" / "summary.json").write_text(json.dumps(checks, indent=2))
    for k, v in checks.items():
        log.info("  %s: %s", k, v)

    # Step 8
    log.info("Step 8: figures and tables")
    for t in tools:
        tool_figure(tabs["main"], tabs["control"], t, out / "figures")
    dt = depth_table(fakes, tools)
    dt.to_csv(out / "tables" / "calls_by_read_depth.csv", index=False)
    depth_figure(dt, tools, out / "figures")
    kt = key_table(tabs["main"], tabs["control"])
    kt.to_csv(out / "tables" / "key_numbers.csv", index=False)
    note = ("Values: % called malignant (95% CI). Healthy-type columns are false calls "
            "(lower is better); cancer-like columns are detections (higher is better).")
    if args.test_run:
        note = "**PIPELINE TEST RUN - not RQ1 results.** " + note
    write_markdown(kt, out / "tables" / "key_numbers.md", "RQ1 key numbers", note)

    meta = {"version": __version__, "args": vars(args), "donors": donors, "assay": adata.uns.get("rq1_assay"),
            "n_fake_cells": int(len(fakes)), "n_base_cells": int(fakes["base_cell"].nunique()),
            "n_mixtures": len(results), "runtime_min": round((time.time() - t0) / 60, 1), "checks": checks}
    (out / "run_summary.json").write_text(json.dumps(meta, indent=2, default=str))
    log.info("done in %.1f min -> %s", (time.time() - t0) / 60, out)


if __name__ == "__main__":
    main()
