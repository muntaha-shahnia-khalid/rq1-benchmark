"""Step 6: false malignant rates, two-level bootstrap CIs and logistic regression.

Bootstrap: donors are resampled with replacement, then base cells within each
drawn donor. All fake cells made from one base cell move together, so copies
of the same cell are never counted as independent.
"""
from __future__ import annotations

import logging
import warnings

import numpy as np
import pandas as pd

log = logging.getLogger("rq1")


def long_table(fakes: pd.DataFrame, tools) -> pd.DataFrame:
    rows = []
    for t in tools:
        d = fakes[["donor", "mixture", "base_cell", "scenario", "kind", "events", "n_arms",
                   "dosage", "base_counts"]].copy()
        d["tool"] = t
        d["called"] = fakes[t].values
        rows.append(d)
    out = pd.concat(rows, ignore_index=True)
    return out


def _bootstrap_rates(df: pd.DataFrame, group_cols, B=2000, seed=0) -> pd.DataFrame:
    """Rate and percentile 95% CI per group, two-level cluster bootstrap."""
    df = df[df["called"].notna()].copy()
    if df.empty:
        return pd.DataFrame()
    rng = np.random.default_rng(seed)
    g_keys = df[group_cols].drop_duplicates().sort_values(group_cols).reset_index(drop=True)
    g_index = df[group_cols].merge(g_keys.reset_index(), on=group_cols, how="left")["index"].values
    base_codes, base_uni = pd.factorize(df["base_cell"])
    donor_of_base = pd.Series(df["donor"].values, index=base_codes).groupby(level=0).first()
    donors = donor_of_base.unique()
    bases_by_donor = {d: donor_of_base.index[donor_of_base.values == d].values for d in donors}
    y = df["called"].values.astype(float)
    G = len(g_keys)

    num0 = np.bincount(g_index, weights=y, minlength=G)
    den0 = np.bincount(g_index, minlength=G).astype(float)
    est = num0 / np.where(den0 > 0, den0, np.nan)

    boots = np.full((B, G), np.nan)
    nb = len(base_uni)
    for b in range(B):
        w = np.zeros(nb)
        for d in rng.choice(donors, size=len(donors), replace=True):
            pool = bases_by_donor[d]
            np.add.at(w, rng.choice(pool, size=pool.size, replace=True), 1.0)
        rw = w[base_codes]
        num = np.bincount(g_index, weights=rw * y, minlength=G)
        den = np.bincount(g_index, weights=rw, minlength=G)
        with np.errstate(invalid="ignore", divide="ignore"):
            boots[b] = num / den
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        lo = np.nanpercentile(boots, 2.5, axis=0)
        hi = np.nanpercentile(boots, 97.5, axis=0)
    out = g_keys.copy()
    out["n_cells"] = den0.astype(int)
    out["n_called"] = num0.astype(int)
    out["n_base_cells"] = df.groupby(g_index)["base_cell"].nunique().reindex(range(G)).values
    out["n_donors"] = df.groupby(g_index)["donor"].nunique().reindex(range(G)).values
    out["rate"] = est
    out["ci_low"] = lo
    out["ci_high"] = hi
    return out


def rate_tables(long: pd.DataFrame, B=2000, seed=0) -> dict[str, pd.DataFrame]:
    """main: tool x kind x n_arms x dosage; by_scenario: one row per combination;
    control: unchanged copies pooled over dosage."""
    healthy = long[long["kind"] == "healthy"]
    cancer = long[long["kind"] == "cancer"]
    control = long[long["kind"] == "control"]
    tabs = {}
    parts = []
    for t, sub in healthy.groupby("tool"):
        r = _bootstrap_rates(sub, ["n_arms", "dosage"], B, seed)
        r.insert(0, "tool", t); r.insert(1, "kind", "healthy"); parts.append(r)
    for t, sub in cancer.groupby("tool"):
        r = _bootstrap_rates(sub, ["scenario", "dosage"], B, seed)
        r.insert(0, "tool", t); r.insert(1, "kind", "cancer"); parts.append(r)
    tabs["main"] = pd.concat(parts, ignore_index=True)
    ctl = []
    for t, sub in control.groupby("tool"):
        sub = sub.assign(all="all")
        r = _bootstrap_rates(sub, ["all"], B, seed).drop(columns="all")
        r.insert(0, "tool", t); ctl.append(r)
    tabs["control"] = pd.concat(ctl, ignore_index=True) if ctl else pd.DataFrame()
    sc_parts = []
    for t, sub in healthy.groupby("tool"):
        r = _bootstrap_rates(sub, ["scenario", "events", "n_arms", "dosage"], B, seed)
        r.insert(0, "tool", t); sc_parts.append(r)
    tabs["by_scenario"] = pd.concat(sc_parts, ignore_index=True) if sc_parts else pd.DataFrame()
    return tabs


def logistic_models(long: pd.DataFrame) -> pd.DataFrame:
    """called ~ dosage + n_arms + log10(reads) + donor, healthy-type cells only.

    Odds ratios are per +0.25 dosage, per extra arm and per 10-fold more reads;
    standard errors are clustered on the base cell.
    """
    import statsmodels.api as sm
    import statsmodels.formula.api as smf

    rows = []
    for t, d in long[(long["kind"] == "healthy") & long["called"].notna()].groupby("tool"):
        d = d.copy()
        d["dosage_q"] = d["dosage"] / 0.25
        d["log10_reads"] = np.log10(d["base_counts"].clip(lower=1))
        terms = ["dosage_q", "n_arms", "log10_reads"]
        if d["donor"].nunique() > 1:
            terms.append("C(donor)")
        formula = "called ~ " + " + ".join(terms)
        rec = {"tool": t, "n_cells": len(d), "n_called": int(d["called"].sum()), "formula": formula}
        if d["called"].nunique() < 2:
            rec["note"] = "not estimable: every cell has the same outcome"
            rows.append(rec)
            continue
        groups = pd.factorize(d["base_cell"])[0]
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fit = smf.glm(formula, data=d, family=sm.families.Binomial()).fit(
                    cov_type="cluster", cov_kwds={"groups": groups})
            ci = fit.conf_int()
            for term, label in [("dosage_q", "per +0.25 dosage"), ("n_arms", "per extra arm"),
                                ("log10_reads", "per 10x more reads")]:
                rec[f"OR {label}"] = float(np.exp(fit.params[term]))
                rec[f"OR {label} CI"] = f"{np.exp(ci.loc[term, 0]):.2f}-{np.exp(ci.loc[term, 1]):.2f}"
                rec[f"p {label}"] = float(fit.pvalues[term])
            if np.any(np.abs(fit.params.drop("Intercept", errors="ignore")) > 10):
                rec["note"] = "possible separation: interpret with care"
        except Exception as e:  # perfect separation etc.
            rec["note"] = f"fit failed: {type(e).__name__}: {e}"
        rows.append(rec)
    return pd.DataFrame(rows)
