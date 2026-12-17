"""Step 7: did the spike-in work, and are unchanged copies left alone?

Check A (simulator): on each changed arm, the fake/base count ratio should be
  about 1 + 0.5*delta for a gain and 1 - 0.5*delta for a loss.
Check B (inference): infercnvpy's arm value in the fake cell, minus the median
  of the real luminal cells in the same mixture, should be > 0 on gained arms,
  < 0 on lost arms, and grow with dosage. Unchanged arms should stay near 0.
Check C (controls): unchanged copies should almost never be called malignant,
  and not more often than the real luminal cells they were copied from.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def simulator_check(fakes: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, r in fakes.iterrows():
        ar = r.get("arm_ratios")
        for arm, d, ratio in (ar if isinstance(ar, list) else []):
            rows.append({"direction": d, "dosage": r["dosage"], "ratio": ratio})
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    out = df.groupby(["direction", "dosage"])["ratio"].agg(["median", "count"]).reset_index()
    out["expected"] = np.where(out["direction"] == "gain", 1 + 0.5 * out["dosage"], 1 - 0.5 * out["dosage"])
    out["pass"] = (out["median"] - out["expected"]).abs() < 0.1
    return out


def inference_check(arm_shift: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """arm_shift: one row per (fake cell, arm) with columns direction
    ('gain'/'loss'/'none'), dosage, shift."""
    a = arm_shift.dropna(subset=["shift"])
    tab = a.groupby(["direction", "dosage"])["shift"].agg(
        median_shift="median",
        right_sign=lambda s: np.nan,
        n="count").reset_index()
    for i, r in tab.iterrows():
        s = a[(a["direction"] == r["direction"]) & (a["dosage"] == r["dosage"])]["shift"]
        if r["direction"] == "gain":
            tab.loc[i, "right_sign"] = (s > 0).mean()
        elif r["direction"] == "loss":
            tab.loc[i, "right_sign"] = (s < 0).mean()
        else:
            tab.loc[i, "right_sign"] = np.nan
    summary = {}
    for d in ("gain", "loss"):
        sub = a[a["direction"] == d]
        if len(sub) > 2:
            rho, p = spearmanr(sub["dosage"], sub["shift"])
            summary[f"{d}: Spearman rho(dosage, shift)"] = round(float(rho), 3)
            full = tab[(tab["direction"] == d) & (tab["dosage"] == tab["dosage"].max())]["right_sign"]
            summary[f"{d}: right sign at top dosage"] = round(float(full.iloc[0]), 3) if len(full) else np.nan
    gain_ok = summary.get("gain: right sign at top dosage", 0) >= 0.8 and summary.get("gain: Spearman rho(dosage, shift)", 0) > 0
    loss_ok = summary.get("loss: right sign at top dosage", 0) >= 0.8 and summary.get("loss: Spearman rho(dosage, shift)", 0) < 0
    summary["PASS: spike-in visible to inference"] = bool(gain_ok and loss_ok)
    return tab, summary


def control_check(control_rates: pd.DataFrame, real_rates: pd.DataFrame,
                  max_rate=0.05, max_excess=0.02) -> pd.DataFrame:
    """control_rates: tool, rate (unchanged copies). real_rates: tool, group, rate."""
    lum = real_rates[real_rates["group"] == "real luminal"].set_index("tool")["rate"]
    held = real_rates[real_rates["group"] == "held-out reference"].set_index("tool")["rate"]
    out = control_rates[["tool", "n_cells", "rate", "ci_low", "ci_high"]].copy()
    out["real_luminal_rate"] = out["tool"].map(lum)
    out["heldout_reference_rate"] = out["tool"].map(held)
    out["PASS"] = (out["rate"] <= max_rate) & (out["rate"] <= out["real_luminal_rate"] + max_excess)
    return out
