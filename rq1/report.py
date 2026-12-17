"""Step 8: figures and tables."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ordinal blue ramp (light -> dark = low -> high dosage)
DOSAGE_COLORS = ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]
INK = "#1f1f1e"
MUTED = "#6b6a66"
GRID = "#e6e5e1"
TOOL_NAMES = {"signal_threshold": "Signal-only threshold", "infercnvpy_cluster": "infercnvpy (clusters)",
              "copykat": "CopyKAT", "scevan": "SCEVAN"}


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelcolor=INK)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def tool_figure(main: pd.DataFrame, control: pd.DataFrame, tool: str, out: Path) -> Path:
    h = main[(main["tool"] == tool) & (main["kind"] == "healthy")]
    c = main[(main["tool"] == tool) & (main["kind"] == "cancer")]
    ctl = control[control["tool"] == tool]
    dosages = sorted(h["dosage"].unique())
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 5), gridspec_kw={"width_ratios": [2.2, 1]})

    if len(ctl):
        r = ctl.iloc[0]
        ax.errorbar([0], [100 * r["rate"]], yerr=[[100 * (r["rate"] - r["ci_low"])], [100 * (r["ci_high"] - r["rate"])]],
                    fmt="o", color=MUTED, ms=8, capsize=3, lw=1.5, zorder=3)
        ax.annotate("no change", (0, 100 * r["rate"]), xytext=(8, 6), textcoords="offset points",
                    color=MUTED, fontsize=9)
    for i, d in enumerate(dosages):
        s = h[h["dosage"] == d].sort_values("n_arms")
        col = DOSAGE_COLORS[min(i, len(DOSAGE_COLORS) - 1)] if len(dosages) <= 4 else plt.cm.Blues(0.35 + 0.6 * i / max(1, len(dosages) - 1))
        jitter = (i - (len(dosages) - 1) / 2) * 0.06
        x = s["n_arms"].values + jitter
        y = 100 * s["rate"].values
        yerr = [100 * (s["rate"] - s["ci_low"]).values, 100 * (s["ci_high"] - s["rate"]).values]
        ax.errorbar(x, y, yerr=yerr, fmt="-o", color=col, lw=2, ms=8, capsize=2, elinewidth=1,
                    markeredgecolor="white", markeredgewidth=1.5, label=f"{d:g}", zorder=4)
    ax.set_xticks(range(0, int(h["n_arms"].max() if len(h) else 4) + 1))
    ax.set_xlim(-0.4, (h["n_arms"].max() if len(h) else 4) + 0.6)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Number of healthy-type arm changes (0 = unchanged copy)", color=INK)
    ax.set_ylabel("Called malignant (%)", color=INK)
    ax.set_title("Healthy-type cells: false malignant rate", color=INK, fontsize=11, loc="left")
    ax.legend(title="Dosage (δ)", frameon=False, fontsize=9, title_fontsize=9, loc="upper center",
              bbox_to_anchor=(0.5, -0.22), ncol=4)
    _style(ax)

    markers = {"cancer3": ("o", "3 arms (1q, 8q, 16p gain)", INK), "cancer7": ("s", "7 arms", "#9a9893")}
    for sid, (mk, lab, colr) in markers.items():
        s = c[c["scenario"] == sid].sort_values("dosage")
        if s.empty:
            continue
        yerr = [100 * (s["rate"] - s["ci_low"]).values, 100 * (s["ci_high"] - s["rate"]).values]
        bx.errorbar(s["dosage"], 100 * s["rate"], yerr=yerr, fmt="-" + mk, color=colr, lw=2, ms=8,
                    capsize=2, elinewidth=1, markeredgecolor="white", markeredgewidth=1.5, label=lab)
    bx.set_ylim(0, 100)
    bx.set_xticks(dosages)
    bx.set_xlabel("Dosage (δ)", color=INK)
    bx.set_ylabel("Detected (%)", color=INK)
    bx.set_title("Cancer-like cells: detection", color=INK, fontsize=11, loc="left")
    bx.legend(frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=1)
    _style(bx)

    fig.suptitle(TOOL_NAMES.get(tool, tool), x=0.01, ha="left", color=INK, fontsize=13, fontweight="bold")
    fig.text(0.01, 0.005, "Error bars: 95% CI, two-level bootstrap (donors, then base cells).",
             color=MUTED, fontsize=8)
    fig.tight_layout(rect=(0, 0.03, 1, 0.97))
    path = out / f"rq1_{tool}.png"
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def _fmt(r):
    if pd.isna(r["rate"]):
        return "n/a"
    return f"{100 * r['rate']:.1f} ({100 * r['ci_low']:.1f}–{100 * r['ci_high']:.1f})"


def key_table(main: pd.DataFrame, control: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (tool, d), g in main.groupby(["tool", "dosage"]):
        rec = {"Tool": TOOL_NAMES.get(tool, tool), "Dosage": d}
        ctl = control[control["tool"] == tool]
        rec["Unchanged copy"] = _fmt(ctl.iloc[0]) if len(ctl) else "n/a"
        for k in range(1, 5):
            s = g[(g["kind"] == "healthy") & (g["n_arms"] == k)]
            rec[f"{k} arm{'s' if k > 1 else ''}"] = _fmt(s.iloc[0]) if len(s) else "n/a"
        for sid, lab in (("cancer3", "Cancer-like 3 arms (detected)"), ("cancer7", "Cancer-like 7 arms (detected)")):
            s = g[(g["kind"] == "cancer") & (g["scenario"] == sid)]
            rec[lab] = _fmt(s.iloc[0]) if len(s) else "n/a"
        rows.append(rec)
    return pd.DataFrame(rows)


def write_markdown(df: pd.DataFrame, path: Path, title: str, note: str = "") -> None:
    lines = [f"## {title}", ""]
    if note:
        lines += [note, ""]
    lines.append(df.to_markdown(index=False))
    path.write_text("\n".join(lines) + "\n")


# Share called by fifth of read depth
def depth_table(fakes: pd.DataFrame, tools) -> pd.DataFrame:
    q = pd.qcut(fakes["base_counts"].rank(method="first"), 5, labels=False) + 1
    rows = []
    for t in tools:
        for k, g in fakes.groupby(q):
            rows.append({"tool": t, "depth_fifth": int(k), "median_reads": g["base_counts"].median(),
                         "n": int(g[t].notna().sum()), "rate": g[t].mean()})
    return pd.DataFrame(rows)


def depth_figure(dt: pd.DataFrame, tools, out: Path) -> Path:
    fig, ax = plt.subplots(figsize=(6, 4))
    for t, c in zip(tools, ("#1c5cab", "#9a9893", "#86b6ef", INK)):
        s = dt[dt["tool"] == t]
        ax.plot(s["median_reads"], 100 * s["rate"], "-o", color=c, label=TOOL_NAMES.get(t, t))
    ax.set_xscale("log"); ax.set_ylim(0, 100); ax.set_xlabel("Reads in base cell"); ax.set_ylabel("Called malignant (%)")
    ax.legend(frameon=False); _style(ax); fig.tight_layout()
    path = out / "rq1_calls_by_depth.png"; fig.savefig(path, dpi=200); plt.close(fig)
    return path
