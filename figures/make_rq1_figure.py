"""RQ1 main figure: false malignant calls in healthy luminal cells, setting A.

Reads only:
  results/four_callers/real_cells.csv                         (Reed, 8 donors)
  second_dataset_kumar/results/four_callers/real_cells.csv    (Kumar, 9 donors)
Writes figures/rq1_false_calls_setting_A.png and .pdf
"""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SOURCES = [("Reed (8 donors)", ROOT / "results/four_callers/real_cells.csv"),
           ("Kumar (9 donors)", ROOT / "second_dataset_kumar/results/four_callers/real_cells.csv")]
CALLERS = [("signal_threshold", "Signal\nthreshold"), ("infercnvpy_cluster", "infercnvpy\nclusters"),
           ("copykat", "CopyKAT"), ("scevan", "SCEVAN")]
DEPTHS = [("A_full", "Full depth", "#1F4E79", None), ("A_3k", "Thinned to 3,000 reads", "#9DC3E6", "///")]

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.labelsize": 11,
                     "xtick.labelsize": 9, "ytick.labelsize": 10, "legend.fontsize": 10,
                     "axes.spines.top": False, "axes.spines.right": False, "hatch.color": "#1F4E79",
                     "hatch.linewidth": 0.8, "pdf.fonttype": 42, "savefig.dpi": 400})

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True)
width = 0.4
for ax, (name, path) in zip(axes, SOURCES):
    d = pd.read_csv(path).set_index(["caller", "run"])["pct_called"]
    for j, (run, label, colour, hatch) in enumerate(DEPTHS):
        xs = [i + (j - 0.5) * width for i in range(len(CALLERS))]
        vals = [d.loc[(c, run)] for c, _ in CALLERS]
        ax.bar(xs, vals, width, color=colour, edgecolor="#1F4E79", linewidth=0.8, hatch=hatch, label=label)
        for x, v in zip(xs, vals):
            ax.text(x, v + 1.5, f"{v:.1f}", ha="center", va="bottom", fontsize=8, clip_on=False)
    ax.set_xticks(range(len(CALLERS)))
    ax.set_xticklabels([l for _, l in CALLERS])
    ax.set_ylim(0, 100)
    ax.set_yticks(range(0, 101, 20))
    ax.set_title(name, loc="left", fontsize=11, pad=14)
    ax.tick_params(axis="x", length=0)
axes[0].set_ylabel("Healthy luminal cells\ncalled malignant (%)")
axes[1].tick_params(axis="y", labelleft=False)
fig.suptitle("False malignant calls in healthy luminal cells (setting A)", x=0.01, ha="left", fontsize=12)
fig.tight_layout(w_pad=1.0, rect=(0, 0, 1, 0.92))
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper left", bbox_to_anchor=(0.01, 0.95), ncol=2, frameon=False, handlelength=1.4)
out = ROOT / "figures"
out.mkdir(exist_ok=True)
for ext in ("png", "pdf"):
    fig.savefig(out / f"rq1_false_calls_setting_A.{ext}", bbox_inches="tight")
print("saved", out)
