"""Gene positions and chromosome arms (hg38).

The table is exported from CopyKAT's bundled `full.anno` (Ensembl, hg38), which
lists each gene's cytoband; the arm is the first letter of the band (p or q).
The short arms of the acrocentric chromosomes 13, 14, 15, 21 and 22 are dropped,
and X and Y are excluded, leaving the 39 autosomal arms used in the report.
"""
from __future__ import annotations

from importlib import resources

import numpy as np
import pandas as pd

ACROCENTRIC = {"13", "14", "15", "21", "22"}
AUTOSOMES = [str(i) for i in range(1, 23)]


def load_gene_positions() -> pd.DataFrame:
    with resources.files("rq1").joinpath("gene_positions_hg38.tsv.gz").open("rb") as fh:
        df = pd.read_csv(fh, sep="\t", compression="gzip", dtype={"chrom": str})
    df = df[df["chrom"].isin(AUTOSOMES)]
    df = df[~((df["chrom"].isin(ACROCENTRIC)) & (df["arm"] == "p"))]
    df["arm_id"] = df["chrom"] + df["arm"]
    return df.set_index("gene")


def arm_order() -> list[str]:
    arms = []
    for c in AUTOSOMES:
        if c not in ACROCENTRIC:
            arms.append(c + "p")
        arms.append(c + "q")
    return arms  # 39 arms


def annotate_var(adata, gene_col: str | None = None) -> None:
    """Add chromosome, start, end and arm_id to adata.var (in place).

    Genes without a position get NaN and are ignored by the CNA steps.
    """
    pos = load_gene_positions()
    names = adata.var[gene_col].astype(str) if gene_col else adata.var_names.astype(str)
    hit = pos.reindex(names.values)
    adata.var["chromosome"] = np.where(hit["chrom"].notna(), "chr" + hit["chrom"].astype(str), None)
    adata.var["start"] = hit["start"].values
    adata.var["end"] = hit["end"].values
    adata.var["arm_id"] = hit["arm_id"].values


def arm_centromeres() -> dict[str, float]:
    """Approximate p/q boundary per chromosome: midpoint between the last p gene
    and the first q gene."""
    pos = load_gene_positions()
    out = {}
    for c, g in pos.groupby("chrom"):
        p = g[g["arm"] == "p"]["end"]
        q = g[g["arm"] == "q"]["start"]
        if len(p) and len(q):
            out[c] = (p.max() + q.min()) / 2.0
        else:
            out[c] = 0.0  # acrocentric: everything is q
    return out
