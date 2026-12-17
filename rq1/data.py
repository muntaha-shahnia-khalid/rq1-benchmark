"""Step 1: choose donors, luminal base cells and each donor's normal reference.

Input: one AnnData (.h5ad) of healthy breast, e.g. Reed et al. 2024 or Kumar et
al. 2023 from CELLxGENE (see scripts/download_atlas.py), with raw counts.

Rules
  * one platform: only cells from a single 10x 3' assay version
  * luminal cells (cell-type label matches --luminal-regex) are the base cells
  * immune and stromal cells (--reference-regex) are the donor's normal reference
  * basal/myoepithelial and anything else is kept in the mixture as "other"
  * donors need >= min_luminal luminal and >= min_reference reference cells;
    the n_donors largest are used (5-10 recommended)
"""
from __future__ import annotations

import logging
import re

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

log = logging.getLogger("rq1")

DEFAULT_LUMINAL_REGEX = r"luminal|lumhr|lumsec|hormone[- ]sensing|secretory|alveolar|mature luminal|luminal progenitor"
DEFAULT_EXCLUDE_REGEX = r"basal|myoepi"
DEFAULT_REFERENCE_REGEX = (
    r"fibroblast|endothelial|pericyte|smooth muscle|adipocyte|lymphatic|vascular|stromal|"
    r"\bt cell|t[- ]cell|\bb cell|b[- ]cell|plasma|macrophage|monocyte|myeloid|dendritic|"
    r"mast|natural killer|\bnk\b|lymphocyte|immune|leukocyte|neutrophil"
)


def get_counts(adata: ad.AnnData, layer: str | None = None):
    """Return a CSR integer-valued count matrix (cells x genes)."""
    if layer:
        X = adata.layers[layer]
    elif adata.raw is not None and adata.raw.shape == adata.shape:
        X = adata.raw.X
    else:
        X = adata.X
    X = sp.csr_matrix(X)
    sample = X.data[: min(10000, X.data.size)]
    if sample.size and not np.allclose(sample, np.round(sample)):
        raise ValueError("The matrix does not look like raw counts (non-integer values). "
                         "Pass --layer with the raw-count layer.")
    return X


def classify_cells(cell_types: pd.Series, luminal_regex=DEFAULT_LUMINAL_REGEX,
                   reference_regex=DEFAULT_REFERENCE_REGEX,
                   exclude_regex=DEFAULT_EXCLUDE_REGEX) -> pd.Series:
    """Map each cell-type label to 'luminal', 'reference' or 'other'."""
    lum = re.compile(luminal_regex, re.I)
    ref = re.compile(reference_regex, re.I)
    exc = re.compile(exclude_regex, re.I)
    labels = {}
    for ct in pd.unique(cell_types.astype(str)):
        if exc.search(ct):
            labels[ct] = "other"
        elif lum.search(ct):
            labels[ct] = "luminal"
        elif ref.search(ct):
            labels[ct] = "reference"
        else:
            labels[ct] = "other"
    return cell_types.astype(str).map(labels)


def basic_qc(adata: ad.AnnData, X, min_genes: int = 300, max_mito: float = 0.25) -> np.ndarray:
    n_genes = np.asarray((X > 0).sum(axis=1)).ravel()
    names = adata.var["gene_symbol"].astype(str).str.upper()
    mito = names.str.startswith("MT-").values
    tot = np.asarray(X.sum(axis=1)).ravel().astype(float)
    mt = np.asarray(X[:, mito].sum(axis=1)).ravel() / np.maximum(tot, 1)
    return (n_genes >= min_genes) & (mt <= max_mito)


def select_donors(adata: ad.AnnData, donor_key="donor_id", celltype_key="cell_type",
                  assay_key="assay", assay: str | None = None, n_donors: int = 8,
                  min_luminal: int = 300, min_reference: int = 200,
                  luminal_regex=DEFAULT_LUMINAL_REGEX, reference_regex=DEFAULT_REFERENCE_REGEX,
                  exclude_regex=DEFAULT_EXCLUDE_REGEX, donors: list[str] | None = None,
                  gene_col: str | None = None, layer: str | None = None,
                  min_genes: int = 300, max_mito: float = 0.25) -> ad.AnnData:
    """Return a clean AnnData with obs columns: donor, cell_type, role
    ('luminal'/'reference'/'other'), total_counts; X = raw counts (CSR)."""
    adata = adata.copy()
    adata.var["gene_symbol"] = adata.var[gene_col].astype(str) if gene_col else adata.var_names.astype(str)

    # --- one platform -------------------------------------------------------
    if assay_key in adata.obs:
        a = adata.obs[assay_key].astype(str)
        if assay is None:
            three = a[a.str.contains("3'", regex=False) | a.str.contains("3 prime", case=False)]
            if three.empty:
                raise ValueError(f"No 10x 3' cells found in obs['{assay_key}']: {a.unique()[:10]}")
            assay = three.value_counts().index[0]
        adata = adata[a == assay].copy()
        log.info("platform: %s (%d cells)", assay, adata.n_obs)
    else:
        log.warning("no obs['%s'] column; cannot check the platform", assay_key)

    X = get_counts(adata, layer)
    keep = basic_qc(adata, X, min_genes, max_mito)
    adata = adata[keep].copy()
    X = X[keep]
    adata.X = X
    adata.layers.clear()
    adata.raw = None

    adata.obs["donor"] = adata.obs[donor_key].astype(str)
    adata.obs["cell_type"] = adata.obs[celltype_key].astype(str)
    adata.obs["role"] = classify_cells(adata.obs["cell_type"], luminal_regex, reference_regex, exclude_regex).values
    adata.obs["total_counts"] = np.asarray(X.sum(axis=1)).ravel()

    tab = pd.crosstab(adata.obs["donor"], adata.obs["role"])
    for col in ("luminal", "reference", "other"):
        if col not in tab:
            tab[col] = 0
    log.info("cells per donor and role:\n%s", tab.sort_values("luminal", ascending=False).to_string())
    roles = adata.obs.groupby("cell_type")["role"].first().sort_values()
    log.info("cell-type roles:\n%s", roles.to_string())

    if donors:
        chosen = [d for d in donors if d in tab.index]
    else:
        ok = tab[(tab["luminal"] >= min_luminal) & (tab["reference"] >= min_reference)]
        chosen = ok.sort_values("luminal", ascending=False).index[:n_donors].tolist()
    if len(chosen) < 5:
        log.warning("only %d donor(s) pass the filters; 5-10 are recommended", len(chosen))
    if not chosen:
        raise ValueError("no donor passes the luminal/reference filters")
    adata = adata[adata.obs["donor"].isin(chosen)].copy()
    adata.uns["rq1_assay"] = assay
    adata.uns["rq1_donors"] = chosen
    return adata
