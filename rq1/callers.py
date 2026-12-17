"""Step 5: the cancer callers.

All tools get the same normal reference (70% of the donor's immune and stromal
cells). The other 30% are held out: they set the signal threshold and give an
extra check that truly normal cells are not called.

  signal_threshold    the report's baseline: a luminal cell is malignant when its
                      infercnvpy CNA signal (mean squared CNA value) is above the
                      99th percentile of held-out reference cells
  infercnvpy_cluster  the usual infercnvpy workflow: Leiden clusters on the CNA
                      profile; a cluster is malignant when its mean signal is above
                      that same 99th percentile, and its luminal cells are called
  copykat             CopyKAT's own call ("aneuploid" = malignant)
  scevan              SCEVAN's own call ("tumor" = malignant)

Numbat is left out of the simulation: it combines expression with allele
(B-allele) evidence from the reads, and a count-level spike-in creates no
allele data, so Numbat would be tested on missing evidence. It belongs in the
real-cell test (RQ5), where allele information exists.

Only epithelial (luminal) cells can be called malignant here; calls on other
cells are kept only for the held-out normal check.
"""
from __future__ import annotations

import logging
import os
import shutil
import subprocess
from importlib import resources
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp

from .genome import annotate_var, arm_centromeres, arm_order

log = logging.getLogger("rq1")

ALL_TOOLS = ("signal_threshold", "infercnvpy_cluster", "copykat", "scevan")


# ---------------------------------------------------------------- infercnvpy
def run_infercnvpy(adata: ad.AnnData, ref_mask: np.ndarray, window_size=100, step=10,
                   leiden_resolution=1.0, seed=0, min_ref_type=10, cluster=True):
    """Run infercnvpy on raw counts in adata.X.

    Returns dict with signal (per cell), arm values (cells x 39 DataFrame) and,
    if cluster=True, the CNA Leiden cluster per cell.
    """
    import infercnvpy as cnv

    a = ad.AnnData(X=sp.csr_matrix(adata.X).astype(np.float32), obs=adata.obs[["cell_type"]].copy(),
                   var=pd.DataFrame(index=adata.var["gene_symbol"].astype(str).values))
    a.var_names_make_unique()
    annotate_var(a)
    a = a[:, a.var["chromosome"].notna()].copy()
    sc.pp.normalize_total(a, target_sum=1e6)
    sc.pp.log1p(a)

    # one baseline per reference cell type (small types pooled)
    ref_type = a.obs["cell_type"].astype(str).where(ref_mask, "query")
    counts = ref_type[ref_mask].value_counts()
    small = counts[counts < min_ref_type].index
    ref_type = ref_type.where(~ref_type.isin(small), "reference_other")
    a.obs["cnv_ref"] = pd.Categorical(ref_type)
    cats = [c for c in a.obs["cnv_ref"].cat.categories if c != "query"]
    cnv.tl.infercnv(a, reference_key="cnv_ref", reference_cat=cats,
                    window_size=window_size, step=step, exclude_chromosomes=("chrX", "chrY"))
    Xc = a.obsm["X_cnv"]
    Xc = Xc.toarray() if sp.issparse(Xc) else np.asarray(Xc)
    signal = (Xc ** 2).mean(axis=1)

    arms = _window_arms(a.uns["cnv"])
    arm_vals = {}
    for arm in arm_order():
        w = arms == arm
        arm_vals[arm] = Xc[:, w].mean(axis=1) if w.any() else np.full(a.n_obs, np.nan)
    arm_df = pd.DataFrame(arm_vals, index=adata.obs_names)

    out = {"signal": pd.Series(signal, index=adata.obs_names), "arms": arm_df}
    if cluster:
        cnv.tl.pca(a, random_state=seed)
        cnv.pp.neighbors(a, random_state=seed)
        cnv.tl.leiden(a, resolution=leiden_resolution, random_state=seed)
        out["cluster"] = pd.Series(a.obs["cnv_leiden"].astype(str).values, index=adata.obs_names)
    return out


def _window_arms(uns_cnv) -> np.ndarray:
    """Arm id for every CNA window, from window midpoints and centromeres."""
    chr_pos = uns_cnv["chr_pos"]
    starts = np.asarray(uns_cnv["window_start"], dtype=float)
    ends = np.asarray(uns_cnv["window_end"], dtype=float)
    n = len(starts)
    order = sorted(chr_pos.items(), key=lambda kv: kv[1])
    chrom = np.empty(n, dtype=object)
    for i, (c, s) in enumerate(order):
        e = order[i + 1][1] if i + 1 < len(order) else n
        chrom[s:e] = c.replace("chr", "")
    cen = arm_centromeres()
    mid = (starts + ends) / 2
    arms = np.array([f"{c}{'p' if m < cen.get(c, 0) else 'q'}" for c, m in zip(chrom, mid)], dtype=object)
    return arms


# ---------------------------------------------------------------- R tools
def _write_mixture_for_r(adata: ad.AnnData, ref_cells: list[str], workdir: Path) -> None:
    workdir.mkdir(parents=True, exist_ok=True)
    X = sp.csr_matrix(adata.X).T.tocoo()  # genes x cells
    scipy.io.mmwrite(str(workdir / "counts.mtx"), X, field="integer")
    (workdir / "genes.txt").write_text("\n".join(adata.var["gene_symbol"].astype(str)) + "\n")
    (workdir / "cells.txt").write_text("\n".join(adata.obs_names) + "\n")
    (workdir / "reference_cells.txt").write_text("\n".join(ref_cells) + "\n")


def _run_r(script: str, workdir: Path, rscript: str, n_cores: int, log_name: str) -> None:
    path = resources.files("rq1").joinpath("r", script)
    with open(workdir / log_name, "w") as fh:
        p = subprocess.run([rscript, str(path), str(workdir), str(n_cores)], stdout=fh,
                           stderr=subprocess.STDOUT, cwd=str(workdir))
    if p.returncode != 0:
        tail = (workdir / log_name).read_text()[-2000:]
        raise RuntimeError(f"{script} failed (see {workdir / log_name}):\n{tail}")


def run_copykat(adata, ref_cells, workdir: Path, rscript="Rscript", n_cores=4) -> pd.Series:
    _write_mixture_for_r(adata, ref_cells, workdir)
    _run_r("run_copykat.R", workdir, rscript, n_cores, "copykat.log")
    df = pd.read_csv(workdir / "copykat_calls.tsv", sep="\t")
    pred = df.set_index("cell.names")["copykat.pred"].reindex(adata.obs_names)
    called = pred.map({"aneuploid": 1.0, "diploid": 0.0})  # not.defined / filtered -> NaN
    return called


def run_scevan(adata, ref_cells, workdir: Path, rscript="Rscript", n_cores=4) -> pd.Series:
    _write_mixture_for_r(adata, ref_cells, workdir)
    _run_r("run_scevan.R", workdir, rscript, n_cores, "scevan.log")
    df = pd.read_csv(workdir / "scevan_calls.tsv", sep="\t")
    cls = df.set_index("cell")["class"].reindex(adata.obs_names)
    return cls.map({"tumor": 1.0, "normal": 0.0})  # filtered -> NaN


# ---------------------------------------------------------------- all tools
def call_mixture(mix: ad.AnnData, tools=ALL_TOOLS, workdir: Path | None = None,
                 rscript="Rscript", n_cores=4, seed=0, threshold_pct=99.0,
                 keep_workdir=False, downsample_to=None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Run the chosen tools on one mixture.

    mix.obs must have: role ('luminal'/'reference'/'other'), ref_split
    ('train'/'heldout' for reference cells), is_fake.
    Returns (calls: cells x tools, 1/0/NaN; arms: infercnvpy arm values).
    """
    if downsample_to:  # Section 4.6 depth matching: keep each read with probability target / total
        X = sp.csr_matrix(mix.X).copy(); tot = np.asarray(X.sum(axis=1)).ravel()
        p = np.minimum(1.0, downsample_to / np.maximum(tot, 1))
        X.data = np.random.default_rng(seed).binomial(X.data.astype(np.int64), np.repeat(p, np.diff(X.indptr))).astype(np.float32)
        X.eliminate_zeros(); mix = mix.copy(); mix.X = X
    ref_train = ((mix.obs["role"] == "reference") & (mix.obs["ref_split"] == "train")) | (mix.obs["ref_split"] == "train_luminal")
    heldout = (mix.obs["role"] == "reference") & (mix.obs["ref_split"] == "heldout")
    callable_ = (mix.obs["role"] == "luminal").values | heldout.values
    calls = pd.DataFrame(index=mix.obs_names)

    res =run_infercnvpy(mix, ref_train.values, seed=seed, cluster="infercnvpy_cluster" in tools)
    # cut-off from every held-out reference cell; in setting B that includes held-out luminal reference cells,
    # which set the cut-off but are never scored
    null = heldout | (mix.obs["ref_split"] == "heldout_luminal")
    thr = np.percentile(res["signal"][null.values], threshold_pct)
    calls["cna_signal"] = res["signal"]
    if "signal_threshold" in tools:
        calls["signal_threshold"] = (res["signal"] > thr).astype(float)
    if "infercnvpy_cluster" in tools:
        cl = res["cluster"]
        cl_mean = res["signal"].groupby(cl).mean()
        tumour_clusters = set(cl_mean[cl_mean > thr].index)
        calls["infercnvpy_cluster"] = cl.isin(tumour_clusters).astype(float)

    ref_names = list(mix.obs_names[ref_train.values])
    if workdir is not None:
        workdir.mkdir(parents=True, exist_ok=True)
    if "copykat" in tools:
        calls["copykat"] = run_copykat(mix, ref_names, workdir / "r_copykat", rscript, n_cores)
    if "scevan" in tools:
        calls["scevan"] = run_scevan(mix, ref_names, workdir / "r_scevan", rscript, n_cores)
    if workdir is not None and not keep_workdir:
        for sub in ("r_copykat", "r_scevan"):
            shutil.rmtree(workdir / sub, ignore_errors=True)

    for t in tools:
        calls.loc[~callable_, t] = np.nan  # only luminal + held-out reference are scored
    if workdir is not None:  # added: keep per-cell values for the RQ2 re-test
        keep = mix.obs[["orig_name", "source_cell", "cell_type", "role", "ref_split", "is_fake", "total_counts"]].join(calls)
        keep.join(res["arms"].astype("float32").add_prefix("arm_")).to_pickle(workdir / "cells.pkl.gz")
    return calls, res["arms"]
