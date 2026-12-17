"""Step 3: count-level fake chromosome changes.

For each gene on a changed arm, with dosage delta:
  gain : x_new = x + Poisson(mu * 0.5 * delta)       (expected 1 + 0.5*delta fold)
  loss : x_new = Binomial(x, 1 - 0.5 * delta)         (expected 1 - 0.5*delta fold)
mu is the gene's expected count in that cell: the cell's library size times the
gene's mean share of counts in the same donor's luminal cells. Using mu rather
than the observed count lets a gain create reads for genes that read zero, which
is how a real gain shows up in sparse 10x data.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp


def gene_shares(X, rows: np.ndarray) -> np.ndarray:
    """Mean share of counts per gene across the given cells (rows)."""
    sub = X[rows]
    lib = np.asarray(sub.sum(axis=1)).ravel().astype(float)
    lib[lib == 0] = 1.0
    if sp.issparse(sub):
        frac = sp.diags(1.0 / lib) @ sub
        return np.asarray(frac.mean(axis=0)).ravel()
    return (sub / lib[:, None]).mean(axis=0)


def spike_cell(x: np.ndarray, shares: np.ndarray, arm_of_gene: np.ndarray,
               events, delta: float, rng: np.random.Generator) -> np.ndarray:
    """Return a modified copy of one cell's count vector x (dense, int)."""
    x = np.asarray(x).astype(np.int64).copy()
    if not events or delta <= 0:
        return x
    lib = x.sum()
    for arm, direction in events:
        idx = np.flatnonzero(arm_of_gene == arm)
        if idx.size == 0:
            continue
        if direction == "gain":
            mu = lib * shares[idx]
            x[idx] = x[idx] + rng.poisson(mu * 0.5 * delta)
        elif direction == "loss":
            x[idx] = rng.binomial(x[idx], 1.0 - 0.5 * delta)
        else:
            raise ValueError(direction)
    return x


def arm_count_ratio(x_new: np.ndarray, x_old: np.ndarray, arm_of_gene: np.ndarray, arm: str) -> float:
    """Observed count ratio on one arm (used by the Step 7 simulator check)."""
    idx = arm_of_gene == arm
    old = x_old[idx].sum()
    return float(x_new[idx].sum() / old) if old > 0 else np.nan
