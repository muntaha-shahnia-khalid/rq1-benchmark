"""Step 4: put fake cells back among their donor's real cells at a low rate.

For each donor:
  1. Pre-screen (on by default; report Section 4.6): run infercnvpy on the donor's
     real cells and drop, from the pool of base cells only, luminal cells whose CNA
     signal is above the median + 3 MADs of that donor's LUMINAL cells
     (MAD scaled by 1.4826, as in the OncoScope-sc QC step).
  2. Build R mixtures. Each mixture holds the donor's real cells (capped) and
     n_fake = fake_fraction x (luminal cells in the mixture) fake cells. Each
     fake cell replaces its own base cell, so no cell appears twice.
  3. Conditions are dealt out in shuffled rounds, so every (scenario, dosage)
     gets about the same number of fake cells per donor, and base cells are
     drawn without replacement as long as the donor has enough of them.
  4. 30% of reference cells are held out (never used as reference by any tool).
"""
from __future__ import annotations

import logging
import math

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .genome import annotate_var
from .spikein import gene_shares, spike_cell

log = logging.getLogger("rq1")
LUMINAL_RESERVE = 300


def split_reference(obs: pd.DataFrame, heldout_frac: float, rng) -> pd.Series:
    split = pd.Series("", index=obs.index, dtype=object)
    ref = obs.index[obs["role"] == "reference"]
    n_hold = int(round(heldout_frac * len(ref)))
    hold = rng.choice(ref, size=n_hold, replace=False) if n_hold else []
    split[ref] = "train"
    split[hold] = "heldout"
    return split


def prescreen(donor: ad.AnnData, seed=0, n_mads=3.0) -> np.ndarray:
    """Boolean mask over donor cells: luminal cells that look diploid."""
    from .callers import run_infercnvpy

    rng = np.random.default_rng(seed)
    obs = donor.obs.copy()
    obs["ref_split"] = split_reference(obs, 0.3, rng)
    res = run_infercnvpy(donor, (obs["ref_split"] == "train").values, seed=seed, cluster=False)
    # Section 4.6: median + 3 MADs of this donor's luminal cells
    s = res["signal"][(obs["role"] == "luminal").values]
    thr = s.median() + n_mads * 1.4826 * (s - s.median()).abs().median()
    ok = (obs["role"] == "luminal").values & (res["signal"].values <= thr)
    log.info("  pre-screen: %d of %d luminal cells kept as base cells",
             ok.sum(), (obs["role"] == "luminal").sum())
    return ok


def build_donor_mixtures(donor: ad.AnnData, conditions, fake_fraction=0.03,
                         per_condition=10, max_luminal=1500, max_reference=600,
                         max_other=400, heldout_frac=0.3, do_prescreen=True,
                         seed=0, max_mixtures=None, luminal_reference=0):
    """Yield (mixture AnnData, fake-cell table) for one donor."""
    rng = np.random.default_rng(seed)
    X = sp.csr_matrix(donor.X)
    gvar = pd.DataFrame(index=donor.var["gene_symbol"].astype(str).values)
    g = ad.AnnData(X=sp.csr_matrix((1, donor.n_vars)), var=gvar)
    annotate_var(g)
    arm_of_gene = g.var["arm_id"].fillna("").astype(str).values

    lum_idx = np.flatnonzero((donor.obs["role"] == "luminal").values)
    base_ok = prescreen(donor, seed=seed) if do_prescreen else (donor.obs["role"] == "luminal").values
    # Setting B luminal reference (Section 4.6): set aside once per donor, never a base cell, never scored.
    # The same cells are set aside in setting A too (there they are simply unused), so both settings
    # share the same base cells, fake cells and real cells (Section 4.9).
    reserve = np.random.default_rng(seed + 1000).choice(lum_idx, size=min(LUMINAL_RESERVE, lum_idx.size // 4), replace=False)
    if luminal_reference > reserve.size:
        raise ValueError(f"luminal_reference={luminal_reference} exceeds the {reserve.size} cells set aside")
    lum_ref = reserve[:luminal_reference]
    base_ok = base_ok.copy(); base_ok[reserve] = False
    lum_idx = np.setdiff1d(lum_idx, reserve)
    base_pool = np.flatnonzero(base_ok)
    if base_pool.size < 10:
        raise ValueError(f"donor {donor.obs['donor'].iat[0]}: only {base_pool.size} usable base cells")
    shares = gene_shares(X, lum_idx)

    n_lum_mix = min(max_luminal, lum_idx.size)
    n_fake = max(1, int(round(fake_fraction * n_lum_mix)))
    n_cond = len(conditions)
    n_mix = math.ceil(n_cond * per_condition / n_fake)
    if max_mixtures:
        n_mix = min(n_mix, max_mixtures)
    if n_mix * n_fake > base_pool.size:
        log.warning("  %d fake cells needed but only %d base cells: base cells are reused "
                    "(the bootstrap still treats each base cell as one unit)", n_mix * n_fake, base_pool.size)
    log.info("  %d luminal per mixture, %d fake cells per mixture (%.1f%%), %d mixtures",
             n_lum_mix, n_fake, 100 * n_fake / n_lum_mix, n_mix)

    # deal conditions in shuffled rounds; base cells without replacement while possible
    cond_seq = np.concatenate([rng.permutation(n_cond) for _ in range(math.ceil(n_mix * n_fake / n_cond) + 1)])
    base_seq = np.concatenate([rng.permutation(base_pool)
                               for _ in range(math.ceil(n_mix * n_fake / base_pool.size) + 1)])

    ref_idx = np.flatnonzero((donor.obs["role"] == "reference").values)
    oth_idx = np.flatnonzero((donor.obs["role"] == "other").values)
    donor_id = str(donor.obs["donor"].iat[0])

    pos = 0
    for m in range(n_mix):
        bases = base_seq[pos:pos + n_fake]
        conds = cond_seq[pos:pos + n_fake]
        pos += n_fake
        # real luminal cells: the base cells' slots are taken by their fakes
        others_lum = np.setdiff1d(lum_idx, bases)
        n_real_lum = max(0, n_lum_mix - n_fake)
        real_lum = rng.choice(others_lum, size=min(n_real_lum, others_lum.size), replace=False)
        real_ref = rng.choice(ref_idx, size=min(max_reference, ref_idx.size), replace=False)
        real_oth = rng.choice(oth_idx, size=min(max_other, oth_idx.size), replace=False) if oth_idx.size else oth_idx
        real = np.concatenate([real_lum, real_ref, real_oth, lum_ref])

        fake_rows, fake_meta = [], []
        for j, (b, ci) in enumerate(zip(bases, conds)):
            scen, delta = conditions[ci]
            x = X[b].toarray().ravel()
            x_new = spike_cell(x, shares, arm_of_gene, scen.events, delta, rng)
            fake_rows.append(sp.csr_matrix(x_new))
            fake_meta.append({
                "cell": f"fake_{donor_id}_{m:03d}_{j:03d}", "donor": donor_id, "mixture": m,
                "base_cell": f"{donor_id}|{donor.obs_names[b]}", "scenario": scen.scenario_id,
                "kind": scen.kind, "events": scen.label, "n_arms": scen.n_arms, "dosage": delta,
                "base_counts": float(x.sum()), "fake_counts": float(x_new.sum()),
            })
            # count-level check data (Step 7)
            for arm, d in scen.events:
                idx = arm_of_gene == arm
                old = x[idx].sum()
                fake_meta[-1].setdefault("arm_ratios", []).append(
                    (arm, d, float(x_new[idx].sum() / old) if old else np.nan))

        Xm = sp.vstack([X[real]] + fake_rows).tocsr()
        obs_real = donor.obs.iloc[real][["donor", "cell_type", "role", "total_counts"]].copy()
        obs_real.index = [f"real_{donor_id}_{m:03d}_{i:05d}" for i in range(len(real))]
        if lum_ref.size:
            obs_real.iloc[-lum_ref.size:, obs_real.columns.get_loc("role")] = "luminal_ref"
        obs_real["is_fake"] = False
        obs_real["source_cell"] = donor.obs_names[real].astype(str)
        fm = pd.DataFrame(fake_meta).set_index("cell")
        obs_fake = pd.DataFrame({
            "donor": donor_id, "cell_type": donor.obs["cell_type"].iloc[bases].astype(str).values,
            "role": "luminal", "total_counts": fm["fake_counts"].values, "is_fake": True,
            "source_cell": donor.obs_names[bases].astype(str),
        }, index=fm.index)
        obs = pd.concat([obs_real, obs_fake])
        obs["ref_split"] = split_reference(obs, heldout_frac, rng)
        if lum_ref.size:  # 30% of ALL reference cells are held out (own generator: keeps A and B mixtures identical)
            lr = obs.index[obs["role"] == "luminal_ref"]
            r2 = np.random.default_rng([seed, m])
            obs.loc[lr, "ref_split"] = "train_luminal"
            obs.loc[r2.choice(lr, size=int(round(heldout_frac * lr.size)), replace=False), "ref_split"] = "heldout_luminal"
        mix = ad.AnnData(X=Xm, obs=obs, var=donor.var[["gene_symbol"]].copy())
        mix.obs_names = [f"c{i:06d}" for i in range(mix.n_obs)]  # R-safe names
        mix.obs["orig_name"] = obs.index.values
        fm = fm.reset_index().rename(columns={"cell": "orig_name"})
        yield mix, fm
