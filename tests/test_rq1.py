import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rq1.data import classify_cells  # noqa: E402
from rq1.genome import arm_order, load_gene_positions  # noqa: E402
from rq1.measure import _bootstrap_rates  # noqa: E402
from rq1.scenarios import build_conditions, build_scenarios  # noqa: E402
from rq1.spikein import spike_cell  # noqa: E402


def test_39_arms():
    arms = arm_order()
    assert len(arms) == 39 and "13p" not in arms and "1q" in arms


def test_gene_positions_have_arms():
    pos = load_gene_positions()
    assert {"1q", "16q", "8q", "16p"} <= set(pos["arm_id"])
    assert pos.loc["EGFR", "chrom"] == "7"


def test_scenarios():
    sc = build_scenarios(n_combos=3, seed=0)
    kinds = pd.Series([s.kind for s in sc]).value_counts()
    assert kinds["healthy"] == 4 * 3  # 3 combinations for each of 1-4 arms
    assert kinds["control"] == 1 and kinds["cancer"] == 2
    for s in sc:
        if s.kind == "healthy":
            assert all(a in {"1q", "3p", "7q", "10q", "16q", "22q"} for a, _ in s.events)
            assert len({a for a, _ in s.events}) == s.n_arms  # no repeated arm
    assert len(build_scenarios(all_combos=True)) == 1 + 56 + 2
    assert len(build_conditions(sc, (0.25, 0.5, 0.75, 1.0))) == 4 * len(sc)


def test_spike_ratios():
    rng = np.random.default_rng(0)
    n = 4000
    arm = np.array(["1q"] * 2000 + ["16q"] * 2000)
    shares = np.full(n, 1.0 / n)
    x = rng.poisson(5, size=n)
    for d in (0.25, 0.5, 1.0):
        y = spike_cell(x, shares, arm, [("1q", "gain"), ("16q", "loss")], d, rng)
        g = y[:2000].sum() / x[:2000].sum()
        l = y[2000:].sum() / x[2000:].sum()
        assert abs(g - (1 + 0.5 * d)) < 0.05
        assert abs(l - (1 - 0.5 * d)) < 0.05
    assert (spike_cell(x, shares, arm, [], 1.0, rng) == x).all()
    assert (spike_cell(x, shares, arm, [("1q", "gain")], 0.0, rng) == x).all()


def test_gain_creates_detection():
    rng = np.random.default_rng(1)
    x = np.zeros(1000, dtype=int)
    x[:10] = 100  # library 1000
    shares = np.full(1000, 1e-3)
    y = spike_cell(x, shares, np.array(["1q"] * 1000), [("1q", "gain")], 1.0, rng)
    assert (y[10:] > 0).sum() > 100  # genes that read zero gain reads


def test_classify():
    s = pd.Series(["luminal hormone-sensing cell", "basal cell", "fibroblast of breast",
                   "T cell", "mammary gland epithelial cell", "endothelial cell"])
    assert classify_cells(s).tolist() == ["luminal", "other", "reference", "reference", "other", "reference"]


def test_bootstrap_clusters_copies():
    # one base cell copied 50 times (all called) + 50 base cells once (none called)
    rows = [{"donor": "d1", "base_cell": "b0", "g": 1, "called": 1.0} for _ in range(50)]
    rows += [{"donor": "d1", "base_cell": f"b{i}", "g": 1, "called": 0.0} for i in range(1, 51)]
    r = _bootstrap_rates(pd.DataFrame(rows), ["g"], B=500, seed=0).iloc[0]
    assert abs(r["rate"] - 0.5) < 1e-9
    # resampling base cells (not rows) makes the CI wide
    assert r["ci_high"] - r["ci_low"] > 0.5


def _toy_donor():
    import anndata as ad
    import scipy.sparse as sp
    rng = np.random.default_rng(0)
    genes = load_gene_positions().index[::12][:2500]
    role = np.array(["luminal"] * 600 + ["reference"] * 200)
    obs = pd.DataFrame({"donor": "d", "role": role, "cell_type": np.where(role == "luminal", "luminal", "fibroblast")},
                       index=[f"x{i}" for i in range(800)])
    X = sp.csr_matrix(rng.poisson(rng.gamma(2, 1.2, size=(800, 1)) * 0.5, size=(800, len(genes))).astype("float32"))
    obs["total_counts"] = np.asarray(X.sum(1)).ravel()
    return ad.AnnData(X, obs=obs, var=pd.DataFrame({"gene_symbol": genes}, index=genes))


def test_prescreen_is_luminal_median_plus_3_mads():
    from rq1.callers import run_infercnvpy
    from rq1.mixing import prescreen, split_reference
    d = _toy_donor()
    ok = prescreen(d, seed=0)
    obs = d.obs.copy(); obs["ref_split"] = split_reference(obs, 0.3, np.random.default_rng(0))
    s = run_infercnvpy(d, (obs["ref_split"] == "train").values, seed=0, cluster=False)["signal"].values[:600]
    m = np.median(s); thr = m + 3 * 1.4826 * np.median(np.abs(s - m))
    assert (ok[:600] == (s <= thr)).all() and not ok[600:].any()


def test_settings_share_fake_cells_and_reference_luminal_is_never_used_twice():
    from rq1.mixing import build_donor_mixtures
    cond = build_conditions(build_scenarios(seed=0), (1.0,))
    kw = dict(max_luminal=300, max_reference=150, do_prescreen=False, seed=3, max_mixtures=2)
    for (a, fa), (b, fb) in zip(build_donor_mixtures(_toy_donor(), cond, **kw),
                                build_donor_mixtures(_toy_donor(), cond, luminal_reference=100, **kw)):
        assert (fa["base_cell"] == fb["base_cell"]).all() and (fa["fake_counts"] == fb["fake_counts"]).all()
        lr = b.obs[b.obs["role"] == "luminal_ref"]
        assert len(lr) == 100 and not set(lr["source_cell"]) & set(b.obs.loc[b.obs["role"] == "luminal", "source_cell"])
        assert a.obs["orig_name"].isin(b.obs["orig_name"]).all()
