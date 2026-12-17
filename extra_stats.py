#!/usr/bin/env python
"""Equivalence, interaction and donor-level statistics (report Section 4.6).
Usage: python scripts/extra_stats.py <folder holding A_full A_3k B_full B_3k> <out_folder>"""
import pickle, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm, statsmodels.formula.api as smf
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rq1.measure import _bootstrap_rates
warnings.filterwarnings("ignore")
TOOLS = ("signal_threshold", "infercnvpy_cluster")


def boot_diff(f, t, B=1000, seed=0):
    """healthy minus unchanged; donors resampled, then base cells within donor"""
    f = f[f.kind.isin(["healthy", "control"]) & f[t].notna()]
    code, _ = pd.factorize(f.base_cell); dob = pd.Series(f.donor.values, index=code).groupby(level=0).first()
    pools = {d: dob.index[dob == d].values for d in dob.unique()}; ds = list(pools)
    y, h = f[t].values, (f.kind == "healthy").values; rng = np.random.default_rng(seed); out = []
    for _ in range(B):
        w = np.zeros(len(dob))
        for d in rng.choice(ds, len(ds)):
            np.add.at(w, rng.choice(pools[d], pools[d].size), 1.0)
        r = w[code]
        out.append(np.average(y[h], weights=r[h]) - np.average(y[~h], weights=r[~h]))
    return y[h].mean() - y[~h].mean(), np.array(out)


def odds(f, t, formula, term):
    d = f[(f.kind == "healthy") & f[t].notna()].copy(); d["called"] = d[t]
    if d.called.nunique() < 2: return "not estimable (no calls)"
    d["dose"] = d.dosage / 0.25; d["reads"] = np.log10(d.base_counts); d["burden"] = d.dosage * d.n_arms
    m = smf.glm("called ~ " + formula + " + reads + C(donor)", d, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(d.base_cell)[0]})
    c = m.conf_int().loc[term]; return f"{np.exp(m.params[term]):.2f} ({np.exp(c[0]):.2f}-{np.exp(c[1]):.2f})"


def main(src, out):
    out = Path(out); out.mkdir(parents=True, exist_ok=True); eq, od, fk, rl, dep, top = [], [], [], [], [], []
    for run in ("A_full", "A_3k", "B_full", "B_3k"):
        p = Path(src) / run; f = pd.read_csv(p / "tables/fake_cell_calls.csv.gz")
        real = pd.concat([pickle.loads(x.read_bytes())["real"] for x in sorted(p.glob("mixtures/*/result.pkl"))])
        lum = real[real.group == "real luminal"]
        for t in TOOLS:
            b = {"run": run, "caller": t}
            g = lum[lum.tool == t].groupby("donor")[["n", "called"]].sum(); rate = g.called / g.n
            rng = np.random.default_rng(0); bs = [rate.sample(len(rate), replace=True, random_state=rng.integers(1 << 31)).mean() for _ in range(2000)]
            rl.append({**b, "n": g.n.sum(), "called": g.called.sum(), "pct": 100 * g.called.sum() / g.n.sum(), "lo": 100 * np.percentile(bs, 2.5),
                       "hi": 100 * np.percentile(bs, 97.5), **{d.replace("HBCA_", ""): 100 * v for d, v in rate.items()}})
            l = f.assign(called=f[t]); r = _bootstrap_rates(l, ["kind"], 2000, 0).set_index("kind")
            fk.append({**b, **{f"{k}_{c}": (100 * r.loc[k, v] if v != "n_cells" else r.loc[k, v]) for k in ("control", "healthy", "cancer") for c, v in (("n", "n_cells"), ("pct", "rate"), ("lo", "ci_low"), ("hi", "ci_high"))}})
            d, bd = boot_diff(f, t); lo, hi = 100 * np.percentile(bd, [5, 95])
            eq.append({**b, "diff": 100 * d, "lo95": 100 * np.percentile(bd, 2.5), "hi95": 100 * np.percentile(bd, 97.5), "equivalent_within": max(abs(lo), abs(hi)), "mdd80": 280 * bd.std(ddof=1)})
            od.append({**b, "per_arm": odds(f, t, "dose + n_arms", "n_arms"), "per_0.25_dose": odds(f, t, "dose + n_arms", "dose"),
                       "per_10x_reads": odds(f, t, "dose + n_arms", "reads"), "interaction": odds(f, t, "dose * n_arms", "dose:n_arms"), "burden": odds(f, t, "burden", "burden")})
        q = pd.read_csv(p / "tables/calls_by_read_depth.csv"); q.insert(0, "run", run); dep.append(q)
        m = pd.read_csv(p / "tables/rates_main.csv"); m.insert(0, "run", run); top.append(m[m.dosage == 1])
    for n, x in (("real_cells", pd.DataFrame(rl)), ("fake_cells", pd.DataFrame(fk)), ("equivalence", pd.DataFrame(eq)), ("odds_ratios", pd.DataFrame(od)),
                 ("calls_by_read_depth", pd.concat(dep)), ("rates_at_full_dosage", pd.concat(top))):
        x.to_csv(out / f"{n}.csv", index=False)


if __name__ == "__main__":
    main(*sys.argv[1:3])
