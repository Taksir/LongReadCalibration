"""Tables and figures for results/sgnex from the experiment pickles (/tmp/work/exp).

  python -m sgnex.analyze [--tests 0,1,2]

Writes results/sgnex/{truth_quality,policy_runs,policy_summary,paired_vs}.tsv and figures/gain_vs_budget.png.
Gain of a policy = mean over universe genes of (error of the short-read-only estimate - error with the long reads);
errors are against the pooled-replicate truth. A cell (test, k, B) is "fed" when every replicate drew the full budget.
"""
import argparse
import glob
import os
import pickle
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path[:0] = [os.path.join(ROOT, "src"), ROOT]
from sgnex.experiment import CFG, WORK, get_cfg  # noqa: E402

OUT = os.environ.get("SGNEX_OUT", os.path.join(ROOT, "results", "sgnex"))


def tci(x, level=0.95):
    x = np.asarray(x, float)
    n = len(x)
    m = x.mean()
    if n < 2:
        return m, np.nan, np.nan
    h = stats.t.ppf(0.5 + level / 2, n - 1) * x.std(ddof=1) / np.sqrt(n)
    return m, m - h, m + h


def truth_tables(ti, prep):
    genes = prep["genes"]
    t = prep["test"]
    T = np.array([g["T"] for g in genes])
    nt = np.array([g["n_truth"] for g in genes])
    nS = np.array([g["nS"] for g in genes])
    dq = np.digitize(nS, np.quantile(nS, [1 / 3, 2 / 3]))
    rows = []
    halves = sorted(genes[0]["theta_halves"])

    def msq(fa, fb, idx):
        v = [((fa(g) - fb(g)) ** 2).sum() for i, g in enumerate(genes)
             if i in idx and fa(g) is not None and fb(g) is not None]
        return (float(np.mean(v)), len(v)) if v else (np.nan, 0)

    strata = {"all": np.arange(len(genes)),
              "T=2": np.where(T == 2)[0], "T=3-4": np.where((T >= 3) & (T <= 4))[0], "T>=5": np.where(T >= 5)[0],
              "short reads: lowest third": np.where(dq == 0)[0], "short reads: middle third": np.where(dq == 1)[0],
              "short reads: highest third": np.where(dq == 2)[0],
              "truth reads<300": np.where(nt < 300)[0], "truth reads 300-999": np.where((nt >= 300) & (nt < 1000))[0],
              "truth reads>=1000": np.where(nt >= 1000)[0]}
    for name, idx in strata.items():
        idx = set(idx.tolist())
        pairs = {"short_vs_truth": (lambda g: g["theta_short"], lambda g: g["theta_truth"]),
                 "test_all_reads_vs_truth": (lambda g: g["theta_testfull"], lambda g: g["theta_truth"]),
                 "short_vs_test_all_reads": (lambda g: g["theta_short"], lambda g: g["theta_testfull"])}
        if len(halves) >= 2:
            pairs["truth_half_vs_half"] = (lambda g: g["theta_halves"].get(halves[0]), lambda g: g["theta_halves"].get(halves[1]))
        for pn, (fa, fb) in pairs.items():
            v, n = msq(fa, fb, idx)
            rows.append(dict(test=ti, line=t["line"], test_rep=t["test_rep"], stratum=name, comparison=pn, mean_sq=v, genes=n))
    # known truth (sequins)
    kn = [g for g in genes if g["theta_known"] is not None]
    if kn:
        for pn, f in {"short": lambda g: g["theta_short"], "pooled_long_truth": lambda g: g["theta_truth"],
                      "test_all_reads": lambda g: g["theta_testfull"]}.items():
            v = [((f(g) - g["theta_known"]) ** 2).sum() for g in kn if f(g) is not None]
            rows.append(dict(test=ti, line=t["line"], test_rep=t["test_rep"], stratum="sequin genes",
                             comparison=f"{pn}_vs_known", mean_sq=float(np.mean(v)), genes=len(v)))
    return rows


def run_tables(ti, prep, variant="main"):
    sfx = "" if variant == "main" else f"_{variant}"
    reps = [pickle.load(open(f, "rb")) for f in sorted(glob.glob(os.path.join(WORK, "exp", f"reps_{ti}{sfx}", "rep_*.pkl")))]
    if not reps:
        return []
    genes = prep["genes"]
    t = prep["test"]
    is_sp = np.array([g["is_spike"] for g in genes])
    base_sq = reps[0]["sq"]["short"].astype(float)
    base_wre = reps[0]["wre"]["short"].astype(float)
    wexp = np.array([g["n_truth"] for g in genes], float)
    wexp = wexp / wexp.sum()
    rows = []
    for r in reps:
        for key, sq in r["sq"].items():
            if key == "short":
                continue
            name, k, B = key
            S = r["panel"][key]
            wre = r["wre"][key].astype(float)
            sq = sq.astype(float)
            info = r["info"][key]
            kn = r["known"].get(key, {})
            ev = [i for i in kn]  # sequin genes that received reads
            rows.append(dict(test=ti, line=t["line"], test_rep=t["test_rep"], rep=r["rep"], policy=name, k=k, B=B,
                             sq_all=sq.mean(), gain_sq_all=(base_sq - sq).mean(),
                             gain_wre_all=(base_wre - wre).mean(),
                             gain_sq_wexpr=float(((base_sq - sq) * wexp).sum()),
                             sq_panel=sq[S].mean(), gain_sq_panel=(base_sq[S] - sq[S]).mean(),
                             gain_wre_panel=(base_wre[S] - wre[S]).mean(),
                             taken=info["taken"], pool=info["pool"], genes_with_reads=info["genes_with_reads"],
                             n_sequin_with_reads=len(ev)))
    return rows


def panel_fed_rows(ti, prep, variant="main"):
    """How many genes a panel holds, how many of them received at least one read, and how many
    reads were delivered, per policy, panel size k and budget B (mean over replicates; min and max for the genes fed)."""
    sfx = "" if variant == "main" else f"_{variant}"
    reps = [pickle.load(open(f, "rb")) for f in sorted(glob.glob(os.path.join(WORK, "exp", f"reps_{ti}{sfx}", "rep_*.pkl")))]
    if not reps:
        return []
    t = prep["test"]
    eta = get_cfg(variant)["on_target_fraction"]
    rows = []
    for key in reps[0]["panel"]:
        name, k, B = key
        on = np.array([len(r["panel"][key]) for r in reps], float)
        fed = np.array([r["info"][key]["genes_with_reads"] for r in reps], float)
        tk = np.array([r["info"][key]["taken"] for r in reps], float)
        pool = np.array([r["info"][key]["pool"] for r in reps], float)
        rows.append(dict(test=ti, line=t["line"], test_rep=t["test_rep"], policy=name, panel_size=k, budget=B,
                         genes_on_panel=on.mean(), genes_with_reads=fed.mean(), genes_with_reads_min=fed.min(),
                         genes_with_reads_max=fed.max(), reads_delivered=tk.mean(), reads_in_panel_pool=pool.mean(),
                         fed_share=float((tk >= 0.999 * eta * B).mean())))
    return rows


def strata_tables(ti, prep, variant="main"):
    """Gain per gene group for cells that every replicate fed fully, averaged over replicates."""
    sfx = "" if variant == "main" else f"_{variant}"
    reps = [pickle.load(open(f, "rb")) for f in sorted(glob.glob(os.path.join(WORK, "exp", f"reps_{ti}{sfx}", "rep_*.pkl")))]
    if not reps:
        return []
    genes = prep["genes"]
    t = prep["test"]
    eta = get_cfg(variant)["on_target_fraction"]
    T = np.array([g["T"] for g in genes])
    rk = np.array([np.linalg.matrix_rank(g["A"]) for g in genes])
    unident = rk < T
    nS = np.array([g["nS"] for g in genes])
    Kv = np.array([g["K"] for g in genes])
    q = lambda x: np.digitize(x, np.nanquantile(x[np.isfinite(x)], [1 / 3, 2 / 3]))
    groups = {"short-read matrix rank-deficient": unident, "short-read matrix full rank": ~unident,
              "T=2": T == 2, "T=3-5": (T >= 3) & (T <= 5), "T=6-10": (T >= 6) & (T <= 10), "T>10": T > 10,
              "short reads: lowest third": q(nS) == 0, "short reads: middle third": q(nS) == 1,
              "short reads: highest third": q(nS) == 2,
              "K: lowest third": q(Kv) == 0, "K: middle third": q(Kv) == 1, "K: highest third": q(Kv) == 2,
              "all": np.ones(len(genes), bool)}
    base = reps[0]["sq"]["short"].astype(float)
    rows = []
    keys = [k for k in reps[0]["sq"] if k != "short"]
    for key in keys:
        name, k, B = key
        if not all(r["info"][key]["taken"] >= 0.999 * eta * B for r in reps):
            continue
        gain = np.mean([base - r["sq"][key].astype(float) for r in reps], axis=0)
        for gname, mask in groups.items():
            rows.append(dict(test=ti, line=t["line"], test_rep=t["test_rep"], policy=name, k=k, B=B, group=gname,
                             genes=int(mask.sum()), gain_sq=float(gain[mask].mean()) if mask.any() else np.nan,
                             base_sq=float(base[mask].mean()) if mask.any() else np.nan))
    return rows


def panel_profile(ti, prep, variant="main"):
    """Mean K, short reads, number of isoforms and share of rank-deficient genes in each panel (first replicate)."""
    sfx = "" if variant == "main" else f"_{variant}"
    fs = sorted(glob.glob(os.path.join(WORK, "exp", f"reps_{ti}{sfx}", "rep_*.pkl")))
    if not fs:
        return []
    r = pickle.load(open(fs[0], "rb"))
    genes = prep["genes"]
    t = prep["test"]
    T = np.array([g["T"] for g in genes])
    rk = np.array([np.linalg.matrix_rank(g["A"]) for g in genes])
    nS = np.array([g["nS"] for g in genes])
    Kv = np.array([g["K"] for g in genes])
    rows = []
    for key, S in r["panel"].items():
        name, k, B = key
        if name == "none":
            continue
        S = np.asarray(S)
        rows.append(dict(test=ti, line=t["line"], test_rep=t["test_rep"], policy=name, k=k, B=B,
                         median_K=float(np.nanmedian(Kv[S])), median_short_reads=float(np.median(nS[S])),
                         median_isoforms=float(np.median(T[S])), share_rank_deficient=float((rk[S] < T[S]).mean()),
                         pool_reads=r["info"][key]["pool"]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tests", default=None)
    ap.add_argument("--variant", default="main")
    a = ap.parse_args()
    os.makedirs(os.path.join(OUT, "figures"), exist_ok=True)
    vs_ = "" if a.variant == "main" else f"_{a.variant}"
    tests = [int(x) for x in a.tests.split(",")] if a.tests else range(len(CFG["tests"]))
    trows, rrows, ginfo, strows, prows, frows = [], [], [], [], [], []
    for ti in tests:
        p = os.path.join(WORK, "exp", f"prep_{ti}.pkl")
        if not os.path.exists(p):
            continue
        prep = pickle.load(open(p, "rb"))
        if a.variant == "main":
            trows += truth_tables(ti, prep)
        rrows += run_tables(ti, prep, a.variant)
        strows += strata_tables(ti, prep, a.variant)
        prows += panel_profile(ti, prep, a.variant)
        frows += panel_fed_rows(ti, prep, a.variant)
        t = prep["test"]
        ginfo.append(dict(test=ti, line=t["line"], test_rep=t["test_rep"], genes=len(prep["genes"]), full_share=prep["ff"]))
    if a.variant == "main":
        pd.DataFrame(ginfo).to_csv(os.path.join(OUT, "configs.tsv"), sep="\t", index=False)
        pd.DataFrame(trows).to_csv(os.path.join(OUT, "truth_quality.tsv"), sep="\t", index=False)
    runs = pd.DataFrame(rrows)
    if runs.empty:
        return
    pd.DataFrame(strows).to_csv(os.path.join(OUT, f"strata{vs_}.tsv"), sep="\t", index=False)
    pd.DataFrame(prows).to_csv(os.path.join(OUT, f"panel_profile{vs_}.tsv"), sep="\t", index=False)
    pd.DataFrame(frows).to_csv(os.path.join(OUT, f"panel_fed{vs_}.tsv"), sep="\t", index=False, float_format="%.4g")
    runs.to_csv(os.path.join(OUT, f"policy_runs{vs_}.tsv.gz"), sep="\t", index=False)
    eta = get_cfg(a.variant)["on_target_fraction"]
    runs["fed"] = runs.taken >= 0.999 * eta * runs.B
    summ = []
    for (ti, pol, k, B), d in runs.groupby(["test", "policy", "k", "B"]):
        row = dict(test=ti, line=d.line.iloc[0], test_rep=d.test_rep.iloc[0], policy=pol, k=k, B=B, reps=len(d),
                   fed_share=d.fed.mean(), taken=d.taken.mean(), pool=d.pool.mean())
        for col in ("gain_sq_all", "gain_sq_wexpr", "gain_wre_all", "gain_sq_panel", "gain_wre_panel", "sq_all"):
            m, lo, hi = tci(d[col])
            row[col], row[col + "_lo"], row[col + "_hi"] = m, lo, hi
        summ.append(row)
    S = pd.DataFrame(summ)
    S.to_csv(os.path.join(OUT, f"policy_summary{vs_}.tsv"), sep="\t", index=False)
    # paired differences between policies (same replicate), per test; then across tests
    vs = []
    pairs = [("voi_capacity", "K"), ("voi_capacity", "K_expr50"), ("voi_capacity", "expr"), ("voi_capacity", "uniform"),
             ("voi_capacity", "invvar"), ("voi_capacity", "none"), ("voi_first", "K_expr50"), ("oracle", "voi_capacity"),
             ("K_expr50", "K"), ("invvar", "K_expr50")]
    piv = {col: runs.pivot_table(index=["test", "rep"], columns=["policy", "k", "B"], values=col)
           for col in ("gain_sq_all", "gain_sq_wexpr", "gain_wre_all", "gain_sq_panel")}
    for (pa, pb) in pairs:
        for k in sorted(runs.k.unique()):
            for B in sorted(runs.B.unique()):
                if k == 0:
                    continue
                for col in ("gain_sq_all", "gain_sq_wexpr", "gain_wre_all", "gain_sq_panel"):
                    P = piv[col]
                    ka = (pa, 0 if pa == "none" else k, B)
                    kb = (pb, 0 if pb == "none" else k, B)
                    if ka not in P.columns or kb not in P.columns:
                        continue
                    diff = (P[ka] - P[kb]).dropna()
                    fed = runs[(runs.policy.isin([pa, pb])) & (runs.k.isin([k, 0])) & (runs.B == B)].groupby("test").fed.all()
                    per_test = diff.groupby(level=0).mean()
                    for ti, v in per_test.items():
                        m, lo, hi = tci(diff.loc[ti])
                        vs.append(dict(scope=f"test{ti}", a=pa, b=pb, k=k, B=B, metric=col, diff=m, lo=lo, hi=hi,
                                       n=len(diff.loc[ti]), fed=bool(fed.get(ti, False))))
                    m, lo, hi = tci(per_test.values)
                    vs.append(dict(scope="across_tests", a=pa, b=pb, k=k, B=B, metric=col, diff=m, lo=lo, hi=hi,
                                   n=len(per_test), fed=bool(fed.reindex(per_test.index).fillna(False).all())))
    pd.DataFrame(vs).to_csv(os.path.join(OUT, f"paired_vs{vs_}.tsv"), sep="\t", index=False)
    print("wrote tables:", len(runs), "run rows,", len(S), "summary rows,", len(vs), "paired rows")


if __name__ == "__main__":
    main()
