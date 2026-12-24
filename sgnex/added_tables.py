"""Tables for the two baselines added on 2026-12-11, and the per-cell-line view.

  SGNEX_WORK=DIR PYTHONPATH=src:. python3 -m sgnex.added_tables

Inputs: DIR/exp/prep_{ti}.pkl, DIR/exp/panels_{ti}_main.pkl and the shards DIR/exp/reps_{ti}_added/ written by
  python3 -m sgnex.experiment run --test ti --only lowdepth,invvar_gridsize --tag added
and results/sgnex/policy_runs.tsv.gz (the main run, all other policies).
Writes results/sgnex/added/:
  policy_runs_added.tsv.gz  per-draw rows of the two added policies (same columns as policy_runs.tsv.gz)
  panel_sizes.tsv           genes on the panel per policy, k and B (mean over tests), and a check that the
                            capacity-grid panel sizes equal those of the committed main run (panel_fed.tsv)
  by_setting.tsv            mean gain over the six tests for every policy and setting, equal and expression weights
  paired.tsv                paired differences (same test and replicate) between policy pairs, across tests (t interval
                            over the six test means) and by cell line
  by_line.tsv               per cell line (mean of its tests), equal line weight, leave-one-line-out range
lowdepth: the k genes with the fewest short reads. invvar_gridsize: the genes of largest short-read posterior variance,
as many as the capacity-grid panel holds. Gains are x1e3 in the derived columns marked _e3.
"""
import os
import pickle
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path[:0] = [os.path.join(ROOT, "src"), ROOT]
from sgnex.analyze import run_tables, tci  # noqa: E402
from sgnex.experiment import CFG, WORK  # noqa: E402

OUT = os.path.join(os.environ.get("SGNEX_OUT", os.path.join(ROOT, "results", "sgnex")), "added")
FED = [(50, 2000), (200, 2000), (200, 5000), (500, 2000), (500, 5000)]
PAIRS = [("voi_capacity", b) for b in ("K_expr50", "K", "none", "expr", "invvar", "voi_first", "lowdepth",
                                       "invvar_gridsize")] + \
        [("invvar", "lowdepth"), ("invvar", "invvar_gridsize"), ("lowdepth", "none"), ("lowdepth", "K")]


def main():
    os.makedirs(OUT, exist_ok=True)
    rows, sizes = [], []
    for ti in range(len(CFG["tests"])):
        prep = pickle.load(open(os.path.join(WORK, "exp", f"prep_{ti}.pkl"), "rb"))
        rows += run_tables(ti, prep, "added")
        pans = pickle.load(open(os.path.join(WORK, "exp", f"panels_{ti}_main.pkl"), "rb"))
        for key, S in pans.items():
            if not (isinstance(key, tuple) and len(key) == 3):
                continue
            name, k, B = key
            sizes.append(dict(test=ti, policy=name, k=k, B=B, genes_on_panel=len(S)))
    add = pd.DataFrame(rows)
    add.to_csv(os.path.join(OUT, "policy_runs_added.tsv.gz"), sep="\t", index=False)
    main_runs = pd.read_csv(os.path.join(os.path.dirname(OUT), "policy_runs.tsv.gz"), sep="\t")
    # The main configuration also produces these two policies on a fresh run.
    key = ["policy", "k", "B", "test", "rep"]
    extra = main_runs[main_runs.policy.isin(["lowdepth","invvar_gridsize"])]
    if len(extra):
        cols = ["taken","gain_sq_all","gain_sq_wexpr"]
        pd.testing.assert_frame_equal(extra.set_index(key)[cols].sort_index(), add.set_index(key)[cols].sort_index(),
                                      check_dtype=False, atol=1e-10, rtol=1e-8)
    runs = pd.concat([main_runs.drop(index=extra.index), add], ignore_index=True)
    if runs.duplicated(key).any() or len(runs) != 18600 or len(add) != 3600:
        raise ValueError("Incomplete or duplicated SG-NEx draw table for the published design")
    runs["fed"] = runs.taken >= 0.999 * 1.0 * runs.B

    # panel sizes, and the check against the committed main run
    sz = pd.DataFrame(sizes)
    pf = pd.read_csv(os.path.join(os.path.dirname(OUT), "panel_fed.tsv"), sep="\t")
    chk = sz[sz.policy == "voi_capacity"].merge(
        pf[pf.policy == "voi_capacity"][["test", "panel_size", "budget", "genes_on_panel"]].rename(
            columns={"panel_size": "k", "budget": "B", "genes_on_panel": "committed"}), on=["test", "k", "B"])
    ok = bool(np.allclose(chk.genes_on_panel, chk.committed))
    szs = sz.groupby(["policy", "k", "B"]).genes_on_panel.agg(["mean", "min", "max"]).reset_index()
    szs["grid_sizes_match_committed_run"] = ok
    szs.to_csv(os.path.join(OUT, "panel_sizes.tsv"), sep="\t", index=False, float_format="%.6g")

    # mean gain per setting over the six tests (each test: mean over its replicates)
    per_test = runs.groupby(["test", "line", "policy", "k", "B"]).agg(
        gain_sq_all=("gain_sq_all", "mean"), gain_sq_wexpr=("gain_sq_wexpr", "mean"), fed=("fed", "all")).reset_index()
    bs = []
    for (pol, k, B), d in per_test.groupby(["policy", "k", "B"]):
        r = dict(policy=pol, k=k, B=B, tests=len(d), fed_all=bool(d.fed.all()))
        for col in ("gain_sq_all", "gain_sq_wexpr"):
            m, lo, hi = tci(d[col])
            r[col + "_e3"], r[col + "_lo_e3"], r[col + "_hi_e3"] = 1e3 * m, 1e3 * lo, 1e3 * hi
        bs.append(r)
    pd.DataFrame(bs).to_csv(os.path.join(OUT, "by_setting.tsv"), sep="\t", index=False, float_format="%.6g")

    # paired differences, same test and replicate
    piv = {c: runs.pivot_table(index=["test", "rep"], columns=["policy", "k", "B"], values=c)
           for c in ("gain_sq_all", "gain_sq_wexpr")}
    line_of = runs.drop_duplicates("test").set_index("test").line
    pr, bl = [], []
    for pa, pb in PAIRS:
        for k in (50, 200, 500):
            for B in sorted(runs.B.unique()):
                for col in ("gain_sq_all", "gain_sq_wexpr"):
                    P = piv[col]
                    ka, kb = (pa, 0 if pa == "none" else k, B), (pb, 0 if pb == "none" else k, B)
                    if ka not in P.columns or kb not in P.columns:
                        continue
                    diff = (P[ka] - P[kb]).dropna()
                    tm = diff.groupby(level=0).mean()
                    fed = bool(per_test[(per_test.policy.isin([pa, pb])) & (per_test.k.isin([k, 0])) &
                                        (per_test.B == B)].fed.all())
                    m, lo, hi = tci(tm.values)
                    pr.append(dict(scope="across_tests", a=pa, b=pb, k=k, B=B, metric=col, diff_e3=1e3 * m,
                                   lo_e3=1e3 * lo, hi_e3=1e3 * hi, n=len(tm), fed=fed, wins=int((tm > 0).sum())))
                    lm = tm.groupby(line_of.reindex(tm.index).values).mean()
                    for ln, v in lm.items():
                        pr.append(dict(scope=ln, a=pa, b=pb, k=k, B=B, metric=col, diff_e3=1e3 * v,
                                       n=int((line_of.reindex(tm.index) == ln).sum()), fed=fed))
                    loo = [lm.drop(ln).mean() for ln in lm.index]
                    bl.append(dict(a=pa, b=pb, k=k, B=B, metric=col, fed=fed,
                                   **{f"{ln}_e3": 1e3 * v for ln, v in lm.items()},
                                   equal_line_weight_e3=1e3 * lm.mean(), test_weight_e3=1e3 * tm.mean(),
                                   loo_min_e3=1e3 * min(loo), loo_max_e3=1e3 * max(loo),
                                   lines_positive=int((lm > 0).sum())))
    pd.DataFrame(pr).to_csv(os.path.join(OUT, "paired.tsv"), sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(bl).to_csv(os.path.join(OUT, "by_line.tsv"), sep="\t", index=False, float_format="%.6g")
    print("added rows", len(add), "grid sizes match committed run:", ok)


if __name__ == "__main__":
    main()
