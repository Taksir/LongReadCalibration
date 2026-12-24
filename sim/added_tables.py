"""Tables for the two baselines added on 2026-12-11 (low depth first, variance ranking at the grid size).

  python sim/added_tables.py --runs WORK/simrun --out results/sim/added

WORK/simrun/<variant>/rep_*.pkl come from
  python sim/run_sim.py --variant <variant> --only none,K,K_expr50,invvar,voi_first,voi_capacity,lowdepth,invvar_gridsize
Seeds do not depend on --only, so the arms that were in the first run are reproduced; reproduced.tsv compares them
with results/sim/<variant>/scenarios.tsv. Writes, in OUT:
  reproduced.tsv     largest relative difference between the rerun and the stored scenario means, per variant
  scenarios.tsv      mean squared usage error per arm in five metric versions (equal, depth0..2, exprw) and popw
  paired.tsv         relative reduction (1 - error of p / error of q) per replicate, t interval, for the added pairs
  panel_sizes.tsv    realised panel size of the grid (voi_capacity) and of invvar_gridsize (same size by construction)
"""
import argparse
import glob
import os
import pickle
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "sim"))
from analyze import ci  # noqa: E402

PAIRS = [("voi_capacity", q) for q in ("lowdepth", "invvar_gridsize", "invvar", "K", "K_expr50", "none", "voi_first")]
PAIRS += [("invvar", "lowdepth"), ("invvar", "invvar_gridsize"), ("invvar", "none"), ("invvar", "K"),
          ("lowdepth", "none"), ("lowdepth", "K"), ("lowdepth", "K_expr50"), ("K", "none")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--variants", default="main,design_rep4,design_indep")
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "sim", "added"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tab = pd.read_csv(os.path.join(ROOT, "results", "sim", "universe.tsv"), sep="\t")
    G = len(tab)
    vers = {"equal": np.ones(G) / G, "exprw": tab.nS_rep3.values / tab.nS_rep3.values.sum(),
            "popw": tab.pop_weight.values / tab.pop_weight.values.sum()}
    for e in range(3):
        m = (tab.ebin == e).values
        vers[f"depth{e}"] = m / m.sum()
    VN = list(vers)
    WM = np.array([vers[v] for v in VN])
    rep_rows, sc_rows, pr_rows, ps_rows = [], [], [], []
    for var in a.variants.split(","):
        fs = sorted(glob.glob(os.path.join(a.runs, var, "rep_*.pkl")))
        reps = [pickle.load(open(f, "rb")) for f in fs]
        keys = [k for k in reps[0]["err_sq"] if k != "short"]
        stored = pd.read_csv(os.path.join(ROOT, "results", "sim", var, "scenarios.tsv"), sep="\t")
        stored = stored[stored.measure == "sq"].set_index(["policy", "panel_size", "budget"])["mean_all"]
        diffs = []
        for k in keys:
            if k in stored.index:
                diffs.append(abs(np.mean([r["err_sq"][k].mean() for r in reps]) / stored[k] - 1))
        rep_rows.append(dict(variant=var, n_reps=len(reps), arms_compared=len(diffs), max_rel_diff=max(diffs)))
        pv = {k: np.array([WM @ r["err_sq"][k] for r in reps]) for k in keys}
        for k in keys:
            for j, vn in enumerate(VN):
                m, lo, hi = ci(pv[k][:, j])
                sc_rows.append(dict(variant=var, policy=k[0], panel_size=k[1], budget=k[2], metric=vn, mean=m,
                                    lo=lo, hi=hi, n_reps=len(reps)))
        for (k, B) in sorted({(kk[1], kk[2]) for kk in keys if kk[1] > 0}):
            for p, q in PAIRS:
                kp = (p, k, B) if p != "none" else (p, 0, B)
                kq = (q, k, B) if q != "none" else (q, 0, B)
                if kp not in pv or kq not in pv:
                    continue
                for j, vn in enumerate(VN):
                    rel = 1 - pv[kp][:, j] / pv[kq][:, j]
                    m, lo, hi = ci(rel)
                    pr_rows.append(dict(variant=var, policy=p, versus=q, panel_size=k, budget=B, metric=vn,
                                        n_reps=len(reps), rel_reduction=m, rel_lo=lo, rel_hi=hi))
            for p in ("voi_capacity", "invvar_gridsize"):
                if (p, k, B) in keys:
                    s = np.array([len(r["panel"][(p, k, B)]) for r in reps])
                    ps_rows.append(dict(variant=var, policy=p, panel_size=k, budget=B, mean_size=s.mean(),
                                        min_size=int(s.min()), max_size=int(s.max())))
    pd.DataFrame(rep_rows).to_csv(os.path.join(a.out, "reproduced.tsv"), sep="\t", index=False, float_format="%.3g")
    pd.DataFrame(sc_rows).to_csv(os.path.join(a.out, "scenarios.tsv"), sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(pr_rows).to_csv(os.path.join(a.out, "paired.tsv"), sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(ps_rows).to_csv(os.path.join(a.out, "panel_sizes.tsv"), sep="\t", index=False, float_format="%.4g")
    print(pd.DataFrame(rep_rows).to_string())


if __name__ == "__main__":
    main()
