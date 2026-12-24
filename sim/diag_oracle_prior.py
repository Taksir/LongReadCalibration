"""Post hoc diagnostic (not in the pre-registered config): why is the Fisher-form 'oracle' (true usage and depth) worse
than voi_capacity (estimated usage and depth)? Hypothesis: the Dirichlet prior curvature a/theta^2 evaluated at the true
usage (floor-level isoforms, theta = 1e-3) makes the design think such isoforms are known.

  python sim/diag_oracle_prior.py --universe DIR/universe.pkl --out results/sim/diag_oracle_prior.tsv

Replicates 0..R-1 with the main seeds, budget 50 reads per gene, panel 200. Oracle variants differ only in the usage at
which the prior curvature is evaluated: truth (as in main), uniform, truth with floor 0.02.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import run_sim as R  # noqa: E402
from voilr import policies as P  # noqa: E402
from voilr.design import gene_design  # noqa: E402


def build(prior_mode, a):
    cs, ms, R0, d1 = [], [], [], []
    for g in R.UNI:
        th = g["theta"]
        pt = {"truth": th, "uniform": np.full(len(th), 1.0 / len(th)), "floor02": np.maximum(th, 0.02)}[prior_mode]
        d = gene_design(g["A"], g["eff"], g["Bd"], th, g["nS"], a, prior_theta=pt)
        cs.append(d["c"]); ms.append(d["m"]); R0.append(d["R0"]); d1.append(d["delta1"])
    C, M = P.pack_curves(cs, ms)
    return P.Design(K=R.META["K"], rho=R.META["rho_true"], cap=R.META["cap_true"], R0=np.array(R0), c=C, m=M,
                    delta1=np.array(d1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--universe", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--reps", type=int, default=8)
    a = ap.parse_args()
    cfg = R.load_config("main")
    cfg["policies"] = ["oracle"]
    cfg["budgets_per_gene"] = [50]
    cfg["panel_sizes"] = [200]
    R.init(a.universe, cfg)
    rows = []
    for mode in ("truth", "uniform", "floor02"):
        R._ORACLE.clear()
        R._ORACLE["oracle"] = build(mode, cfg["prior_a"])
        errs = [R.run_rep(r) for r in range(a.reps)]
        for key in errs[0]["err_sq"]:
            if key[0] == "oracle":
                v = np.array([e["err_sq"][key].mean() for e in errs])
                rows.append(dict(prior_curvature_at=mode, reps=a.reps, mean_sq=v.mean(), se=v.std(ddof=1) / np.sqrt(len(v))))
                print(mode, v.mean(), flush=True)
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
