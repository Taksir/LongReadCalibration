"""How far is the cardinality-limited capacity-grid panel (policies.voi_capacity) from brute force?

  python sim/cardinality_check.py --universe DIR/universe.pkl --out results/sim/cardinality_check.tsv

Small instances: m real genes of the universe (design at the true usage and depth, Fisher-form curves), panel limit k,
on-target budget B. The exact optimum of G(S) = sum_{g in S} h_g(B / W(S)) over all sets with |S| <= k is found by
enumeration. Compared: voi_capacity without and with local search, plain forward greedy (S4.8), and top-k by the
capture index at the capacity of the whole gene set.
"""
import argparse
import itertools
import json
import os
import pickle
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from voilr import policies as P  # noqa: E402
from voilr.design import combine_long, gene_design  # noqa: E402


def forward_greedy(d, k, B):
    S = []
    best = 0.0
    while len(S) < k:
        cand = [g for g in range(d.G) if g not in S]
        vals = [P.panel_gain(d, np.array(S + [g]), B) for g in cand]
        i = int(np.argmax(vals))
        if vals[i] <= best:
            break
        best = vals[i]
        S.append(cand[i])
    return np.array(S, int)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--universe", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    cfg = json.load(open(os.path.join(ROOT, "sim", "config.json")))
    raw = pickle.load(open(a.universe, "rb"))
    prior, ff = cfg["prior_a"], cfg["long_reads"]["full_length_share"]
    des = []
    for u in raw:
        des.append(gene_design(u["A"], u["eff"], combine_long(u["Bf"], u["Bt"], ff), u["theta_rep3"], u["nS_rep3"], prior))
    mol = np.array([u["mol_rep3"] for u in raw])
    rho = mol / mol.sum()
    rng = np.random.default_rng(cfg["seeds"]["policy"] + 5)
    rows = []
    m = 12
    for inst in range(150):
        idx = rng.choice(len(raw), m, replace=False)
        C, M = P.pack_curves([des[i]["c"] for i in idx], [des[i]["m"] for i in idx])
        r = rho[idx] / rho[idx].sum()
        d = P.Design(K=np.ones(m), rho=r, cap=np.ones(m), R0=C.sum(1), c=C, m=M, delta1=(C * M).sum(1))
        for k in (3, 5, 8):
            # budget in reads per gene of the small world: 10, 50, 250
            for bpg in (10, 50, 250):
                B = bpg * m * 0.8
                best = 0.0
                for rr in range(1, k + 1):
                    for S in itertools.combinations(range(m), rr):
                        best = max(best, P.panel_gain(d, np.array(S), B))
                S0 = P.voi_capacity(d, k, B, polish=False)
                S1 = P.voi_capacity(d, k, B, polish=True)
                Sg = forward_greedy(d, k, B)
                Si = np.argsort(-(d.R0 - d.risk(B / d.w.sum() * d.w)) / d.w)[:k]
                rows.append(dict(instance=inst, genes=m, k=k, reads_per_gene=bpg, optimum=best,
                                 grid_no_polish=P.panel_gain(d, S0, B) / best,
                                 grid_polish=P.panel_gain(d, S1, B) / best,
                                 forward_greedy=P.panel_gain(d, Sg, B) / best,
                                 top_k_index=P.panel_gain(d, Si, B) / best))
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)
    df = pd.DataFrame(rows)
    print(df[["grid_no_polish", "grid_polish", "forward_greedy", "top_k_index"]].describe().T[["mean", "min", "50%"]])


if __name__ == "__main__":
    main()
