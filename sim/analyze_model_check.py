"""Summarise results/sim/model_check.tsv: predicted (Fisher form) against simulated risk reduction, by regime.

  python sim/analyze_model_check.py --in results/sim/model_check.tsv --out results/sim/model_check_summary.tsv
Regime: max sd/theta < 0.2 at the gene's real depth ("inside"; the numerical checks), column sdr of the input.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = pd.read_csv(a.inp, sep="\t")
    grid = json.load(open(os.path.join(ROOT, "sim", "config.json")))["model_check"]["n_grid"]
    d["regime"] = np.where(d.sdr < 0.2, "inside (sd/theta<0.2)", "outside")
    d["rank_deficient"] = d.rank_A < d["T"]
    rows = []
    groups = [("all", np.ones(len(d), bool)), ("inside (sd/theta<0.2)", (d.sdr < 0.2).values),
              ("outside", (d.sdr >= 0.2).values), ("rank deficient", d.rank_deficient.values),
              ("full rank, outside", ((d.sdr >= 0.2) & ~d.rank_deficient).values)]
    for name, m in groups:
        s = d[m]
        if len(s) < 5:
            rows.append(dict(group=name, n_genes=len(s)))
            continue
        row = dict(group=name, n_genes=len(s), median_mse0_over_R0pred=float((s.mse0 / s.R0_pred).median()))
        for n in grid:
            g_p, g_s, se = s[f"gain{n}_pred"], s[f"gain{n}_sim"], s[f"gain{n}_sim_se"]
            ok = g_p > 0
            ratio = (g_s / g_p)[ok]
            row[f"n{n}_median_ratio_sim_over_pred"] = float(ratio.median())
            row[f"n{n}_q25"] = float(ratio.quantile(0.25))
            row[f"n{n}_q75"] = float(ratio.quantile(0.75))
            row[f"n{n}_share_within_1.5x"] = float(((ratio > 1 / 1.5) & (ratio < 1.5)).mean())
            row[f"n{n}_spearman"] = float(stats.spearmanr(g_p, g_s)[0])
            row[f"n{n}_total_sim_over_pred"] = float(g_s.sum() / g_p.sum())
            row[f"n{n}_share_sim_gain_not_positive"] = float((g_s <= 0).mean())
        rows.append(row)
    # top-set agreement: does the predicted ranking pick the genes that gain most in simulation?
    for n in grid:
        for top in (100, 500):
            p = set(d.sort_values(f"gain{n}_pred", ascending=False).gene_id.head(top))
            s = set(d.sort_values(f"gain{n}_sim", ascending=False).gene_id.head(top))
            rows.append(dict(group=f"top{top}_overlap_pred_vs_sim_n{n}", n_genes=len(d), value=len(p & s),
                             chance=top * top / len(d)))
    # ranking model values (prior precision 1 on tangent coordinates, first-read value voi1_expr) against simulation
    ph2 = pd.read_csv(os.path.join(ROOT, "results", "rankings", "ensembl91_k562rep3_expression.tsv.gz"), sep="\t",
                      usecols=["gene_id", "voi1_expr", "R0_expr", "sdr_expr"])
    m = d.merge(ph2, on="gene_id", how="inner").dropna(subset=["voi1_expr"])
    for name, mask in (("all", np.ones(len(m), bool)), ("inside (ranking sdr_expr<0.2)", (m.sdr_expr < 0.2).values),
                       ("outside", (m.sdr_expr >= 0.2).values)):
        t = m[mask]
        if len(t) > 5:
            rows.append(dict(group="ranking_voi1_expr_vs_sim_gain10: " + name, n_genes=len(t),
                             value=float(stats.spearmanr(t.voi1_expr, t.gain10_sim)[0]),
                             spearman_R0_expr_vs_mse0=float(stats.spearmanr(t.R0_expr, t.mse0)[0]),
                             spearman_main_pred_vs_sim_gain10=float(stats.spearmanr(t.gain10_pred, t.gain10_sim)[0])))
    # genes where the simulated gain far exceeds the prediction: do they have one dominant isoform?
    uni = pd.read_csv(os.path.join(ROOT, "results", "sim", "universe.tsv"), sep="\t", usecols=["gene_id", "max_theta"])
    mm = d.merge(uni, on="gene_id")
    bad = mm[(mm.gain100_sim > 1e-2) & (mm.gain100_pred < 1e-4)]
    rows.append(dict(group="mismatch genes (gain100_sim>0.01 and gain100_pred<1e-4)", n_genes=len(bad),
                     value=int((bad.max_theta >= 0.99).sum()), chance=float((mm.max_theta >= 0.99).mean() * len(bad))))
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)
    print(pd.DataFrame(rows).iloc[:5].T.to_string())


if __name__ == "__main__":
    main()
