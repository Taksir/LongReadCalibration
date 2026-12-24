"""Figure: relative regret of the stopping rules by cost level, one panel per panel size.

  python sim/fig_stopping.py --root results/stopping --out results/stopping/figures/regret.png
Source file: results/stopping/regret_by_rule.tsv. Fisher regret (left column) is (F(N_hat) - F(N*)) / F(N*) at the true
Fisher curves; realised regret (right column) is the realised loss relative to the realised loss at the Fisher-oracle stop.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

COL = {"batch_fisher": "#0072B2", "derivative_hybrid": "#009E73", "plan_from_pilot": "#D55E00",
       "fixed_best_loo": "#7F7F7F", "fisher_oracle_grid": "#000000"}
LAB = {"batch_fisher": "batch rule (Fisher plug-in)", "derivative_hybrid": "derivative rule, exact one-read value in low-depth genes",
       "plan_from_pilot": "planned from pilot", "fixed_best_loo": "best fixed depth (other replicates)",
       "fisher_oracle_grid": "oracle stop on the batch grid"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = pd.read_csv(os.path.join(a.root, "regret_by_rule.tsv"), sep="\t")
    ks = sorted(d.k.unique())
    fig, ax = plt.subplots(2, len(ks), figsize=(4 * len(ks), 6.4), dpi=150, sharex=True)
    for j, k in enumerate(ks):
        for i, (col, ylab) in enumerate((("fisher_rel", "Fisher regret, relative"), ("real_rel_vs_oracle", "realised loss against oracle stop"))):
            for rule in COL:
                s = d[(d.k == k) & (d.rule == rule)].sort_values("target")
                if not len(s):
                    continue
                lo, hi = (s[col + "_lo"], s[col + "_hi"]) if col + "_lo" in s and s[col + "_lo"].notna().any() else (None, None)
                ax[i, j].plot(s.target, s[col + "_mean"], "-o", ms=3, lw=1, color=COL[rule], label=LAB[rule])
                if lo is not None:
                    ax[i, j].fill_between(s.target, lo, hi, color=COL[rule], alpha=0.15, lw=0)
            ax[i, j].set_xscale("log")
            if i == 0:
                ax[i, j].set_yscale("symlog", linthresh=1e-3)
                ax[i, j].set_title(f"panel of {k} genes", fontsize=9)
            ax[i, j].axhline(0, color="k", lw=0.4)
            ax[i, j].set_ylabel(ylab, fontsize=8)
            ax[i, j].tick_params(labelsize=7)
        ax[1, j].set_xlabel("cost level: oracle stop in reads per panel gene (nominal)", fontsize=8)
    ax[0, 0].legend(fontsize=6, frameon=False)
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    fig.savefig(a.out)


if __name__ == "__main__":
    main()
