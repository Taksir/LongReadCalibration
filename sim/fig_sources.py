"""Figure: where the error reduction of voi_capacity over K_expr50 comes from (main variant, squared usage error).

  python sim/fig_sources.py --in results/sim/main/gain_by_stratum.tsv --out results/sim/figures/gain_sources_main.png
Source file: results/sim/main/gain_by_stratum.tsv. Bars show total reduction (mean error over all genes, K_expr50 minus
voi_capacity) split by gene group; groups inside one panel do not overlap.
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

PANELS = [
    ("by depth (short reads of the gene)", ["depth_tercile=0", "depth_tercile=1", "depth_tercile=2"],
     ["lowest third", "middle third", "highest third"], ["#D55E00", "#E69F00", "#56B4E9"]),
    ("by gene type", ["stratum=grid", "stratum=rankdef_ours", "stratum=rankdef_code_only"],
     ["ordinary", "rank deficient (our matrix)", "rank deficient (miniQuant code only)"], ["#999999", "#CC79A7", "#009E73"]),
    ("by panel membership", ["in_voi_panel_only", "in_K_expr50_panel_only", "in_both_panels", "in_neither_panel"],
     ["VoI panel only", "K+filter panel only", "both", "neither"], ["#D55E00", "#0072B2", "#999999", "#DDDDDD"]),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = pd.read_csv(a.inp, sep="\t")
    sc = sorted(d[["budget", "panel_size"]].drop_duplicates().itertuples(index=False))
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6), dpi=150, sharey=True)
    for a_, (title, groups, labels, cols) in zip(ax, PANELS):
        bottoms_pos = np.zeros(len(sc))
        bottoms_neg = np.zeros(len(sc))
        for g, lab, c in zip(groups, labels, cols):
            v = np.array([d[(d.budget == b) & (d.panel_size == k) & (d.group == g)].total_reduction.iloc[0]
                          for b, k in sc])
            pos, neg = np.clip(v, 0, None), np.clip(v, None, 0)
            a_.bar(range(len(sc)), pos, bottom=bottoms_pos, color=c, label=lab, width=0.8)
            a_.bar(range(len(sc)), neg, bottom=bottoms_neg, color=c, width=0.8)
            bottoms_pos += pos
            bottoms_neg += neg
        a_.set_xticks(range(len(sc)))
        a_.set_xticklabels([f"B={b}\nk={k}" for b, k in sc], fontsize=5, rotation=90)
        a_.set_title(title, fontsize=8)
        a_.axhline(0, color="k", lw=0.5)
        a_.legend(fontsize=6, frameon=False)
        a_.tick_params(labelsize=6)
    ax[0].set_ylabel("reduction of mean squared usage error\n(K_expr50 minus voi_capacity)", fontsize=7)
    fig.tight_layout()
    fig.savefig(a.out)


if __name__ == "__main__":
    main()
