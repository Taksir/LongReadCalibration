"""Figures for results/sgnex from policy_summary.tsv (one script per figure group)."""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.environ.get("SGNEX_OUT", os.path.join(ROOT, "results", "sgnex"))  # same default as sgnex.analyze

COL = {"voi_capacity": "#1b6ca8", "voi_first": "#6fa8d6", "invvar": "#7a9e3a", "oracle": "#222222", "K": "#c4572a",
       "K_expr50": "#e39a2d", "expr": "#8c6bb1", "uniform": "#999999", "none": "#444444"}
LAB = {"voi_capacity": "value of information (capacity grid)", "voi_first": "value of information (first read)",
       "invvar": "short-read posterior variance", "oracle": "oracle (truth known)", "K": "K-value",
       "K_expr50": "K-value, top half by expression", "expr": "expression", "uniform": "random panel",
       "none": "no panel"}


def gain_vs_budget():
    S = pd.read_csv(os.path.join(OUT, "policy_summary.tsv"), sep="\t")
    ks = [k for k in sorted(S.k.unique()) if k > 0]
    fig, axes = plt.subplots(1, len(ks), figsize=(4.4 * len(ks), 4.2), sharey=True)
    for ax, k in zip(np.atleast_1d(axes), ks):
        for pol in ["none", "uniform", "K", "K_expr50", "expr", "voi_first", "invvar", "voi_capacity", "oracle"]:
            d = S[(S.policy == pol) & (S.k.isin([k, 0]))]
            if d.empty:
                continue
            g = d.groupby("B").agg(gain=("gain_sq_all", "mean"), fed=("fed_share", "min")).reset_index()
            ax.plot(g.B, g.gain, "-", color=COL[pol], lw=1.6, label=LAB[pol], zorder=3)
            unfed = g[g.fed < 0.999]
            ax.plot(unfed.B, unfed.gain, "o", mfc="white", mec=COL[pol], ms=5, zorder=4)
            fed = g[g.fed >= 0.999]
            ax.plot(fed.B, fed.gain, "o", color=COL[pol], ms=5, zorder=4)
        ax.set_xscale("log")
        ax.set_title(f"panel of {k} genes")
        ax.set_xlabel("long-read budget (reads)")
        ax.grid(alpha=0.25)
    np.atleast_1d(axes)[0].set_ylabel("gain in squared usage error per gene\n(short-only minus with long reads)")
    h, l = np.atleast_1d(axes)[-1].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    os.makedirs(os.path.join(OUT, "figures"), exist_ok=True)
    fig.savefig(os.path.join(OUT, "figures", "gain_vs_budget.png"), dpi=200)


if __name__ == "__main__":
    gain_vs_budget()
