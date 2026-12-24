"""Figure: mean squared error of usage per policy, by budget (rows) and panel size (columns). Main variant.

  python sim/fig_policies.py --scenarios results/sim/main/scenarios.tsv --out results/sim/figures/policies_main.png
Source files: results/sim/main/scenarios.tsv.
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ORDER = ["uniform", "K", "K_expr50", "expr", "invvar", "voi_first", "voi_capacity", "voi_capacity_mc", "oracle",
         "oracle_mc"]
LABEL = {"uniform": "uniform", "K": "K", "K_expr50": "K + expr. filter", "expr": "expression", "invvar": "inferential\nvariance",
         "voi_first": "VoI first read", "voi_capacity": "VoI capacity", "voi_capacity_mc": "VoI capacity\n(simulated)",
         "oracle": "oracle", "oracle_mc": "oracle\n(simulated)"}
COL = {"uniform": "#999999", "K": "#0072B2", "K_expr50": "#56B4E9", "expr": "#CC79A7", "invvar": "#E69F00",
       "voi_first": "#009E73", "voi_capacity": "#D55E00", "voi_capacity_mc": "#F0A070", "oracle": "#000000",
       "oracle_mc": "#555555"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenarios", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--measure", default="sq")
    a = ap.parse_args()
    d = pd.read_csv(a.scenarios, sep="\t")
    d = d[d.measure == a.measure]
    Bs = sorted(d.budget.unique())
    Ks = sorted(k for k in d.panel_size.unique() if k > 0)
    fig, ax = plt.subplots(len(Bs), len(Ks), figsize=(4.2 * len(Ks), 3.0 * len(Bs)), sharex=True, dpi=150)
    ax = np.atleast_2d(ax)
    for i, B in enumerate(Bs):
        for j, k in enumerate(Ks):
            a_ = ax[i, j]
            s = d[(d.budget == B) & (d.panel_size == k)]
            x = 0
            for p in ORDER:
                r = s[s.policy == p]
                if len(r) == 0:
                    continue
                r = r.iloc[0]
                a_.errorbar(x, r.mean_all, yerr=[[r.mean_all - r.lo_all], [r.hi_all - r.mean_all]], fmt="o", color=COL[p],
                            capsize=2, ms=4)
                x += 1
            none = d[(d.budget == B) & (d.policy == "none")].iloc[0]
            free = d[(d.budget == B) & (d.policy == "oracle_free")]
            a_.axhline(none.mean_all, color="#999999", ls="--", lw=0.8)
            a_.axhline(none.short_only_all, color="#999999", ls=":", lw=0.8)
            if len(free):
                a_.axhline(free.iloc[0].mean_all, color="#000000", ls="-.", lw=0.8)
            a_.set_title(f"{B} long reads, panel {k} genes", fontsize=8)
            a_.tick_params(labelsize=7)
            present = [p for p in ORDER if len(s[s.policy == p])]
            a_.set_xticks(range(len(present)))
            a_.set_xticklabels([LABEL[p] for p in present], rotation=60, ha="right", fontsize=6)
            if j == 0:
                a_.set_ylabel("mean squared error of usage", fontsize=8)
    fig.text(0.99, 0.01, "dotted: short reads only; dashed: no panel; dash-dot: free allocation (no capture limit)",
             ha="right", fontsize=6)
    fig.tight_layout()
    fig.savefig(a.out)


if __name__ == "__main__":
    main()
