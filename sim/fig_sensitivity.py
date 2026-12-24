"""Figure: relative reduction of squared usage error of voi_capacity against K_expr50 (and against none), by variant.

  python sim/fig_sensitivity.py --root results/sim --out results/sim/figures/sensitivity.png
Source files: results/sim/<variant>/paired.tsv for main and every variant in sim/config.json.
"""
import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    variants = ["main"] + list(json.load(open(os.path.join(ROOT, "sim", "config.json")))["variants"])
    rows = []
    for v in variants:
        f = os.path.join(a.root, v, "paired.tsv")
        if os.path.exists(f):
            rows.append(pd.read_csv(f, sep="\t"))
    d = pd.concat(rows)
    d = d[(d.policy == "voi_capacity") & (d.measure == "sq")]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), dpi=150, sharey=True)
    for a_, vs, title in zip(ax, ["K_expr50", "none"], ["against K + expression filter", "against no panel"]):
        s = d[d.versus == vs]
        for i, v in enumerate([x for x in variants if x in set(s.variant)]):
            sv = s[s.variant == v]
            a_.scatter([i] * len(sv), 100 * sv.rel_reduction, s=14, color="#D55E00" if v == "main" else "#0072B2", alpha=0.8)
        a_.set_xticks(range(len([x for x in variants if x in set(s.variant)])))
        a_.set_xticklabels([x for x in variants if x in set(s.variant)], rotation=70, ha="right", fontsize=7)
        a_.axhline(0, color="k", lw=0.5)
        a_.set_title(title + " (one point per panel size and budget)", fontsize=8)
    ax[0].set_ylabel("reduction of mean squared usage error, %", fontsize=8)
    fig.tight_layout()
    fig.savefig(a.out)


if __name__ == "__main__":
    main()
