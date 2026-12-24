"""Figure: predicted (Fisher form) against simulated reduction of squared error for 100 long reads, per gene.

  python sim/fig_model_check.py --in results/sim/model_check.tsv --out results/sim/figures/model_check.png
Source file: results/sim/model_check.tsv (sim/model_check.py). Colour: inside or outside the regime sd/theta < 0.2.
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = pd.read_csv(a.inp, sep="\t")
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.8), dpi=150)
    for a_, n in zip(ax, (10, 100, 1000)):
        x, y = d[f"gain{n}_pred"], d[f"gain{n}_sim"]
        ins = d.sdr < 0.2
        a_.scatter(x[~ins], np.clip(y[~ins], 1e-9, None), s=4, color="#0072B2", alpha=0.4, label="outside regime")
        a_.scatter(x[ins], np.clip(y[ins], 1e-9, None), s=6, color="#D55E00", alpha=0.7, label="inside regime (sd/theta<0.2)")
        lim = [1e-7, 2]
        a_.plot(lim, lim, "k-", lw=0.5)
        a_.set_xscale("log")
        a_.set_yscale("log")
        a_.set_xlim(lim)
        a_.set_ylim(lim)
        a_.set_xlabel("predicted reduction (Fisher form)", fontsize=8)
        a_.set_title(f"{n} long reads", fontsize=8)
        a_.tick_params(labelsize=6)
    ax[0].set_ylabel("simulated reduction of mean squared error\n(100 replicates; values <= 0 plotted at 1e-9)", fontsize=7)
    ax[0].legend(fontsize=6, frameon=False)
    fig.tight_layout()
    fig.savefig(a.out)


if __name__ == "__main__":
    main()
