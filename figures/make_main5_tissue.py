"""Main figure 5: short-read usage of GTEx samples calibrated with other donors.
(a) error of each sample against its own nanopore cDNA, (b) share of the error removed by the tissue of the calibration samples,
(c) error by the weight of the short-read change, (d) error by the number of calibration donors.
Inputs: results/heldout/gtex_error.tsv, gtex_tissue.tsv, gtex_weight.tsv, gtex_number.tsv."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
import figstyle as S

S.setup()
TISSUES = {"Brain - Cerebellar Hemisphere": "Cerebellar hemisphere", "Brain - Frontal Cortex (BA9)": "Frontal cortex",
           "Brain - Putamen (basal ganglia)": "Putamen", "Heart - Atrial Appendage": "Atrial appendage",
           "Heart - Left Ventricle": "Left ventricle", "Muscle - Skeletal": "Skeletal muscle", "Liver": "Liver", "Lung": "Lung",
           "Cells - Cultured fibroblasts": "Fibroblasts"}
GREY = "#8a8a8a"
err, pair = S.heldout("gtex_error"), S.heldout("gtex_tissue")
same = err[err.source == "same"]
assert set(same.tissue) == set(TISSUES)

fig = plt.figure(figsize=(S.W2, 13.6 * S.CM))
gs = fig.add_gridspec(2, 1, height_ratios=[1.45, 1], hspace=0.62)
top, low = gs[0].subgridspec(1, 2, wspace=0.06, width_ratios=[1, 1.06]), gs[1].subgridspec(1, 2, wspace=0.28)

# a: one symbol per sample
ax = fig.add_subplot(top[0])
for i, t in enumerate(TISSUES):
    q = same[same.tissue == t]
    for kind, col, mk, dy in (("short", S.BLUE, "s", 0), ("calibrated", S.LEARNED, "o", -0.17), ("copied", GREY, "D", 0.2)):
        ax.scatter(q[f"error_{kind}"], [i + dy] * len(q), s=13 if kind != "copied" else 10, marker=mk, facecolor="white" if kind == "copied" else col,
                   edgecolor=col, linewidths=0.8, alpha=0.85, zorder=3)
ax.set_xscale("log"); ax.set_xlim(0.0016, 0.5)
ax.set_xticks([0.003, 0.01, 0.03, 0.1, 0.3], ["0.003", "0.01", "0.03", "0.1", "0.3"]); ax.minorticks_off()
ax.set_yticks(range(len(TISSUES)), list(TISSUES.values())); ax.tick_params(axis="y", length=0)
ax.set_ylim(len(TISSUES) - 0.5, -0.5)
ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_xlabel("Error against nanopore cDNA")
for col, mk, face, lab in ((S.LEARNED, "o", S.LEARNED, "RSEM, calibrated"), (GREY, "D", "white", "Copied usage"), (S.BLUE, "s", S.BLUE, "RSEM")):
    ax.scatter([], [], s=13, marker=mk, facecolor=face, edgecolor=col, linewidths=0.8, label=lab)
ax.legend(loc="lower center", bbox_to_anchor=(0.42, 1.0), ncol=3, fontsize=6.8, handletextpad=0.1, columnspacing=0.9, borderaxespad=0.1)
ax.text(-0.42, 1.03, "a", transform=ax.transAxes, fontsize=9, fontweight="bold")

# b: tissue of the scored samples in rows, tissue of the calibration samples in columns
ax = fig.add_subplot(top[1])
z = np.array([[(lambda r: 1 - r.error_calibrated / r.error_short)(pair[(pair.tissue == t) & (pair.source == ("same" if t == u else u))].iloc[0])
               for u in TISSUES] for t in TISSUES]) * 100
lo, hi = 84, 100
ax.imshow(z, cmap=LinearSegmentedColormap.from_list("share", ["#f6edf2", "#d9a9c1", S.LEARNED]), vmin=lo, vmax=hi, aspect="auto")
for i in range(len(TISSUES)):
    for j in range(len(TISSUES)):
        ax.text(j, i, f"{z[i, j]:.0f}", ha="center", va="center", fontsize=6.6, color="white" if z[i, j] > 94.5 else S.INK, fontweight="bold" if i == j else "normal")
for k in range(len(TISSUES) + 1):
    ax.axhline(k - 0.5, color="white", lw=0.8); ax.axvline(k - 0.5, color="white", lw=0.8)
ax.set_yticks([]); ax.set_xticks(range(len(TISSUES)), list(TISSUES.values()), rotation=40, ha="right", rotation_mode="anchor", fontsize=6.8)
ax.tick_params(length=0)
for sp in ax.spines.values():
    sp.set_visible(False)
ax.set_title("Error removed (%), by calibration tissue", fontsize=7.6, pad=5)
ax.text(0, 1.03, "b", transform=ax.transAxes, fontsize=9, fontweight="bold")

# c: weight of the short-read change
ax = fig.add_subplot(low[0])
w = S.heldout("gtex_weight")
w = w[w["sample"].isin(same["sample"])].groupby(["source", "weight"]).error.mean()
for src, lab, col, mk, ls in (("other", "All other tissues", S.INK, "^", (0, (4, 2))), ("same", "Same tissue", S.LEARNED, "o", "-")):
    ax.plot(w[src].index, w[src].values, color=col, marker=mk, ls=ls, ms=3.6)
    ax.text(0.5, w[src].loc[0.5] + 0.0011, lab, fontsize=7, ha="center", va="bottom", color=S.INK)
ax.set_xlim(-0.03, 1.03); ax.set_ylim(0, 0.023); ax.set_yticks([0, 0.01, 0.02])
ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0\ncopied usage", "0.25", "0.5\ncalibrated", "0.75", "1\nfull offset"])
ax.yaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_ylabel("Mean error"); ax.set_xlabel("Weight of the short-read change")
ax.text(-0.2, 1.04, "c", transform=ax.transAxes, fontsize=9, fontweight="bold")

# d: number of calibration donors of the same tissue; the mean ends where a tissue runs out of donors
ax = fig.add_subplot(low[1])
n = S.heldout("gtex_number").groupby(["tissue", "calibration_samples"]).error.mean().unstack(0)
for t in TISSUES:
    ax.plot(n.index, n[t], color=S.LEARNED, lw=0.6, alpha=0.45)
full = n.dropna()
ax.plot(full.index, full.mean(axis=1), color=S.LEARNED, marker="o", ms=4, lw=1.8)
ax.set_yscale("log"); ax.set_yticks([0.003, 0.01, 0.03, 0.1, 0.3], ["0.003", "0.01", "0.03", "0.1", "0.3"]); ax.minorticks_off()
ax.set_ylim(0.0025, 0.45); ax.set_xticks(range(int(n.index.max()) + 1))
ax.yaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_xlabel("Calibration donors of the same tissue"); ax.set_ylabel("Mean error")
ax.text(-0.2, 1.04, "d", transform=ax.transAxes, fontsize=9, fontweight="bold")
S.save(fig, "main5_tissue")
