"""Main figure 3: transcript features and predicted proteins behind the offset between short and long reads.
(a) shift of usage from short to long reads for five isoform classes, (b) difference in the usage-weighted mean length,
(c) share of protein-coding genes whose main isoforms have different predicted products.
Inputs: results/heldout/biology_features.tsv, biology_product.tsv, biology_library.tsv."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
import figstyle as S

S.setup()
feat, prod, lib = S.heldout("biology_features"), S.heldout("biology_product"), S.heldout("biology_library")
STUDIES = ["SG-NEx", "LongBench", "GTEx"]
# long-read type -> group; blue is kept for short reads (c), so nanopore cDNA is dark here
KIND = {"direct_cDNA": "cDNA", "ONT_cDNA": "cDNA", "nanopore_cDNA": "cDNA", "direct_RNA": "RNA", "ONT_direct_RNA": "RNA", "PacBio": "PacBio"}
LOOK = {"cDNA": (S.INK, "s", "nanopore cDNA"), "RNA": ("#009E73", "D", "direct RNA"), "PacBio": ("#CC79A7", "v", "PacBio")}
GREY = "#8a8a8a"
CLASSES = [("coding", "Protein coding"), ("retained_intron", "Retained intron"), ("lacks_3prime", "Without a 3\u2032 part"),
           ("lacks_5prime", "Without a 5\u2032 part"), ("nmd", "Marked for decay (NMD)")]
assert set(feat.truth) == set(KIND) and len(prod) == 44


def cells(ax, q, y, scale):
    """One mark per comparison, spread within the row; open marks have an interval that includes zero."""
    q = q.assign(kind=q.truth.map(KIND)).sort_values(["kind", "cell"])
    off = {"cDNA": -0.24, "RNA": 0.0, "PacBio": 0.24}
    for k, g in q.groupby("kind"):
        col, mk, _ = LOOK[k]
        only = q.kind.nunique() == 1
        yy = y + (0 if only else off[k]) + np.linspace(-0.09, 0.09, len(g)) * (2 if only else 1)
        ax.hlines(yy, scale(g.ci_lo), scale(g.ci_hi), color=col, lw=0.6, alpha=0.6, zorder=2)
        sure = ((g.ci_lo > 0) | (g.ci_hi < 0)).to_numpy()
        ax.scatter(scale(g["shift"]), yy, s=11, marker=mk, facecolor=np.where(sure, col, "white"), edgecolor=col, linewidths=0.6, zorder=3)


fig = plt.figure(figsize=(S.W2, 11.6 * S.CM))
gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1], wspace=0.60)
right = gs[1].subgridspec(2, 1, height_ratios=[1, 2.9], hspace=0.62)

# a: five classes, one row per study
ax = fig.add_subplot(gs[0])
ticks, names, y = [], [], 0.0
for code, lab in CLASSES:
    ax.text(-0.30, y - 0.1, lab, transform=ax.get_yaxis_transform(), fontsize=7.4, fontweight="bold", va="center", ha="left", color=S.INK)
    for st in STUDIES:
        y += 0.92
        cells(ax, feat[(feat.feature == code) & (feat.study == st)], y, lambda v: v)
        ticks.append(y); names.append(st)
    y += 1.25
ax.axvline(0, color=S.INK, lw=0.7)
ax.set_yticks(ticks, names, fontsize=6.8, color=S.MUTED); ax.tick_params(axis="y", length=0)
ax.set_ylim(y - 0.45, -0.55); ax.set_xlim(-0.14, 0.23); ax.set_xticks([-0.1, 0, 0.1, 0.2], ["\u22120.1", "0", "0.1", "0.2"])
ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True); ax.spines["left"].set_visible(False)
ax.set_xlabel("Usage in long reads minus usage in short reads", labelpad=2)
ax.text(-0.30, 1.015, "a", transform=ax.transAxes, fontsize=9, fontweight="bold")
hand = [Line2D([], [], color=c, marker=m, ls="", ms=3.6, label=t) for c, m, t in LOOK.values()]
ax.legend(handles=hand, loc="lower left", bbox_to_anchor=(-0.24, 1.0), ncol=3, fontsize=6.8, handletextpad=0.1, columnspacing=0.9, borderaxespad=0.1)

# b: length
ax = fig.add_subplot(right[0])
for i, st in enumerate(STUDIES):
    cells(ax, feat[(feat.feature == "length") & (feat.study == st)], i * 0.92, lambda v: 100 * (2 ** v - 1))
ax.axvline(0, color=S.INK, lw=0.7)
ax.set_yticks([0, 0.92, 1.84], STUDIES, fontsize=6.8, color=S.MUTED); ax.tick_params(axis="y", length=0)
ax.set_ylim(2.35, -0.5); ax.set_xlim(-2, 50); ax.set_xticks([0, 10, 20, 30, 40, 50])
ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True); ax.spines["left"].set_visible(False)
ax.set_xlabel("Gain in mean isoform length in long reads (%)", labelpad=2)
ax.text(-0.47, 1.06, "b", transform=ax.transAxes, fontsize=9, fontweight="bold")

# c: predicted products, one row per study and long-read type
ax = fig.add_subplot(right[1])
ROWS = [("SG-NEx", "direct_cDNA", "direct cDNA"), ("SG-NEx", "direct_RNA", "direct RNA"), ("SG-NEx", "PacBio", "PacBio"),
        ("LongBench", "ONT_cDNA", "nanopore cDNA"), ("LongBench", "ONT_direct_RNA", "direct RNA"), ("LongBench", "PacBio", "PacBio"),
        ("GTEx", "nanopore_cDNA", "nanopore cDNA")]
ticks, names, y, last = [], [], 0.0, None
for st, tr, lab in ROWS:
    if st != last:
        y += 0.1 if last else 0
        ax.text(-0.47, y - 0.05, st, transform=ax.get_yaxis_transform(), fontsize=7.4, fontweight="bold", va="center", ha="left")
        y += 0.95; last = st
    q = prod[(prod.study == st) & (prod.truth == tr)]
    second = lib.product_differs_library if st == "GTEx" else q.product_differs_library.dropna()
    for v, col, mk, face, dy in ((q.product_differs_short, S.BLUE, "s", S.BLUE, -0.2), (q.product_differs_calibrated, S.LEARNED, "o", S.LEARNED, 0.02),
                                 (second, GREY, "D", "white", 0.25)):
        ax.scatter(100 * v, np.full(len(v), y + dy), s=12, marker=mk, facecolor=face, edgecolor=col, linewidths=0.8, zorder=3, alpha=0.85)
    ticks.append(y); names.append(lab); y += 1.0
ax.set_yticks(ticks, names); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
ax.set_ylim(y - 0.4, -0.45); ax.set_xlim(-0.8, 30); ax.set_xticks([0, 10, 20, 30])
ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_xlabel("Protein-coding genes with different\npredicted products (%)", labelpad=2)
for col, mk, face, lab in ((S.BLUE, "s", S.BLUE, "Short reads"), (S.LEARNED, "o", S.LEARNED, "Calibrated"), (GREY, "D", "white", "Second long-read library")):
    ax.scatter([], [], s=12, marker=mk, facecolor=face, edgecolor=col, linewidths=0.8, label=lab)
ax.legend(loc="lower left", bbox_to_anchor=(-0.42, 1.015), ncol=3, fontsize=6.8, handletextpad=0.1, columnspacing=0.8, borderaxespad=0.1)
ax.text(-0.47, 1.03, "c", transform=ax.transAxes, fontsize=9, fontweight="bold")
S.save(fig, "main3_biology")
