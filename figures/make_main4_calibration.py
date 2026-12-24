"""Main figure 4: short-read usage calibrated with the other cell lines of the same study.
(a, b) error against direct RNA and PacBio, (c) agreement on the main isoform, (d) genes whose main isoform differs from
the calibration lines (LongBench). Input: results/heldout/calibration_error.tsv."""
import pandas as pd
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
err = S.heldout("calibration_error")
LB = ["H1975", "H2228", "HCC827", "H211", "H526", "H146", "H69", "SHP77"]
KINDS = [("own_library", "The line's own nanopore cDNA library", S.INK, "|"), ("copied", "Usage copied from the calibration lines", "#8a8a8a", "D"),
         ("short", "Salmon", S.BLUE, "s"), ("calibrated", "Salmon, calibrated", S.LEARNED, "o")]
ORDER = [KINDS[2], KINDS[3], KINDS[1], KINDS[0]]  # rows of d, from the top


def value(ln, truth, kind, what):
    """what: error, or share of genes with the main isoform of the long reads. None where SG-NEx has no PacBio reads."""
    q = err[(err.line == ln) & (err.truth.str.replace("ONT_", "") == truth) & (err.group == "all")]
    return None if q.empty else q[f"{'error' if what == 'error' else 'main_isoform'}_{kind}"].iloc[0]


fig = plt.figure(figsize=(S.W2, 13.2 * S.CM))
gs = fig.add_gridspec(2, 1, height_ratios=[2.15, 1], hspace=0.46)
top, low = gs[0].subgridspec(1, 3, wspace=0.09), gs[1].subgridspec(1, 2, wspace=0.09)
rows = S.LINES + LB
ypos = {ln: (12.8 - i if i < 4 else 12.0 - i) for i, ln in enumerate(rows)}


def mark(ax, x, y, col, mk, size=22, **kw):
    if mk == "|":
        ax.plot([x, x], [y - 0.36, y + 0.36], color=col, lw=1.6, zorder=2, solid_capstyle="butt")
    else:
        ax.scatter([x], [y], s=size, marker=mk, facecolor="white" if mk == "D" else col, edgecolor=col, linewidths=0.9, zorder=4 if mk == "o" else 3, **kw)


for i, (truth, what, title) in enumerate((("direct_RNA", "error", "Error against direct RNA"), ("PacBio", "error", "Error against PacBio"),
                                          ("direct_RNA", "main", "Genes with the main isoform\nof direct RNA (%)"))):
    ax = fig.add_subplot(top[i])
    k = 1 if what == "error" else 100
    for ln in rows:
        y = ypos[ln]
        if value(ln, truth, "short", what) is None:
            ax.text(0.17, y, "no PacBio reads", fontsize=6.4, color=S.MUTED, va="center", ha="center"); continue
        ax.plot([k * value(ln, truth, "short", what), k * value(ln, truth, "calibrated", what)], [y, y], color="#cfcfcf", lw=1.6, zorder=1)
        for kind, lab, col, mk in KINDS:
            mark(ax, k * value(ln, truth, kind, what), y, col, mk, 14 if mk == "D" else 22)
    ax.set_ylim(0.3, 13.5)
    ax.set_yticks(list(ypos.values()), rows if i == 0 else []); ax.tick_params(axis="y", length=0)
    if what == "error":
        ax.set_xlim(0, 0.36); ax.set_xticks([0, .1, .2, .3])
    else:
        ax.set_xlim(60, 90); ax.set_xticks([60, 70, 80, 90])
    ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_title(title, fontsize=8, pad=5, va="bottom")
    if i:
        ax.spines["left"].set_visible(False)
    else:
        ax.text(-0.36, 11.3 / 13.2, "SG-NEx", transform=ax.transAxes, fontsize=7.2, rotation=90, va="center", ha="center", color=S.MUTED)
        ax.text(-0.36, 4.2 / 13.2, "LongBench", transform=ax.transAxes, fontsize=7.2, rotation=90, va="center", ha="center", color=S.MUTED)
    ax.text(-0.30 if i == 0 else -0.03, 1.02, "abc"[i], transform=ax.transAxes, fontsize=9, fontweight="bold")

# d: genes that keep, and genes that change, their main isoform relative to the calibration lines
lb = err[err.study == "LongBench"]
for i, (g, title) in enumerate((("main_isoform_kept", "Main isoform as in the calibration lines,\n"), ("main_isoform_differs", "Main isoform differs from the calibration lines,\n"))):
    ax = fig.add_subplot(low[i])
    for j, (kind, lab, col, mk) in enumerate(ORDER):
        for truth, dy in (("ONT_direct_RNA", 0.17), ("PacBio", -0.17)):
            q = lb[(lb.truth == truth) & (lb.group == g)]
            v = q[f"error_{kind}"]
            assert len(v) == 8, (g, kind, truth)
            ax.scatter(v, [3 - j + dy] * len(v), s=13, marker="o" if dy > 0 else "v", facecolor=col if dy > 0 else "white", edgecolor=col, linewidths=0.8,
                       alpha=0.85, zorder=3)
    lo, hi = lb[lb.group == g].groupby(["line", "truth"]).genes.sum().div(lb[lb.group == "all"].groupby(["line", "truth"]).genes.sum()).agg(["min", "max"])
    ax.set_title(f"{title}{100 * lo:.0f}\u2013{100 * hi:.0f}% of genes", fontsize=7.6, pad=4)
    ax.set_xlim(0, 0.43); ax.set_xticks([0, .1, .2, .3, .4]); ax.set_ylim(-0.5, 3.5)
    ax.set_yticks(range(4), [k[1].replace("The line's own nanopore cDNA library", "Own cDNA library").replace("Usage copied from the calibration lines", "Copied usage")
                             for k in reversed(ORDER)] if i == 0 else [])
    ax.tick_params(axis="y", length=0)
    ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_xlabel("Error in LongBench")
    if i:
        ax.spines["left"].set_visible(False)
    else:
        ax.text(-0.36, 1.06, "d", transform=ax.transAxes, fontsize=9, fontweight="bold")
        first = ax
    if i == 1:
        for mk, face, lab in (("o", S.INK, "against direct RNA"), ("v", "white", "against PacBio")):
            ax.scatter([], [], s=13, marker=mk, facecolor=face, edgecolor=S.INK, linewidths=0.8, label=lab)
        ax.legend(loc="lower left", fontsize=6.6, handletextpad=0.1, borderaxespad=0.2)
from matplotlib.lines import Line2D
h = [Line2D([], [], ls="", marker=mk, ms=9 if mk == "|" else 4.6, mew=1.6 if mk == "|" else 0.9, mfc="white" if mk == "D" else col, mec=col, label=lab)
     for _, lab, col, mk in (KINDS[2], KINDS[3], KINDS[1], KINDS[0])]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.945), ncol=4, handletextpad=0.2, columnspacing=1.6)
S.save(fig, "main4_calibration")
