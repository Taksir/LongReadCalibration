"""Main figure 1: (a) schematic of the calibration, no data; (b, c) short-read isoform error by read depth in
SG-NEx and in LongBench; (d) error of the same genes after part of the short reads is discarded.
Input: results/heldout/<line>_depth.tsv, longbench_depth.tsv, thinning.tsv."""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
import figstyle as S

S.setup()
d, lb, thin = S.heldout("depth"), S.heldout("longbench_depth"), S.heldout("thinning")
fig = plt.figure(figsize=(S.W2, 13.2 * S.CM))
gs = fig.add_gridspec(2, 3, height_ratios=[1.18, 1], width_ratios=[1.25, 1.25, 1], hspace=0.26, wspace=0.16)

# a: schematic
ax = fig.add_subplot(gs[0, :])
ax.set_position([0.035, ax.get_position().y0, 0.90, ax.get_position().height])
ax.set_xlim(0, 100); ax.set_ylim(0, 40); ax.axis("off")
ISO = ["#4d4d4d", "#b8b8b8"]


def usage(x, y, share, w=9.4, h=1.9):
    """One gene's usage as a two-part bar (drawn, not data)."""
    ax.add_patch(Rectangle((x, y), w * share - 0.15, h, fc=ISO[0], ec="none"))
    ax.add_patch(Rectangle((x + w * share + 0.15, y), w * (1 - share) - 0.15, h, fc=ISO[1], ec="none"))


def box(x, y, w, h, title):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.1", fc="#f7f7f7", ec="#cfcfcf", lw=0.6))
    ax.text(x + 1.4, y + h - 2.0, title, fontsize=7.0, fontweight="bold", va="top")


def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=8, lw=0.9, color=S.INK))


def head(x, y, t):
    ax.text(x, y, t, fontsize=6.7, ha="center", va="center", color=S.MUTED)


# Two isoforms per gene. Share of isoform 1: mean short-read and mean long-read usage of the calibration lines, short reads of the new line.
GENES = (("gene 1", .85, .25, .75), ("gene 2", .55, .50, .65), ("gene 3", .20, .70, .20))
WEIGHT = 0.5


def signed(v):
    return f"{'+' if v > 0 else '$-$'}{abs(v):.2f}" if abs(v) > 1e-9 else "0"


box(0, 1, 37, 37.5, "Calibration samples, both read types")
head(12.7, 29.8, "short reads,\nmean"); head(23.7, 29.8, "long reads,\nmean"); head(33.0, 29.8, "offset")
for y, (g, s, l, _) in zip((23.0, 17.0, 11.0), GENES):
    ax.text(1.2, y + .9, g, fontsize=7, va="center")
    usage(8, y, s); usage(19, y, l)
    big = abs(l - s) > .1
    ax.text(33.0, y + .9, signed(l - s), fontsize=7, ha="center", va="center", color=S.LEARNED if big else S.INK, fontweight="bold" if big else "normal")
ax.text(1.4, 5.4, "Bars: usage of two isoforms (drawn, not data).\nOffset: dark isoform, long minus short reads.", fontsize=6.5, va="center", color=S.MUTED)
arrow(37.8, 19.0, 41.4, 19.0)
box(42, 1, 58, 37.5, "Calibration of a new sample, short reads only")
for x, h in ((56.6, "short reads,\nnew sample"), (68.6, "change from the\nmean, times \u00bd"), (80.6, "long reads,\nmean"), (93.0, "calibrated\nusage")):
    head(x, 29.8, h)
for y, (g, s, l, new) in zip((23.0, 17.0, 11.0), GENES):
    ax.text(43.3, y + .9, g, fontsize=7, va="center")
    usage(51.9, y, new); usage(75.9, y, l); usage(88.3, y, l + WEIGHT * (new - s))
    ax.text(68.6, y + .9, signed(WEIGHT * (new - s)), fontsize=7, ha="center", va="center")
    ax.text(73.9, y + .9, "+", fontsize=8, ha="center", va="center", color=S.MUTED); ax.text(86.8, y + .9, "=", fontsize=8, ha="center", va="center", color=S.MUTED)
ax.text(43.4, 5.4, "The level of usage comes from the calibration samples,\nthe change from the short reads of the new sample.", fontsize=6.5, va="center", color=S.MUTED)
ax.text(-0.6, 41.0, "a", fontsize=9, fontweight="bold", va="top")


def dress(ax, title, first):
    ax.set_ylim(0, 0.34); ax.set_yticks([0, .1, .2, .3]); ax.minorticks_off()
    ax.yaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_title(title, fontsize=8, pad=4)
    if not first:
        ax.set_yticklabels([]); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)


def lines(ax, q, x, y, col, mk, lab):
    """Thin line per cell line, thick line for the mean over the lines at each fifth."""
    for _, r in q.groupby("line"):
        r = r.sort_values("fifth")
        ax.plot(r[x], r[y], color=col, lw=0.6, alpha=0.4)
    m = q.groupby("fifth")[[x, y]].mean()
    ax.plot(m[x], m[y], color=col, marker=mk, lw=1.7, ms=4.4, mec="white", mew=0.5, label=lab)


# b: SG-NEx, three short-read tools
axb = fig.add_subplot(gs[1, 0])
q = d[(d.truth == "direct_cDNA") & (d.fifth > 0)]
for tool, lab, col, mk in (("this_paper", "Our estimator", S.INK, "o"), ("Salmon", "Salmon", S.BLUE, "s"), ("RSEM", "RSEM", S.KCOL, "^")):
    lines(axb, q[q.tool == tool], "median_reads", "error", col, mk, lab)
r = q[q.tool == "Salmon"].groupby("fifth")[["median_reads", "error", "mean_inverse_reads"]].mean()
axb.plot(r.median_reads, r.error.iloc[0] * r.mean_inverse_reads / r.mean_inverse_reads.iloc[0], color=S.MUTED, ls=(0, (4, 2)), lw=1.1,
         label="Noise alone")
axb.set_xscale("log"); axb.set_xlim(420, 21000); axb.set_xticks([1000, 10000], ["1,000", "10,000"])
dress(axb, "SG-NEx, four lines", True)
axb.set_ylabel("Squared error of\nshort-read usage")
axb.legend(loc="upper center", bbox_to_anchor=(0.45, -0.27), fontsize=6.6, handlelength=1.8, labelspacing=0.3, ncol=2, columnspacing=1.0)

# c: LongBench, Salmon against three long-read types
axc = fig.add_subplot(gs[1, 1])
for t, lab, col, mk in (("ONT_cDNA", "against nanopore cDNA", S.BLUE, "s"), ("ONT_direct_RNA", "against direct RNA", "#009E73", "D"),
                        ("PacBio", "against PacBio", "#CC79A7", "v")):
    lines(axc, lb[(lb.truth == t) & (lb.fifth > 0)], "median_short_reads", "short_read_error", col, mk, lab)
axc.set_xscale("log"); axc.set_xlim(420, 21000); axc.set_xticks([1000, 10000], ["1,000", "10,000"])
dress(axc, "LongBench, eight lines", False)
axc.legend(loc="upper center", bbox_to_anchor=(0.62, -0.27), fontsize=6.6, handlelength=1.8, labelspacing=0.3, ncol=2, columnspacing=1.0)
fig.text(0.385, 0.045, "Median short reads per gene, by fifth of read depth", fontsize=8, ha="center", va="center")

# d: same genes, reads discarded
ax = fig.add_subplot(gs[1, 2])
q = thin[thin.truth == "direct_cDNA"].pivot(index="fraction", columns="line", values="error")
for ln in S.LINES:
    ax.plot(100 * q.index, q[ln], color=S.INK, lw=0.6, alpha=0.4)
ax.plot(100 * q.index, q.mean(axis=1), color=S.INK, marker="o", lw=1.7, ms=4.4, mec="white", mew=0.5)
ax.set_xscale("log"); ax.set_xlim(2.3, 130); ax.set_xticks([3, 10, 50, 100], ["3", "10", "50", "100"])
dress(ax, "SG-NEx, same genes", False)
fig.text(0.79, 0.045, "Short reads kept (%)", fontsize=8, ha="center", va="center")
axb.text(-0.27, 1.05, "b", transform=axb.transAxes, fontsize=9, fontweight="bold")
axc.text(-0.05, 1.05, "c", transform=axc.transAxes, fontsize=9, fontweight="bold")
ax.text(-0.08, 1.05, "d", transform=ax.transAxes, fontsize=9, fontweight="bold")
S.save(fig, "main1_depth")
