"""Supplementary figure 8: panels on the four held-out lines, 5,000 long reads.
Input: results/heldout/<line>_panels.tsv."""
import numpy as np
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
d = S.heldout("panels")
ROWS = [("learned_free", "Learned bias, free size"), ("learned", "Learned bias"), ("none", "No panel"), ("lowdepth", "Fewest short reads"),
        ("K_expr50", "K-value, expressed genes"), ("invvar", "Posterior variance"), ("expr", "Expression"), ("K", "K-value"),
        ("voi_capacity", "Value from sampling noise")]
PRIMARY = [("direct_cDNA", True, 0.15), ("direct_RNA", False, -0.15)]
ALL = [("direct_cDNA", "o", True, 0.26), ("direct_RNA", "o", False, 0.0), ("PacBio", "v", False, -0.26)]
start = {}
for (ln, t), q in d[d.setting == "short_prior"].groupby(["line", "truth"]):
    start[ln, t] = (q.error + q.removed).iloc[0]


def cell(ln, truth, panel):
    q = d[(d.line == ln) & (d.truth == truth) & (d.panel == panel) & (d.setting == ("short_prior_free" if panel == "learned_free" else "short_prior"))]
    assert len(q) == 1, (ln, truth, panel)
    return q.iloc[0]


fig = plt.figure(figsize=(S.W2, 14.2 * S.CM))
gs = fig.add_gridspec(2, 4, height_ratios=[1.35, 1], hspace=0.52, wspace=0.12)

# a: share of the short-read error that each panel removes
axs = [fig.add_subplot(gs[0, i]) for i in range(4)]
for i, (ax, ln) in enumerate(zip(axs, S.LINES)):
    for j, (p, lab) in enumerate(ROWS):
        y = len(ROWS) - 1 - j
        col = S.LEARNED if p.startswith("learned") else S.INK if p == "none" else S.KCOL if p == "K" else "#8a8a8a"
        for t, full, dy in PRIMARY:
            r = cell(ln, t, p)
            x = 100 * r.removed / start[ln, t]
            ax.plot([0, x], [y + dy] * 2, color=col, lw=1.0, alpha=0.55 if full else 0.35, solid_capstyle="butt")
            ax.scatter([x], [y + dy], s=20, facecolor=col if full else "white", edgecolor=col, linewidths=1.0, zorder=3)
    ax.set_ylim(-0.6, len(ROWS) - 0.4); ax.set_xlim(-3, 62); ax.set_xticks([0, 20, 40, 60])
    ax.axvline(0, color="#9a9a9a", lw=0.6)
    ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_title(f"{ln} ({int(cell(ln, 'direct_cDNA', 'none').genes):,} genes)", fontsize=8, pad=4)
    ax.set_yticks(range(len(ROWS)), [r[1] for r in ROWS[::-1]] if i == 0 else [])
    ax.tick_params(axis="y", length=0)
    if i:
        ax.spines["left"].set_visible(False)
fig.text(0.513, 0.452, "Short-read error removed (%)", ha="center", fontsize=8)
for full, lab in ((True, "against direct cDNA"), (False, "against direct RNA")):
    axs[0].scatter([], [], s=20, facecolor=S.INK if full else "white", edgecolor=S.INK, linewidths=1.0, label=lab)
axs[0].scatter([], [], s=18, marker="v", facecolor="white", edgecolor=S.INK, linewidths=1.0, label="against PacBio (b)")
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.513, 0.93), ncol=3, handletextpad=0.1)
axs[0].text(-1.08, 1.05, "a", transform=axs[0].transAxes, fontsize=9, fontweight="bold")

# b: paired differences in error with 95% intervals
CMP = [("learned", "K", "Learned minus\nK-value"), ("learned", "best", "Learned minus\nbest other rule"), ("learned", "none", "Learned minus\nno panel"),
       ("learned_free", "none", "Learned (free size)\nminus no panel")]
OTHER = ["K", "K_expr50", "expr", "lowdepth", "invvar", "voi_capacity"]
axs = [fig.add_subplot(gs[1, i]) for i in range(4)]
for i, (ax, (a, b, lab)) in enumerate(zip(axs, CMP)):
    for j, ln in enumerate(S.LINES):
        for t, mk, full, dy in ALL:
            if d[(d.line == ln) & (d.truth == t)].empty:
                continue
            if b == "best":
                b_ = max(OTHER, key=lambda p: cell(ln, t, p).removed)
            else:
                b_ = b
            q = d[(d.line == ln) & (d.truth == t) & (d.panel == b_) & (d.setting == ("short_prior_free" if a == "learned_free" else "short_prior"))].iloc[0]
            y, col = len(S.LINES) - 1 - j + dy, S.LEARNED
            ax.plot([1e3 * q.ci_lo, 1e3 * q.ci_hi], [y, y], color=col, lw=1.1)
            ax.scatter([1e3 * q.excess_over_ref], [y], s=18, marker=mk, facecolor=col if full else "white", edgecolor=col, linewidths=1.0, zorder=3)
    ax.axvline(0, color=S.INK, lw=0.8)
    ax.set_xlim(*((-34, 95) if i < 2 else (-34, 40))); ax.set_xticks([0, 40, 80] if i < 2 else [-20, 0, 20, 40])
    ax.set_ylim(-0.5, 3.5); ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_yticks(range(4), S.LINES[::-1] if i == 0 else []); ax.tick_params(axis="y", length=0)
    ax.set_title(lab, fontsize=7.4, pad=4, va="bottom")
    if i:
        ax.spines["left"].set_visible(False)
fig.text(0.513, 0.035, "Extra error removed, 95% interval ($\\times10^{-3}$)", ha="center", fontsize=8)
axs[0].text(-1.08, 1.07, "b", transform=axs[0].transAxes, fontsize=9, fontweight="bold")
S.save(fig, "fig8_panels")
