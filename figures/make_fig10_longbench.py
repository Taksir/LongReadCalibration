"""Supplementary figure 10: learned panels in LongBench and their transfer between studies.
(a) share of Salmon error removed in LongBench by 5,000 long reads, with the bias learned in SG-NEx or in LongBench,
(b) the same as paired differences.
Inputs: results/heldout/longbench_panels.tsv, longbench_same_study_panels.tsv, longbench_criteria.tsv."""
import numpy as np
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
p, crit, same = S.heldout("longbench_panels"), S.heldout("longbench_criteria"), S.heldout("longbench_same_study_panels")
TR = [("ONT_direct_RNA", "o", True, 0.16, "against direct RNA"), ("PacBio", "v", False, -0.16, "against PacBio")]
SGCOL = S.BLUE
fig = plt.figure(figsize=(S.W2, 7.6 * S.CM))
top = fig.add_gridspec(1, 2, wspace=0.42, width_ratios=[0.72, 1])

# a: share of the error removed by each panel
ax = fig.add_subplot(top[0])
ROWS = [("same_study_free", "Learned in LongBench, free size", S.LEARNED), ("same_study", "Learned in LongBench", S.LEARNED),
        ("learned_free", "Learned in SG-NEx, free size", SGCOL), ("learned", "Learned in SG-NEx", SGCOL), ("none", "No panel", S.INK),
        ("expr", "Expression", "#8a8a8a"), ("lowdepth", "Fewest short reads", "#8a8a8a"), ("K_expr50", "K-value, expressed genes", "#8a8a8a"),
        ("K", "K-value", S.KCOL)]
q5 = p[p.budget == 5000]
for j, (pan, lab, col) in enumerate(ROWS):
    for t, mk, full, dy, _ in TR:
        v = 100 * q5[(q5.truth == t) & (q5.panel == pan)].removed_share
        assert len(v) == 8, (pan, t)
        ax.scatter(v, [len(ROWS) - 1 - j + dy] * 8, s=14, marker=mk, facecolor=col if full else "white", edgecolor=col, linewidths=0.8, alpha=0.9, zorder=3)
ax.set_yticks(range(len(ROWS)), [r[1] for r in ROWS[::-1]]); ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(ROWS) - 0.4); ax.set_xlim(0, 15); ax.set_xticks([0, 5, 10, 15])
ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_xlabel("Salmon error removed (%)")
for t, mk, full, dy, lab in TR:
    ax.scatter([], [], s=14, marker=mk, facecolor=S.INK if full else "white", edgecolor=S.INK, linewidths=0.8, label=lab)
ax.legend(loc="lower center", bbox_to_anchor=(0.1, 1.0), ncol=2, handletextpad=0.1, columnspacing=1.0)
ax.text(-1.16, 1.05, "a", transform=ax.transAxes, fontsize=9, fontweight="bold")

# b: paired differences, one interval per line and reference
sub = top[1].subgridspec(1, 2, wspace=0.14)
r5 = same[(same.budget == 5000)]
SETS = [("Learned in SG-NEx", SGCOL, [("500 genes,\nminus K-value", crit[crit.criterion == "X2a"], "value"), ("500 genes,\nminus best\nother rule", crit[crit.criterion == "X2b"], "value"),
                                     ("free size,\nminus no panel", crit[crit.criterion == "X3"], "value")]),
        ("Learned in LongBench", S.LEARNED, [("500 genes,\nminus K-value", r5[(r5.panel == "same_study") & (r5.against == "K")], "gain"),
                                             ("500 genes,\nminus best\nother rule", r5[(r5.panel == "same_study") & (r5.against == "best_rule")], "gain"),
                                             ("free size,\nminus no panel", r5[(r5.panel == "same_study_free") & (r5.against == "none")], "gain")])]
LB = ["H1975", "H2228", "HCC827", "H211", "H526", "H146", "H69", "SHP77"]
for i, (title, col, comps) in enumerate(SETS):
    ax = fig.add_subplot(sub[i])
    y = 0
    ticks = []
    for lab, tab, vcol in comps:
        ys = []
        for t, mk, full, dy, _ in TR:
            for ln in LB:
                q = tab[(tab.line == ln) & (tab.truth == t)]
                assert len(q) == 1, (title, lab, t, ln)
                q = q.iloc[0]
                ax.plot([1e3 * q.ci_lo, 1e3 * q.ci_hi], [y, y], color=col, lw=0.8)
                ax.scatter([1e3 * q[vcol]], [y], s=9, marker=mk, facecolor=col if full else "white", edgecolor=col, linewidths=0.7, zorder=3)
                ys.append(y); y -= 1
        ticks.append((np.mean(ys), lab))
        y -= 2
    ax.axvline(0, color=S.INK, lw=0.8)
    ax.set_xlim(-13, 34); ax.set_xticks([-10, 0, 10, 20, 30]); ax.set_ylim(y + 1.6, 1.4)
    ax.set_yticks([v for v, _ in ticks], [t for _, t in ticks] if i == 0 else []); ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(i == 0)
    ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_title(title, fontsize=8, pad=3)
    if i == 0:
        ax.text(-0.62, 1.05, "b", transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right")
        ax.set_xlabel("Extra error removed, 95% interval ($\\times10^{-3}$)", x=1.07)

S.save(fig, "fig10_longbench")
