"""Supplementary figure 7: value of long reads under a bias (a, theory), and mean error against reads per gene (b, c, held-out lines).
Inputs: results/heldout/bias_model.tsv, bias_model_curves.tsv, <line>_curves.tsv."""
import numpy as np
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
bm, mc, cu = S.heldout("bias_model"), S.heldout("bias_model_curves"), S.heldout("curves")
fig = plt.figure(figsize=(S.W2, 6.4 * S.CM))
gs = fig.add_gridspec(1, 5, wspace=0, width_ratios=[1, 0.42, 1, 0.42, 1])
axs = [fig.add_subplot(gs[i]) for i in (0, 2, 4)]
READS = [0, 1, 2, 4, 8, 16, 32, 64, 256]


def pos(n):
    return np.log2(1 + np.asarray(n, float))


def reads_axis(ax, last):
    t = [n for n in (0, 1, 2, 4, 8, 16, 32, 64, 256) if n <= last and n != 1]
    ax.set_xticks(pos(t), [str(x) for x in t]); ax.set_xlim(-0.15, pos(last) + 0.15)
    ax.set_xlabel("Long reads per gene")
    ax.yaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)


# a: expected error when the short reads get weight kappa, for the median gene of the reference
ax = axs[0]
r = bm[bm.genes_in == "reference"].iloc[0]
b, v = r.median_bias, r.median_variance
n = np.linspace(0, 64, 1500)
err = lambda k: (k ** 2 * b + n * v) / (k + n) ** 2
for k, lab, col, ls, y, dx in ((v / b, "best weight $v/b$", S.LEARNED, "-", None, 0), (10, "weight 10", S.INK, "-", None, 0),
                               (1000, "weight 1,000", S.MUTED, (0, (4, 2)), None, 0)):
    ax.plot(pos(n), err(k), color=col, ls=ls, lw=1.5, label=lab)
n1 = n[n > 0.35]
ax.plot(pos(n1), v / n1, color=S.BLUE, ls=(0, (1, 1.2)), lw=1.5, label="long reads only")
ax.set_ylim(0, 0.31); reads_axis(ax, 64); ax.set_yticks([0, .1, .2, .3])
ax.set_ylabel("Expected squared error")
ax.legend(loc="lower left", bbox_to_anchor=(-0.04, 0.99), handlelength=2.0, labelspacing=0.25)
S.panel_letter(ax, "a", dx=-0.3, dy=1.3)

# b: observed error of three estimators, mean over the four lines, with each line behind
ax = axs[1]
for e, lab, col, mk in (("tempered", "capped at 10 reads", S.LEARNED, "o"), ("full", "full joint estimate", S.INK, "s"),
                        ("long", "long reads only", S.BLUE, "^")):
    q = cu[(cu.truth == "direct_cDNA") & (cu.subset == "all") & (cu.estimator == e)].pivot(index="reads", columns="line", values="error")
    if e == "long":
        q = q[q.index > 0]
    for ln in S.LINES:
        ax.plot(pos(q.index), q[ln], color=col, lw=0.6, alpha=0.45)
    ax.plot(pos(q.index), q.mean(axis=1), color=col, marker=mk, lw=1.7, ms=4.6, mec="white", mew=0.5, label=lab)
ax.set_ylim(0, 0.31); reads_axis(ax, 256); ax.set_yticks([0, .1, .2, .3]); ax.set_ylabel("Observed squared error")
ax.legend(loc="lower left", bbox_to_anchor=(-0.04, 0.99), ncol=1, handlelength=2.0, labelspacing=0.25)
S.panel_letter(ax, "b", dx=-0.3, dy=1.3)

# c: observed curve of the capped estimate and the model with its best-fitting weight
ax = axs[2]
for ln, mk, col in zip(S.LINES, "osD^", ("#222222", "#5c5c5c", "#8c8c8c", "#b5b5b5")):
    q = mc[mc.line == ln].sort_values("reads")
    ax.plot(pos(q.reads), q.observed, ls="none", marker=mk, ms=4.6, color=col, mec="white", mew=0.4, label=ln)
q = mc.groupby("reads")[["model_fitted_weight", "model_own_error"]].mean()
ax.plot(pos(q.index), q.model_fitted_weight, color=S.LEARNED, lw=1.5, label=f"model, weight {mc.fitted_weight.min():.1f} to {mc.fitted_weight.max():.1f} (fitted)", zorder=1)
ax.plot(pos(q.index), q.model_own_error, color=S.INK, lw=1.1, ls=(0, (4, 2)), label="model, weight 10", zorder=1)
ax.set_ylim(0, 0.31); reads_axis(ax, 256); ax.set_yticks([0, .1, .2, .3]); ax.set_ylabel("Squared error, capped estimate")
h, l = ax.get_legend_handles_labels()
first = ax.legend(h[:4], l[:4], loc="lower left", bbox_to_anchor=(-0.04, 1.15), ncol=2, handletextpad=0.2, columnspacing=1.0, labelspacing=0.25)
ax.add_artist(first)
ax.legend(h[4:], l[4:], loc="lower left", bbox_to_anchor=(-0.04, 0.99), handlelength=2.0, labelspacing=0.25)
S.panel_letter(ax, "c", dx=-0.3, dy=1.3)
S.save(fig, "fig7_value")
