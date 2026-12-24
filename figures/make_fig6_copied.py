"""Supplementary figure 6: error against long reads per gene, with own short reads or usage copied from the calibration lines.
Input: results/heldout/<line>_curves.tsv."""
import numpy as np
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
c = S.heldout("curves")
fig = plt.figure(figsize=(S.W2, 6.6 * S.CM))
top = fig.add_gridspec(1, 3, wspace=0.12)
T = [0, 2, 8, 32, 256]


def pos(n):
    return np.log2(1 + np.asarray(n, float))


# a to c: genes with a reference, error against reads per gene
axs = [fig.add_subplot(top[i]) for i in range(3)]
for i, (ax, t) in enumerate(zip(axs, S.TRUTHS)):
    for e, lab, col, mk in (("tempered", "own short reads, plus long reads", S.INK, "s"),
                            ("reference", "usage copied from the calibration lines, plus long reads", S.LEARNED, "o")):
        q = c[(c.truth == t) & (c.subset == "with_reference") & (c.estimator == e)].pivot(index="reads", columns="line", values="error")
        for ln in q.columns:
            ax.plot(pos(q.index), q[ln], color=col, lw=0.6, alpha=0.45)
        ax.plot(pos(q.index), q.mean(axis=1), color=col, marker=mk, lw=1.7, ms=4.6, mec="white", mew=0.5, label=lab)
    ax.set_xticks(pos(T), [str(x) for x in T]); ax.set_ylim(0, 0.36); ax.set_yticks([0, .1, .2, .3])
    ax.yaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_title(f"against {S.TRUTHS[t]}" + (" (3 lines)" if t == "PacBio" else " (4 lines)"), fontsize=7.5, pad=4, x=0.56)
    ax.set_xlabel("Direct cDNA reads per gene")
    if i:
        ax.set_yticklabels([]); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    ax.text(-0.02 if i else -0.24, 1.05, "abc"[i], transform=ax.transAxes, fontsize=9, fontweight="bold")
axs[0].set_ylabel("Squared error of usage")
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, handlelength=2.2)

S.save(fig, "fig6_copied")
