"""Supplementary figure 9: error removed against the read budget, for fixed and free panel sizes.
Input: results/heldout/<line>_grid.tsv (expected error read from the per-gene error curves)."""
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
d = S.heldout("grid")
d = d[d.estimator == "tempered"]
SER = [("learned", "free", "Learned bias, free size", S.LEARNED, "D", "-"), ("learned", "500", "Learned bias, 500 genes", S.LEARNED, "o", (0, (4, 1.6))),
       ("learned", "200", "Learned bias, 200 genes", S.LEARNED, "^", (0, (1, 1.2))), ("none", "500", "No panel", S.INK, "x", "-"),
       ("K", "500", "K-value, 500 genes", S.KCOL, "s", "-")]
fig, axs = plt.subplots(2, 4, figsize=(S.W2, 10.2 * S.CM), sharex=True, gridspec_kw=dict(hspace=0.16, wspace=0.16))
for i, t in enumerate(("direct_cDNA", "direct_RNA")):
    for j, ln in enumerate(S.LINES):
        ax, q = axs[i, j], d[(d.line == ln) & (d.truth == t)]
        for p, k, lab, col, mk, ls in SER:
            r = q[(q.panel == p) & (q.k.astype(str) == k)].sort_values("B")
            assert len(r) == 3, (ln, t, p, k)
            ax.plot(r.B, 100 * r.removed / (r.error + r.removed), color=col, marker=mk, ls=ls, lw=1.4, ms=4.6,
                    mec="white" if mk != "x" else col, mew=0.5 if mk != "x" else 1.2, label=lab)
        ax.set_xscale("log"); ax.set_xlim(640, 47000); ax.set_xticks([1000, 5000, 30000], ["1,000", "5,000", "30,000"], fontsize=6.8); ax.minorticks_off()
        ax.set_ylim(-3, 88 if i == 0 else 60); ax.set_yticks([0, 20, 40, 60, 80] if i == 0 else [0, 20, 40])
        ax.yaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
        if j:
            ax.set_yticklabels([]); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
        if i == 0:
            ax.set_title(ln, fontsize=8, pad=4)
    axs[i, 0].set_ylabel(f"Error removed (%),\nagainst {S.TRUTHS[t]}")
    axs[i, 0].text(-0.42, 1.02, "ab"[i], transform=axs[i, 0].transAxes, fontsize=9, fontweight="bold")
fig.supxlabel("Long reads in total", fontsize=8, y=0.015)
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, 1.03), ncol=3, handlelength=2.6, columnspacing=1.6)
S.save(fig, "fig9_budget")
