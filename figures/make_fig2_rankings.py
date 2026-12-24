"""Figure 2: K ranking against value ranking (genome-wide), top-k overlap, divergence regimes.
Inputs: results/rankings/gencode50_structure.tsv.gz, agreement.tsv, regimes.tsv."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
R = S.RES / "rankings"
g = pd.read_csv(R / "gencode50_structure.tsv.gz", sep="\t",
                usecols=["rank_K", "rank_voi_structure", "rank_deficient"]).dropna()
ag = pd.read_csv(R / "agreement.tsv", sep="\t")
rg = pd.read_csv(R / "regimes.tsv", sep="\t")

fig = plt.figure(figsize=(S.W2, 11.5 * S.CM))
gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.25], height_ratios=[1.25, 0.8], wspace=0.35, hspace=0.55)

# a: rank scatter (percentile rank, 0 = top)
ax = fig.add_subplot(gs[0, 0])
n = len(g)
x = g.rank_K / n; y = g.rank_voi_structure / n
from matplotlib.colors import LinearSegmentedColormap
pale = LinearSegmentedColormap.from_list("pale", ["#f0f0f0", "#a0a0a0"])   # light greys so the black points stay visible
hb = ax.hexbin(x, y, gridsize=40, bins="log", cmap=pale, mincnt=1, linewidths=0)
rd = g.rank_deficient.astype(bool)
ax.scatter(x[rd], y[rd], s=0.8, c="black", alpha=0.45, linewidths=0, rasterized=True, label=f"Rank-deficient ({rd.mean()*100:.1f}%)")
ax.plot([0, 1], [0, 1], color="k", lw=0.5, ls=(0, (3, 2)))
row = ag[(ag.a == "K_mq_code") & (ag.b == "voi_structure_L150_f30_n1000") & (ag.set == "gencode50_multi_isoform")].iloc[0]
ax.text(0.03, 0.97, f"Spearman {row.spearman:.2f}", transform=ax.transAxes, va="top", fontsize=7.5,
        bbox=dict(fc="white", ec="none", pad=1.5))
ax.set_xlabel("K-value rank (percentile, 0 = top)"); ax.set_ylabel("Value rank (percentile)")
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal")
lg = ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), markerscale=6, handletextpad=0.2)
for h in lg.legend_handles: h.set_alpha(1)
S.panel_letter(ax, "a", dx=-0.3)

# b: top-k overlap as share of k
ax = fig.add_subplot(gs[0, 1])
cmp_ = [
    ("GENCODE v50: structure-only value", "gencode50_multi_isoform", "K_mq_code", "voi_structure_L150_f30_n1000", "#0072B2", ""),
    ("K562: structure-only value", "ensembl91_expressed_k562_rep3", "K", "voi_structure", "#56B4E9", "//"),
    ("K562: expression-aware value", "ensembl91_expressed_k562_rep3", "K", "voi_first_read_expr", "#009E73", "xx"),
    ("K562: capture index", "ensembl91_expressed_k562_rep3", "K", "capture_idx_n100", "#CC79A7", ".."),
]
ks = [100, 500, 2000]
w = 0.2
for i, (lab, st, a, b, col, h) in enumerate(cmp_):
    r = ag[(ag.set == st) & (ag.a == a) & (ag.b == b)].iloc[0]
    obs = [r[f"top{k}_overlap"] / k for k in ks]
    chance = [r[f"top{k}_expected_random"] / k for k in ks]
    xs = np.arange(3) + (i - 1.5) * w
    ax.bar(xs, obs, w * 0.9, color=col, hatch=h, edgecolor="k", linewidth=0.4, label=lab)
    ax.scatter(xs, chance, marker="_", s=22, color="k", linewidths=1.0, zorder=3,
               label="Expected by chance" if i == 0 else None)
ax.set_xticks(range(3)); ax.set_xticklabels([f"top {k:,}" for k in ks])
ax.set_ylabel("Share of top list in common"); ax.set_ylim(0, 0.85)
ax.legend(loc="upper left", fontsize=6.3, handlelength=1.2, labelspacing=0.25)
S.panel_letter(ax, "b", dx=-0.2)

# c: divergence at the 0.25 percentile threshold, split by regime label
ax = fig.add_subplot(gs[1, :])
rows = [("GENCODE v50\nK vs structure-only value", "gencode50: K vs structure-only VoI"),
        ("K562\nK vs structure-only value", "ensembl91 expressed: K vs structure-only VoI"),
        ("K562\nK vs expression-aware value", "ensembl91 expressed: K vs expression-aware first-read VoI"),
        ("K562\nK vs capture index", "ensembl91 expressed: K vs capture index (100 reads at median expression)")]
parts = [("diverging_rank_deficient", "Rank-deficient", "#D55E00", "\\\\"),
         ("diverging_full_rank_trunc_sensitive", "Truncation-sensitive", "#E69F00", "//"),
         ("diverging_other", "Other (includes depth)", "#9a9a9a", "")]
ypos = np.arange(len(rows))[::-1]
left = np.zeros(len(rows))
for col, lab, c, h in parts:
    vals = []
    for _, key in rows:
        r = rg[(rg.comparison == key) & (rg.threshold == 0.25)].iloc[0]
        vals.append(100 * r[col] / r["n_genes"])
    ax.barh(ypos, vals, 0.62, left=left, color=c, hatch=h, edgecolor="k", linewidth=0.4, label=lab)
    left += np.array(vals)
ax.set_yticks(ypos); ax.set_yticklabels([r[0].replace("\n", ": ") for r in rows], fontsize=7)
ax.set_xlabel("Genes whose rank differs by 0.25 or more (%)")
ax.legend(loc="upper right", fontsize=6.8, handlelength=1.2)
ax.set_xlim(0, 60)
S.panel_letter(ax, "c", dx=-0.3)
S.save(fig, "fig2_rankings")
