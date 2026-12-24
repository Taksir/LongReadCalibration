"""Main figure 2: the offset between long and short reads is shared by the cell lines of a study.
Inputs: results/heldout/reference.tsv.gz, calibration_offset.tsv, crossline.tsv, crossline_fifths.tsv, longbench_same_study_scores.tsv."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
ref = pd.read_csv(S.RES / "heldout" / "reference.tsv.gz", sep="\t")
c, f, lb = S.heldout("crossline"), S.heldout("crossline_fifths"), S.heldout("longbench_same_study_scores")
off = S.heldout("calibration_offset")
fig = plt.figure(figsize=(S.W2, 13.4 * S.CM))
gs = fig.add_gridspec(2, 1, hspace=0.42, height_ratios=[1, 1.02])
top, low = gs[0].subgridspec(1, 2, wspace=0.62, width_ratios=[1, 1.45]), gs[1].subgridspec(1, 2, wspace=0.62, width_ratios=[1, 1.45])
axs = [fig.add_subplot(g) for g in (top[0], top[1], low[0], low[1])]

# a: offset of each isoform in two lines
ax = axs[0]
d = pd.DataFrame({ln: ref[f"long_{ln}"] - ref[f"short_{ln}"] for ln in ("Hct116", "K562")}).assign(gene=ref.gene).dropna()
ax.axhline(0, color="#c9c9c9", lw=0.6, zorder=1); ax.axvline(0, color="#c9c9c9", lw=0.6, zorder=1)
ax.plot([-1, 1], [-1, 1], color=S.MUTED, lw=0.7, ls=(0, (4, 2)), zorder=1)
ax.scatter(d.Hct116, d.K562, s=3, color=S.LEARNED, alpha=0.16, linewidths=0, rasterized=True, zorder=2)
ax.set_xlim(-1.03, 1.03); ax.set_ylim(-1.03, 1.03); ax.set_aspect("equal")
ax.set_xticks([-1, -.5, 0, .5, 1]); ax.set_yticks([-1, -.5, 0, .5, 1])
ax.set_xlabel("Offset in HCT116"); ax.set_ylabel("Offset in K562")
ax.text(0.03, 0.97, f"{len(d):,} isoforms\nof {d.gene.nunique():,} genes\nPearson {np.corrcoef(d.Hct116, d.K562)[0, 1]:.2f}", transform=ax.transAxes, va="top", fontsize=7)
S.panel_letter(ax, "a", dx=-0.42)

# b: share of the squared disagreement that the shared offset makes up
ax = axs[1]
ROWS = [("SG-NEx", "direct_cDNA", "direct cDNA"), ("SG-NEx", "direct_RNA", "direct RNA"), ("SG-NEx", "PacBio", "PacBio"),
        ("LongBench", "ONT_cDNA", "nanopore cDNA"), ("LongBench", "ONT_direct_RNA", "direct RNA"), ("LongBench", "PacBio", "PacBio")]
ticks, y = [], 0.0
for k, (study, truth, lab) in enumerate(ROWS):
    if k == 3:
        y -= 0.9
    r = off[(off.study == study) & (off.truth == truth)].iloc[0]
    share = 100 * r.shared_share
    ax.barh(y, share, height=0.62, color=S.LEARNED, zorder=2)
    ax.barh(y, 100 - share - 0.6, left=share + 0.6, height=0.62, color="#cfcfcf", zorder=2)
    ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [y, y], color="white", lw=1.4, zorder=3)
    ax.text(3, y, f"{share:.0f}%", color="white", fontsize=7, va="center", zorder=4)
    ticks.append((y, f"{lab}, {r.lines} lines")); y -= 1
ax.set_yticks([v for v, _ in ticks], [t for _, t in ticks]); ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_ylim(y + 0.45, 1.05)
ax.set_xlabel("Share of the squared disagreement (%)")
for name, hi in (("SG-NEx", 0), ("LongBench", 3)):
    ax.text(-0.02, ticks[hi][0] + 0.82, name, transform=ax.get_yaxis_transform(), va="center", ha="right", fontsize=7, color=S.MUTED)
ax.bar(0, 0, color=S.LEARNED, label="offset shared by the lines"); ax.bar(0, 0, color="#cfcfcf", label="specific to a line")
ax.legend(loc="lower center", bbox_to_anchor=(0.42, 0.99), ncol=2, handlelength=1.0, handleheight=0.8, columnspacing=1.2)
S.panel_letter(ax, "b", dx=-0.52)

# c: error of the test lines by fifth of the score
ax = axs[2]
for score, lab, col, mk in (("K", "K-value", S.KCOL, "s"), ("learned_bias", "Learned bias", S.LEARNED, "o")):
    q = f[(f.truth == "direct_cDNA") & (f.score == score)].pivot(index="fifth", columns="line", values="error")
    for ln in S.LINES:
        ax.plot(q.index, q[ln], color=col, lw=0.7, alpha=0.45)
    ax.plot(q.index, q.mean(axis=1), color=col, marker=mk, lw=1.8, ms=5, mec="white", mew=0.6, label=lab)
ax.set_xticks(range(1, 6)); ax.set_ylim(0, 0.75); ax.set_yticks([0, .2, .4, .6])
ax.yaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_xlabel("Fifth of genes, by score"); ax.set_ylabel("Short-read error in a test line")
h, l = ax.get_legend_handles_labels()
ax.legend(h[::-1], l[::-1], loc="upper left", borderaxespad=0.1, handlelength=1.8)
S.panel_letter(ax, "c", dx=-0.42)

# d: rank correlation of the scores with the error of the new line, in both studies
ax = axs[3]
SC = [("learned_bias", "Learned bias"), ("K", "K-value"), ("posterior_variance", "Posterior variance"), ("expression", "Expression"),
      ("fewest_short_reads", "Fewest short reads")]
LSC = [("same_study_bias", "Learned bias"), ("K", "K-value")]
TRUTH = {"direct_cDNA": ("o", True, "direct cDNA"), "direct_RNA": ("o", False, "direct RNA"), "PacBio": ("v", False, "PacBio")}
rows = []
y = 7.6
for study, scores, tab in (("SG-NEx", SC, c[c.kind == "test_line"]), ("LongBench", LSC, lb.assign(truth=lb.truth.str.replace("ONT_", "")))):
    y0 = y
    for score, lab in scores:
        for t, (mk, full, _) in TRUTH.items():
            q = tab[(tab.truth == t) & (tab.score == score)]
            col = S.LEARNED if score.endswith("_bias") else S.MUTED
            dy = {"direct_cDNA": 0.25, "direct_RNA": 0.0, "PacBio": -0.25}[t]
            ax.scatter(q.spearman, np.full(len(q), y + dy), s=15, marker=mk, facecolor=col if full else "white", edgecolor=col, linewidths=0.8, zorder=3)
        rows.append((y, lab)); y -= 1
    ax.text(-0.02, y0 + 0.86, study, va="center", ha="right", fontsize=7, color=S.MUTED, transform=ax.get_yaxis_transform())
    y -= 0.9
ax.axvline(0, color="#9a9a9a", lw=0.6)
ax.set_yticks([r[0] for r in rows], [r[1] for r in rows]); ax.tick_params(axis="y", length=0)
ax.set_ylim(0.1, 8.7); ax.set_xlim(-0.25, 1); ax.set_xticks([0, .5, 1])
ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_xlabel("Spearman correlation with\nshort-read error in the line")
for mk, full, lab in TRUTH.values():
    ax.scatter([], [], s=15, marker=mk, facecolor=S.INK if full else "white", edgecolor=S.INK, linewidths=0.8, label=lab)
ax.legend(loc="lower center", bbox_to_anchor=(0.42, 0.99), ncol=3, handletextpad=0.0, columnspacing=0.6, fontsize=6.6, title="Long reads that define the error", title_fontsize=6.6)
S.panel_letter(ax, "d", dx=-0.52)
S.save(fig, "main2_shared")
