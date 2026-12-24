"""Figure 4: SG-NEx real-data check.
Inputs: results/sgnex/added/by_setting.tsv, added/paired.tsv, added/by_line.tsv, truth_quality.tsv, sequin_check.tsv."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
R = S.RES / "sgnex"
bs = pd.read_csv(R / "added" / "by_setting.tsv", sep="\t")
pd_ = pd.read_csv(R / "added" / "paired.tsv", sep="\t")
bl = pd.read_csv(R / "added" / "by_line.tsv", sep="\t")
tq = pd.read_csv(R / "truth_quality.tsv", sep="\t")
sq = pd.read_csv(R / "sequin_check.tsv", sep="\t")
K_, B_ = 500, 5000            # panel size and budget shown in b and c
X = 1000                      # panel d: per gene error, shown times 10^3
SHORT = {"none": "No panel", "expr": "Expression", "K": "Top K", "K_expr50": "K, filter", "lowdepth": "Few short reads",
         "invvar": "Post. var.", "invvar_gridsize": "Post. var., matched", "voi_first": "Value, first",
         "voi_capacity": "Value, grid"}

fig, axs = plt.subplots(2, 2, figsize=(S.W2, 15.5 * S.CM), gridspec_kw=dict(hspace=1.45, wspace=0.5))

# a: equal-weight gain against budget, only cells where every test configuration was fully fed
ax = axs[0, 0]
for p in ["none", "K", "K_expr50", "lowdepth", "invvar", "voi_first", "voi_capacity", "oracle"]:
    lab, col, mk, ls, _ = S.POLICY[p]
    d = bs[(bs.policy == p) & (bs.k == (0 if p == "none" else K_)) & bs.fed_all].sort_values("B")
    ax.errorbar(d.B, d.gain_sq_all_e3, yerr=[d.gain_sq_all_e3 - d.gain_sq_all_lo_e3, d.gain_sq_all_hi_e3 - d.gain_sq_all_e3],
                color=col, marker=mk, ls=ls, capsize=1.2, elinewidth=0.5, label=lab, lw=1.6 if p.startswith("voi") else 1.0)
BS = sorted(bs.B.unique())
ax.set_xscale("log"); ax.set_xticks(BS); ax.set_xticklabels([f"{int(b):,}" for b in BS], fontsize=6.3, rotation=30, ha="right")
ax.set_xlabel("Long reads in total"); ax.set_ylabel("Gain in squared usage error ($\\times10^{3}$)")
ax.minorticks_off()
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.55), ncol=2, fontsize=6.3, handlelength=2.2, columnspacing=1.0)
S.panel_letter(ax, "a", dx=-0.34)

# b: paired difference, value panel minus each other policy, with cell-line means
ax = axs[0, 1]
OTH = ["none", "expr", "K", "K_expr50", "lowdepth", "invvar", "invvar_gridsize", "voi_first"]
LINES = [("Hct116_e3", "HCT116", "o"), ("K562_e3", "K562", "s"), ("MCF7_e3", "MCF7", "^")]
for i, b in enumerate(OTH):
    r = pd_[(pd_.scope == "across_tests") & (pd_.a == "voi_capacity") & (pd_.b == b) & (pd_.k == K_) & (pd_.B == B_) &
            (pd_.metric == "gain_sq_all")]
    assert len(r) == 1, b
    r = r.iloc[0]
    y = len(OTH) - 1 - i
    ax.errorbar(r.diff_e3, y, xerr=[[r.diff_e3 - r.lo_e3], [r.hi_e3 - r.diff_e3]], fmt="none", ecolor="k", elinewidth=0.9, capsize=1.8)
    ax.plot([r.diff_e3], [y], marker="|", color="k", ms=7, mew=1.4)
    l = bl[(bl.a == "voi_capacity") & (bl.b == b) & (bl.k == K_) & (bl.B == B_) & (bl.metric == "gain_sq_all")].iloc[0]
    for j, (c, nm, mk) in enumerate(LINES):
        ax.scatter([l[c]], [y + (j - 1) * 0.22], marker=mk, s=9, facecolor="white", edgecolor=S.POLICY[b][1], linewidths=0.8,
                   zorder=3, label=nm if i == 0 else None)
ax.axvline(0, color="#777777", lw=0.6)
ax.set_yticks(range(len(OTH))); ax.set_yticklabels([SHORT[b] for b in OTH[::-1]], fontsize=6.3)
ax.set_xlabel("Value panel minus policy ($\\times10^{3}$)")
leg = ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=3, fontsize=6.3, handletextpad=0.2)
for h in leg.legend_handles:
    h.set_edgecolor("k")
S.panel_letter(ax, "b", dx=-0.42)

# c: expression-weighted gain
ax = axs[1, 0]
POLC = ["none", "expr", "K", "K_expr50", "lowdepth", "invvar", "voi_first", "voi_capacity"]
for j, p in enumerate(POLC):
    lab, col, mk, ls, h = S.POLICY[p]
    r = bs[(bs.policy == p) & (bs.k == (0 if p == "none" else K_)) & (bs.B == B_)].iloc[0]
    ax.bar(j, r.gain_sq_wexpr_e3, 0.7, color=col, edgecolor="k", linewidth=0.4, hatch=h,
           yerr=[[r.gain_sq_wexpr_e3 - r.gain_sq_wexpr_lo_e3], [r.gain_sq_wexpr_hi_e3 - r.gain_sq_wexpr_e3]],
           error_kw=dict(elinewidth=0.6, capsize=1.5))
ax.set_xticks(range(len(POLC))); ax.set_xticklabels([SHORT[p] for p in POLC], fontsize=6.2, rotation=40, ha="right")
ax.set_ylabel("Expression-weighted gain ($\\times10^{3}$)")
S.panel_letter(ax, "c", dx=-0.34)

# d: error floor of the truth
ax = axs[1, 1]
cats = []
for comp, lab in [("short_vs_known", "Short reads"), ("pooled_long_truth_vs_known", "Long-read truth"), ("test_all_reads_vs_known", "Test long reads")]:
    cats.append((lab, "sequins", sq[sq.comparison == comp].mean_sq.values, "#0072B2", "o"))
for stratum, lab in [("short reads: lowest third", "Shallow"), ("short reads: middle third", "Middle"), ("short reads: highest third", "Deep")]:
    cats.append((lab, "halves", tq[(tq.comparison == "truth_half_vs_half") & (tq.stratum == stratum)].mean_sq.values, "#555555", "s"))
for i, (lab, kind, vals, col, mk) in enumerate(cats):
    xs = i + np.linspace(-0.12, 0.12, len(vals))
    ax.scatter(xs, X * vals, color=col, marker=mk, s=10, zorder=3, edgecolors="k", linewidths=0.3)
    ax.hlines(X * vals.mean(), i - 0.3, i + 0.3, color="k", lw=1.0)
ax.set_xticks(range(len(cats))); ax.set_xticklabels([c[0] for c in cats], fontsize=6.3, rotation=30, ha="right")
ax.axvline(2.5, color="#999999", lw=0.5)
ax.text(1.0, 0.97, "Sequins against\nknown mix", transform=ax.get_xaxis_transform(), fontsize=6.3, ha="center", va="top")
ax.text(4.0, 0.97, "Truth halves by\ndepth third", transform=ax.get_xaxis_transform(), fontsize=6.3, ha="center", va="top")
ax.set_ylim(0, 115)
ax.set_ylabel("Squared usage error ($\\times10^{3}$)")
S.panel_letter(ax, "d", dx=-0.34)

S.save(fig, "fig4_sgnex")
