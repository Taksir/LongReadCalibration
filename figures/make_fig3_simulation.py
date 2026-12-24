"""Figure 3: simulation at equal long-read budget.
Inputs: results/sim/main/scenarios_by_metric.tsv (policies of the main run) and results/sim/added/scenarios.tsv,
results/sim/added/paired.tsv (fewest-short-reads baseline, design variants, all weightings)."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import figstyle as S

S.setup()
sc = pd.read_csv(S.RES / "sim" / "main" / "scenarios_by_metric.tsv", sep="\t")
ad = pd.read_csv(S.RES / "sim" / "added" / "scenarios.tsv", sep="\t")
pr = pd.read_csv(S.RES / "sim" / "added" / "paired.tsv", sep="\t")
BUD = int(sorted(sc.budget.unique())[1])           # middle budget (108,100 long reads)
PANELS = sorted(p for p in sc.panel_size.unique() if p > 0)
SHADE = {p: c for p, c in zip(PANELS, ["#d0d0d0", "#808080", "#101010"])}
METRICS = [("equal", "Equal\nweight"), ("exprw", "Expression\nweights"), ("popw", "Reweighted to\nall expressed")]
DESIGNS = [("main", "Evaluated\nshort reads"), ("design_indep", "Independent\ndraw"), ("design_rep4", "Second\nreplicate")]

fig, axs = plt.subplots(2, 2, figsize=(S.W2, 14 * S.CM), gridspec_kw=dict(hspace=0.95, wspace=0.38))

# a: squared usage error against panel size, equal weight
ax = axs[0, 0]
base = sc[(sc.policy == "none") & (sc.budget == BUD) & (sc.measure == "sq") & (sc.metric == "equal")].iloc[0]
ax.axhline(base["mean"] * 1000, color=S.POLICY["none"][1], ls=S.POLICY["none"][3], lw=1.0)
ax.text(95, base["mean"] * 1000 - 0.25, "No panel", ha="left", va="top", fontsize=7, color=S.POLICY["none"][1])
for p in ["uniform", "expr", "K", "K_expr50", "lowdepth", "invvar", "voi_first", "voi_capacity"]:
    lab, col, mk, ls, _ = S.POLICY[p]
    if p == "lowdepth":
        d = ad[(ad.variant == "main") & (ad.policy == p) & (ad.budget == BUD) & (ad.metric == "equal")]
    else:
        d = sc[(sc.policy == p) & (sc.budget == BUD) & (sc.measure == "sq") & (sc.metric == "equal") & (sc.panel_size > 0)]
    d = d.sort_values("panel_size")
    ax.errorbar(d.panel_size, d["mean"] * 1000, yerr=[(d["mean"] - d.lo) * 1000, (d.hi - d["mean"]) * 1000],
                color=col, marker=mk, ls=ls, capsize=1.5, elinewidth=0.6, label=lab, lw=1.6 if p.startswith("voi") else 1.0)
ax.set_xscale("log"); ax.set_xticks(PANELS); ax.set_xticklabels([str(p) for p in PANELS])
ax.minorticks_off()
ax.set_xlabel("Genes on the panel"); ax.set_ylabel("Squared usage error ($\\times10^{3}$)"); ax.set_ylim(None, 31)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=2, fontsize=6.3, handlelength=2.2, columnspacing=1.0)
S.panel_letter(ax, "a", dx=-0.2)


def grouped(ax, groups, select):
    """Bars: one group per entry of groups, one bar per panel size, value-panel reduction with paired 95% interval."""
    w = 0.26
    for j, p in enumerate(PANELS):
        vals, lo, hi = [], [], []
        for g, _ in groups:
            r = pr[select(g) & (pr.policy == "voi_capacity") & (pr.budget == BUD) & (pr.panel_size == p)]
            assert len(r) == 1, (g, p, len(r))
            r = r.iloc[0]
            vals.append(100 * r.rel_reduction); lo.append(100 * (r.rel_reduction - r.rel_lo)); hi.append(100 * (r.rel_hi - r.rel_reduction))
        xs = np.arange(len(groups)) + (j - 1) * w
        ax.bar(xs, vals, w * 0.92, color=SHADE[p], edgecolor="k", linewidth=0.4, label=f"{p} genes",
               yerr=[lo, hi], error_kw=dict(elinewidth=0.6, capsize=1.2))
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xticks(range(len(groups))); ax.set_xticklabels([l for _, l in groups], fontsize=6.5)
    ax.set_ylabel("Error reduction (%)")


for ax, groups, select, title, ylim in [
        (axs[0, 1], METRICS, lambda m: (pr.variant == "main") & (pr.versus == "K") & (pr.metric == m), "Against top K", (-10, 100)),
        (axs[1, 0], METRICS, lambda m: (pr.variant == "main") & (pr.versus == "lowdepth") & (pr.metric == m),
         "Against the fewest short reads", (-10, 42)),
        (axs[1, 1], DESIGNS, lambda v: (pr.variant == v) & (pr.versus == "lowdepth") & (pr.metric == "equal"),
         "By source of the design data", (-45, 45))]:
    grouped(ax, groups, select)
    ax.set_ylim(*ylim)
    ax.set_title(title, fontsize=7.5)
    ax.legend(loc="upper center", ncol=3, fontsize=6.5, handlelength=1.2, columnspacing=1.0)
for ax, letter in [(axs[0, 1], "b"), (axs[1, 0], "c"), (axs[1, 1], "d")]:
    S.panel_letter(ax, letter, dx=-0.2)
S.save(fig, "fig3_simulation")
