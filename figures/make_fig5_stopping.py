"""Figure 5: regret of stopping rules against the oracle stop.
Inputs: results/stopping/regret_by_rule.tsv (columns k, target, rule, fisher_rel_mean/lo/hi, N_over_Nstar_median)."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
r = pd.read_csv(S.RES / "stopping" / "regret_by_rule.tsv", sep="\t")
# rule -> (label, colour, marker, linestyle)
RULE = {
    "batch_fisher":        ("Batch rule",                        "#0072B2", "P", "-"),
    "plan_from_pilot":     ("Planned from pilot",                "#009E73", "o", "-"),
    "derivative_fisher":   ("Derivative rule",                   "#56B4E9", "^", "-"),
    "derivative_hybrid":   ("Mixed rule",                        "#CC79A7", "v", (0, (3, 1, 1, 1))),
    "fixed_best_loo":      ("Best fixed depth",                  "#D55E00", "D", "-"),
    "pilot_only":          ("Stop at pilot",                     "#E69F00", "s", (0, (1, 1))),
    "fisher_oracle_grid":  ("Oracle on the batch grid (floor)",  "#000000", "x", (0, (4, 2))),
}
KS = sorted(r.k.unique()); TG = sorted(r.target.unique())
fig, axs = plt.subplots(2, 2, figsize=(S.W2, 13 * S.CM), gridspec_kw=dict(hspace=0.55, wspace=0.34))
for ax, k, L in zip([axs[0, 0], axs[0, 1], axs[1, 0]], KS, "abc"):
    for rule, (lab, col, mk, ls) in RULE.items():
        d = r[(r.k == k) & (r.rule == rule)].sort_values("target")
        ax.errorbar(d.target, 100 * d.fisher_rel_mean, yerr=[100 * (d.fisher_rel_mean - d.fisher_rel_lo), 100 * (d.fisher_rel_hi - d.fisher_rel_mean)],
                    color=col, marker=mk, ls=ls, ms=3.5, capsize=1.2, elinewidth=0.5, label=lab, lw=1.5 if rule == "batch_fisher" else 1.0)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xticks(TG); ax.set_xticklabels([str(t) for t in TG]); ax.minorticks_off()
    ax.set_xlabel("Nominal oracle stop (reads per panel gene)")
    ax.set_ylabel("Regret against oracle stop (%)")
    ax.text(0.03, 0.97, f"{k} panel genes", transform=ax.transAxes, ha="left", va="top", fontsize=7)
    S.panel_letter(ax, L, dx=-0.22)
axs[0, 0].set_ylim(1e-2, 2e3); axs[0, 1].set_ylim(1e-2, 2e3); axs[1, 0].set_ylim(1e-2, 2e3)

ax = axs[1, 1]
K2 = KS[1]
for rule, (lab, col, mk, ls) in RULE.items():
    if rule == "pilot_only": continue
    d = r[(r.k == K2) & (r.rule == rule)].sort_values("target")
    ax.plot(d.target, d.N_over_Nstar_median, color=col, marker=mk, ls=ls, ms=3.5, lw=1.5 if rule == "batch_fisher" else 1.0)
ax.axhline(1, color="k", lw=0.5)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xticks(TG); ax.set_xticklabels([str(t) for t in TG]); ax.minorticks_off()
ax.set_xlabel("Nominal oracle stop (reads per panel gene)"); ax.set_ylabel("Median stop over oracle stop")
ax.set_yticks([0.5, 1, 2, 4]); ax.set_yticklabels(["0.5", "1", "2", "4"])
ax.text(0.97, 0.97, f"{K2} panel genes", transform=ax.transAxes, ha="right", va="top", fontsize=7)
S.panel_letter(ax, "d", dx=-0.22)

hs, ls_ = axs[0, 0].get_legend_handles_labels()
fig.legend(hs, ls_, loc="lower center", ncol=3, fontsize=6.5, handlelength=2.2, bbox_to_anchor=(0.5, -0.1))
S.save(fig, "fig5_stopping")
