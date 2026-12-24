#!/usr/bin/env python3
"""Build the supplementary tables in tables/*.tex from files in results/.

Run from the repository root: python3 tables/make_supp_tables.py
Each table is one LaTeX file that the manuscript reads.
"""
import os

import pandas as pd

R = "results/"
OUT = "tables/"
os.makedirs(OUT, exist_ok=True)


def tsv(path):
    return pd.read_csv(path, sep="\t")


def num(x, dec=1):
    """Format a number for LaTeX, with a true minus sign."""
    s = f"{x:.{dec}f}"
    if s.startswith("-"):
        if float(s) == 0:
            s = s[1:]
        else:
            return f"$-${s[1:]}"
    return s


def ci(x, lo, hi, dec=1, scale=1.0):
    return f"{num(x * scale, dec)} ({num(lo * scale, dec)}, {num(hi * scale, dec)})"


def write(name, body):
    with open(OUT + name, "w") as fh:
        fh.write("% Built by tables/make_supp_tables.py. Do not edit by hand.\n")
        fh.write(body)


BUDGETS = [21620, 108100, 540500]
SIZES = [50, 200, 500]
BUD = {21620: "21,620", 108100: "108,100", 540500: "540,500"}

# ---------------------------------------------------------------- simulation, all settings
P = tsv(R + "sim/added/paired.tsv")
PS = tsv(R + "sim/added/panel_sizes.tsv")


def rel(variant, versus, k, B, metric, policy="voi_capacity"):
    r = P[(P.variant == variant) & (P.policy == policy) & (P.versus == versus) & (P.panel_size == k)
          & (P.budget == B) & (P.metric == metric)]
    assert len(r) == 1, (variant, versus, k, B, metric)
    r = r.iloc[0]
    return ci(r.rel_reduction, r.rel_lo, r.rel_hi, 1, 100)


VS = [("K", "Top K"), ("K_expr50", "K, expression filter"), ("lowdepth", "Fewest short reads"),
      ("invvar", "Posterior variance"), ("invvar_gridsize", "Posterior variance, same size"), ("none", "No panel")]
METRICS = [("equal", "Equal weight per gene"), ("exprw", "Expression weights"),
           ("popw", "Reweighted to all expressed genes")]
lines = []
lines.append("\\begin{table}[!tbp]\n\\centering\n")
lines.append("\\caption{Relative reduction (\\%) of the mean squared usage error by the value panel against each listed "
             "policy, main design, all nine settings, with paired 95\\% intervals over 40 replicates. A negative "
             "number means that the value panel has the larger error.}\n\\label{tab:simall}\n")
lines.append("\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{@{}rr" + "c" * len(VS) + "@{}}\n\\toprule\n")
lines.append("Genes & Reads & " + " & ".join(n for _, n in VS) + " \\\\\n")
for m, mname in METRICS:
    lines.append("\\midrule\n\\multicolumn{%d}{@{}l}{\\emph{%s}} \\\\\n" % (2 + len(VS), mname))
    for k in SIZES:
        for B in BUDGETS:
            cells = [rel("main", v, k, B, m) for v, _ in VS]
            lines.append(f"{k} & {BUD[B]} & " + " & ".join(cells) + " \\\\\n")
lines.append("\\bottomrule\n\\end{tabular}}\n\\end{table}\n")
write("sim_all.tex", "".join(lines))

# ---------------------------------------------------------------- simulation, by source of the design data
VARS = [("main", "Evaluated short reads (40 replicates)"), ("design_indep", "Independent draw (16 replicates)"),
        ("design_rep4", "Second K562 replicate (16 replicates)")]
VS2 = [("K", "Top K"), ("K_expr50", "K, expression filter"), ("lowdepth", "Fewest short reads"),
       ("invvar", "Posterior variance")]
lines = ["\\begin{table}[!tbp]\n\\centering\n"]
lines.append("\\caption{Relative reduction (\\%) of the mean squared usage error by the value panel, equal weight per "
             "gene, by the source of the design data, with paired 95\\% intervals. The simulation truth always comes from K562 "
             "Rep3. The last column is the mean number of genes in the value panel.}\n\\label{tab:simdesign}\n")
lines.append("\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{@{}rr" + "c" * len(VS2) + "r@{}}\n\\toprule\n")
lines.append("Genes & Reads & " + " & ".join(n for _, n in VS2) + " & Panel genes \\\\\n")
for var, vname in VARS:
    lines.append("\\midrule\n\\multicolumn{%d}{@{}l}{\\emph{%s}} \\\\\n" % (3 + len(VS2), vname))
    for k in SIZES:
        for B in BUDGETS:
            cells = [rel(var, v, k, B, "equal") for v, _ in VS2]
            s = PS[(PS.variant == var) & (PS.policy == "voi_capacity") & (PS.panel_size == k) & (PS.budget == B)]
            assert len(s) == 1
            lines.append(f"{k} & {BUD[B]} & " + " & ".join(cells) + f" & {s.iloc[0].mean_size:.0f} \\\\\n")
lines.append("\\bottomrule\n\\end{tabular}}\n\\end{table}\n")
write("sim_design.tex", "".join(lines))

# ---------------------------------------------------------------- SG-NEx, all cells
BS = tsv(R + "sgnex/added/by_setting.tsv")
POL = [("none", "No panel"), ("uniform", "Random"), ("expr", "Expr."), ("K", "Top K"), ("K_expr50", "K filter"),
       ("lowdepth", "Fewest SR"), ("invvar", "PV"), ("invvar_gridsize", "Matched PV"),
       ("voi_first", "First read"), ("voi_capacity", "Value"), ("oracle", "Reference")]
lines = ["\\begin{table}[!tbp]\n\\centering\n"]
runs = pd.concat([tsv(R + "sgnex/policy_runs.tsv.gz"), tsv(R + "sgnex/added/policy_runs_added.tsv.gz")], ignore_index=True)
ident = ["policy","k","B","test","rep"]
# Fresh combined runs may already contain the two additional policies.
assert not runs[runs.duplicated(ident,keep=False)].groupby(ident)[["taken","gain_sq_all","gain_sq_wexpr"]].nunique().gt(1).any().any()
runs = runs.drop_duplicates(ident)
assert len(runs)==18600
nfull = (runs.assign(complete=(runs.taken == runs.B)).groupby(["policy","k","B","test"]).complete.all()
         .groupby(level=[0,1,2]).sum())
lines.append("\\caption{SG-NEx gain in mean squared usage error per gene ($\\times10^{-3}$). Each mean includes all "
             "six configurations, including draws that exhausted the pool. Superscripts give the number of configurations "
             "that supplied every requested read in every draw whenever this was below six. Only unmarked rows compare "
             "all policies at the same realised budget. Genes denotes the cap. No panel uses all eligible genes. "
             "PV is short-read variance. Matched PV uses the size chosen by the grid. The reference design uses both "
             "reference usage and observed test-pool shares.}\\label{tab:sgnexgrid}\n")
lines.append("\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{@{}rr" + "r" * len(POL) + "@{}}\n\\toprule\n")
lines.append("Genes & Reads & " + " & ".join(n for _, n in POL) + " \\\\\n")
for col, mname in [("gain_sq_all_e3", "Equal weight per gene"), ("gain_sq_wexpr_e3", "Expression weights")]:
    lines.append("\\midrule\n\\multicolumn{%d}{@{}l}{\\emph{%s}} \\\\\n" % (2 + len(POL), mname))
    for k in SIZES:
        for B in sorted(BS.B.unique()):
            cells = []
            for p, _ in POL:
                kk = 0 if p == "none" else k
                r = BS[(BS.policy == p) & (BS.k == kk) & (BS.B == B)]
                if len(r) == 0:
                    cells.append("")
                    continue
                r = r.iloc[0]
                c = num(r[col], 2)
                n = int(nfull.loc[(p,kk,B)])
                if n < 6:
                    c += "$^{"+str(n)+"}$"
                cells.append(c)
            lines.append(f"{k} & {B:,} & " + " & ".join(cells) + " \\\\\n")
lines.append("\\bottomrule\n\\end{tabular}}\n\\end{table}\n")
write("sgnex_grid.tex", "".join(lines))

# ---------------------------------------------------------------- SG-NEx, value panel minus others by cell line
BL = tsv(R + "sgnex/added/by_line.tsv")
PA = tsv(R + "sgnex/added/paired.tsv")
OTH = [("K", "Top K"), ("K_expr50", "K, expression filter"), ("none", "No panel"), ("expr", "Expression only"),
       ("lowdepth", "Fewest short reads"), ("invvar", "Posterior variance"),
       ("invvar_gridsize", "Posterior variance, same size"), ("voi_first", "First-read value")]
lines = ["\\begin{table}[!tbp]\n\\centering\n"]
lines.append("\\caption{SG-NEx, 500 genes and 5,000 reads. Gain of the value panel minus the gain of each other policy "
             "($\\times10^{-3}$). The first numeric column reports the six-configuration mean with a nominal 95\\% $t$-interval. "
             "Configurations share reference samples, so intervals are descriptive only. We give the mean for each "
             "cell line, the range of equal-line means after omitting one line, and the number of lines with a positive "
             "difference.}\n\\label{tab:sgnexline}\n")
lines.append("\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{@{}lcrrrcc@{}}\n\\toprule\n")
lines.append("Value panel minus & All & HCT116 & K562 & MCF7 & One line left out & Lines positive \\\\\n")
for metric, mname in [("gain_sq_all", "Equal weight per gene"), ("gain_sq_wexpr", "Expression weights")]:
    lines.append("\\midrule\n\\multicolumn{7}{@{}l}{\\emph{%s}} \\\\\n" % mname)
    for b, bname in OTH:
        a = PA[(PA.scope == "across_tests") & (PA.a == "voi_capacity") & (PA.b == b) & (PA.k == 500)
               & (PA.B == 5000) & (PA.metric == metric)]
        l = BL[(BL.a == "voi_capacity") & (BL.b == b) & (BL.k == 500) & (BL.B == 5000) & (BL.metric == metric)]
        assert len(a) == 1 and len(l) == 1, b
        a, l = a.iloc[0], l.iloc[0]
        lines.append(f"{bname} & {ci(a.diff_e3, a.lo_e3, a.hi_e3, 2)} & {num(l.Hct116_e3, 2)} & {num(l.K562_e3, 2)} & "
                     f"{num(l.MCF7_e3, 2)} & {num(l.loo_min_e3, 2)} to {num(l.loo_max_e3, 2)} & {int(l.lines_positive)} \\\\\n")
lines.append("\\bottomrule\n\\end{tabular}}\n\\end{table}\n")
write("sgnex_line.tex", "".join(lines))

# Individual configurations. Each is a mean of twenty draws.
sub = runs[(runs.k==500) & (runs.B==5000)]
names=["lowdepth","invvar","invvar_gridsize","voi_first","voi_capacity","K"]
blocks=[r"\begin{table}[!tbp]",r"\centering\small",
        r"\caption{SG-NEx gains at a cap of 500 genes and 5,000 reads, in units of $10^{-3}$. Each row averages 20 draws. PV denotes short-read variance. Matched PV uses the number of genes selected by the grid. The same configurations supply both sets of scores.}\label{tab:sgnextests}",
        r"\begin{tabular}{@{}lrrrrrrr@{}}",r"\toprule",r"Line & Rep. & Depth & PV & Matched PV & First read & Grid & Top K \\",r"\midrule"]
for col,desc in [("gain_sq_all","Equal gene weights"),("gain_sq_wexpr","Expression weights")]:
    blocks.append(r"\multicolumn{8}{@{}l}{\emph{"+desc+r"}} \\")
    for i in range(6):
        ti=sub[sub.test==i]
        assert all((ti.policy==p).sum()==20 for p in names)
        blocks.append(" & ".join([ti.line.iloc[0].upper(),str(int(ti.test_rep.iloc[0]))]+[num(1000*ti[ti.policy==p][col].mean(),2) for p in names])+r" \\")
    blocks.append(r"\midrule")
blocks[-1]=r"\bottomrule"
write("sgnex_tests.tex","\n".join(blocks+[r"\end{tabular}",r"\end{table}",""]))

# ---------------------------------------------------------------- rank deficiency at the top of the rankings
C = tsv(R + "rankings/composition.tsv")
AN = tsv(R + "rankings/rankdef_by_annotation.tsv")
RK = [("gencode50", "K_mq_code", "GENCODE v50", "K"), ("gencode50", "voi_structure", "GENCODE v50", "Structure-only value"),
      ("ensembl91_expressed", "K_mq_code", "Ensembl 91, expressed", "K"),
      ("ensembl91_expressed", "voi_structure", "Ensembl 91, expressed", "Structure-only value"),
      ("ensembl91_expressed", "voi_first_read_expr", "Ensembl 91, expressed", "Expression-aware value"),
      ("ensembl91_expressed", "capture_idx_n100", "Ensembl 91, expressed", "Capture index"),
      ("ensembl91_expressed", "expr_only", "Ensembl 91, expressed", "Expression")]
lines = ["\\begin{table}[!tbp]\n\\centering\n"]
lines.append("\\caption{Share (\\%) of rank-deficient genes among the top genes of each ranking, with our short-read "
             "matrix and with the matrix of the released miniQuant code. Each group row gives the share among all "
             "genes of the set. Bottom: share of rank-deficient genes among the 12,018 expressed K562 genes that "
             "both annotations hold, by the annotation that defines the isoforms.}\n\\label{tab:composition}\n")
lines.append("\\begin{tabular}{@{}lrrrrrr@{}}\n\\toprule\n")
lines.append(" & \\multicolumn{3}{c}{Our matrix} & \\multicolumn{3}{c}{Released code} \\\\\n"
             "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\n")
lines.append("Ranking & Top 100 & Top 500 & Top 2000 & Top 100 & Top 500 & Top 2000 \\\\\n")
last = None
for ds, rk, dname, rname in RK:
    cells = []
    for flag in ["rank_deficient_ours", "rank_deficient_code"]:
        for t in [100, 500, 2000]:
            r = C[(C.dataset == ds) & (C.ranking == rk) & (C.top_k == t) & (C.flag == flag)]
            assert len(r) == 1, (ds, rk, t, flag)
            cells.append(num(100 * r.iloc[0].share_flagged, 1))
    base = [C[(C.dataset == ds) & (C.ranking == rk) & (C.flag == f)].share_flagged_all.iloc[0] for f in
            ["rank_deficient_ours", "rank_deficient_code"]]
    if dname != last:
        lines.append("\\midrule\n")
        lines.append(f"\\multicolumn{{7}}{{@{{}}l}}{{\\emph{{{dname}; all genes: {num(100 * base[0], 1)} (our matrix), "
                     f"{num(100 * base[1], 1)} (released code)}}}} \\\\\n")
        last = dname
    lines.append(f"{rname} & " + " & ".join(cells) + " \\\\\n")
lines.append("\\midrule\n")
lines.append("Isoforms from & \\multicolumn{2}{r}{Our matrix} & \\multicolumn{2}{r}{Released code} & "
             "\\multicolumn{2}{r}{Median isoforms} \\\\\n\\midrule\n")
for ann, aname in [("gencode50_models", "GENCODE v50"), ("ensembl91_models", "Ensembl 91")]:
    r = AN[(AN.set == "expressed_genes_in_both") & (AN.annotation == ann)]
    assert len(r) == 1
    r = r.iloc[0]
    lines.append(f"{aname} & \\multicolumn{{2}}{{r}}{{{num(100 * r.rank_deficient_ours, 1)}}} & "
                 f"\\multicolumn{{2}}{{r}}{{{num(100 * r.rank_deficient_code, 1)}}} & "
                 f"\\multicolumn{{2}}{{r}}{{{r.median_isoforms_used:.0f}}} \\\\\n")
lines.append("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
write("composition.tex", "".join(lines))

# ---------------------------------------------------------------- stopping replay: Fisher regret and realised loss
RB = tsv(R + "stopping/regret_by_rule.tsv")


def get(k, t, rule, col):
    r = RB[(RB.k == k) & (RB.target == t) & (RB.rule == rule)]
    assert len(r) == 1, (k, t, rule)
    return float(r.iloc[0][col])


FR = [("batch_fisher", "Batch"), ("plan_from_pilot", "Planned"), ("derivative_fisher", "Derivative"),
      ("fixed_best_loo", "Fixed")]
RL = [("batch_fisher", "Batch"), ("plan_from_pilot", "Planned"), ("derivative_fisher", "Derivative"),
      ("derivative_hybrid", "Mixed"), ("fisher_oracle_stop", "Oracle stop")]
lines = ["\\begin{table}[!tbp]\n\\centering\n"]
lines.append("\\caption{Stopping replay, 30 replicates per setting. Left: mean regret on the Fisher-form loss, in \\% of "
             "the oracle loss. Right: mean realised loss in \\% above the mean realised loss of the fixed depth, which "
             "minimises the realised loss of the other 29 replicates. A negative number means that the rule has the "
             "lower realised loss. Batch: batch rule. Planned: stop planned from the pilot. Derivative: derivative "
             "rule with the Fisher form. Mixed: the derivative rule with the Gaussian one-read value $\\Delta_1$ in place of "
             "the derivative for genes outside the Fisher regime. Oracle stop: the "
             "Fisher-form oracle stop of each replicate.}\n\\label{tab:stoploss}\n")
lines.append("\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{@{}rr" + "r" * len(FR) + "r" * len(RL) + "@{}}\n\\toprule\n")
lines.append(" & & \\multicolumn{%d}{c}{Fisher-form regret (\\%%)} & \\multicolumn{%d}{c}{Realised loss above fixed depth (\\%%)} \\\\\n"
             % (len(FR), len(RL)))
lines.append("\\cmidrule(lr){3-%d}\\cmidrule(lr){%d-%d}\n" % (2 + len(FR), 3 + len(FR), 2 + len(FR) + len(RL)))
lines.append("Genes & Nominal stop & " + " & ".join(n for _, n in FR) + " & " + " & ".join(n for _, n in RL) + " \\\\\n")
for k in [50, 200, 500]:
    lines.append("\\midrule\n")
    for t in [5, 20, 60, 200, 600]:
        fx = get(k, t, "fixed_best_loo", "real_loss_mean")
        a = [num(100 * get(k, t, r, "fisher_rel_mean"), 2) for r, _ in FR]
        b = [num(100 * (get(k, t, r, "real_loss_mean") / fx - 1), 2) for r, _ in RL]
        lines.append(f"{k} & {t} & " + " & ".join(a) + " & " + " & ".join(b) + " \\\\\n")
lines.append("\\bottomrule\n\\end{tabular}}\n\\end{table}\n")
write("stop_loss.tex", "".join(lines))

print("wrote", sorted(os.listdir(OUT)))
