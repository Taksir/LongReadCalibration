#!/usr/bin/env python3
"""Build Table 1 and the supplementary tables on the held-out lines in tables/ from results/heldout/.

Run from the repository root: python3 tables/make_heldout_tables.py
Each table is one LaTeX file that the manuscript reads.
"""
import json
import re

import pandas as pd

H = "results/heldout/"
OUT = "tables/"
LINES = ["A549", "HepG2", "H9", "HEYA8"]
TRUTHS = [("direct_cDNA", "direct cDNA"), ("direct_RNA", "direct RNA"), ("PacBio", "PacBio")]
SIX = [("K", "K-value"), ("K_expr50", "K, expressed genes"), ("expr", "highest expression"),
       ("lowdepth", "fewest short reads"), ("invvar", "posterior variance"), ("voi_capacity", "noise-based search")]


def tsv(name):
    return pd.read_csv(H + name + ".tsv", sep="\t")


def lines_of(name):
    return pd.concat([tsv(f"{ln}_{name}").assign(line=ln) for ln in LINES], ignore_index=True)


def num(x, dec=1):
    """Format a number for LaTeX, with a true minus sign and no negative zero."""
    s = f"{x:.{dec}f}"
    if s.startswith("-"):
        return s[1:] if float(s) == 0 else f"$-${s[1:]}"
    return s


def ci(x, lo, hi, dec=3):
    return f"{num(x, dec)} ({num(lo, dec)}, {num(hi, dec)})"


def pick(df, **kw):
    for k, v in kw.items():
        df = df[df[k] == v]
    assert len(df) == 1, (kw, len(df))
    return df.iloc[0]


def table(name, label, caption, cols, head, body, size="\\footnotesize", wide=False):
    """body: list of rows (lists of cells) or strings, which are written as they are."""
    rows = [r if isinstance(r, str) else " & ".join(r) + " \\\\\n" for r in body]
    box = ("\\resizebox{\\textwidth}{!}{%\n", "}") if wide else ("", "")
    with open(OUT + name + ".tex", "w") as fh:
        fh.write("% Built by tables/make_heldout_tables.py. Do not edit by hand.\n")
        fh.write(f"\\begin{{table}}[!tbp]\n\\centering\n{size}\n\\caption{{{caption}}}\\label{{tab:{label}}}\n")
        fh.write(f"{box[0]}\\begin{{tabular}}{{@{{}}{cols}@{{}}}}\n\\toprule\n{head} \\\\\n\\midrule\n")
        fh.write("".join(rows) + f"\\bottomrule\n\\end{{tabular}}{box[1]}\n\\end{{table}}\n")


def group(text, ncol):
    return f"\\multicolumn{{{ncol}}}{{@{{}}l}}{{\\emph{{{text}}}}} \\\\\n"


P = lines_of("panels")
P["share"] = 100 * P.removed / (P.error + P.removed)
MAIN = P[P.setting == "short_prior"]
FREE = P[P.setting == "short_prior_free"]
CELLS = [(ln, t, tn) for t, tn in TRUTHS for ln in LINES if len(MAIN[(MAIN.line == ln) & (MAIN.truth == t)])]


def cell(ln, t, panel, df=MAIN):
    return pick(df, line=ln, truth=t, panel=panel)


# ---------------------------------------------------------------- cell lines and replicates
RUNS = json.load(open("sgnex/config.json"))["lines"]
CONF = json.load(open("heldout/config.json"))
OLD = json.load(open("sgnex/experiment.json"))["tests"]
REF = pd.read_csv(H + "reference.tsv.gz", sep="\t")


def refs(line, rep):
    """Direct cDNA replicates of a line other than rep, which form its long-read reference."""
    reps = {int(re.search(r"replicate(\d+)", r).group(1)) for r in RUNS[line]["ont"]}
    return ", ".join(str(r) for r in sorted(reps - {rep}))


body = [group("Calibration lines", 7)]
for ln, i in CONF["training"].items():
    t = OLD[i]
    n = REF.loc[REF["long_" + ln].notna(), "gene"].nunique()
    body.append([ln.replace("Hct116", "HCT116"), str(t["design_illumina_rep"]), "", refs(ln, t["test_rep"]), f"{n:,}", f"{n:,}", ""])
body += ["\\addlinespace\n", group("Test lines", 7)]
SC = tsv("crossline")
for t in CONF["tests"]:
    ln = t["line"]
    pb = MAIN[(MAIN.line == ln) & (MAIN.truth == "PacBio")]
    cov = SC[(SC.line == ln) & (SC.truth == "direct_cDNA") & (SC.score == "learned_bias")].genes.iloc[0]
    body.append([ln, str(t["design_illumina_rep"]), str(t["test_rep"]), refs(ln, t["test_rep"]),
                 f"{int(cell(ln, 'direct_cDNA', 'learned').genes):,}", f"{int(cov):,}",
                 f"{int(pb.genes.iloc[0]):,}" if len(pb) else "none"])
table("heldout_lines", "hlines",
      "SG-NEx replicates and genes of each cell line. The short reads come from one Illumina replicate. Panels draw their long "
      "reads from one direct cDNA replicate, and the other direct cDNA replicates are pooled as the reference. The last "
      "column counts the test genes that also have a PacBio estimate.", "lrrlrrr",
      " & Illumina & Panel reads, & Reference, & & Genes with a & Genes with \\\\\n"
      "Line & replicate & replicate & replicates & Genes & learned bias & PacBio usage", body)

# ---------------------------------------------------------------- Table 1
body = []
for t, tn in TRUTHS[:2]:
    body.append(group("Reference: " + tn + " reads", 9))
    for ln in LINES:
        L, N, K = cell(ln, t, "learned"), cell(ln, t, "none"), cell(ln, t, "K")
        best, bname = max(((cell(ln, t, p), n) for p, n in SIX), key=lambda r: r[0].removed)
        F = cell(ln, t, "learned_free")
        free_none = cell(ln, t, "none", FREE)
        body.append([ln, f"{int(L.genes):,}", num(L.error + L.removed, 3), num(L.share), num(F.share), num(N.share),
                     num(K.share), f"{num(best.share)} ({bname})", ci(best.excess_over_ref, best.ci_lo, best.ci_hi)])
        assert abs(free_none.excess_over_ref - (N.error - F.error)) < 1e-4
    if t == "direct_cDNA":
        body.append("\\addlinespace\n")
table("heldout_main", "main",
      "Short-read isoform error and the share of it that 5,000 long reads remove, in four held-out cell lines. The "
      "short-read error is that of the capped estimate before any long read is added. Learned panels hold 500 genes or have a free size (619 to 1,713 genes). The best of six rules is the rule that removed the "
      "most error among the K-value, the K-value among expressed genes, highest expression, fewest short reads, largest "
      "posterior variance and the noise-based search, with 500 genes at most. The last column is the mean squared error of "
      "that rule minus that of the learned 500-gene panel, with a paired 95\\% bootstrap interval over genes.",
      "lrrrrrrll",
      " & & Short-read & \\multicolumn{5}{c}{Error removed (\\%)} & Learned panel \\\\\n\\cmidrule(lr){4-8}\n"
      "Line & Genes & error & Learned & Learned, free & No panel & K-value & Best of six rules & against best rule",
      body, wide=True)

# ---------------------------------------------------------------- share removed by every rule
RULES = [("learned", "Learned, 500 genes"), ("learned_free", "Learned, free size"),
         ("learned_free_half_on_target", "Learned, free size, half on target"),
         ("learned_top", "Largest learned bias"), ("none", "No panel"), ("K", "K-value"), ("K_expr50", "K, expressed genes"),
         ("expr", "Highest expression"), ("lowdepth", "Fewest short reads"), ("invvar", "Posterior variance"),
         ("voi_capacity", "Noise-based search")]
body = [["Genes evaluated"] + [f"{int(cell(ln, t, 'learned').genes):,}" for ln, t, _ in CELLS], "\\midrule\n"]
body += [[n] + [num(cell(ln, t, p).share) for ln, t, _ in CELLS] for p, n in RULES]
NC = [sum(t == u for _, u, _ in CELLS) for t, _ in TRUTHS]
EDGE = [2 + sum(NC[:i]) for i in range(len(NC) + 1)]
table("heldout_rules", "hrules",
      "Share (\\%) of the short-read error removed by each rule with 5,000 long reads. Panels hold 500 genes, except the "
      "free ones, the noise-based search (94 to 235 genes) and no panel (all genes). ``Largest learned bias'' takes the 500 "
      "genes with the largest learned bias and ignores abundance. ``Half on target'' is the free panel with 2,500 of the "
      "5,000 reads lost off target.", "l" + "r" * len(CELLS),
      "".join(f" & \\multicolumn{{{n}}}{{c}}{{{tn}}}" for n, (_, tn) in zip(NC, TRUTHS)) + " \\\\\n"
      + "".join(f"\\cmidrule(lr){{{EDGE[i]}-{EDGE[i + 1] - 1}}}" for i in range(len(NC))) + "\n"
      + "Rule" + "".join(" & " + ln for ln, _, _ in CELLS), body, wide=True)

# ---------------------------------------------------------------- paired differences
OTH = [("none", "No panel"), ("K", "K-value"), ("K_expr50", "K, expressed genes"), ("expr", "Highest expression"),
       ("lowdepth", "Fewest short reads"), ("invvar", "Posterior variance"), ("voi_capacity", "Noise-based search")]


def by_line(t, f):
    """One cell per test line, empty where the line has no such reference."""
    return [f(ln) if (ln, t) in {(a, b) for a, b, _ in CELLS} else "" for ln in LINES]


def gap(r):
    return ci(r.excess_over_ref, r.ci_lo, r.ci_hi)


body = []
for t, tn in TRUTHS:
    body.append(("\\addlinespace\n" if body else "") + group("Reference: " + tn, 5))
    body.append(["No panel, against free size"] + by_line(t, lambda ln: gap(cell(ln, t, "none", FREE))))
    body += [[n] + by_line(t, lambda ln: gap(cell(ln, t, p))) for p, n in OTH]
table("heldout_diffs", "hdiffs",
      "Mean squared error of other rules minus that of the learned panel, with paired 95\\% bootstrap intervals over genes "
      "(5,000 long reads). The first row of each block compares no panel with the learned panel of free size. The others "
      "compare each rule with the learned panel of 500 genes. Positive values favour the learned panel. H9 has no PacBio "
      "reads.", "lllll", "Rule & " + " & ".join(LINES), body, size="\\scriptsize\\setlength{\\tabcolsep}{3.7pt}")

# ---------------------------------------------------------------- budgets and sizes
G = lines_of("grid")
G = G[G.estimator == "tempered"].copy()
G["k"] = G.k.astype(str)
G["share"] = 100 * G.removed / (G.error + G.removed)
COL = [("free", "learned", "Learned"), ("500", "learned", "Learned"), ("200", "learned", "Learned"), ("free", "none", "None"),
       ("500", "K", "K"), ("500", "lowdepth", "Fewest"), ("500", "invvar", "Post. var."), ("500", "voi_capacity", "Noise")]
body, last = [], None
for ln, t, tn in CELLS:
    if t != last:
        body.append(("\\addlinespace\n" if last else "") + group("Reference: " + tn, 3 + len(COL)))
        last = t
    for B in (1000, 5000, 30000):
        size = pick(G, line=ln, truth=t, B=B, k="free", panel="learned").panel_genes
        body.append([ln if B == 1000 else "", f"{B:,}", f"{int(size):,}"]
                    + [num(pick(G, line=ln, truth=t, B=B, k=k, panel=p).share) for k, p, _ in COL])
table("heldout_grid", "hgrid",
      "Share (\\%) of the short-read error removed at three read budgets, from the error curves of single genes. ``Free "
      "size'' is the number of genes in the learned panel of free size.", "lrr" + "r" * len(COL),
      " & & Free & Free & 500 genes & 200 genes & No panel & \\multicolumn{4}{c}{500 genes} \\\\\n\\cmidrule(l){8-11}\n"
      "Line & Reads & size & " + " & ".join(n if n != "None" else "" for _, _, n in COL), body, size="\\scriptsize")

# ---------------------------------------------------------------- error curves
C = lines_of("curves")
READS = [0, 1, 2, 4, 8, 16, 32, 64, 256]
EST = [("tempered", "all", "Capped"), ("full", "all", "Every short read"), ("long", "all", "Long reads alone"),
       ("reference", "with_reference", "Copied usage")]
body, last = [], None
for ln, t, tn in CELLS:
    if t != last:
        body.append(("\\addlinespace\n" if last else "") + group("Reference: " + tn, 3 + len(READS)))
        last = t
    for e, sub, en in EST:
        r = C[(C.line == ln) & (C.truth == t) & (C.estimator == e) & (C.subset == sub)].set_index("reads")
        body.append([ln if e == "tempered" else "", en, f"{int(r.genes.iloc[0]):,}"] + [num(r.error[n], 3) for n in READS])
table("heldout_curves", "hcurves",
      "Mean squared usage error after 0 to 256 direct cDNA reads per gene. ``Copied usage'' starts from the mean long-read "
      "usage of the calibration lines and covers genes with a learned bias. With no long read, the fit to long reads alone "
      "returns the short-read estimate.", "llr" + "r" * len(READS),
      " & & & \\multicolumn{%d}{c}{Long reads per gene} \\\\\n\\cmidrule(l){4-%d}\nLine & Estimate & Genes & "
      % (len(READS), 3 + len(READS)) + " & ".join(map(str, READS)), body, size="\\scriptsize")

# ---------------------------------------------------------------- depth fifths and thinning
D = lines_of("depth")
TOOLS = [("Salmon", "Salmon"), ("RSEM", "RSEM"), ("this_paper", "This paper")]
body = []
for ln in LINES:
    m = D[(D.line == ln) & (D.tool == "this_paper") & (D.truth == "direct_cDNA")].set_index("fifth")
    body.append([ln, "Median short reads", ""] + [f"{m.median_reads[q]:,.0f}" for q in range(1, 6)] + [""])
    for tool, name in TOOLS:
        for t, tn in TRUTHS[:2]:
            r = D[(D.line == ln) & (D.tool == tool) & (D.truth == t)].set_index("fifth").error
            body.append(["", name, tn] + [num(r[q], 3) for q in range(1, 6)] + [num(r[5] / r[1], 2)])
    if ln != LINES[-1]:
        body.append("\\addlinespace\n")
table("heldout_depth", "hdepth",
      "Mean squared usage error of short-read estimates by fifth of short-read depth, from the shallowest (1) to the "
      "deepest (5). The last column is the error of fifth 5 divided by that of fifth 1. Sampling noise alone would give a "
      "ratio near 0.05.", "lllrrrrrr", "Line & Tool & Reference & 1 & 2 & 3 & 4 & 5 & Ratio", body)

T = tsv("thinning")
body = []
for t, tn in TRUTHS[:2]:
    for ln in LINES:
        r = T[(T.line == ln) & (T.truth == t)].set_index("fraction")
        body.append([ln, tn, f"{r.median_reads[1.0]:,.0f}"] + [num(r.error[f], 3) for f in (1.0, 0.5, 0.1, 0.03)]
                    + [num(r.ratio_to_full[f], 2) for f in (0.5, 0.1, 0.03)] + [num(100 * r.sampling_share[1.0], 1)])
table("heldout_thinning", "thinning",
      "Error of the same genes when a random part of the short reads is kept. Ratios are relative to all reads. The last "
      "column is the sampling variance of the full library, measured between disjoint halves, as a share of its error.",
      "llrrrrrrrrr",
      " & & Median & \\multicolumn{4}{c}{Error with reads kept} & \\multicolumn{3}{c}{Ratio} & Sampling \\\\\n"
      "\\cmidrule(lr){4-7}\\cmidrule(lr){8-10}\n"
      "Line & Reference & reads & 100\\% & 50\\% & 10\\% & 3\\% & 50\\% & 10\\% & 3\\% & share (\\%)", body)

# ---------------------------------------------------------------- correlation with the error
X = tsv("crossline")
SC = [("learned_bias", "Learned bias"), ("K", "K-value"), ("posterior_variance", "Posterior variance"),
      ("expression", "Expression"), ("fewest_short_reads", "Fewest short reads")]
XT = X[X.kind == "test_line"].set_index(["line", "truth", "score"])
body = []
for t, tn in TRUTHS:
    body.append(("\\addlinespace\n" if body else "") + group("Reference: " + tn, 5))
    body.append(["Genes"] + by_line(t, lambda ln: f"{XT.genes[ln, t, 'K']:,}"))
    for score, sn in SC:
        body.append([sn] + by_line(t, lambda ln: ci(*XT.loc[(ln, t, score), ["spearman", "ci_lo", "ci_hi"]], 2)))
PAIR = X[X.kind == "training_pair"]
body += ["\\midrule\n", " & ".join(["Calibration lines"] + [n.replace("Hct116", "HCT116").replace("-", ", ") for n in PAIR.line])
         + " & \\\\\n\\midrule\n",
         ["Genes"] + [f"{n:,}" for n in PAIR.genes] + [""],
         ["Short-read error"] + [ci(r.spearman, r.ci_lo, r.ci_hi, 2) for r in PAIR.itertuples()] + [""]]
table("heldout_scores", "hscores",
      "Spearman correlation of gene scores with the short-read error in the test lines, and of the short-read error between "
      "two calibration lines (last block, against direct cDNA). Brackets are 95\\% bootstrap intervals over genes. Test genes "
      "are those with a learned bias.", "lllll", "Test lines & " + " & ".join(LINES), body)

F = tsv("crossline_fifths")
body = []
for s, sn in (("learned_bias", "Learned bias"), ("K", "K-value")):
    for t, tn in TRUTHS[:2]:
        for ln in LINES:
            r = F[(F.line == ln) & (F.truth == t) & (F.score == s)].set_index("fifth").error
            body.append([sn, tn, ln] + [num(r[q], 3) for q in range(1, 6)])
    if s == "learned_bias":
        body.append("\\addlinespace\n")
table("heldout_fifths", "hfifths",
      "Mean short-read error in the test lines by fifth of the learned bias and of the K-value, from the lowest (1) to the "
      "highest (5), for genes with a learned bias.", "lllrrrrr", "Score & Reference & Line & 1 & 2 & 3 & 4 & 5", body)

# ---------------------------------------------------------------- lack of fit of the sample's own short reads (post hoc)
MF, MP = tsv("misfit"), tsv("misfit_panel")
body = []
for ln, t, tn in CELLS:
    r = MF[(MF.line == ln) & (MF.truth == t) & (MF.score == "chi_square_per_read")].iloc[0]
    q = MP[(MP.line == ln) & (MP.truth == t)].set_index("compared_with")
    body.append([ln, tn, ci(r.spearman, r.ci_lo, r.ci_hi, 2), num(100 * q.removed_share["learned"]), num(cell(ln, t, "K").share),
                 num(cell(ln, t, "learned").share), ci(q.excess_over_other["learned"], q.ci_lo["learned"], q.ci_hi["learned"])])
table("heldout_misfit", "hmisfit",
      "Lack of fit between the short reads of a gene and its own estimate, added after the test. Correlation is the Spearman "
      "correlation of this score with the short-read error, for genes with a learned bias. The panel holds the 500 genes "
      "with the worst fit and has 5,000 long reads. The last column is the error it leaves minus the error that the learned "
      "panel leaves, in mean squared error. Brackets are 95\\% bootstrap intervals over genes.", "lllrrrl",
      " & & & \\multicolumn{3}{c}{Error removed (\\%)} & Excess over \\\\\n\\cmidrule(lr){4-6}\n"
      "Line & Reference & Correlation & Worst fit & K-value & Learned & learned panel", body, wide=True)

# ---------------------------------------------------------------- calibration lines
S = tsv("reference_size")
S = S[(S.k.astype(str) == "500") & (S.B == 5000)]
NAMES = [n for n in S.training.unique()]
ALL3 = max(NAMES, key=len)
TR = [(ALL3, "All three")] + [(n, n.replace("Hct116", "HCT116")) for n in ("Hct116", "MCF7", "K562")]
body, last = [], None
for ln, t, tn in CELLS[:8]:
    if t != last:
        body.append(("\\addlinespace\n" if last else "") + group("Reference: " + tn, 10))
        last = t
    r = S[(S.line == ln) & (S.truth == t)].set_index("training")
    start = cell(ln, t, "learned").error + cell(ln, t, "learned").removed
    best = max(cell(ln, t, p).share for p, _ in SIX)
    assert abs(100 * r.removed[ALL3] / start - cell(ln, t, "learned").share) <= 0.4
    body.append([ln] + [f"{int(r.genes_with_reference[n]):,}" for n, _ in TR]
                + [num(100 * r.removed[n] / start) for n, _ in TR] + [num(best)])
table("heldout_training", "htraining",
      "Learned panels of 500 genes with 5,000 long reads, by the calibration lines behind the learned bias. Values come from "
      "the error curves of single genes and differ from those of Table~\\ref{tab:hrules} by at most 0.4 points. The last column is "
      "the best of the six other rules.", "l" + "r" * 9,
      " & \\multicolumn{4}{c}{Test genes with a learned bias} & \\multicolumn{4}{c}{Error removed (\\%)} & Best \\\\\n"
      "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\nLine & " + " & ".join([n for _, n in TR] * 2) + " & other", body)

# ---------------------------------------------------------------- bias model
M, MC = tsv("bias_model"), tsv("bias_model_curves")
body = []
GN = {"reference": "Calibration lines, mean", "line_with_reference": "all genes with a learned bias", "learned_panel": "learned 500-gene panel"}
for r in M.itertuples():
    who = GN[r.genes_in] if r.genes_in == "reference" else f"{r.line}, {GN[r.genes_in]}"
    fit = ""
    if r.genes_in == "line_with_reference":
        fit = num(MC[MC.line == r.line].fitted_weight.iloc[0], 2)
    body.append([who, f"{r.genes:,}", num(r.median_bias, 3), num(r.median_variance, 3),
                 f"{num(r.best_weight_median, 2)} ({num(r.best_weight_q25, 2)} to {num(r.best_weight_q75, 2)})", fit,
                 num(100 * r.share_monotone), num(100 * r.share_grid_bound)])
table("heldout_biasmodel", "hbias",
      "Bias and best short-read weight per gene. Learned bias $b$ and variance $v$ are medians. The best weight $v/b$ is a "
      "median with quartiles, in long reads. The fitted weight is the one that reproduces the mean error curve of the line. "
      "The last two columns give the share (\\%) of genes that meet the conditions of Proposition~\\ref{s:S6-3}(b) and (c) "
      "at $\\kappa=10$. Rows of a line count genes with a learned bias only.", "lrrrlrrr",
      "Genes & Number & $b$ & $v$ & Best weight & Fitted & $b\\ge v/(2\\kappa)$ & $b\\ge 2v/(3\\kappa)$", body, wide=True)

# ---------------------------------------------------------------- what the panels hold
Q = tsv("panel_profile")
PN = [("learned", "Learned"), ("learned_free", "Learned, free"), ("K", "K-value"), ("K_expr50", "K, expressed genes"),
      ("expr", "Highest expression"), ("lowdepth", "Fewest short reads"), ("invvar", "Posterior variance"),
      ("voi_capacity", "Noise-based search"), ("none", "No panel")]
body = []
for ln in LINES:
    for p, n in PN:
        r = pick(Q, line=ln, panel=p)
        body.append([ln if p == "learned" else "", n, f"{int(r.genes):,}", f"{int(r.shared_with_learned):,}",
                     f"{r.median_short_reads:,.0f}", num(r.median_isoforms, 0), num(r.median_K, 1),
                     num(r.median_expected_long_reads, 1), num(100 * r.share_of_total_error), num(100 * r.share_of_line_reads)])
    if ln != LINES[-1]:
        body.append("\\addlinespace\n")
table("heldout_profile", "hprofile",
      "Genes in each panel. ``Shared'' counts genes that are also in the learned 500-gene panel. Short reads, isoforms, K "
      "and long reads (expected with 5,000 reads) are medians over the genes of the panel. The last two columns give the "
      "share (\\%) of the short-read error of the line against direct cDNA and of its long reads that fall on the panel genes.",
      "llrrrrrrrr", " & & & & Short & & & Long & Share of & Share of \\\\\n"
      "Line & Panel & Genes & Shared & reads & Isoforms & K & reads & error & long reads", body, size="\\scriptsize")

# ---------------------------------------------------------------- main isoform
I = tsv("main_isoform")
body = []
for ln in LINES:
    for tool, name in TOOLS:
        r = {t: pick(I, line=ln, tool=tool, truth=t) for t, _ in TRUTHS[:2]}
        c, a = r["direct_cDNA"], r["direct_RNA"]
        body.append([ln if tool == "Salmon" else "", name, f"{int(c.genes):,}"]
                    + [x for q in (c, a) for x in (num(q.error, 3), num(100 * q.main_isoform_differs), num(100 * q.error_share_of_these))])
table("heldout_mainiso", "hmainiso",
      "Genes whose main isoform differs between short and long reads. ``Differs'' is the share (\\%) of genes, and ``share of "
      "error'' the part (\\%) of the total error on these genes.", "llrrrrrrr",
      " & & & \\multicolumn{3}{c}{Against direct cDNA} & \\multicolumn{3}{c}{Against direct RNA} \\\\\n"
      "\\cmidrule(lr){4-6}\\cmidrule(l){7-9}\nLine & Tool & Genes & Error & Differs & Share of error & Error & Differs & "
      "Share of error", body)

# ---------------------------------------------------------------- shift panels on copied usage
REF = P[P.setting == "reference_prior"]
body, last = [], None
for ln, t, tn in CELLS:
    if t != last:
        body.append(("\\addlinespace\n" if last else "") + group("Reference: " + tn, 9))
        last = t
    r = {p: pick(REF, line=ln, truth=t, panel=p) for p in ("shift", "none", "K")}
    s = r["shift"]
    e = 1000
    body.append([ln, f"{int(s.genes):,}", f"{int(s.panel_genes)}", num(e * (s.error + s.removed), 2)]
                + [num(r[p].share) for p in ("shift", "none", "K")]
                + [ci(e * r[p].excess_over_ref, e * r[p].ci_lo, e * r[p].ci_hi, 2) for p in ("none", "K")])
table("heldout_shift", "hshift",
      "Panels on top of copied usage, with 5,000 long reads. The start error is that of the copied usage before any long "
      "read ($\\times10^{-3}$). The last columns give the mean squared error of no panel and of the K-value panel minus that "
      "of the shift panel ($\\times10^{-3}$), with paired 95\\% bootstrap intervals over genes.", "lrrrrrrll",
      " & & Shift & Start & \\multicolumn{3}{c}{Error removed (\\%)} & \\multicolumn{2}{c}{Shift panel against} \\\\\n"
      "\\cmidrule(lr){5-7}\\cmidrule(l){8-9}\nLine & Genes & genes & error & Shift & No panel & K-value & No panel & K-value",
      body, wide=True)

# ---------------------------------------------------------------- spike-ins
Z = tsv("spikein_summary")
Z = Z[~Z.statement.str.contains(r"\b(?:1|4|16|32) reads")]
ST = {"Spearman, short-to-long distance and short-read error": "Correlation of the short-to-long distance with the short-read error",
      "short-read error minus pooled long-read error": "Short reads alone minus pooled long reads",
      "short alone minus capped, 2 reads": "Short reads alone minus capped estimate, 2 long reads per gene",
      "short alone minus capped, 8 reads": "Short reads alone minus capped estimate, 8 long reads per gene",
      "full minus capped, 2 reads": "Every short read minus capped estimate, 2 long reads per gene",
      "full minus capped, 8 reads": "Every short read minus capped estimate, 8 long reads per gene",
      "long minus capped, 2 reads": "Long reads alone minus capped estimate, 2 long reads per gene",
      "long minus capped, 8 reads": "Long reads alone minus capped estimate, 8 long reads per gene",
      "K panel minus learned panel": "K-value panel minus learned panel, 8 genes and 80 reads",
      "no panel minus learned panel": "No panel minus learned panel, 80 reads",
      "no long reads minus learned panel": "No long reads minus learned panel, 80 reads"}
CRIT = {"S1": "1", "S2": "2", "S3": "3", "S4": "4", "info": ""}
order = {k: i for i, k in enumerate(ST)}
Z = Z.assign(o=Z.statement.map(order)).sort_values("o")
assert Z.o.notna().all()
body = [[ST[r.statement], ci(r.value, r.ci_lo, r.ci_hi, 2 if r.code == "S1" else 3), CRIT[r.code],
         {True: "yes", False: "no", "True": "yes", "False": "no"}.get(r.passed, "")] for r in Z.itertuples()]
table("heldout_spikein", "hspikein",
      "Spike-in check against the known mixture, 23 Sequin genes with two isoforms. Rows after the first are differences in "
      "mean squared usage error. Brackets give 95\\% bootstrap intervals over genes. A criterion is met when every interval "
      "under its number lies above zero.", "llcc", "Quantity & Value & Criterion & Interval above zero", body, wide=True)

# ================================================================ correction of the short reads, both studies
def rng_(v, dec=1, scale=1):
    """Range of a set of values as `lowest to highest`."""
    a, b = (f"{int(x):,}" if dec == 0 else num(scale * x, dec) for x in (min(v), max(v)))
    return a if a == b else f"{a} to {b}"


LB = ["H1975", "H2228", "HCC827", "H211", "H526", "H146", "H69", "SHP77"]
LBT = [("ONT_direct_RNA", "direct RNA"), ("PacBio", "PacBio")]
LB3 = [("ONT_cDNA", "nanopore cDNA")] + LBT
U = tsv("usage_change")
CM = tsv("correct_first_main")
SE = tsv("longbench_same_study_estimates")

# ---------------------------------------------------------------- correction with three short-read tools, SG-NEx
body = []
for ln in LINES:
    a = {t: U[(U.line == ln) & (U.group == "all") & (U.truth == t)] for t, _ in TRUTHS}
    a = {t: (q.iloc[0] if len(q) else None) for t, q in a.items()}
    own = {t: CM[(CM.line == ln) & (CM.truth == t)] for t, _ in TRUTHS}
    for i, (tool, name) in enumerate((("this_paper", "This paper"), ("Salmon", "Salmon"), ("RSEM", "RSEM"))):
        body.append([ln if i == 0 else "", name]
                    + [x for t, _ in TRUTHS for x in ((num(a[t]["short_" + tool], 3), num(a[t]["corrected_" + tool], 3)) if a[t] is not None else ("", ""))])
    body.append(["", "Copied usage"] + [x for t, _ in TRUTHS for x in ("", num(a[t].copied, 3) if a[t] is not None else "")])
    body.append(["", "Own direct cDNA"] + [x for t, _ in TRUTHS for x in ("", num(own[t].error_own_direct_cDNA.iloc[0], 3) if len(own[t]) and t != "direct_cDNA" else "")])
    if ln != LINES[-1]:
        body.append("\\addlinespace\n")
table("heldout_correction", "hcorrection",
      "Mean squared usage error of short-read estimates in SG-NEx before and after the correction with the mean difference "
      "of the calibration lines, added after the test. ``Copied usage'' is the mean long-read usage of the calibration lines and "
      "``own direct cDNA'' the pooled direct cDNA reads of the line itself. Genes have a learned bias (1,720, 1,286, 4,324 and "
      "3,951 in the four lines, and 766, 656 and 1,762 against PacBio).", "llrrrrrr",
      " & " + "".join(f" & \\multicolumn{{2}}{{c}}{{Against {n}}}" for _, n in TRUTHS) + " \\\\\n\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(l){7-8}\n"
      "Line & Estimate" + " & Before & After" * 3, body)
for ln, n in zip(LINES, (1720, 1286, 4324, 3951)):
    assert int(pick(CM, line=ln, truth="direct_RNA").genes) == n
assert [int(pick(CM, line=ln, truth="PacBio").genes) for ln in ("A549", "HepG2", "HEYA8")] == [766, 656, 1762]

# ---------------------------------------------------------------- twelve lines, error and main isoform (Fig. 3a-c)
body = [group("SG-NEx, difference learned from direct cDNA of three calibration lines", 11)]
for t, tn in TRUTHS[1:]:
    for ln in LINES:
        q = CM[(CM.line == ln) & (CM.truth == t)]
        if q.empty:
            continue
        r = q.iloc[0]
        body.append([ln, tn, f"{int(r.genes):,}"] + [num(r["error_" + k], 3) for k in ("short", "corrected", "copied", "own_direct_cDNA")]
                    + [num(100 * r["main_isoform_right_" + k]) for k in ("short", "corrected", "copied", "own_direct_cDNA")])
body += ["\\addlinespace\n", group("LongBench, difference learned from nanopore cDNA of the seven other lines", 11)]
for t, tn in LBT:
    for ln in LB:
        r = pick(SE, line=ln, truth=t, group="all")
        body.append([ln, tn, f"{int(r.genes):,}"] + [num(r[k], 3) for k in ("short", "corrected", "copied", "own_ONT_cDNA")]
                    + [num(100 * r["main_isoform_right_" + k]) for k in ("short", "corrected", "copied", "own_ONT_cDNA")])
table("heldout_twelve", "htwelve",
      "Salmon usage before and after the correction in twelve cell lines, added after the tests. ``Own nanopore cDNA'' is the "
      "cDNA long-read library of the line itself. The last four columns give the share (\\%) of genes whose most used "
      "isoform is the one that the reference reads report.", "llrrrrrrrrr",
      " & & & \\multicolumn{4}{c}{Mean squared usage error} & \\multicolumn{4}{c}{Main isoform as in the reference (\\%)} \\\\\n"
      "\\cmidrule(lr){4-7}\\cmidrule(l){8-11}\n"
      "Line & Reference & Genes" + " & Salmon & Corrected & Copied & Own nanopore cDNA" * 2, body, wide=True)

# ---------------------------------------------------------------- copied usage, correction and their average, gene by gene
CU = tsv("copied_usage")
body = []
for study, lines, refs in (("SG-NEx", LINES, ("direct_RNA", "PacBio")), ("LongBench", LB, ("ONT_direct_RNA", "PacBio"))):
    body.append(group(study, 10))
    for ln in lines:
        row = [ln, f"{int(pick(CU, study=study, line=ln, truth=refs[0]).genes):,}"]
        for t in refs:
            q = CU[(CU.study == study) & (CU.line == ln) & (CU.truth == t)]
            row += ([num(q.iloc[0]["error_" + k], 3) for k in ("corrected", "copied", "average")]
                    + [num(100 * q.iloc[0].share_copied_closer, 0)]) if len(q) else [""] * 4
        body.append(row)
    if study == "SG-NEx":
        body.append("\\addlinespace\n")
table("heldout_copied", "hcopied",
      "Mean squared usage error of corrected Salmon estimates, of usage copied from the calibration lines and of the plain average "
      "of both, added after the tests. ``Closer'' is the share (\\%) of genes in which copied usage is closer to the reference than "
      "corrected usage. The number of genes is that against direct RNA. PacBio covers fewer genes in SG-NEx "
      "(Table~\\ref{tab:hcorrection}).", "lrrrrrrrrr",
      " & & \\multicolumn{4}{c}{Against direct RNA} & \\multicolumn{4}{c}{Against PacBio} \\\\\n"
      "\\cmidrule(lr){3-6}\\cmidrule(l){7-10}\n"
      "Line & Genes" + " & Corrected & Copied & Average & Closer" * 2, body)

# ---------------------------------------------------------------- genes whose main isoform changes between lines
body = [group("SG-NEx, change seen by direct cDNA", 9)]
CH = [("main_isoform_kept", "same"), ("main_isoform_changes", "differs")]
for by, t, tn in (("direct_cDNA", "direct_RNA", "direct RNA"), ("direct_cDNA", "PacBio", "PacBio"), ("direct_RNA", "direct_cDNA", "direct cDNA")):
    if by == "direct_RNA":
        body.append(group("SG-NEx, change seen by direct RNA", 9))
    for g, gn in CH:
        q = U[(U.change_by == by) & (U.truth == t) & (U.group == g)]
        body.append([tn, gn, str(len(q)), rng_(q.genes, 0)]
                    + [rng_(q[k], 3) for k in ("short_Salmon", "corrected_Salmon", "copied", "learned_panel_Salmon")] + [""])
body += ["\\addlinespace\n", group("LongBench, change seen by the other of the two references", 9)]
for t, tn in LBT:
    for g, gn in (("main_isoform_kept", "same"), ("main_isoform_differs", "differs")):
        q = SE[(SE.truth == t) & (SE.group == g)]
        body.append([tn, gn, str(len(q)), rng_(q.genes, 0)]
                    + [rng_(q[k], 3) for k in ("short", "corrected", "copied", "same_study_free_panel", "own_ONT_cDNA")])
table("heldout_change", "hchange",
      "Error for genes whose main isoform is the same as, or differs from, the main isoform of the mean long-read usage of "
      "the calibration lines, added after the tests. Cells give the lowest and highest value over the lines. The panel has 500 "
      "genes in SG-NEx and a free size in LongBench, with 5,000 long reads.", "llrlrrrrr",
      "Reference & Main isoform & Lines & Genes & Salmon & Corrected & Copied & Learned panel & Own nanopore cDNA", body, wide=True)

# ---------------------------------------------------------------- panels with Salmon, RSEM and this paper's estimate
OT = tsv("other_tools")
SIXK = [p for p, _ in SIX]
SHORT = dict(SIX)
body, last = [], None
for ln, t, tn in CELLS:
    if t != last:
        body.append(("\\addlinespace\n" if last else "") + group("Reference: " + tn, 9))
        last = t
    for i, (tool, name) in enumerate((("this_paper", "This paper"), ("Salmon", "Salmon"), ("RSEM", "RSEM"))):
        q = OT[(OT.line == ln) & (OT.truth == t) & (OT.tool == tool)].set_index("panel")
        best = q.loc[SIXK].removed.idxmax()
        body.append([ln if i == 0 else "", name] + [num(100 * q.removed_share[p]) for p in ("learned", "learned_free", "none", "K")]
                    + [f"{num(100 * q.removed_share[best])} ({SHORT[best]})", ci(*q.loc[best, ["excess_over_learned", "lo_learned", "hi_learned"]]),
                       ci(*q.loc["none", ["excess_over_learned_free", "lo_learned_free", "hi_learned_free"]])])
table("heldout_tools", "htools",
      "Panels in the four SG-NEx test lines when the short-read estimate comes from three tools, added after the test. Every "
      "estimate enters with the weight of 10 long reads, and the bias is learned with the same tool in the calibration lines. "
      "``This paper'' rounds the usage and drops the capped fit, so its values differ from Table~\\ref{tab:hrules}. The last "
      "two columns give the mean squared error of the best other rule minus that of the learned 500-gene panel, and of no "
      "panel minus that of the learned panel of free size, with 95\\% bootstrap intervals over genes.", "llrrrrlll",
      " & & \\multicolumn{5}{c}{Error removed (\\%)} & \\multicolumn{2}{c}{Difference in error} \\\\\n\\cmidrule(lr){3-7}\\cmidrule(l){8-9}\n"
      "Line & Tool & Learned & Free size & No panel & K-value & Best other rule & Best other rule & No panel, free size", body, wide=True)

# ================================================================ LongBench
LU, LP, LC = tsv("longbench_universe"), tsv("longbench_panels"), tsv("longbench_criteria")
LS, LX, LD = tsv("longbench_scores"), tsv("longbench_correction"), tsv("longbench_depth")
body = []
for ln in LB:
    r = pick(LU, line=ln)
    body.append([ln, f"{int(r.genes):,}", f"{int(r.with_learned_bias):,}", num(r.median_isoforms, 0)]
                + [f"{r[c]:,.0f}" for c in ("median_short_reads", "median_ONT_cDNA_reads", "median_ONT_direct_RNA_reads", "median_PacBio_reads")]
                + [num(LD[(LD.line == ln) & (LD.truth == t)].short_read_error.mean(), 3) for t, _ in LB3])
table("longbench_lines", "lblines",
      "LongBench cell lines. Reads are medians per gene. The third column counts genes that also have a bias learned in "
      "SG-NEx. The last columns give the mean squared error of the Salmon usage against each long-read type.",
      "lrrrrrrrrrr",
      " & & With SG-NEx & & \\multicolumn{4}{c}{Median reads per gene} & \\multicolumn{3}{c}{Salmon error against} \\\\\n"
      "\\cmidrule(lr){5-8}\\cmidrule(l){9-11}\n"
      "Line & Genes & bias & Isoforms & Short & nanopore cDNA & Direct RNA & PacBio & nanopore cDNA & Direct RNA & PacBio", body, wide=True)

body = []
for t, tn in LB3:
    body.append(("\\addlinespace\n" if body else "") + group("Reference: " + tn, 9))
    for ln in LB:
        r = LD[(LD.line == ln) & (LD.truth == t)].set_index("fifth")
        body.append([ln] + [num(r.short_read_error[q], 3) for q in range(1, 6)] + [num(r.short_read_error[5] / r.short_read_error[1], 2)]
                    + [num(1e3 * r.sampling_error[q], 2) for q in (1, 5)])
table("longbench_depth", "lbdepth",
      "Mean squared error of the Salmon usage in LongBench by fifth of short-read depth, from the shallowest (1) to the deepest (5). The ratio "
      "is fifth 5 over fifth 1. The last two columns give the error that sampling the reads would add to a perfect estimate, $\\sum_i p_i(1-p_i)/n$ "
      "($\\times10^{-3}$).", "lrrrrrrrr",
      " & \\multicolumn{5}{c}{Fifth of read depth} & & \\multicolumn{2}{c}{Sampling error, fifth} \\\\\n\\cmidrule(lr){2-6}\\cmidrule(l){8-9}\n"
      "Line & 1 & 2 & 3 & 4 & 5 & Ratio & 1 & 5", body, size="\\scriptsize")

# ---------------------------------------------------------------- the outside test: scores and correction (criteria 1 and 5)
body = []
for t, tn in LB3:
    body.append(("\\addlinespace\n" if body else "") + group("Reference: " + tn, 7))
    for ln in LB:
        b, k = pick(LS, line=ln, truth=t, score="learned_bias"), pick(LS, line=ln, truth=t, score="K")
        x = pick(LX, line=ln, truth=t, scope="all_transcripts")
        body.append([ln, num(b.spearman, 2), num(k.spearman, 2), ci(k.learned_minus, k.diff_lo, k.diff_hi, 2),
                     num(x.short, 3), num(x.corrected, 3), ci(x.short_minus_corrected, x.lo_short_corrected, x.hi_short_corrected)])
table("longbench_learned", "lblearned",
      "Bias learned in SG-NEx as a score and as a correction in LongBench, for genes with a learned bias. Left: "
      "Spearman correlation with the Salmon error, and the difference between the two scores. Right: Salmon error before and "
      "after the correction with the mean SG-NEx difference. Brackets are 95\\% bootstrap intervals over genes.", "lrrlrrl",
      " & \\multicolumn{3}{c}{Correlation with Salmon error} & \\multicolumn{3}{c}{Salmon error} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(l){5-7}\n"
      "Line & Learned bias & K-value & Difference & Before & After & Difference", body, size="\\scriptsize")

# ---------------------------------------------------------------- the outside test: panels (criteria 2 to 4)
LN = {"expr": "highest expression", "lowdepth": "fewest short reads", "K_expr50": "K, expressed genes", "K": "K-value"}
body = []
for t, tn in LBT:
    body.append(("\\addlinespace\n" if body else "") + group("Reference: " + tn, 9))
    for ln in LB:
        q = LP[(LP.line == ln) & (LP.truth == t) & (LP.budget == 5000)].set_index("panel")
        c = {k: pick(LC, line=ln, truth=t, criterion=k) for k in ("X2a", "X2b", "X3")}
        best = q.loc[list(LN)].removed.idxmax()
        body.append([ln] + [num(100 * q.removed_share[p]) for p in ("learned", "learned_free", "none", "K")] + [f"{num(100 * q.removed_share[best])} ({LN[best]})"]
                    + [ci(1e3 * c[k].value, 1e3 * c[k].ci_lo, 1e3 * c[k].ci_hi, 1) for k in ("X2a", "X2b", "X3")])
table("longbench_test", "lbtest",
      "Panels in LongBench with the bias learned in SG-NEx and 5,000 long reads. The last columns give the mean squared error "
      "of the K-value panel and of the best other rule minus that of the learned 500-gene panel, and of no panel minus that of "
      "the learned panel of free size ($\\times10^{-3}$), with 95\\% bootstrap intervals over genes.", "lrrrrllll",
      " & \\multicolumn{5}{c}{Salmon error removed (\\%)} & \\multicolumn{3}{c}{Difference in error ($\\times10^{-3}$)} \\\\\n\\cmidrule(lr){2-6}\\cmidrule(l){7-9}\n"
      "Line & Learned & Free size & No panel & K-value & Best other rule & K-value & Best other rule & No panel, free size", body, wide=True)

# ---------------------------------------------------------------- calibration inside LongBench
SP = tsv("longbench_same_study_panels")
SS = tsv("longbench_same_study_scores")
body = []
for t, tn in LBT:
    body.append(("\\addlinespace\n" if body else "") + group("Reference: " + tn, 10))
    for ln in LB:
        g = {(p, a): pick(SP, line=ln, truth=t, budget=5000, panel=p, against=a) for p in ("same_study", "same_study_free") for a in ("none", "K", "best_rule")}
        d = lambda p, a: ci(1e3 * g[p, a].gain, 1e3 * g[p, a].ci_lo, 1e3 * g[p, a].ci_hi, 1)
        f = g["same_study_free", "none"]
        body.append([ln, num(pick(SS, line=ln, truth=t, score="same_study_bias").spearman, 2), num(pick(SS, line=ln, truth=t, score="K").spearman, 2),
                     num(100 * g["same_study", "none"].removed_share), f"{num(100 * f.removed_share)} ({int(f.panel_genes):,})",
                     num(100 * f.removed_share_against), num(100 * g["same_study", "K"].removed_share_against),
                     num(100 * g["same_study", "best_rule"].removed_share_against), d("same_study", "best_rule"), d("same_study_free", "none")])
table("longbench_same", "lbsame",
      "Panels in LongBench with the bias learned from the nanopore cDNA reads of the seven other LongBench lines, 5,000 long "
      "reads. This comparison had no criterion and was analysed after the test of Table~\\ref{tab:lbtest}. The number of genes of the free "
      "panel is in parentheses. The best other rule is highest expression in every row. Differences are mean squared error of the other design minus "
      "that of the learned panel ($\\times10^{-3}$), with 95\\% bootstrap intervals over genes.", "lrrrrrrrll",
      " & \\multicolumn{2}{c}{Correlation with error} & \\multicolumn{5}{c}{Salmon error removed (\\%)} & \\multicolumn{2}{c}{Difference in error} \\\\\n"
      "\\cmidrule(lr){2-3}\\cmidrule(lr){4-8}\\cmidrule(l){9-10}\n"
      "Line & Learned & K-value & Learned & Free size & No panel & K-value & Best rule & Best rule & No panel, free size", body, wide=True)
assert set(SP[(SP.budget == 5000) & (SP.against == "best_rule")].rule) == {"expr"}

# budgets, and one calibration line at a time
ONE = tsv("longbench_same_study_one_line")
body = []
for B in (1000, 5000, 30000):
    for p, pn in (("same_study", "500 genes"), ("same_study_free", "free size")):
        q = SP[(SP.budget == B) & (SP.panel == p)]
        cells = [f"{B:,}" if p == "same_study" else "", "seven lines", pn, rng_(q.panel_genes, 0)]
        n = {a: q[q.against == a] for a in ("none", "K", "best_rule")}
        cells += [rng_(n["none"].removed_share, 1, 100), rng_(n["none"].removed_share_against, 1, 100)]
        cells += [f"{int((n[a].ci_lo > 0).sum())} of {len(n[a])}" for a in ("none", "K", "best_rule")]
        body.append(cells)
    if B == 5000:
        for p, pn in (("one_line", "500 genes"), ("one_line_free", "free size")):
            q = ONE[ONE.panel == p]
            body.append(["", "one line", pn, rng_(q.panel_genes, 0), rng_(q.removed_share, 1, 100), ""]
                        + [f"{int((q['lo_' + a] > 0).sum())} of {len(q)}" for a in ("none", "K", "best_rule")])
table("longbench_budget", "lbbudget",
      "Read budgets and calibration lines for panels learned inside LongBench. Shares are the lowest and highest value over eight "
      "lines and two references (direct RNA and PacBio). With one calibration line, every one of the 56 ordered pairs of lines is scored against both "
      "references. The last columns count comparisons whose 95\\% interval lies above zero in favour of the learned panel.",
      "rllrrrlll",
      " & Bias learned & & & \\multicolumn{2}{c}{Error removed (\\%)} & \\multicolumn{3}{c}{Interval above zero against} \\\\\n\\cmidrule(lr){5-6}\\cmidrule(l){7-9}\n"
      "Reads & from & Panel & Genes & Learned & No panel & No panel & K-value & Best other rule", body, wide=True)

# ---------------------------------------------------------------- long reads on top of the corrected estimate
CF, LF = tsv("correct_first"), tsv("longbench_same_study_correct_first")
body = []
for name, tab, truths in (("SG-NEx", CF, TRUTHS), ("LongBench", LF, LBT)):
    body.append(("\\addlinespace\n" if body else "") + group(name, 7))
    for t, tn in truths:
        for w in (10, 30):
            q = tab[(tab.truth == t) & (tab.weight == w)]
            one = q[(q.budget == 5000) & (q.panel == "none")]
            row = [tn if w == 10 else "", rng_(one.removed_by_correction, 1, 100) if w == 10 else "", str(w)]
            for B, ps in ((5000, ("residual", "none")), (30000, ("residual_free", "none"))):
                row += [rng_(q[(q.budget == B) & (q.panel == p)].removed_by_reads, 1, 100) for p in ps]
            body.append(row)
table("heldout_after", "hafter",
      "New long reads on top of the corrected Salmon usage, added after the tests. The first numeric column is the share of the "
      "Salmon error that the correction removes, over all evaluated genes. The others are the share of the remaining error that "
      "new reads remove, as lowest and highest value over the lines. ``Panel'' takes genes by the error that the correction left in "
      "the calibration lines, with 500 genes at 5,000 reads and a free size at 30,000. The weight is that of the corrected usage in long reads.",
      "lrrrrrr",
      " & Removed by & & \\multicolumn{2}{c}{5,000 reads (\\%)} & \\multicolumn{2}{c}{30,000 reads (\\%)} \\\\\n\\cmidrule(lr){4-5}\\cmidrule(l){6-7}\n"
      "Reference & correction (\\%) & Weight & Panel & No panel & Panel & No panel", body)

# ================================================================ long-read tools
RD, RT, RP = tsv("reference_tools_distance"), tsv("reference_tools_transfer"), tsv("reference_tools_panels")
NM = {"Salmon": "Salmon", "own_cDNA": "direct cDNA, this paper", "NanoCount_dRNA": "direct RNA, NanoCount", "bambu_dRNA": "direct RNA, bambu",
      "NanoCount_PacBio": "PacBio, NanoCount", "bambu_PacBio": "PacBio, bambu", "Oarfish_cDNA": "nanopore cDNA, Oarfish", "Oarfish_dRNA": "direct RNA, Oarfish",
      "Oarfish_PacBio": "PacBio, Oarfish"}
body = []
for st in ("SG-NEx", "LongBench"):
    body.append(("\\addlinespace\n" if body else "") + group(st, 5))
    q = RD[RD.study == st]
    for (a, b), r in q.groupby(["a", "b"], sort=False):
        body.append([NM[a], NM[b], str(len(r)), num(r.distance.mean(), 3), rng_(r.distance, 3)])
table("reference_distance", "reftools",
      "Mean squared distance between two usage estimates of the same cell line, added after the tests. SG-NEx rows use genes "
      "with enough reads in both estimates.", "llrrr", "Estimate 1 & Estimate 2 & Lines & Mean & Lowest to highest", body, size="\\scriptsize")

KEY = [("SG-NEx", k) for k in ("own_cDNA", "NanoCount_dRNA", "bambu_dRNA", "NanoCount_PacBio", "bambu_PacBio")] + [("LongBench", k) for k in ("Oarfish_cDNA", "Oarfish_dRNA", "Oarfish_PacBio")]
SHN = {"own_cDNA": "cDNA", "NanoCount_dRNA": "RNA, N", "bambu_dRNA": "RNA, b", "NanoCount_PacBio": "PacBio, N", "bambu_PacBio": "PacBio, b",
       "Oarfish_cDNA": "cDNA", "Oarfish_dRNA": "RNA", "Oarfish_PacBio": "PacBio"}
RT["cut"] = 100 * (1 - RT.corrected_error / RT.mean_error)
body = []
for what, title, dec in (("cut", "Share of the Salmon error that the correction removes (\\%)", 0), ("spearman", "Spearman correlation of the learned bias with the Salmon error", 2)):
    body.append(("\\addlinespace\n" if body else "") + group(title, 9))
    for s, k in KEY:
        body.append([s + ", " + NM[k].replace(", this paper", "").replace(", Oarfish", "")]
                    + [num(RT[(RT.learned_in == s) & (RT.learned_from == k) & (RT.tested_in == s2) & (RT.truth == k2)][what].mean(), dec) for s2, k2 in KEY])
table("reference_transfer", "reftransfer",
      "Transfer of the learned bias between long-read references and between studies, added after the tests. Rows are the reads and tool that the "
      "difference was learned from, columns those that define the error (N, NanoCount; b, bambu). In SG-NEx the calibration lines "
      "teach and the test lines are scored, in LongBench the seven other lines teach. Cells are means over the scored lines. A negative share means that the "
      "correction raises the error.", "lrrrrrrrr",
      " & \\multicolumn{5}{c}{SG-NEx} & \\multicolumn{3}{c}{LongBench} \\\\\n\\cmidrule(lr){2-6}\\cmidrule(l){7-9}\nLearned from & "
      + " & ".join(SHN[k] for _, k in KEY), body, wide=True)

body, last = [], None
for t, tn in (("bambu_dRNA", "direct RNA with bambu"), ("bambu_PacBio", "PacBio with bambu")):
    body.append(("\\addlinespace\n" if body else "") + group("Reference: " + tn, 8))
    for ln in LINES:
        q = RP[(RP.line == ln) & (RP.truth == t)].set_index("panel")
        if q.empty:
            continue
        a, f = q.loc["learned"], q.loc["learned_free"]
        body.append([ln] + [num(100 * q.removed_share[p]) for p in ("learned", "learned_free", "none", "K")]
                    + [ci(a.gain_over_best_rule, a.lo_best_rule, a.hi_best_rule), ci(a.gain_over_none, a.lo_none, a.hi_none), ci(f.gain_over_none, f.lo_none, f.hi_none)])
table("reference_panels", "refpanels",
      "Learned panels in SG-NEx scored against direct RNA and PacBio reads counted with bambu, added after the test. "
      "The bias is still learned from direct cDNA, and panels hold 500 genes with 5,000 long reads. Differences are mean squared error of the other design minus that of the "
      "learned panel, with 95\\% bootstrap intervals over genes.", "lrrrrlll",
      " & \\multicolumn{4}{c}{Error removed (\\%)} & \\multicolumn{3}{c}{Difference in error} \\\\\n\\cmidrule(lr){2-5}\\cmidrule(l){6-8}\n"
      "Line & Learned & Free size & No panel & K-value & Best other rule & No panel & No panel, free size", body, wide=True)

BI = tsv("budget_intervals")
BI = BI[BI.against == "none"]
body = []
for t, tn in TRUTHS:
    body.append(("\\addlinespace\n" if body else "") + group("Reference: " + tn, 7))
    for ln in LINES:
        if BI[(BI.line == ln) & (BI.truth == t)].empty:
            continue
        row = [ln]
        for n, p in ((1000, "free"), (5000, "500"), (5000, "free"), (5000, "free_half_on_target"), (30000, "500"), (30000, "free")):
            r = pick(BI, line=ln, truth=t, reads=n, panel=p)
            row.append(ci(1000 * r.difference, 1000 * r.ci_lo, 1000 * r.ci_hi, 1))
        body.append(row)
table("heldout_budget_ci", "hbudget",
      "Learned panels against sequencing without a panel at three read budgets. Cells give the mean squared error without a panel minus that "
      "with the panel ($\\times10^{-3}$), with paired 95\\% bootstrap intervals over genes. ``Half on target'' gives the panel genes half of the reads. "
      "Values come from the error curves of single genes. Panels of free size hold fewer than 500 genes at 1,000 reads.",
      "lllllll", " & 1,000 reads & \\multicolumn{3}{c}{5,000 reads} & \\multicolumn{2}{c}{30,000 reads} \\\\\n\\cmidrule(lr){2-2}\\cmidrule(lr){3-5}\\cmidrule(l){6-7}\n"
      "Line & Free size & 500 genes & Free size & Free size, half on target & 500 genes & Free size", body, wide=True)
# ---------------------------------------------------------------- calibration: split of the disagreement
LT = {"SG-NEx": [("direct_cDNA", "direct cDNA"), ("direct_RNA", "direct RNA"), ("PacBio", "PacBio")],
      "LongBench": [("ONT_cDNA", "nanopore cDNA"), ("ONT_direct_RNA", "direct RNA"), ("PacBio", "PacBio")]}
CO = tsv("calibration_offset")
body = []
for study, types in LT.items():
    for t, tn in types:
        r = pick(CO, study=study, truth=t)
        body.append([study if t == types[0][0] else "", tn, f"{r.lines}", f"{r.genes:,}", num(r.disagreement, 3), num(r.shared, 3),
                     f"{num(100 * r.shared_share)} ({num(100 * r.ci_lo)}, {num(100 * r.ci_hi)})", num(r.line_specific, 4), num(r.between_lines, 4),
                     num(r.shared / r.between_lines), num(r.line_specific / r.between_lines)])
table("calibration_offset", "caloffset",
      "Split of the squared disagreement between Salmon and long reads. The shared part is the squared norm of the offset. $E$ is the "
      "variance over lines of the difference between short-read and long-read usage, and $C$ the variance over lines of long-read usage. "
      "Values are means over genes that at least two lines cover. Brackets are 95\\% bootstrap intervals over genes.", "llrrrrlrrrr",
      " & & & & Dis- & Shared & Shared part & & & Shared & \\\\\n"
      "Study & Long reads & Lines & Genes & agreement & part & (\\% of all) & $E$ & $C$ & part$/C$ & $E/C$", body, wide=True)

# ---------------------------------------------------------------- calibration: error of every line
CE = tsv("calibration_error")
SG = {"SG-NEx": LINES, "LongBench": LB}
body = []
for study, types in LT.items():
    for t, tn in types:
        body.append(("\\addlinespace\n" if body else "") + group(f"{study}, against {tn}", 9))
        for ln in SG[study]:
            q = CE[(CE.study == study) & (CE.line == ln) & (CE.truth == t) & (CE.group == "all")]
            if q.empty:
                continue
            r = q.iloc[0]
            row = [ln, f"{r.genes:,}", num(r.error_short, 3), num(r.error_calibrated, 3)]
            for k in ("short", "copied", "corrected", "own_library"):
                same = k == "own_library" and t == types[0][0]
                row.append("" if same else ci(1000 * r[k + "_minus_calibrated"], 1000 * r["lo_" + k], 1000 * r["hi_" + k], 1))
            body.append(row + [f"{num(100 * r.main_isoform_short)} / {num(100 * r.main_isoform_calibrated)}"])
table("calibration_error", "calerror",
      "Calibrated Salmon usage in 12 cell lines. Differences are the mean squared usage error of another estimate minus that of "
      "the calibrated usage ($\\times10^{-3}$), with 95\\% bootstrap intervals over genes. Values above zero favour calibration. The own library is the direct "
      "cDNA (SG-NEx) or nanopore cDNA (LongBench) library of the line, the read type of the calibration. The last column is the share of "
      "genes whose main isoform is that of the reference, before and after calibration.", "lrrrlllll",
      " & & \\multicolumn{2}{c}{Error} & \\multicolumn{4}{c}{Error of another estimate minus the calibrated error} & Main isoform \\\\\n"
      "\\cmidrule(lr){3-4}\\cmidrule(lr){5-8}\n"
      "Line & Genes & Salmon & Calibrated & Salmon & Copied usage & Full offset & Own library & as in reference (\\%)", body, wide=True)

# ---------------------------------------------------------------- calibration: genes that keep or change their main isoform
body = []
for study, types in LT.items():
    for t, tn in types[1:]:
        for g, gn in (("main_isoform_kept", "same"), ("main_isoform_differs", "different")):
            q = CE[(CE.study == study) & (CE.truth == t) & (CE.group == g)]
            every = CE[(CE.study == study) & (CE.truth == t) & (CE.group == "all")]
            share = 100 * q.genes.values / every.genes.values
            assert list(q.line) == list(every.line)
            body.append([study if (t, g) == (types[1][0], "main_isoform_kept") else "", tn if g == "main_isoform_kept" else "", gn, f"{len(q)}", rng_(share, 1)]
                        + [num(q["error_" + k].mean(), 3) for k in ("short", "calibrated", "copied", "corrected", "own_library")]
                        + [f"{num(100 * q.main_isoform_short.mean())} / {num(100 * q.main_isoform_calibrated.mean())}"])
    if study == "SG-NEx":
        body.append("\\addlinespace\n")
table("calibration_groups", "calgroups",
      "Calibration by whether the main isoform of a gene is the same in the scored line and in the calibration lines. The main isoform of the scored line comes from the "
      "long-read type that neither calibrates nor scores (LongBench) or from the direct cDNA of the line (SG-NEx). Errors and shares of main isoforms are means over lines.",
      "lllrlrrrrrl", " & & Main & & Genes & \\multicolumn{5}{c}{Mean squared usage error} & Main isoform \\\\\n\\cmidrule(lr){6-10}\n"
      "Study & Reference & isoform & Lines & (\\%) & Salmon & Calibrated & Copied & Full offset & Own library & as in reference (\\%)", body, wide=True)

# ---------------------------------------------------------------- calibration: weight, number of lines, changes between lines
CW = tsv("calibration_weight")
W = sorted(CW.weight.unique())
body = []
for role, study in (("test", "SG-NEx"), ("calibration", "SG-NEx"), ("test", "LongBench")):
    types = LT[study]
    body.append(("\\addlinespace\n" if body else "") + group({"test": "SG-NEx test lines", "calibration": "SG-NEx calibration lines, each calibrated on the other two"}[role]
                                                             if study == "SG-NEx" else "LongBench, each line calibrated on the other seven", 2 + len(W)))
    for t, tn in types:
        q = CW[(CW.study == study) & (CW.role == role) & (CW.truth == t)]
        if q.empty:
            continue
        m = q.groupby("weight").error.mean()
        body.append([tn, f"{q.line.nunique()}"] + [("\\textbf{%s}" if m[w] == m.min() else "%s") % num(m[w], 4) for w in W])
table("calibration_weight", "calweight",
      "Mean squared usage error of calibrated Salmon usage by the weight $w$ of the short-read change, averaged over lines. Weight 0 is copied usage and weight 1 the "
      "full offset. Bold marks the smallest value of a row.", "lr" + "r" * len(W),
      " & & \\multicolumn{%d}{c}{Weight $w$} \\\\\n\\cmidrule(l){3-%d}\nReference & Lines & " % (len(W), 2 + len(W)) + " & ".join(f"{w:g}" for w in W), body, wide=True)

CL = tsv("calibration_lines")
body = []
for study, types in LT.items():
    for t, tn in types[1:]:
        q = CL[(CL.study == study) & (CL.truth == t)].groupby(["calibration_lines", "line"])[["error", "main_isoform"]].mean().groupby("calibration_lines").mean()
        k = CL[CL.study == study].calibration_lines.max()
        for c, n, f in (("error", "error", lambda x: num(x, 3)), ("main_isoform", "main isoform (\\%)", lambda x: num(100 * x))):
            body.append([study if (t, c) == (types[1][0], "error") else "", tn if c == "error" else "", n] + [f(q[c][i]) if i <= k else "" for i in range(8)])
table("calibration_lines", "callines",
      "Calibrated Salmon usage by the number of calibration lines. Every choice of calibration lines was used, and values are means over choices and then over the "
      "scored lines. No calibration line means Salmon usage as it is.", "lllrrrrrrrr",
      " & & & \\multicolumn{8}{c}{Number of calibration lines} \\\\\n\\cmidrule(l){4-11}\n"
      "Study & Reference & Measure & " + " & ".join(map(str, range(8))), body, wide=True)

CR = tsv("calibration_reads").assign(reads_per_library=lambda d: d.reads_per_library.astype(str))
READS = ["30000", "100000", "300000", "1000000", "3000000", "10000000", "all"]
body = []
for t, tn in LT["LongBench"][1:]:
    body.append(("\\addlinespace\n" if body else "") + group(f"Against {tn}", 8))
    for est, k, n in (("calibrated", 1, "Calibrated, one line"), ("calibrated", 3, "Calibrated, three lines"), ("calibrated", 7, "Calibrated, seven lines"),
                      ("copied", 7, "Copied usage, seven lines"), ("own_library", 0, "Library of the line itself")):
        q = CR[(CR.truth == t) & (CR.estimate == est) & (CR.calibration_lines == k)].groupby("reads_per_library").error.mean()
        body.append([n] + [num(q[r], 4) for r in READS])
table("calibration_reads", "calreads",
      "Mean squared usage error in LongBench by the number of nanopore cDNA reads per library, averaged over the eight lines. Reads were thinned three times. Long-read usage "
      "of a library includes the Salmon usage of the same line with the weight of 10 reads.", "lrrrrrrr",
      " & \\multicolumn{7}{c}{Reads per library} \\\\\n\\cmidrule(l){2-8}\nEstimate & 30,000 & 100,000 & 300,000 & 1 million & 3 million & 10 million & all", body, wide=True)

CC = tsv("calibration_changes")
body = []
for study, types in LT.items():
    for t, tn in types[1:]:
        for g, gn in (("all", "all"), ("changed", "changed")):
            q = CC[(CC.study == study) & (CC.truth == t) & (CC.group == g)]
            body.append([study if (t, g) == (types[1][0], "all") else "", tn if g == "all" else "", gn, f"{len(q)}", f"{q.genes.min():,}--{q.genes.max():,}"]
                        + [num(q[c].mean(), 3) for c in ("level_error_short", "change_size", "change_error_short", "change_error_library")])
    if study == "SG-NEx":
        body.append("\\addlinespace\n")
table("calibration_changes", "calchanges",
      "Change in usage between two lines, by short reads and by cDNA libraries. The level error is the squared error of Salmon usage within a line. The size of a change is its squared "
      "norm in the reference. Values are means over genes and then over pairs of lines. Changed genes have a squared change of at least 0.18 in a read type that does not score.",
      "lllrlrrrr", " & & & & Genes & Level error, & Size of & \\multicolumn{2}{c}{Squared error of the change} \\\\\n\\cmidrule(l){8-9}\n"
      "Study & Reference & Genes & Pairs & per pair & short reads & change & Short reads & cDNA library", body, wide=True)
# ---------------------------------------------------------------- calibration: genes without a calibration line, long-read types, spike-ins
CV = tsv("calibration_coverage")
body = []
for study, types in LT.items():
    body.append(("\\addlinespace\n" if body else "") + group(study, 13))
    for ln in SG[study]:
        row = [ln]
        for t, _ in types:
            q = CV[(CV.study == study) & (CV.line == ln) & (CV.truth == t)]
            row += [""] * 4 if q.empty else [f"{q.genes.iloc[0]:,}"] + [num(100 * q[c].iloc[0]) for c in ("covered_share", "removed_covered", "removed_all")]
        body.append(row)
table("calibration_coverage", "calcoverage",
      "Share of the Salmon error that calibration removes in the genes that a calibration line covers and in all evaluated genes. A gene without a calibration line "
      "keeps its Salmon usage. The cDNA is direct cDNA in SG-NEx and nanopore cDNA in LongBench, the read type of the calibration.", "l" + "r" * 12,
      " & \\multicolumn{4}{c}{Against cDNA} & \\multicolumn{4}{c}{Against direct RNA} & \\multicolumn{4}{c}{Against PacBio} \\\\\n"
      "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(l){10-13}\n"
      + "".join(" & & Covered & \\multicolumn{2}{c}{Removed (\\%)}" for _ in range(3)) + " \\\\\n"
      "Line" + " & Genes & (\\%) & Covered & All" * 3, body, wide=True)

CP = tsv("calibration_protocols")
TYPE = {"direct_cDNA": "direct cDNA", "direct_RNA": "direct RNA", "PacBio": "PacBio", "ONT_cDNA": "nanopore cDNA", "ONT_direct_RNA": "direct RNA"}
body = []
for study in LT:
    for k, r in enumerate(CP[CP.study == study].itertuples()):
        body.append([study if k == 0 else "", f"{TYPE[r.type_a]} and {TYPE[r.type_b]}", f"{r.lines}", f"{r.genes:,}", num(r.disagreement, 3), num(r.shared, 3),
                     f"{num(100 * r.shared_share)} ({num(100 * r.ci_lo)}, {num(100 * r.ci_hi)})", num(r.line_specific, 4)])
table("calibration_protocols", "calprotocols",
      "Split of the squared disagreement between two long-read types into a part shared by the lines and a line-specific part. Definitions are those of "
      "Table~\\ref{tab:caloffset}, with 95\\% bootstrap intervals over genes.", "llrrrrlr",
      " & & & & Dis- & Shared & Shared part & Line-specific \\\\\nStudy & Long-read types & Lines & Genes & agreement & part & (\\% of all) & part", body, wide=True)

CS = tsv("calibration_spikein_mean")
body = []
for r in CS.iloc[[3, 0, 1, 2]].itertuples():
    body.append([r.kit, TYPE[r.library], f"{r.lines}", f"{r.genes}", num(r.error_short, 3), num(r.error_calibrated, 3), num(r.error_own_library, 3),
                 ci(r.short_minus_calibrated, r.lo_short, r.hi_short), ci(r.own_library_minus_calibrated, r.lo_own_library, r.hi_own_library, 4)])
table("calibration_spikein", "calspikein",
      "Calibrated usage of spike-in genes against their known amounts. Errors are mean squared usage errors over genes. Values of a difference above zero favour "
      "calibration, with 95\\% bootstrap intervals over genes.", "llrrrrrll",
      " & Calibrating & & & \\multicolumn{3}{c}{Error} & \\multicolumn{2}{c}{Error minus calibrated error} \\\\\n\\cmidrule(lr){5-7}\\cmidrule(l){8-9}\n"
      "Kit & reads & Data sets & Genes & Short reads & Calibrated & Own library & Short reads & Own library", body, wide=True)

# ---------------------------------------------------------------- GTEx tissues
TISSUE = {"Brain - Cerebellar Hemisphere": "Cerebellar hemisphere", "Brain - Frontal Cortex (BA9)": "Frontal cortex", "Brain - Putamen (basal ganglia)": "Putamen",
          "Cells - Cultured fibroblasts": "Cultured fibroblasts", "Heart - Atrial Appendage": "Atrial appendage", "Heart - Left Ventricle": "Left ventricle",
          "Liver": "Liver", "Lung": "Lung", "Muscle - Skeletal": "Skeletal muscle"}
SINGLE = {"Adipose - Subcutaneous": "Subcutaneous adipose", "Brain - Anterior cingulate cortex (BA24)": "Anterior cingulate cortex",
          "Brain - Caudate (basal ganglia)": "Caudate", "Breast - Mammary Tissue": "Breast", "Pancreas": "Pancreas"}
GC = tsv("gtex_criteria").set_index("code")
STATEMENT = [("G1", "Calibration with the same tissue lowers the RSEM error", "samples"),
             ("G2", "The shared offset is more than half of the disagreement", "tissues"),
             ("G3", "Calibration with another tissue lowers the RSEM error", "ordered pairs of tissues"),
             ("G4a", "Calibrated usage has a lower error than copied usage, same tissue", "tissues"),
             ("G4b", "Calibrated usage has a lower error than copied usage, another tissue", "ordered pairs of tissues")]
table("gtex_criteria", "gtexcriteria",
      "Criteria of the GTEx test. A case passes if the 95\\% bootstrap interval over genes lies above zero, or above one half for the shared part. A criterion is met if every case passes.",
      "llrl", "Criterion & Cases & Passed & Met",
      [[text, unit, f"{GC.passed[c]} of {GC.cells[c]}", "yes" if GC.result[c] == "pass" else "no"] for c, text, unit in STATEMENT])

GO = tsv("gtex_offset").set_index("tissue")
body = []
for t, tn in {**TISSUE, "all samples": "All samples of the test"}.items():
    r = GO.loc[t]
    if t == "all samples":
        body.append("\\addlinespace\n")
    body.append([tn, f"{r.samples:.0f}", f"{r.genes:,.0f}", num(r.disagreement, 3), f"{num(100 * r.shared_share)} ({num(100 * r.ci_lo)}, {num(100 * r.ci_hi)})",
                 num(r.sample_specific, 4), num(r.between_samples, 4), num(r.disagreement * r.shared_share / r.between_samples),
                 num(r.sample_specific / r.between_samples, 2)])
table("gtex_offset", "gtexoffset",
      "Split of the squared disagreement between RSEM and nanopore cDNA in GTEx. $E$ is the variance over samples of the difference between short-read and long-read "
      "usage, and $C$ the variance over samples of long-read usage. Values are means over genes that at least two samples cover, with 95\\% bootstrap intervals over genes.",
      "lrrrlrrrr", " & & & Dis- & Shared part & & & Shared & \\\\\nTissue & Samples & Genes & agreement & (\\% of all) & $E$ & $C$ & part$/C$ & $E/C$", body, wide=True)

GT = tsv("gtex_tissue")
GE = tsv("gtex_error")


def gtex_row(name, n, r):
    return [name, n, f"{r.genes:,.0f}", num(r.error_short, 3), num(r.error_calibrated, 4), num(r.error_copied, 4), num(r.error_full_offset, 4)] + [
        ci(1000 * r[k + "_minus_calibrated"], 1000 * r["lo_" + k], 1000 * r["hi_" + k], 1) for k in ("copied", "full_offset")] + [
        f"{num(100 * r.main_isoform_short)} to {num(100 * r.main_isoform_calibrated)}"]


body = [group("Calibrated with the other donors of the tissue", 10)]
body += [gtex_row(tn, f"{pick(GT, tissue=t, source='same').samples}", pick(GT, tissue=t, source="same")) for t, tn in TISSUE.items()]
body += ["\\addlinespace\n" + group("Calibrated with all other tissues", 10)]
body += [gtex_row(tn, f"{pick(GT, tissue=t, source='other').samples}", pick(GT, tissue=t, source="other")) for t, tn in TISSUE.items()]
body += ["\\addlinespace\n" + group("Tissues with one sample, calibrated with all other tissues", 10)]
body += [gtex_row(tn, "1", pick(GE, tissue=t, source="other")) for t, tn in SINGLE.items()]
table("gtex_tissue", "gtextissue",
      "Calibrated RSEM usage in GTEx against the nanopore cDNA of the same sample. Genes, errors and shares of main isoforms are means over samples. Differences are the error of copied usage or of the "
      "full offset minus the calibrated error ($\\times10^{-3}$), with 95\\% bootstrap intervals over genes. Values above zero favour calibration. The last column is the "
      "share of genes whose main isoform is that of the nanopore cDNA, before and after calibration.", "lrrrrrrlll",
      " & & & \\multicolumn{4}{c}{Error} & \\multicolumn{2}{c}{Error minus calibrated error} & Main isoform \\\\\n\\cmidrule(lr){4-7}\\cmidrule(lr){8-9}\n"
      "Tissue & Samples & Genes & RSEM & Calibrated & Copied & Full offset & Copied & Full offset & as in reference (\\%)", body, wide=True)

body = []
for t, tn in TISSUE.items():
    row = [tn]
    for s in TISSUE:
        r = pick(GT, tissue=t, source="same" if s == t else s)
        row.append(("\\emph{%s / %s}" if s == t else "%s / %s") % (num(1000 * r.error_calibrated), num(1000 * r.error_copied)))
    body.append(row)
table("gtex_pairs", "gtexpairs",
      "Error of calibrated usage and of copied usage ($\\times10^{-3}$, calibrated / copied) by the tissue that calibrates. Values are means over the samples of the scored tissue. Samples of the "
      "scored donor were left out of the calibration. The diagonal (italic) uses the other donors of the same tissue.", "l" + "r" * 9,
      " & \\multicolumn{9}{c}{Calibrating tissue} \\\\\n\\cmidrule(l){2-10}\nScored tissue & "
      + " & ".join(n.replace(" ", " \\\\ ").join(("\\shortstack[r]{", "}")) for n in TISSUE.values()), body, wide=True)

GW = tsv("gtex_weight")
nine = set(GW[GW.source == "same"]["sample"])
W = sorted(GW.weight.unique())
body = []
for q, name in ((GW[GW.source == "same"], "Same tissue"), (GW[(GW.source == "other") & GW["sample"].isin(nine)], "All other tissues, same samples"), (GW[GW.source == "other"], "All other tissues, every sample")):
    m = q.groupby("weight").error.mean()
    body.append([name, f"{q['sample'].nunique()}"] + [("\\textbf{%s}" if m[w] == m.min() else "%s") % num(1000 * m[w]) for w in W])
table("gtex_weight", "gtexweight",
      "Mean error in GTEx ($\\times10^{-3}$) by the weight $w$ of the short-read change. Weight 0 is copied usage and weight 1 the full offset. Bold marks the smallest value of a row.",
      "lr" + "r" * len(W), " & & \\multicolumn{%d}{c}{Weight $w$} \\\\\n\\cmidrule(l){3-%d}\nCalibration samples & Samples & " % (len(W), 2 + len(W)) + " & ".join(f"{w:g}" for w in W), body, wide=True)

GN = tsv("gtex_number")
M = GN.groupby(["tissue", "calibration_samples"]).error.mean().unstack()
body = [[tn] + [num(1000 * M.loc[t, k]) if k in M and pd.notna(M.loc[t, k]) else "" for k in range(7)] for t, tn in TISSUE.items()]
ALL = GN.groupby("calibration_samples").error.mean()
body += ["\\addlinespace\n", ["Mean over samples"] + [num(1000 * ALL[k]) if k <= 4 else "" for k in range(7)]]
table("gtex_number", "gtexnumber",
      "Mean error in GTEx ($\\times10^{-3}$) by the number of calibration donors of the same tissue, averaged over every choice of donors. Genes are those that all donors of the tissue together "
      "cover. A gene that the chosen donors do not cover keeps its RSEM usage. Zero donors means RSEM usage as it is. The mean stops at four, the largest number that every tissue has.", "lrrrrrrr",
      " & \\multicolumn{7}{c}{Number of calibration donors} \\\\\n\\cmidrule(l){2-8}\nTissue & " + " & ".join(map(str, range(7))), body)

GL = tsv("gtex_library")
body = []
for kind, name in (("repeat", "Repeat nanopore cDNA library"), ("direct_cDNA", "Direct cDNA library, fibroblasts")):
    body.append(("\\addlinespace\n" if body else "") + group(name, 9))
    for by, g, gn in (("first", "all", "all genes"), ("second", "all", "all genes"), ("first", "main_isoform_kept", "same main isoform"),
                      ("first", "main_isoform_differs", "different main isoform")):
        q = GL[(GL.kind == kind) & (GL.scored_by == by) & (GL.group == g)]
        body.append([gn, {"first": "first", "second": "second"}[by], f"{len(q)}", f"{q.genes.mean():,.0f}"]
                    + [num(q[c].mean(), 4 if c != "error_short" else 3) for c in ("between_libraries", "error_short", "error_calibrated", "error_copied", "error_full_offset")])
table("gtex_library", "gtexlibrary",
      "GTEx samples with two long-read libraries, calibrated with the other donors of the tissue. The first library is the one used in the test, and the second a repeat or a direct cDNA library that took no "
      "part in the calibration. The second library decides whether the main isoform of a gene is that of the calibration donors. Values are means over pairs of libraries.", "llrrrrrrr",
      " & Scoring & & & Between & \\multicolumn{4}{c}{Error} \\\\\n\\cmidrule(l){6-9}\nGenes & library & Pairs & Genes & libraries & RSEM & Calibrated & Copied & Full offset", body, wide=True)

GH = tsv("gtex_cohort").set_index("tissue")
body = []
for t, tn in TISSUE.items():
    r = GH.loc[t]
    body.append([tn, f"{r.calibration_samples:.0f}", f"{r.samples:.0f}", f"{r.genes_covered:,.0f}", f"{num(100 * r.main_isoform_changed)} ({num(100 * r.changed_min)}--{num(100 * r.changed_max)})",
                 num(100 * r.consistent_short / r.genes_in_half_of_samples), num(100 * r.consistent_calibrated / r.genes_in_half_of_samples),
                 num(100 * r.consistently_renamed / r.genes_in_half_of_samples)])
table("gtex_cohort", "gtexcohort",
      "Calibration of 3,546 further short-read samples of GTEx v8 that have no nanopore cDNA. The range is over samples. A consistent main isoform is the same one in at least 90\\% of the samples. Renamed genes have a consistent "
      "main isoform before and after calibration, and the two differ. Shares are of the genes that at least half of the samples express.", "lrrrlrrr",
      " & Calibration & New & Covered & Main isoform changed, & \\multicolumn{2}{c}{Consistent (\\%)} & Renamed \\\\\n\\cmidrule(lr){6-7}\n"
      "Tissue & donors & samples & genes & \\% of genes (range) & RSEM & Calibrated & (\\%)", body, wide=True)
assert GH.samples.sum() == 3546

# ---------------------------------------------------------------- isoform features and predicted proteins
BC, BF, BP = tsv("biology_criteria"), tsv("biology_features"), tsv("biology_product")
KINDS = [("SG-NEx", t, tn) for t, tn in LT["SG-NEx"]] + [("LongBench", t, tn) for t, tn in LT["LongBench"]] + [("GTEx", "nanopore_cDNA", "nanopore cDNA")]
ITEM = {"length": "Longer isoforms have more usage in long reads", "coding": "Coding isoforms have more usage in long reads",
        "retained_intron": "Isoforms with a retained intron have less usage in long reads", "nmd": "Isoforms marked for nonsense-mediated decay have less usage in long reads",
        "lacks_5prime": "Isoforms without a 5$'$ part have less usage in long reads", "lacks_3prime": "Isoforms without a 3$'$ part have less usage in long reads"}
BSTATE = {"B1": "Main isoforms of short and long reads have different predicted products in more than a tenth of protein-coding genes",
          "B2": "They differ in more genes than those of two long-read libraries of the sample", "B3": "Calibration lowers the share of genes with different predicted products"}
body = []
for r in BC.itertuples():
    body.append([r.code, BSTATE.get(r.code) or ITEM[r.statement.split(":")[0]], f"{r.passed} of {r.cells}", {"pass": "met", "fail": "not met"}[r.result]])
table("biology_criteria", "biologycriteria",
      "Criteria for isoform features and predicted products, fixed before the analysis. A comparison is one line and long-read type, or one GTEx tissue. It meets a criterion if the 95\\% bootstrap "
      "interval over genes lies on the stated side. A criterion is met only if every comparison meets it.", "llrl", "Code & Statement & Comparisons & Result", body, wide=True)


def span(x, dec=3):
    return f"{num(x.min(), dec)} to {num(x.max(), dec)}"


body = []
for study, t, tn in KINDS:
    q = {k: v["shift"] for k, v in BF[(BF.study == study) & (BF.truth == t)].groupby("feature")}
    body.append([study if t in ("direct_cDNA", "ONT_cDNA", "nanopore_cDNA") else "", tn, f"{len(q['length'])}", span(100 * (2 ** q["length"] - 1), 1)]
                + [span(q[k], 2) for k in ("coding", "retained_intron", "lacks_3prime", "lacks_5prime", "nmd")])
table("biology_features", "biologyfeatures",
      "Usage in long reads minus usage in short reads by isoform feature, as the range over comparisons. The length column is the gain of the usage-weighted mean isoform length in long reads. The other columns "
      "are summed usage of the isoforms with the feature, averaged over the genes that have isoforms with and without it.", "llrllllll",
      " & & & Mean & \\multicolumn{5}{c}{Long minus short usage} \\\\\n\\cmidrule(l){5-9}\n"
      "Study & Long reads & $n$ & length (\\%) & Protein coding & Retained intron & Without 3$'$ part & Without 5$'$ part & Marked for decay", body, wide=True)

BE = tsv("biology_spread")
SIGN = {"length": 1, "coding": 1, "retained_intron": -1, "nmd": -1, "lacks_5prime": -1, "lacks_3prime": -1}
NAME = {"length": "Mean length (log$_2$ ratio)", "coding": "Protein coding", "retained_intron": "Retained intron", "nmd": "Marked for decay",
        "lacks_3prime": "Without 3$'$ part", "lacks_5prime": "Without 5$'$ part"}
body = []
for k, kn in NAME.items():
    q = BE[BE.feature == k]
    body.append([kn, "more" if SIGN[k] > 0 else "less"] + [x for c in ("observed", "spread", "focused") for x in (span(q[c], 2), f"{(SIGN[k] * q[c] > 0).sum()}")])
table("biology_spread", "biologyspread",
      "Shift of each feature from short to long reads, observed and after an even spread of long-read usage, as the range over the 44 comparisons. The even spread mixes long-read usage with equal usage of all "
      "isoforms of a gene, at the weight that gives the observed squared disagreement. Concentrated genes are those in which the sum of squared short-read usage is at least that of long-read usage. $n$ counts "
      "the comparisons in which long reads have more (or less) of the feature, without regard to intervals.", "lllrlrlr",
      " & Long & \\multicolumn{2}{c}{Observed} & \\multicolumn{2}{c}{Even spread} & \\multicolumn{2}{c}{Concentrated genes} \\\\\n\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(l){7-8}\n"
      "Feature & reads & Shift & $n$ & Shift & $n$ & Shift & $n$", body, wide=True)


def share(r, col, lo=None, hi=None):
    if pd.isna(r[col]):
        return ""
    return num(100 * r[col]) + (f" ({num(100 * r[lo])}, {num(100 * r[hi])})" if lo else "")


body = []
for study, t, tn in KINDS:
    body.append(("\\addlinespace\n" if body else "") + group(f"{study}, {tn}", 7))
    for _, r in BP[(BP.study == study) & (BP.truth == t)].iterrows():
        body.append([TISSUE.get(r.cell, r.cell), f"{r.genes:,.0f}", share(r, "product_differs_short", "lo_short", "hi_short"),
                     share(r, "product_differs_calibrated", "lo_calibrated", "hi_calibrated"), share(r, "product_differs_copied"), share(r, "product_differs_library"),
                     share(r, "short_minus_calibrated", "lo_minus_calibrated", "hi_minus_calibrated")])
table("biology_product", "biologyproduct",
      "Share of protein-coding genes (\\%) whose main isoform has another predicted product than the main isoform of the long reads, with 95\\% bootstrap intervals over genes. The own library is the "
      "nanopore cDNA library of the line. GTEx rows are means over the samples of a tissue.", "lrlllll",
      "Line or tissue & Genes & Short reads & Calibrated & Copied & Own library & Short reads minus calibrated", body, size="\\scriptsize")

CLASS = ["same_isoform", "same_protein", "other_protein", "undetermined", "coding_by_short_only", "coding_by_long_only", "neither_coding"]
body = []
for study, t, tn in KINDS:
    q = BP[(BP.study == study) & (BP.truth == t)]
    body.append([study if t in ("direct_cDNA", "ONT_cDNA", "nanopore_cDNA") else "", tn] + [num(100 * q["short_" + c].mean()) for c in CLASS] + [num(100 * q.product_differs_clear.mean())])
table("biology_classes", "biologyclasses",
      "Main isoform of the short reads against main isoform of the long reads in protein-coding genes (\\%), as means over comparisons. Undetermined pairs hold an incomplete coding sequence. The last column "
      "counts different products among genes in which both main isoforms hold at least half of the usage.", "llrrrrrrrr",
      " & & Same & Same & Other & Undeter- & \\multicolumn{2}{c}{Coding in one read type} & Neither & Different, \\\\\n\\cmidrule(lr){7-8}\n"
      "Study & Long reads & isoform & protein & protein & mined & short only & long only & coding & clear genes", body, wide=True)

BR = tsv("biology_pairs")
PART = [("first_introns", "First introns"), ("last_introns", "Last introns"), ("first_and_last_introns", "First and last introns"), ("internal_introns", "Internal introns"),
        ("transcript_ends", "Transcript ends only"), ("one_unspliced", "One isoform unspliced")]
body = []
for part, pn in PART:
    row = [pn]
    for study in ("SG-NEx", "LongBench", "GTEx"):
        q, whole = (BR[(BR.study == study) & (BR.part == x)] for x in (part, "all"))
        row += [num(100 * q.share.sum() / len(whole)), num(100 * q.disagreement.sum() / len(whole))]
    body.append(row)
row = ["All"]
for study in ("SG-NEx", "LongBench", "GTEx"):
    row += [num(100), num(100 * BR[(BR.study == study) & (BR.part == "all")].disagreement.mean())]
body += ["\\addlinespace\n", row]
table("biology_pairs", "biologypairs",
      "Place at which the main isoforms of short and long reads differ, for genes with two different main isoforms. The columns give the share of these genes (\\%) and the part of the squared disagreement of all "
      "genes that they hold (\\%), as means over comparisons.", "lrrrrrr",
      " & \\multicolumn{2}{c}{SG-NEx} & \\multicolumn{2}{c}{LongBench} & \\multicolumn{2}{c}{GTEx} \\\\\n\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(l){6-7}\n"
      "Difference & Genes & Disagreement & Genes & Disagreement & Genes & Disagreement", body)

BG = tsv("biology_genes")
body = [[f"\\emph{{{r.name_}}}", r.short_main, f"{r.short_aa}" if r.short_aa else "none", r.long_main, f"{r.long_aa}" if r.long_aa else "none", num(r.gtex_tpm, 0)]
        for r in BG.rename(columns={"name": "name_"}).itertuples()]
table("biology_genes", "biologygenes",
      "Genes for which short and long reads name the same pair of main isoforms in SG-NEx, LongBench and GTEx, with different predicted products in at least 80\\% of the comparisons of each study. Length is "
      "that of the annotated protein in amino acids. Expression is the mean over the 55 GTEx samples.", "llrlrr",
      " & \\multicolumn{2}{c}{Main isoform in short reads} & \\multicolumn{2}{c}{Main isoform in long reads} & Expression \\\\\n\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\n"
      "Gene & Transcript & Length & Transcript & Length & (TPM)", body)
print("tables written")
