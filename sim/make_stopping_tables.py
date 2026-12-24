"""Markdown tables for results/stopping/summary.md from the committed result tables only.

  python sim/make_stopping_tables.py --root results/stopping --out results/stopping/summary_tables.md
"""
import argparse
import os

import pandas as pd

NAME = {"batch_fisher": "batch rule (Fisher plug-in)", "derivative_fisher": "derivative rule (Fisher plug-in)",
        "derivative_hybrid": "derivative rule, exact one-read value where max sd/theta > 0.2",
        "plan_from_pilot": "planned once from the pilot", "pilot_only": "stop at the pilot", "run_to_end": "run to the largest depth",
        "fixed_best_loo": "best fixed depth (chosen on the other replicates)",
        "fixed_best_insample": "best fixed depth (chosen on all replicates, optimistic)",
        "fisher_oracle_grid": "oracle stop on the batch grid", "fisher_oracle_stop": "oracle stop (continuous)",
        "hindsight_best_grid": "hindsight-best stop on the grid"}


def md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(out)


def pc(m, lo=None, hi=None, d=2):
    if pd.isna(m):
        return ""
    s = f"{100 * m:.{d}f}%"
    if lo is not None and not pd.isna(lo):
        s += f" ({100 * lo:.{d}f}, {100 * hi:.{d}f})"
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    R = pd.read_csv(os.path.join(a.root, "regret_by_rule.tsv"), sep="\t")
    B = pd.read_csv(os.path.join(a.root, "bound_check.tsv"), sep="\t")
    F = pd.read_csv(os.path.join(a.root, "fixed_depth.tsv"), sep="\t")
    C = pd.read_csv(os.path.join(a.root, "calibration.tsv"), sep="\t")
    parts = []
    c = C.copy()
    t = pd.DataFrame({"panel genes": c.k, "target (reads per panel gene)": c.target, "lambda*c (squared error per read)": c.lam.map(lambda x: f"{x:.2e}"),
                      "oracle N* on the oracle panel": c.N_star_calibration.round(0).astype(int),
                      "mean N* over replicates (min, max)": [f"{m:.0f} ({lo:.0f}, {hi:.0f})" for m, lo, hi in zip(c.N_star_mean, c.N_star_min, c.N_star_max)],
                      "pilot reads": c.pilot_reads.astype(int), "share of replicates with N* below the pilot": c.frac_oracle_below_pilot.round(2)})
    parts.append("## Table S1. Cost levels and oracle stops\n\nSource: `results/stopping/calibration.tsv`, `sim/stopping_lambda.json`.\n\n" + md(t))
    rules = ["batch_fisher", "derivative_fisher", "derivative_hybrid", "plan_from_pilot", "fixed_best_loo", "fixed_best_insample",
             "pilot_only", "run_to_end", "fisher_oracle_grid"]
    for k in sorted(R.k.unique()):
        s = R[R.k == k]
        rows = []
        for tg in sorted(s.target.unique()):
            for rl in rules:
                q = s[(s.target == tg) & (s.rule == rl)]
                if not len(q):
                    continue
                q = q.iloc[0]
                rows.append({"target": tg, "rule": NAME[rl], "mean stop N": f"{q.N_mean:.0f}",
                             "median N / N*": f"{q.N_over_Nstar_median:.2f}",
                             "Fisher regret, relative": pc(q.fisher_rel_mean, q.fisher_rel_lo, q.fisher_rel_hi),
                             "Fisher regret, 90th percentile": pc(q.fisher_rel_p90) if rl not in ("fisher_oracle_grid",) else "",
                             "realised loss against oracle stop": pc(q.real_rel_vs_oracle_mean, q.real_rel_vs_oracle_lo, q.real_rel_vs_oracle_hi, 1),
                             "share stopped at pilot": f"{q.frac_at_pilot:.2f}" if not pd.isna(q.frac_at_pilot) else ""})
        parts.append(f"## Table S2-{k}. Regret of the rules, panel of {k} genes, 30 replicates, mean (95% interval)\n\n"
                     "Source: `results/stopping/regret_by_rule.tsv`.\n\n" + md(pd.DataFrame(rows)))
    b = B.copy()
    bt = pd.DataFrame({"panel genes": b.k, "target": b.target, "rule": b.rule, "bound": b.bound, "replicates covered": b.n_cover,
                       "share where regret <= bound": b.frac_holds.round(2), "mean regret": b.regret_mean.map(lambda x: f"{x:.2e}"),
                       "mean bound": b.bound_mean.map(lambda x: f"{x:.2e}"), "median regret / bound": b.ratio_median.map(lambda x: f"{x:.2g}"),
                       "median eta": b.eta_median.map(lambda x: "" if pd.isna(x) else f"{x:.2f}"),
                       "max eta": b.eta_max.map(lambda x: "" if pd.isna(x) else f"{x:.2f}")})
    parts.append("## Table S3. Regret bounds against realised Fisher regret\n\nSource: `results/stopping/bound_check.tsv`. Regret is the Fisher regret "
                 "(absolute, squared-error units) at the true curves.\n\n" + md(bt))
    ft = pd.DataFrame({"panel genes": F.k, "target": F.target, "mean N*": F.N_star_mean.round(0).astype(int),
                       "best fixed N (realised loss)": F.best_fixed_N_realised.round(0).astype(int),
                       "best fixed N (Fisher loss)": F.best_fixed_N_fisher.round(0).astype(int),
                       "Fisher regret of the first": F.fixed_realised_fisher_rel.map(lambda x: pc(x)),
                       "Fisher regret of the second": F.fixed_fisher_fisher_rel.map(lambda x: pc(x))})
    parts.append("## Table S4. Best fixed depth chosen in sample\n\nSource: `results/stopping/fixed_depth.tsv`.\n\n" + md(ft))
    open(a.out, "w").write("\n\n".join(parts) + "\n")


if __name__ == "__main__":
    main()
