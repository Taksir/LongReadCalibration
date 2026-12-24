"""Markdown tables for results/sim/summary.md, built from the committed result files only.

  python sim/make_summary_tables.py --out results/sim/summary_tables.md
"""
import argparse
import json
import os

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
R = os.path.join(ROOT, "results", "sim")
NAME = {"none": "no panel", "uniform": "uniform", "K": "K", "K_expr50": "K + expression filter (top half)",
        "K_expr25": "K + filter (top 75%)", "K_expr75": "K + filter (top quarter)", "expr": "expression only",
        "invvar": "inferential variance", "voi_first": "VoI, first read", "voi_capacity": "VoI, capacity grid",
        "voi_capacity_mc": "VoI, capacity grid, simulated curves", "oracle": "VoI at true usage (Fisher form)",
        "oracle_mc": "VoI at true usage (simulated curves)", "oracle_free": "free allocation at true usage (no capture)"}
ORDER = list(NAME)


def f(x, d=2):
    return f"{x * 1000:.{d}f}"


def md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(out)


def policy_table(variant="main", measure="sq", scale=1000.0, tag="1e-3"):
    s = pd.read_csv(os.path.join(R, variant, "scenarios.tsv"), sep="\t")
    s = s[s.measure == measure]
    rows = []
    for B in sorted(s.budget.unique()):
        for k in sorted(x for x in s.panel_size.unique() if x > 0):
            r = {"long reads": B, "panel genes": k}
            for p in ORDER:
                q = s[(s.policy == p) & (s.budget == B) & (s.panel_size.isin([k, 0]))]
                if len(q):
                    q = q.iloc[0]
                    r[NAME[p]] = f"{q.mean_all * scale:.2f} ({q.lo_all * scale:.2f}, {q.hi_all * scale:.2f})"
            rows.append(r)
    df = pd.DataFrame(rows)
    return df


def key_table(variant="main", measure="sq"):
    p = pd.read_csv(os.path.join(R, variant, "paired.tsv"), sep="\t")
    p = p[(p.measure == measure) & (p.policy == "voi_capacity")]
    rows = []
    for B in sorted(p.budget.unique()):
        for k in sorted(p.panel_size.unique()):
            r = {"long reads": B, "panel genes": k}
            for v in ("K_expr50", "K", "none", "invvar", "voi_first", "oracle", "oracle_mc"):
                q = p[(p.versus == v) & (p.budget == B) & (p.panel_size == k)]
                if len(q):
                    q = q.iloc[0]
                    r[f"vs {NAME[v]}"] = f"{100 * q.rel_reduction:.1f}% ({100 * q.rel_lo:.1f}, {100 * q.rel_hi:.1f})"
            rows.append(r)
    return pd.DataFrame(rows)


def sens_table():
    variants = ["main"] + list(json.load(open(os.path.join(ROOT, "sim", "config.json")))["variants"])
    rows = []
    for v in variants:
        fp = os.path.join(R, v, "paired.tsv")
        if not os.path.exists(fp):
            continue
        p = pd.read_csv(fp, sep="\t")
        p = p[(p.measure == "sq") & (p.policy == "voi_capacity")]
        s = pd.read_csv(os.path.join(R, v, "scenarios.tsv"), sep="\t")
        s = s[s.measure == "sq"]
        for B, k in (( 108100, 200), (108100, 50), (108100, 500)):
            r = {"variant": v, "reps": int(p.n_reps.iloc[0]), "reads": B, "panel": k}
            for vs in ("K_expr50", "none", "invvar"):
                q = p[(p.versus == vs) & (p.budget == B) & (p.panel_size == k)]
                if len(q):
                    q = q.iloc[0]
                    r[f"VoI vs {NAME[vs]}"] = f"{100 * q.rel_reduction:.1f}% ({100 * q.rel_lo:.1f}, {100 * q.rel_hi:.1f})"
            q = s[(s.policy == "none") & (s.budget == B)]
            r["error, no panel (1e-3)"] = f"{q.mean_all.iloc[0] * 1000:.2f}"
            q = s[(s.policy == "voi_capacity") & (s.budget == B) & (s.panel_size == k)]
            r["error, VoI (1e-3)"] = f"{q.mean_all.iloc[0] * 1000:.2f}"
            q = s[(s.policy == "K_expr50") & (s.budget == B) & (s.panel_size == k)]
            r["error, K+filter (1e-3)"] = f"{q.mean_all.iloc[0] * 1000:.2f}"
            rows.append(r)
    return pd.DataFrame(rows)


METRICS = [("equal", "all genes, equal weight (headline)"), ("depth0", "shallowest third by short-read depth"),
           ("depth1", "middle third"), ("depth2", "deepest third"), ("exprw", "expression-weighted")]


def policy_table_m(metric, variant="main", measure="sq", scale=1000.0, pols=None):
    s = pd.read_csv(os.path.join(R, variant, "scenarios_by_metric.tsv"), sep="\t")
    s = s[(s.measure == measure) & (s.metric == metric)]
    pols = pols or [p for p in ORDER if p in set(s.policy)]
    rows = []
    for B in sorted(s.budget.unique()):
        for k in sorted(x for x in s.panel_size.unique() if x > 0):
            r = {"long reads": B, "panel genes": k}
            for p in pols:
                q = s[(s.policy == p) & (s.budget == B) & (s.panel_size.isin([k, 0]))]
                if len(q):
                    q = q.iloc[0]
                    r[NAME[p]] = f"{q['mean'] * scale:.2f} ({q.lo * scale:.2f}, {q.hi * scale:.2f})"
            rows.append(r)
    return pd.DataFrame(rows)


def key_table_m(metric, variant="main", measure="sq"):
    p = pd.read_csv(os.path.join(R, variant, "paired_by_metric.tsv"), sep="\t")
    p = p[(p.measure == measure) & (p.metric == metric) & (p.policy == "voi_capacity")]
    rows = []
    for B in sorted(p.budget.unique()):
        for k in sorted(p.panel_size.unique()):
            r = {"long reads": B, "panel genes": k}
            for v in ("K_expr50", "K", "none", "invvar", "voi_first", "oracle", "oracle_mc"):
                q = p[(p.versus == v) & (p.budget == B) & (p.panel_size == k)]
                if len(q):
                    q = q.iloc[0]
                    r[f"vs {NAME[v]}"] = f"{100 * q.rel_reduction:.1f}% ({100 * q.rel_lo:.1f}, {100 * q.rel_hi:.1f})"
            rows.append(r)
    return pd.DataFrame(rows)


def sens_table_m(vs="K_expr50"):
    """VoI against `vs`, one column per metric version, 108,100 reads, all variants."""
    variants = ["main"] + list(json.load(open(os.path.join(ROOT, "sim", "config.json")))["variants"])
    rows = []
    for v in variants:
        fp = os.path.join(R, v, "paired_by_metric.tsv")
        if not os.path.exists(fp):
            continue
        p = pd.read_csv(fp, sep="\t")
        p = p[(p.measure == "sq") & (p.policy == "voi_capacity") & (p.versus == vs) & (p.budget == 108100)]
        for k in (50, 200, 500):
            r = {"variant": v, "reps": int(p.n_reps.iloc[0]), "panel": k}
            for m, lab in METRICS:
                q = p[(p.metric == m) & (p.panel_size == k)]
                if len(q):
                    q = q.iloc[0]
                    r[m] = f"{100 * q.rel_reduction:.1f}% ({100 * q.rel_lo:.1f}, {100 * q.rel_hi:.1f})"
            rows.append(r)
    return pd.DataFrame(rows)


PRIOR_VARIANTS = ["main", "prior_lo", "prior_hi", "design_rep4"]
PRIOR_POL = ["none", "uniform", "K", "K_expr50", "expr", "invvar", "voi_first", "voi_capacity"]


def prior_check(metric="depth0", budget=108100):
    """Policy order in one metric version, by variant. Returns long table and markdown text."""
    from scipy.stats import kendalltau
    rows = []
    for v in PRIOR_VARIANTS:
        s = pd.read_csv(os.path.join(R, v, "scenarios_by_metric.tsv"), sep="\t")
        s = s[(s.measure == "sq") & (s.metric == metric) & (s.budget == budget)]
        p = pd.read_csv(os.path.join(R, v, "paired_by_metric.tsv"), sep="\t")
        p = p[(p.measure == "sq") & (p.metric == metric) & (p.budget == budget) & (p.policy == "voi_capacity")]
        for k in (50, 200, 500):
            none = s[s.policy == "none"]["mean"].iloc[0]
            for pol in PRIOR_POL:
                q = s[(s.policy == pol) & (s.panel_size.isin([0, k]))]
                if not len(q):
                    continue
                q = q.iloc[0]
                rows.append(dict(variant=v, reps=int(q.n_reps), metric=metric, budget=budget, panel=k, policy=pol,
                                 mean=q["mean"], lo=q.lo, hi=q.hi, rel_vs_none=1 - q["mean"] / none))
    df = pd.DataFrame(rows)
    df["rank"] = df.groupby(["variant", "panel"])["mean"].rank(method="min").astype(int)
    tau = []
    for v in PRIOR_VARIANTS:
        for k in (50, 200, 500):
            a = df[(df.variant == "main") & (df.panel == k)].set_index("policy")["mean"]
            b = df[(df.variant == v) & (df.panel == k)].set_index("policy")["mean"]
            t = kendalltau(a.loc[PRIOR_POL], b.loc[PRIOR_POL])[0]
            tau.append(((v, k), t))
    return df, dict(tau)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    parts = []
    parts.append("## Table 1. Mean squared error of usage (x 1e-3), all genes, main run, mean over 40 replicates (95% interval)\n\n"
                 "Source: results/sim/main/scenarios.tsv (measure sq, column mean_all).\n\n" + md(policy_table()))
    parts.append("\n\n## Table 2. Abundance-weighted relative error of isoform abundance (percent), main run\n\n"
                 "Source: results/sim/main/scenarios.tsv (measure wre).\n\n" + md(policy_table(measure="wre", scale=100.0)))
    parts.append("\n\n## Table 3. Relative reduction of squared usage error by VoI (capacity grid) against other policies, %\n\n"
                 "Paired over replicates. Source: results/sim/main/paired.tsv.\n\n" + md(key_table()))
    st = sens_table()
    if len(st):
        parts.append("\n\n## Table 4. Sensitivity: VoI (capacity grid) against other policies, 108,100 long reads\n\n"
                     "Source: results/sim/<variant>/paired.tsv and scenarios.tsv.\n\n" + md(st))
    # three-version tables (equal weight, depth thirds, expression weighted)
    for m, lab in METRICS:
        parts.append(f"\n\n## Table 1-{m}. Mean squared usage error (x 1e-3), main run, {lab}\n\n"
                     "Source: results/sim/main/scenarios_by_metric.tsv.\n\n" + md(policy_table_m(m)))
    for m, lab in METRICS:
        parts.append(f"\n\n## Table 3-{m}. VoI (capacity grid) relative reduction of squared usage error, %, main run, {lab}\n\n"
                     "Source: results/sim/main/paired_by_metric.tsv.\n\n" + md(key_table_m(m)))
    parts.append("\n\n## Table 4-metrics. VoI (capacity grid) against K + expression filter, 108,100 long reads, by metric version, all variants\n\n"
                 "Source: results/sim/<variant>/paired_by_metric.tsv.\n\n" + md(sens_table_m("K_expr50")))
    parts.append("\n\n## Table 4-none. VoI (capacity grid) against no panel, 108,100 long reads, by metric version, all variants\n\n"
                 "Source: results/sim/<variant>/paired_by_metric.tsv.\n\n" + md(sens_table_m("none")))
    df, tau = prior_check("depth0")
    df.to_csv(os.path.join(R, "prior_check_shallow.tsv"), sep="\t", index=False)
    pc = df.pivot_table(index=["panel", "policy"], columns="variant", values="mean").reindex(columns=PRIOR_VARIANTS)
    pr = df.pivot_table(index=["panel", "policy"], columns="variant", values="rank").reindex(columns=PRIOR_VARIANTS)
    rows = []
    for (k, pol), r in pc.iterrows():
        rows.append({"panel": k, "policy": NAME[pol], **{f"{v} error (1e-3) [rank]": f"{r[v] * 1000:.2f} [{int(pr.loc[(k, pol), v])}]" for v in PRIOR_VARIANTS}})
    parts.append("\n\n## Table 5. Shallowest depth third: policy order under other priors and under the cross-replicate design, 108,100 long reads\n\n"
                 "Squared usage error (x 1e-3) and rank among the eight policies (1 = lowest error). main = prior a 0.05, 40 reps; prior_lo = 0.005; "
                 "prior_hi = 0.5; design_rep4 = design from Rep4, truth Rep3 (each 16 reps). Source: results/sim/prior_check_shallow.tsv.\n\n"
                 + md(pd.DataFrame(rows)))
    tt = pd.DataFrame([{"variant": v, "panel": k, "Kendall tau vs main": f"{t:.2f}"} for (v, k), t in tau.items() if v != "main"])
    parts.append("\n\nKendall tau of the policy order against the main run (eight policies):\n\n" + md(tt))
    open(a.out, "w").write("\n".join(parts) + "\n")


if __name__ == "__main__":
    main()
