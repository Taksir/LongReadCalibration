"""Compact tables for results/sgnex/summary.md from the analysis tables. Writes results/sgnex/headline.tsv,
strata_across_tests.tsv, variants_across_tests.tsv, sequin_check.tsv and prints markdown."""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.environ.get("SGNEX_OUT", os.path.join(ROOT, "results", "sgnex"))  # same default as sgnex.analyze
POL = ["none", "uniform", "K", "K_expr50", "expr", "invvar", "voi_first", "voi_capacity", "oracle"]


def tci(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 2:
        return x.mean() if n else np.nan, np.nan, np.nan
    h = stats.t.ppf(0.975, n - 1) * x.std(ddof=1) / np.sqrt(n)
    return x.mean(), x.mean() - h, x.mean() + h


def headline(sfx=""):
    S = pd.read_csv(os.path.join(OUT, f"policy_summary{sfx}.tsv"), sep="\t")
    rows = []
    for (k, B), d in S[S.k > 0].groupby(["k", "B"]):
        none = S[(S.policy == "none") & (S.B == B)]
        for pol in POL:
            if pol == "none":
                dd = none
            else:
                dd = d[d.policy == pol]
            if dd.empty:
                continue
            row = dict(k=k, B=B, policy=pol, tests=len(dd), fed_tests=int((dd.fed_share >= 0.999).sum()))
            for col in ("gain_sq_all", "gain_sq_wexpr", "sq_all"):
                m, lo, hi = tci(dd[col])
                row[col], row[col + "_lo"], row[col + "_hi"] = m, lo, hi
            rows.append(row)
    H = pd.DataFrame(rows)
    H.to_csv(os.path.join(OUT, f"headline{sfx}.tsv"), sep="\t", index=False)
    return H


def strata_across(sfx=""):
    s = pd.read_csv(os.path.join(OUT, f"strata{sfx}.tsv"), sep="\t")
    g = s.groupby(["policy", "k", "B", "group"]).agg(gain_sq=("gain_sq", "mean"), tests=("test", "nunique"),
                                                     genes=("genes", "mean"), base_sq=("base_sq", "mean")).reset_index()
    g.to_csv(os.path.join(OUT, f"strata_across_tests{sfx}.tsv"), sep="\t", index=False)
    return g


def sequin():
    t = pd.read_csv(os.path.join(OUT, "truth_quality.tsv"), sep="\t")
    d = t[t.stratum == "sequin genes"]
    d.to_csv(os.path.join(OUT, "sequin_check.tsv"), sep="\t", index=False)
    return d


if __name__ == "__main__":
    H = headline()
    for v in ("design_alt", "ff_est01", "ff_est03", "ot80"):
        headline("_" + v)
        strata_across("_" + v)
    strata_across()
    print(sequin().to_string())
