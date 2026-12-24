"""Short-read isoform error of the same genes after part of the short reads is thrown away.

  python -m heldout.thinning             # -> results/heldout/thinning.tsv

Descriptive table, written after the held-out test had been scored. It chooses no setting and has no pass rule. Each
gene keeps a fraction f of its short reads, drawn without replacement, and is refitted with the short-read estimator of
the paper. Two estimates from disjoint halves of the reads give the sampling variance at half depth, mean(|x1 - x2|^2) / 2.
Half of that is the sampling variance at full depth if it falls as 1/n (column sampling_variance, full-depth row).
"""
import os
import sys
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import crossline as X  # noqa: E402
from heldout import run as H  # noqa: E402

FRACTIONS = [1.0, 0.5, 0.1, 0.03]
TRUTHS = ["direct_cDNA", "direct_RNA"]


def fit(g, y):
    est = H.X.CFG["estimator"]
    if y.sum() == 0:
        return np.full(g["T"], 1.0 / g["T"])
    return H.estimate_gene(g["A"], g["eff"], g["B"], y, None, H.CFG["prior_a"], None, est["maxit"], est["tol"])[0]


def one_gene(i):
    """[fraction x truth] squared error, reads kept per fraction, and the split-half sampling variance."""
    g = H.D["genes"][i]
    y = np.rint(g["y"]).astype(np.int64)
    n = int(y.sum())
    err, kept = np.zeros((len(FRACTIONS), len(TRUTHS))), np.zeros(len(FRACTIONS))
    for j, f in enumerate(FRACTIONS):
        rng = np.random.default_rng([H.CFG["seed"], 31, i, j])
        m = n if f == 1 else int(round(f * n))
        part = y if f == 1 else rng.multivariate_hypergeometric(y, m)
        th = g["theta_short"] if f == 1 else fit(g, part.astype(float))
        err[j] = [H.sq(th, H.D["truths"][t][i]) for t in range(len(TRUTHS))]
        kept[j] = m
        if f == 0.5:
            half = 0.5 * H.sq(th, fit(g, (y - part).astype(float)))
    return err, kept, half


def main():
    rows = []
    for t in H.CFG["tests"]:
        line = t["line"]
        genes = X.load_line(line)
        with Pool(4) as pool:
            res = pool.map(one_gene, range(len(genes)), chunksize=20)
        err, kept = np.array([r[0] for r in res]), np.array([r[1] for r in res])
        var = np.mean([r[2] for r in res]) / 2
        for j, f in enumerate(FRACTIONS):
            for k, truth in enumerate(TRUTHS):
                rows.append(dict(line=line, truth=truth, fraction=f, genes=len(genes), median_reads=np.median(kept[:, j]),
                                 error=err[:, j, k].mean(), ratio_to_full=err[:, j, k].mean() / err[:, 0, k].mean(),
                                 sampling_variance=var if f == 1 else np.nan,
                                 sampling_share=var / err[:, 0, k].mean() if f == 1 else np.nan))
        print(pd.DataFrame(rows).tail(8).to_string(index=False), flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(H.OUT, "thinning.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
