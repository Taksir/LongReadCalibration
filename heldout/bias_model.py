"""How well the bias model of the panel rule describes the genes and the error curves.

  python -m heldout.bias_model           # -> results/heldout/bias_model.tsv, bias_model_curves.tsv

Descriptive tables, written after the held-out test had been scored. They choose no setting and no panel, and they have
no pass rule. bias_model.tsv: the short-read weight v/b that the model calls best, in long reads, and the share of genes
above the two thresholds of statements S6.x. bias_model_curves.tsv: mean error after n long reads against direct
cDNA as observed, as the model predicts from the reference (used by the panel rule) and from the gene's own error.
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import crossline as X  # noqa: E402
from heldout import run as H  # noqa: E402


def gene_rows(set_name, line, b, v, kappa):
    ok = np.isfinite(b) & (v > 0)
    b, v = b[ok], v[ok]
    w = v / np.maximum(b, 1e-12)
    q = np.quantile(w, [0.25, 0.5, 0.75])
    return dict(genes_in=set_name, line=line, genes=len(b), median_bias=np.median(b), median_variance=np.median(v),
                best_weight_q25=q[0], best_weight_median=q[1], best_weight_q75=q[2],
                share_monotone=np.mean(b >= v / (2 * kappa)), share_grid_bound=np.mean(b >= 2 * v / (3 * kappa)))


def model(n, b, v, kappa):
    return (kappa ** 2 * b + n * v) / (kappa + n) ** 2


def main():
    kappa, reads = H.CFG["kappa_short"], H.CFG["curve_reads"]
    ref = pd.read_csv(H.REFERENCE, sep="\t")
    by = ref.gene
    sq = [((ref[f"long_{ln}"] - ref[f"short_{ln}"]) ** 2).groupby(by).sum(min_count=1) for ln in H.CFG["training"]]
    gini = [1 - (ref[f"long_{ln}"] ** 2).groupby(by).sum(min_count=1) for ln in H.CFG["training"]]
    b, v = pd.concat(sq, axis=1).mean(axis=1), pd.concat(gini, axis=1).mean(axis=1)
    rows, curves = [gene_rows("reference", "training", b.values, v.values, kappa)], []
    for t in H.CFG["tests"]:
        line = t["line"]
        X.load_line(line)
        z = np.load(os.path.join(H.X.WORK, "exp", f"heldout_{line}.npz"), allow_pickle=True)
        genes = H.D["genes"]
        assert [g["gid"] for g in genes] == list(z["gid"])
        L = z["L"][:, 0, :, 0]                                  # capped estimate, direct cDNA truth
        seen = np.array([r is not None for r in H.D["ref"]])
        b_ref = np.array([r["b"] if r else np.nan for r in H.D["ref"]])
        v_short = np.array([1 - (g["theta_short"] ** 2).sum() for g in genes])
        v_true = np.array([1 - (g["theta_truth"] ** 2).sum() for g in genes])
        rows.append(gene_rows("line_with_reference", line, b_ref[seen], v_short[seen], kappa))
        S = H.make_panels(H.CFG["panel_size"], H.CFG["budget"])["learned"]
        rows.append(gene_rows("learned_panel", line, b_ref[S], v_short[S], kappa))
        k = np.geomspace(1, 30, 400)
        own = np.array([[model(n, L[seen, 0], v_true[seen], x).mean() for n in reads] for x in k])
        obs = L[seen].mean(0)
        fit = float(k[np.argmin(((own[:, 1:] - obs[1:]) ** 2).sum(1))])
        for j, n in enumerate(reads):
            curves.append(dict(line=line, reads=n, genes=int(seen.sum()), observed=obs[j],
                               model_reference=model(n, b_ref[seen], v_short[seen], kappa).mean(),
                               model_own_error=model(n, L[seen, 0], v_true[seen], kappa).mean(),
                               fitted_weight=fit, model_fitted_weight=model(n, L[seen, 0], v_true[seen], fit).mean()))
    pd.DataFrame(rows).to_csv(os.path.join(H.OUT, "bias_model.tsv"), sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(curves).to_csv(os.path.join(H.OUT, "bias_model_curves.tsv"), sep="\t", index=False,
                                float_format="%.6g")


if __name__ == "__main__":
    main()
