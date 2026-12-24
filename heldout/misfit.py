"""Can a sample's own short reads show which of its isoform estimates are wrong?

  python -m heldout.misfit               # -> results/heldout/misfit.tsv, misfit_panel.tsv

Post hoc and descriptive: written after the held-out test had been scored, with no pass rule. The score of a gene is the
lack of fit of the short-read model, the chi-square distance per read between the observed read-class counts and the
counts that the fitted usage predicts. It is close in purpose to the junction coverage compatibility score of Soneson
et al. (2019), which compares observed and predicted junction reads. Three versions are reported; the paper quotes the
version with the highest correlation. The panel holds the 500 genes with the largest chi-square score and is evaluated
with the reads and the estimator of the held-out test.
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
from heldout import run as H  # noqa: E402
from heldout.crossline import TRUTHS, boot_spearman, load_line  # noqa: E402


def misfit(g):
    """Chi-square distance per read, total variation and squared distance between observed and fitted class shares."""
    p = g["A"] @ g["theta_short"]
    p, q = p / p.sum(), g["y"] / g["y"].sum()
    chi = ((q - p) ** 2 / np.maximum(p, 1e-12)).sum()
    return chi, 0.5 * np.abs(q - p).sum(), ((q - p) ** 2).sum()


def main():
    rng = np.random.default_rng([H.CFG["seed"], 13])
    corr, panel = [], []
    k, B = H.CFG["panel_size"], H.CFG["budget"]
    for t in H.CFG["tests"]:
        line = t["line"]
        genes = load_line(line)
        npz = np.load(os.path.join(H.X.WORK, "exp", f"heldout_{line}.npz"))
        assert list(npz["gid"]) == [g["gid"] for g in genes]
        base = npz["L"][:, 0, 0]                      # short reads alone, [gene, truth]
        seen = np.array([r is not None for r in H.D["ref"]])
        M = np.array([misfit(g) for g in genes])
        for j, truth in enumerate(TRUTHS):
            ok = seen & np.isfinite(base[:, j])
            if ok.sum() < 100:
                continue
            for name, s in zip(("chi_square_per_read", "total_variation", "squared_distance"), M.T):
                r, lo, hi = boot_spearman(s[ok], base[ok, j], rng)
                corr.append(dict(line=line, truth=truth, score=name, genes=int(ok.sum()), spearman=r, ci_lo=lo, ci_hi=hi))
        S = H.P._topk(M[:, 0], k)
        H.D["truth_names"] = TRUTHS
        with Pool(4) as pool:
            err = H.eval_panels(pool, {"misfit": (S, B)}, B, "tempered", base)["misfit"]
        for j, truth in enumerate(TRUTHS):
            ok = np.isfinite(base[:, j])
            if ok.sum() < 100:
                continue
            for other in ("learned", "K"):
                d = err[ok, j] - npz[f"err_{other}"][ok, j]
                lo, hi = H.boot_ci(d, np.random.default_rng([H.CFG["seed"], 9]))
                panel.append(dict(line=line, truth=truth, k=k, B=B, genes=int(ok.sum()), error=err[ok, j].mean(),
                                  removed=(base[ok, j] - err[ok, j]).mean(),
                                  removed_share=(base[ok, j] - err[ok, j]).sum() / base[ok, j].sum(),
                                  compared_with=other, excess_over_other=d.mean(), ci_lo=lo, ci_hi=hi))
        print(line, len(genes), flush=True)
    for name, rows in (("misfit", corr), ("misfit_panel", panel)):
        pd.DataFrame(rows).to_csv(os.path.join(H.OUT, f"{name}.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
