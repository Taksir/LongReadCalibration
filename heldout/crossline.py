"""How well scores known before long-read sequencing order the genes of a new line by short-read error.

  python -m heldout.crossline            # -> results/heldout/crossline.tsv, crossline_fifths.tsv, panel_profile.tsv

Descriptive tables, written after the held-out test had been scored. They choose no setting and no panel, and they have
no pass rule. They use the committed reference, the per-gene inputs of the four test lines and the panels of the test.
"""
import os
import sys
from itertools import combinations
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import rankdata, spearmanr  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import run as H  # noqa: E402

TRUTHS = ["direct_cDNA", "direct_RNA", "PacBio"]


def boot_spearman(x, y, rng, draws=1000):
    """Spearman correlation with a 95% bootstrap interval over genes (ranks fixed at the full sample)."""
    a, b = rankdata(x), rankdata(y)
    n = len(a)
    r = []
    for _ in range(draws):
        i = rng.integers(0, n, n)
        r.append(np.corrcoef(a[i], b[i])[0, 1])
    return spearmanr(x, y)[0], *np.quantile(r, [0.025, 0.975])


def training_pairs(rng):
    ref = pd.read_csv(H.REFERENCE, sep="\t")
    err = pd.DataFrame({ln: ((ref[f"long_{ln}"] - ref[f"short_{ln}"]) ** 2).groupby(ref.gene).sum(min_count=1)
                        for ln in H.CFG["training"]})
    rows = []
    for a, b in combinations(err.columns, 2):
        e = err[[a, b]].dropna()
        rho, lo, hi = boot_spearman(e[a], e[b], rng)
        rows.append(dict(kind="training_pair", line=f"{a}-{b}", truth="direct_cDNA", score="short_read_error",
                         genes=len(e), spearman=rho, ci_lo=lo, ci_hi=hi))
    return rows


def load_line(line):
    """Fill H.D for one test line as H.test does, without the read draws."""
    genes = H.load_prep(line)
    rna = H.external_usage(line, genes, "directRNA", "NanoCount_lr")[0]
    keep = [i for i, u in enumerate(rna) if u is not None]
    genes, rna = [genes[i] for i in keep], [rna[i] for i in keep]
    pb, cpm, _ = H.external_usage(line, genes, "PacBio-SMRTcell", "bambu_lr")
    pb = [u if c >= H.CFG["min_pacbio_cpm"] else None for u, c in zip(pb, cpm)]
    rho = np.array([g["nS"] / (g["eff"] @ g["theta_short"]) for g in genes])
    H.D.clear()
    H.D.update(genes=genes, ref=H.load_reference(genes, line), truths=[[g["theta_truth"] for g in genes], rna, pb],
               w_test=np.array([g["z_test"].sum() for g in genes], float),
               gini=np.array([1 - (g["theta_short"] ** 2).sum() for g in genes]))
    with Pool(4) as pool:
        r = pool.map(H._paper_design, range(len(genes)), chunksize=20)
    C, M = H.P.pack_curves([a[0] for a in r], [a[1] for a in r])
    H.D["design"] = H.P.Design(K=np.array([g["K"] for g in genes]), rho=rho / rho.sum(), cap=np.ones(len(genes)),
                               R0=np.array([a[2] for a in r]), c=C, m=M, delta1=np.array([a[3] for a in r]),
                               extra=dict(nS=np.array([g["nS"] for g in genes])))
    return genes


def main():
    rng = np.random.default_rng([H.CFG["seed"], 11])
    corr, fifths, prof = training_pairs(rng), [], []
    for t in H.CFG["tests"]:
        line = t["line"]
        genes = load_line(line)
        d = H.D["design"]
        npz = np.load(os.path.join(H.X.WORK, "exp", f"heldout_{line}.npz"))
        assert list(npz["gid"]) == [g["gid"] for g in genes]
        start = npz["L"][:, 0, 0]                     # short reads alone, [gene, truth]
        seen = np.array([r is not None for r in H.D["ref"]])
        b = np.array([r["b"] if r else np.nan for r in H.D["ref"]])
        score = {"learned_bias": b, "K": d.K, "expression": d.rho, "fewest_short_reads": -d.extra["nS"],
                 "posterior_variance": d.R0}
        for k, truth in enumerate(TRUTHS):
            ok = seen & np.isfinite(start[:, k]) & np.isfinite(d.K)
            if ok.sum() < 100:
                continue
            for name, s in score.items():
                r, lo, hi = boot_spearman(s[ok], start[ok, k], rng)
                corr.append(dict(kind="test_line", line=line, truth=truth, score=name, genes=int(ok.sum()), spearman=r,
                                 ci_lo=lo, ci_hi=hi))
                q = np.argsort(np.argsort(s[ok], kind="stable"), kind="stable") * 5 // ok.sum()
                fifths += [dict(line=line, truth=truth, score=name, fifth=j + 1, genes=int((q == j).sum()),
                                error=start[ok, k][q == j].mean()) for j in range(5)]
        # the genes that each panel holds
        k, B = H.CFG["panel_size"], H.CFG["budget"]
        pan = H.make_panels(k, B)
        pan["learned_free"] = H.make_panels(len(genes), B)["learned"]
        for name, S in pan.items():
            if name == "none":
                S = np.arange(len(genes))
            else:
                S = np.asarray(S)
            w = H.D["w_test"]
            prof.append(dict(line=line, panel=name, genes=len(S), with_reference=int(seen[S].sum()),
                             shared_with_learned=len(np.intersect1d(S, pan["learned"])),
                             median_short_reads=np.median(d.extra["nS"][S]), median_K=np.nanmedian(d.K[S]),
                             median_isoforms=np.median([genes[i]["T"] for i in S]),
                             median_expected_long_reads=np.median(B * w[S] / w[S].sum()),
                             short_read_error=start[S, 0].mean(), share_of_total_error=start[S, 0].sum() / start[:, 0].sum(),
                             share_of_line_reads=w[S].sum() / w.sum()))
        print(line, len(genes), int(seen.sum()), flush=True)
    for name, rows in (("crossline", corr), ("crossline_fifths", fifths), ("panel_profile", prof)):
        pd.DataFrame(rows).to_csv(os.path.join(H.OUT, f"{name}.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
