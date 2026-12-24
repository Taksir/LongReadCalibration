"""Coverage of the condition sigma_T^2 C_S < T of Lemma S3-2 (needed for the lower bounds of Theorems S3-3 and
S3-5) on real genes (2026-12-11).

  python -m voilr.check_ca --gtf Homo_sapiens.GRCh38.91.gtf \
      --genes results/rankings/ensembl91_k562rep3_expression.tsv.gz --out results/rankings/ca_condition.tsv

For every multi-isoform gene of the annotation it builds the miniQuant region matrix A at read length 150 (isoforms
shorter than 150 bases left out, as in the rankings), and records whether A has full column rank (relative tolerance
1e-9) and whether sigma_T^2 C_S < T, with C_S the number of rows of A. Writes per-set counts. The gene sets are all
multi-isoform genes with two or more isoforms of at least 150 bases, and the 12,498 expressed genes of the rankings
(column `expressed` and a finite expression-aware value)."""
import argparse
import os
import pickle

import numpy as np
import pandas as pd

from .gtf import read_gtf_exons
from .matrices import short_region_matrix

L = 150


def gene_row(isos):
    isos = [x for x in isos if sum(e - s for s, e in x) >= L]
    T = len(isos)
    if T < 2:
        return None
    A, _, _ = short_region_matrix(isos, L)
    s = np.linalg.svd(A, compute_uv=False)
    full = bool(s[min(T, len(s)) - 1] > 1e-9 * s[0]) if len(s) >= T else False
    sT = s[T - 1] if len(s) >= T else 0.0
    cond = bool(full and sT ** 2 * A.shape[0] < T)
    return dict(T=T, C_S=A.shape[0], full_rank=full, sigma_T=sT, sigma_1=s[0], cond_ok=cond,
                cA=(1 + s[0] * np.sqrt(A.shape[0] / T)) / np.sqrt(1 - sT ** 2 * A.shape[0] / T) if cond else np.nan)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--gtf", required=True)
    p.add_argument("--cache", default=None, help="pickle of read_gtf_exons output (optional)")
    p.add_argument("--genes", default="results/rankings/ensembl91_k562rep3_expression.tsv.gz")
    p.add_argument("--out", default="results/rankings/ca_condition.tsv")
    a = p.parse_args(argv)
    if a.cache and os.path.exists(a.cache):
        genes = pickle.load(open(a.cache, "rb"))
    else:
        genes = read_gtf_exons(a.gtf)
    e = pd.read_csv(a.genes, sep="\t", usecols=["gene_id", "expressed", "voi1_expr"])
    expressed = set(e.loc[e["expressed"].astype(bool) & e["voi1_expr"].notna(), "gene_id"])
    rows = []
    for gid, g in genes.items():
        if len(g["isoforms"]) < 2:
            continue
        r = gene_row(list(g["isoforms"].values()))
        if r is None:
            continue
        r["gene_id"] = gid
        r["expressed"] = gid in expressed
        rows.append(r)
    d = pd.DataFrame(rows)
    out = []
    for name, x in (("ensembl91_multi_isoform", d), ("ensembl91_expressed", d[d.expressed])):
        fr = x[x.full_rank]
        out.append(dict(set=name, n_genes=len(x), n_full_rank=len(fr), n_cond_ok=int(fr.cond_ok.sum()),
                        frac_cond_ok_of_full_rank=float(fr.cond_ok.mean()), frac_cond_ok_of_all=float(x.cond_ok.mean()),
                        median_cA=float(fr.cA.median()), max_cA=float(fr.cA.max())))
    pd.DataFrame(out).to_csv(a.out, sep="\t", index=False, float_format="%.6g")
    print(pd.DataFrame(out).to_string())


if __name__ == "__main__":
    main()
