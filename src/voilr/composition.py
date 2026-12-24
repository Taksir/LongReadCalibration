"""Composition of the top of each ranking, and agreement on full-rank genes only (2026-12-11).

  python -m voilr.composition --rankings results/rankings --out results/rankings/composition.tsv

Reads the two ranking tables. For the top 100, 500 and 2000 genes of each ranking it counts the genes whose
short-read matrix is rank deficient (our matrix, column rank_deficient; the miniQuant code matrix, infinite
regular condition number). It then repeats the K-versus-value agreement on genes that are full rank under both
matrices, so that the prior on the unidentified directions cannot drive the result.
"""
import argparse
import os

import numpy as np
import pandas as pd

from .analyze import TOPK, agree
from .pipeline import BASE_FF, BASE_L, BASE_NS, cfg_tag

BASE = cfg_tag(BASE_L, BASE_FF, BASE_NS)


def topk_counts(df, col, flags, label, dataset):
    rows = []
    order = np.argsort(-df[col].to_numpy(), kind="stable")
    for k in TOPK:
        top = df.iloc[order[:k]]
        for fname, f in flags.items():
            rows.append(dict(dataset=dataset, ranking=label, top_k=k, flag=fname,
                             n_flagged=int(top[f].sum()), share_flagged=float(top[f].mean()),
                             share_flagged_all=float(df[f].mean())))
    return rows


def run(a):
    g = pd.read_csv(os.path.join(a.rankings, "gencode50_structure.tsv.gz"), sep="\t")
    e = pd.read_csv(os.path.join(a.rankings, "ensembl91_k562rep3_expression.tsv.gz"), sep="\t")
    v = "voi1_" + BASE
    rows, agr = [], []

    m = g[g[v].notna() & g["K_mq_code"].notna()].copy()
    m["rd_ours"] = m["rank_deficient"].astype(bool)
    m["rd_code"] = np.isinf(m["mq_regular"])
    m["rd_any"] = m["rd_ours"] | m["rd_code"]
    flags = {"rank_deficient_ours": "rd_ours", "rank_deficient_code": "rd_code", "rank_deficient_either": "rd_any"}
    rows += topk_counts(m, "K_mq_code", flags, "K_mq_code", "gencode50")
    rows += topk_counts(m, v, flags, "voi_structure", "gencode50")
    fr = m[~m["rd_any"]]
    agr.append({**agree(fr["K_mq_code"], fr[v], "K_mq_code", "voi_structure"), "set": "gencode50_full_rank_both"})
    for c in ("voi1_L150_f05_n1000", "voi1_L150_f70_n1000", "voi1_L150_f30_n100", "voi1_L150_f30_n10000"):
        mm = m[m[c].notna()]
        agr.append({**agree(mm["K_mq_code"], mm[c], "K_mq_code", c), "set": "gencode50_sensitivity_code_K"})
        agr.append({**agree(mm[v], mm[c], v, c), "set": "gencode50_sensitivity_vs_base_value"})

    E = e[e["expressed"].astype(bool) & e["K_mq_code"].notna() & e["voi1_expr"].notna()].copy()
    E["rd_ours"] = E["rank_deficient"].astype(bool)
    E["rd_code"] = np.isinf(E["mq_regular"])
    E["rd_any"] = E["rd_ours"] | E["rd_code"]
    for col, lab in (("K_mq_code", "K_mq_code"), (v, "voi_structure"), ("voi1_expr", "voi_first_read_expr"),
                     ("capture_idx_n100", "capture_idx_n100"), ("w", "expr_only")):
        rows += topk_counts(E, col, flags, lab, "ensembl91_expressed")
    fr = E[~E["rd_any"]]
    for c, lab in ((v, "voi_structure"), ("voi1_expr", "voi_first_read_expr")):
        agr.append({**agree(fr["K_mq_code"], fr[c], "K_mq_code", lab), "set": "ensembl91_full_rank_both"})

    # Rank deficiency of the same expressed genes under the two annotations (GENCODE v50 against Ensembl 91), and
    # the genes with two or more transcripts that drop out of the GENCODE comparison (fewer than two isoforms of at
    # least the read length).
    ann = []
    gid = g["gene_id"].str.split(".").str[0]
    E["gid"] = E["gene_id"].str.split(".").str[0]
    both = g[gid.isin(set(E["gid"]))]
    Eb = E[E["gid"].isin(set(gid[gid.isin(set(E["gid"]))]))]
    for lab, d in (("gencode50_models", both), ("ensembl91_models", Eb)):
        ann.append(dict(set="expressed_genes_in_both", annotation=lab, n_genes=len(d),
                        rank_deficient_ours=float(d["rank_deficient"].astype(bool).mean()),
                        rank_deficient_code=float(np.isinf(d["mq_regular"]).mean()),
                        median_isoforms_used=float(d["T_used_L150"].median())))
    ann.append(dict(set="gencode50_all", annotation="gencode50_models", n_genes=len(g),
                    rank_deficient_ours=float(g["rank_deficient"].astype(bool).mean()),
                    rank_deficient_code=float(np.isinf(g["mq_regular"]).mean()),
                    median_isoforms_used=float(g["T_used_L150"].median())))
    drop = g[g[v].isna() | g["K_mq_code"].isna()]
    ann.append(dict(set="gencode50_dropped_fewer_than_2_isoforms_at_L150", annotation="gencode50_models",
                    n_genes=len(drop), rank_deficient_ours=np.nan, rank_deficient_code=np.nan,
                    median_isoforms_used=float(drop["T_used_L150"].median())))

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    pd.DataFrame(ann).to_csv(a.out.replace("composition.tsv", "rankdef_by_annotation.tsv"), sep="\t", index=False,
                             float_format="%.5g")
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(agr).to_csv(a.out.replace(".tsv", "_agreement.tsv"), sep="\t", index=False, float_format="%.5g")
    print(len(m), len(E), len(fr))


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--rankings", default="results/rankings")
    p.add_argument("--out", default="results/rankings/composition.tsv")
    run(p.parse_args(argv))


if __name__ == "__main__":
    main()
