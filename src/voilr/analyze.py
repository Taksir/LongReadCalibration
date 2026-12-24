"""Collect shards, write ranking tables, agreement analysis and figures for the rankings.

  python -m voilr.analyze --gencode WORK --ens91 WORK --mq-xlsx XLSX --out results/rankings [--mq-k TSV]
Every number in summary.md is read back from the tables written here.
"""
import argparse
import os
import pickle

import numpy as np
import pandas as pd
from scipy import stats

from .info import capture_index
from .pipeline import BASE_FF, BASE_L, BASE_NS, NBAR, cfg_tag, structure_config_names

BASE = cfg_tag(BASE_L, BASE_FF, BASE_NS)
TOPK = (100, 500, 2000)
MIN_COUNT = 10  # expressed gene: at least 10 short reads in the replicate
DIV = 0.25      # percentile-rank gap that counts as a divergence (0.10 reported as sensitivity)


def collect(work):
    rows = []
    for fn in sorted(os.listdir(work)):
        if fn.startswith("shard_") and fn.endswith(".pkl"):
            rows += pickle.load(open(os.path.join(work, fn), "rb"))
    return rows


def pct(x, desc=True):
    """Percentile rank in [0,1]; 1 = top of the ranking (highest value)."""
    return stats.rankdata(x, method="average") / len(x)


def agree(a, b, name_a, name_b, ks=TOPK):
    n = len(a)
    out = {"a": name_a, "b": name_b, "n_genes": n,
           "spearman": stats.spearmanr(a, b)[0], "kendall": stats.kendalltau(a, b)[0]}
    oa, ob = np.argsort(-np.asarray(a), kind="stable"), np.argsort(-np.asarray(b), kind="stable")
    for k in ks:
        k2 = min(k, n)
        out[f"top{k}_overlap"] = len(set(oa[:k2]) & set(ob[:k2]))
        out[f"top{k}_expected_random"] = k2 * k2 / n
    return out


def regime_table(df, ka, kb, tag):
    """Share of genes whose percentile rank differs by >= DIV between two rankings, split by regime label."""
    d = pct(df[kb]) - pct(df[ka])
    res = []
    for thr in (0.10, DIV):
        div = np.abs(d) >= thr
        rd = (df["rank_deficient"]).values
        trs = (df["trunc_sensitive"]).values
        res.append(dict(comparison=tag, threshold=thr, n_genes=len(df), n_diverging=int(div.sum()),
                        share_diverging=div.mean(),
                        diverging_rank_deficient=int((div & rd).sum()),
                        diverging_full_rank_trunc_sensitive=int((div & ~rd & trs).sum()),
                        diverging_other=int((div & ~rd & ~trs).sum()),
                        diverging_vo_higher=int((div & (d > 0)).sum()), diverging_k_higher=int((div & (d < 0)).sum())))
    return res


def prepare_structure(rows, extra_drop=("_J0", "_IL")):
    df = pd.DataFrame([{k: v for k, v in r.items() if k not in extra_drop} for r in rows])
    df["rank_deficient"] = df["rank_L150"] < df["T_used_L150"]
    df["joint_unidentifiable"] = df["rankJ_joint"] < df["dimTangent"]
    ok = df["voi1_" + BASE].notna()
    # truncation sensitivity: percentile rank of the first-read value moves >= 0.10 between 5% and 70% full length
    t5, t70 = "voi1_" + cfg_tag(BASE_L, 0.05, BASE_NS), "voi1_" + cfg_tag(BASE_L, 0.7, BASE_NS)
    df["trunc_sensitive"] = False
    s = df.loc[ok]
    df.loc[ok, "trunc_sensitive"] = (np.abs(pct(s[t5]) - pct(s[t70])) >= 0.10)
    return df


def run(a):
    os.makedirs(a.out, exist_ok=True)
    fig_dir = os.path.join(a.out, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    tabs = {}
    agree_rows, regime_rows = [], []

    # ---------------- GENCODE v50, annotation only ----------------
    g = prepare_structure(collect(a.gencode))
    mq = None
    for f in (a.mq_k, a.mq_k_ens, a.mq_xlsx):
        if f and not os.path.exists(f):
            # a missing code-derived K table would silently change the K ranking to the K_L150 fallback
            raise SystemExit(f"input file not found: {f}")
    if a.mq_k:
        mq = pd.read_csv(a.mq_k, sep="\t", na_values=["NA"])
        mq["mq_T"] = mq["SR_A_dim"].str.extract(r"\((\d+),\s*(\d+)\)")[1].astype(float)
        mq["mq_S"] = mq["SR_A_dim"].str.extract(r"\((\d+),\s*(\d+)\)")[0].astype(float)
        g = g.merge(mq[["Gene", "SR_generalized_condition_number", "SR_k_value", "SR_regular_condition_number", "mq_T", "mq_S"]].rename(
            columns={"Gene": "gene_id", "SR_generalized_condition_number": "K_mq_code", "SR_k_value": "K_mq_code_kvalue_col",
                     "SR_regular_condition_number": "mq_regular"}), on="gene_id", how="left")
    KH = "K_mq_code" if "K_mq_code" in g else "K_L150"
    tabs["headline_K"] = KH
    main = g[g["voi1_" + BASE].notna() & g[KH].notna()].copy()
    for c in [KH, "voi1_" + BASE]:
        main["rank_" + c] = main[c].rank(ascending=False, method="min").astype(int)
    main["pct_K"], main["pct_voi"] = pct(main[KH]), pct(main["voi1_" + BASE])
    g = g.merge(main[["gene_id", "rank_" + KH, "rank_voi1_" + BASE]].rename(
        columns={"rank_" + KH: "rank_K", "rank_voi1_" + BASE: "rank_voi_structure"}), on="gene_id", how="left")
    g.to_csv(os.path.join(a.out, "gencode50_structure.tsv.gz"), sep="\t", index=False, float_format="%.6g")
    tabs["g_n_multi"] = len(g)
    agree_rows.append({**agree(main[KH], main["voi1_" + BASE], KH, "voi_structure_" + BASE), "set": "gencode50_multi_isoform"})
    agree_rows.append({**agree(main[KH], main["voiD_" + BASE], KH, "voiD_structure_" + BASE), "set": "gencode50_multi_isoform"})
    # sensitivity: each voi configuration against K at the matching read length
    for L, ff, nS in structure_config_names():
        c = "voi1_" + cfg_tag(L, ff, nS)
        m = g[g[c].notna() & g[f"K_L{L}"].notna()]
        agree_rows.append({**agree(m[f"K_L{L}"], m[c], f"K_L{L}", c), "set": "gencode50_sensitivity"})
    if "K_mq_code" in g:
        m = g[g["voi1_" + BASE].notna() & g["K_mq_code"].notna() & g["K_L150"].notna()]
        agree_rows.append({**agree(m["K_mq_code"], m["K_L150"], "K_mq_code", "K_L150_note2"), "set": "gencode50_K_versions"})
        agree_rows.append({**agree(m["K_L150"], m["voi1_" + BASE], "K_L150_note2", "voi_structure_" + BASE), "set": "gencode50_note2_K"})
        for rd, lab in [(True, "rank_deficient_note2"), (False, "full_rank_note2")]:
            mm = m[m["rank_deficient"] == rd]
            agree_rows.append({**agree(mm["K_mq_code"], mm["K_L150"], "K_mq_code", "K_L150_note2"), "set": "gencode50_K_versions_" + lab})
        kv = m.copy()
        kv["ratio"] = kv["K_mq_code"] / kv["K_L150"]
        tabs["k_versions_ratio_median"] = float(kv["ratio"].median())
        tabs["k_versions_ratio_q05"] = float(kv["ratio"].quantile(0.05))
        tabs["k_versions_ratio_q95"] = float(kv["ratio"].quantile(0.95))
        tabs["mq_merged_isoform_genes"] = int((g["mq_T"] < g["T_used_L150"]).sum())
        tabs["mq_rank_deficient_regular_inf"] = int(np.isinf(g["mq_regular"]).sum())
        tabs["mq_NA_genes"] = int(g["K_mq_code"].isna().sum())
        tabs["mq_K_eq1_multi"] = int((g["K_mq_code"] < 1 + 1e-9).sum())
        tabs["note2_rankdef_and_mq_inf_both"] = int(((g["rank_deficient"]) & np.isinf(g["mq_regular"])).sum())
        tabs["note2_rankdef_mq_full"] = int(((g["rank_deficient"]) & ~np.isinf(g["mq_regular"])).sum())
        tabs["note2_full_mq_rankdef"] = int(((~g["rank_deficient"]) & np.isinf(g["mq_regular"])).sum())
    # regime of the numerical checks: Fisher form is reliable only when max sd/theta < 0.2
    sdr = "sdr_" + BASE
    inr = main[main[sdr] < 0.2]
    tabs["g_in_regime"] = len(inr)
    for c in ("voi1_" + BASE, "voiD_" + BASE):
        agree_rows.append({**agree(inr[KH], inr[c], KH, c), "set": "gencode50_in_regime_sdr<0.2"})
    outr = main[main[sdr] >= 0.2]
    agree_rows.append({**agree(outr[KH], outr["voi1_" + BASE], KH, "voi1_" + BASE), "set": "gencode50_outside_regime"})
    regime_rows += regime_table(main, KH, "voi1_" + BASE, "gencode50: K vs structure-only VoI")
    tabs["g_rankdef"] = int(main["rank_deficient"].sum())
    tabs["g_rankdef_all"] = int(g["rank_deficient"].sum())
    tabs["g_joint_unid"] = int(main["joint_unidentifiable"].sum())
    tabs["g_n_main"] = len(main)
    tabs["g_dup"] = int((g["n_identical_isoforms"] > 0).sum())
    tabs["g_K_na"] = int(g[KH].isna().sum())
    tabs["g_T1_after_L"] = int((g["T_used_L150"] == 1).sum())
    tabs["g_K1_multi"] = int((main[KH] < 1 + 1e-9).sum())

    # agreement inside strata of isoform count (K and the value both grow with T)
    sb = pd.cut(main["T_used_L150"], [1, 2, 3, 5, 9, 19, 10000], labels=["2", "3", "4-5", "6-9", "10-19", "20+"])
    strata = []
    for lab, d in main.groupby(sb, observed=True):
        strata.append(dict(T_used=lab, n_genes=len(d), spearman=stats.spearmanr(d[KH], d["voi1_" + BASE])[0],
                           kendall=stats.kendalltau(d[KH], d["voi1_" + BASE])[0],
                           top10pct_overlap=len(set(d.nlargest(max(1, len(d) // 10), KH)["gene_id"]) &
                                                set(d.nlargest(max(1, len(d) // 10), "voi1_" + BASE)["gene_id"])) / max(1, len(d) // 10)))
    pd.DataFrame(strata).to_csv(os.path.join(a.out, "agreement_by_isoform_count.tsv"), sep="\t", index=False, float_format="%.4g")

    # ---------------- Ensembl 91 with expression ----------------
    rows = collect(a.ens91)
    e = prepare_structure(rows)
    if a.mq_k_ens:
        mqe = pd.read_csv(a.mq_k_ens, sep="\t", na_values=["NA"], low_memory=False)
        e = e.merge(mqe[["Gene", "SR_generalized_condition_number", "SR_regular_condition_number"]].rename(
            columns={"Gene": "gene_id", "SR_generalized_condition_number": "K_mq_code", "SR_regular_condition_number": "mq_regular"}),
            on="gene_id", how="left")
    KE = "K_mq_code" if "K_mq_code" in e else "K_L150"
    tabs["headline_K_ens91"] = KE
    # attach stored matrices for the capture index
    J0 = {r["gene_id"]: (r.get("_J0"), r.get("_IL")) for r in rows}
    e["expressed"] = e["n_S_expr_used"].fillna(0) >= MIN_COUNT
    E = e[e["expressed"] & e["voi1_expr"].notna() & e[KE].notna() & e["voi1_" + BASE].notna()].copy()
    E["w"] = E["mol_abund_expr"] / E["mol_abund_expr"].sum()
    med_w = float(E["w"].median())
    for nb in NBAR:
        mu = nb / med_w
        idx = []
        for gid, w in zip(E["gene_id"], E["w"]):
            J, IL = J0[gid]
            idx.append(capture_index(J, IL, mu, w)[1])
        E[f"capture_idx_n{nb}"] = idx
    E["voi_first_read_expr"] = E["voi1_expr"]
    E["ratio_exact_over_deriv"] = E["voi1_expr"] / E["voiD_expr"]
    E["expr_only"] = E["w"]
    tabs.update(e_n_multi=len(e), e_n_expressed=int(e["expressed"].sum()), e_n_E=len(E), e_med_w=med_w)
    cols = [KE, "voi1_" + BASE, "voi1_expr", "expr_only"] + [f"capture_idx_n{nb}" for nb in NBAR]
    names = {KE: "K", "voi1_" + BASE: "voi_structure", "voi1_expr": "voi_first_read_expr", "expr_only": "expr_only"}
    for nb in NBAR:
        names[f"capture_idx_n{nb}"] = f"capture_idx_n{nb}"
    pairs = [(KE, c) for c in cols[1:]] + [("voi1_" + BASE, "voi1_expr")] + [("expr_only", f"capture_idx_n{nb}") for nb in NBAR] \
        + [("voi1_" + BASE, f"capture_idx_n{nb}") for nb in NBAR]
    for x, y in pairs:
        agree_rows.append({**agree(E[x], E[y], names[x], names[y]), "set": "ensembl91_expressed_k562_rep3"})
    sdre = E["sdr_expr"] < 0.2
    tabs["e_in_regime"] = int(sdre.sum())
    Ei = E[sdre]
    for x, y in [(KE, "voi1_expr"), (KE, "voiD_expr"), (KE, "capture_idx_n100"),
                 ("voi1_" + BASE, "voi1_expr"), ("expr_only", "capture_idx_n100")]:
        agree_rows.append({**agree(E[x], E[y], names.get(x, x), names.get(y, y)), "set": "ensembl91_expressed_all_genes_check"})
        agree_rows.append({**agree(Ei[x], Ei[y], names.get(x, x), names.get(y, y)), "set": "ensembl91_in_regime_sdr<0.2"})
    agree_rows.append({**agree(E["voi1_expr"], E["voiD_expr"], "voi1_expr_exact", "voiD_expr_derivative"), "set": "ensembl91_expressed_k562_rep3"})
    agree_rows.append({**agree(Ei["voi1_expr"], Ei["voiD_expr"], "voi1_expr_exact", "voiD_expr_derivative"), "set": "ensembl91_in_regime_sdr<0.2"})
    # K with an expression filter: ranking of K among expressed genes is K itself on E; the baseline differs from
    # plain K only by the gene set. Report its overlap with plain K on all multi-isoform genes.
    if KE == "K_mq_code":
        m2 = E[E["K_L150"].notna()]
        agree_rows.append({**agree(m2["K_mq_code"], m2["K_L150"], "K_mq_code", "K_L150_note2"), "set": "ensembl91_expressed_K_versions"})
        tabs["e_mq_rankdef_regular_inf"] = int(np.isinf(E["mq_regular"]).sum())
        tabs["e_mq_K_na_expressed"] = int(e.loc[e["expressed"], "K_mq_code"].isna().sum())
        agree_rows.append({**agree(m2["K_L150"], m2["voi1_expr"], "K_L150_note2", "voi_first_read_expr"), "set": "ensembl91_expressed_note2_K"})
        agree_rows.append({**agree(m2["K_L150"], m2["voi1_" + BASE], "K_L150_note2", "voi_structure"), "set": "ensembl91_expressed_note2_K"})
    allm = e[e["voi1_" + BASE].notna() & e[KE].notna()]
    kk = allm[KE].rank(ascending=False, method="first")
    for k in TOPK:
        top_all = set(allm.loc[kk <= k, "gene_id"])
        top_E = set(E.nlargest(k, KE)["gene_id"])
        agree_rows.append(dict(a="K_all_multi_isoform_genes", b="K_filtered_expressed", set="ensembl91", n_genes=len(allm),
                               **{f"top{k}_overlap": len(top_all & top_E)}))
    # percentile ranks and regimes (depth effect)
    E["pct_K"] = pct(E[KE])
    E["pct_voi_struct"] = pct(E["voi1_" + BASE])
    E["pct_voi_expr"] = pct(E["voi1_expr"])
    E["pct_capture_n100"] = pct(E["capture_idx_n100"])
    regime_rows += regime_table(E, KE, "voi1_" + BASE, "ensembl91 expressed: K vs structure-only VoI")
    regime_rows += regime_table(E, KE, "voi1_expr", "ensembl91 expressed: K vs expression-aware first-read VoI")
    regime_rows += regime_table(E, KE, "capture_idx_n100", "ensembl91 expressed: K vs capture index (100 reads at median expression)")
    regime_rows += regime_table(E, "voi1_" + BASE, "voi1_expr", "ensembl91 expressed: structure-only VoI vs expression-aware first-read VoI (depth effect)")
    regime_rows += regime_table(E, "voi1_" + BASE, "capture_idx_n100", "ensembl91 expressed: structure-only VoI vs capture index")
    tabs["e_rankdef"] = int(E["rank_deficient"].sum())
    out_cols = [c for c in e.columns if not c.startswith("_")]
    e2 = e[out_cols].merge(E[["gene_id", "w"] + [f"capture_idx_n{nb}" for nb in NBAR]], on="gene_id", how="left")
    e2.to_csv(os.path.join(a.out, "ensembl91_k562rep3_expression.tsv.gz"), sep="\t", index=False, float_format="%.6g")

    # ---------------- miniQuant K-bin shape comparison ----------------
    bins = [1, 2, 3, 5, 8, 13, 25, np.inf]
    labels = ["1<K<=2", "2<K<=3", "3<K<=5", "5<K<=8", "8<K<=13", "13<K<=25", "K>25"]
    binrows = []
    if a.mq_xlsx:
        import openpyxl
        ws = openpyxl.load_workbook(a.mq_xlsx, read_only=True)["Supplementary Table 3"]
        for r in ws.iter_rows(values_only=True):
            if r[0] in ("HepG2", "K562"):
                cnt = np.array(r[8:15], dtype=float)
                binrows.append(dict(source=f"miniQuant Supp Table 3 {r[0]} (GENCODE v39 filtered; read length median {r[4]})",
                                    **{l: v for l, v in zip(labels, cnt / cnt.sum())}, n_genes_in_bins=int(cnt.sum())))
    extra = ([("miniQuant code K, Ensembl 91 expressed K562, L=150", E["K_mq_code"])] if "K_mq_code" in E else []) + \
        ([("miniQuant code K (cal_K_value), GENCODE v50 multi-isoform, L=150", main["K_mq_code"])] if "K_mq_code" in main else [])
    for nm, d in extra + [("ours GENCODE v50 multi-isoform, L=150, Note-2 K", main["K_L150"]),
                  ("ours GENCODE v50 multi-isoform, L=100, Note-2 K", g.loc[g["K_L100"].notna() & (g["T_used_L100"] >= 2), "K_L100"]),
                  ("ours Ensembl91 expressed K562, L=150, Note-2 K", E["K_L150"])]:
        d = d[d > 1 + 1e-9]
        h = np.histogram(d, bins=bins)[0].astype(float)
        binrows.append(dict(source=nm, **{l: v for l, v in zip(labels, h / h.sum())}, n_genes_in_bins=int(h.sum())))
    pd.DataFrame(binrows).to_csv(os.path.join(a.out, "kbin_comparison.tsv"), sep="\t", index=False, float_format="%.4f")

    pd.DataFrame(agree_rows).to_csv(os.path.join(a.out, "agreement.tsv"), sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(regime_rows).to_csv(os.path.join(a.out, "regimes.tsv"), sep="\t", index=False, float_format="%.5g")
    pd.Series(tabs).to_csv(os.path.join(a.out, "counts.tsv"), sep="\t", header=["value"])

    # ---------------- figures ----------------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.4), dpi=150)
    for axi, d, t in [(ax[0], main, "GENCODE v50, annotation only"), (ax[1], E, "Ensembl 91, expressed genes, K562 rep 3")]:
        y = d["pct_voi"] if "pct_voi" in d else d["pct_voi_struct"]
        axi.hexbin(d["pct_K"], y, gridsize=45, cmap="viridis", mincnt=1, bins="log")
        axi.set_xlabel("percentile rank by K-value (Note-2 definition)")
        axi.set_ylabel("percentile rank by structure-only first-read value")
        axi.set_title(t, fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "rank_scatter_K_vs_voi.png"))
    plt.close(fig)
    ag = pd.DataFrame(agree_rows)
    sel = ag[(ag["a"] == "K") | (ag["a"] == "K_L150")]
    sel = sel[sel["set"].isin(["gencode50_multi_isoform", "ensembl91_expressed_k562_rep3"])]
    fig, ax = plt.subplots(figsize=(9, 4.4), dpi=150)
    w = 0.12
    for i, (_, r) in enumerate(sel.iterrows()):
        vals = [r[f"top{k}_overlap"] / min(k, r["n_genes"]) for k in TOPK]
        ax.bar(np.arange(3) + i * w, vals, w, label=f"{r['set'][:9]} {r['b']}")
    ax.set_xticks(np.arange(3) + w * (len(sel) - 1) / 2)
    ax.set_xticklabels([f"top {k}" for k in TOPK])
    ax.set_ylabel("overlap with K-value top set (share)")
    ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "topk_overlap.png"))
    plt.close(fig)
    print("done", tabs)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--gencode", required=True)
    ap.add_argument("--ens91", required=True)
    ap.add_argument("--mq-xlsx")
    ap.add_argument("--mq-k")
    ap.add_argument("--mq-k-ens")
    ap.add_argument("--out", required=True)
    run(ap.parse_args(argv))


if __name__ == "__main__":
    main()
