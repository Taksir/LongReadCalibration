"""Build the gene universe of the simulation (stratified sample of expressed multi-isoform Ensembl 91 genes).

  python sim/build_universe.py --config sim/config.json --gtf-cache PKL --expr CSV --out-dir DIR

Inputs: results/rankings/ensembl91_k562rep3_expression.tsv.gz (ranking table: strata variables, code K),
the Ensembl 91 gene models (pickle of voilr.gtf.read_gtf_exons), and the K562 salmon_sr table of three Illumina runs
(CSV with tx_name, gene_name, estimates, runname; extracted from the SG-NEx RDS, manifest row
sgnex_manuscript_transcript_expr). Truth = Rep3 expression ("plug-in truth for simulation only").
Writes DIR/universe.pkl (matrices, not committed) and results/sim/universe.tsv (gene table, committed).
"""
import argparse
import json
import os
import pickle
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from voilr import long_read_components, short_region_matrix  # noqa: E402
from voilr.design import THETA_FLOOR  # noqa: E402
from voilr.info import kvalue  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def read_expr(path, runs):
    df = pd.read_csv(path, usecols=["tx_name", "estimates", "runname"])
    out = {}
    for key, run in runs.items():
        s = df[df.runname == run]
        out[key] = {str(t).split(".")[0]: float(c) for t, c in zip(s.tx_name.values, s.estimates.values)}
    return out


def usage(cnt, eff):
    """True usage of the simulated universe: molecule shares, smoothed by adding THETA_FLOOR to each isoform and
    renormalising, so that no isoform has usage zero. This smoothing changes the truth; the floor in
    voilr.design.prior_precision only bounds the prior curvature and leaves theta unchanged."""
    mol = cnt / eff
    th = mol / mol.sum()
    T = len(th)
    return (th + THETA_FLOOR) / (1 + T * THETA_FLOOR), float(mol.sum())


def build_gene(args):
    gid, tids, isos, cnt3, cnt4, cnt5, L, min_len = args
    A, eff, _ = short_region_matrix(isos, L)
    Bf, Bt, _ = long_read_components(isos, min_len)
    K, rk = kvalue(A)
    out = dict(gene_id=gid, tids=tids, isos=isos, A=A, eff=eff, Bf=Bf, Bt=Bt, K_note2=K, rank_A=rk, T=len(isos))
    for key, cnt in (("rep3", cnt3), ("rep4", cnt4), ("rep5", cnt5)):
        c = np.asarray(cnt, float)
        if c.sum() > 0:
            th, mol = usage(c, eff)
        else:
            th, mol = np.full(len(c), 1.0 / len(c)), 0.0
        out[f"theta_{key}"], out[f"mol_{key}"], out[f"nS_{key}"] = th, mol, float(c.sum())
    return out


def choose(df, cfg):
    u = cfg["universe"]
    rng = np.random.default_rng(u["seed"])
    e = df[(df.expressed.astype(str) == "True") & df.w.notna() & df.K_mq_code.notna()].copy()
    e["rd_ours"] = e.rank_deficient.astype(str) == "True"
    e["rd_code"] = ~np.isfinite(e.mq_regular.astype(float))
    e["tbin"] = pd.cut(e.T_used_L150, u["isoform_bins"], labels=False)
    e["kbin"] = pd.qcut(e.K_mq_code, 3, labels=False)
    e["ebin"] = pd.qcut(e.n_S_expr_used, 3, labels=False)
    e["stratum"] = "grid"
    e.loc[e.rd_code, "stratum"] = "rankdef_code_only"
    e.loc[e.rd_ours, "stratum"] = "rankdef_ours"
    parts = []
    rd = e[e.stratum != "grid"]
    parts.append(rd)
    grid = e[e.stratum == "grid"]
    for key, cell in grid.groupby(["tbin", "kbin", "ebin"]):
        n = min(len(cell), u["per_cell"])
        parts.append(cell.iloc[np.sort(rng.choice(len(cell), n, replace=False))])
    sel = pd.concat(parts)
    # sampling weights: cell population / cell sample size (grid), 1 for rank-deficient strata
    pop = grid.groupby(["tbin", "kbin", "ebin"]).size().rename("cell_pop")
    ns = sel[sel.stratum == "grid"].groupby(["tbin", "kbin", "ebin"]).size().rename("cell_n")
    sel = sel.join(pop, on=["tbin", "kbin", "ebin"]).join(ns, on=["tbin", "kbin", "ebin"])
    sel["pop_weight"] = np.where(sel.stratum == "grid", sel.cell_pop / sel.cell_n, 1.0)
    return sel.sort_values("gene_id").reset_index(drop=True), len(e)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=os.path.join(ROOT, "sim", "config.json"))
    ap.add_argument("--gtf-cache", required=True)
    ap.add_argument("--expr", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    cfg = json.load(open(a.config))
    os.makedirs(a.out_dir, exist_ok=True)
    df = pd.read_csv(os.path.join(ROOT, "results", "rankings", "ensembl91_k562rep3_expression.tsv.gz"), sep="\t")
    sel, n_pop = choose(df, cfg)
    print("expressed population", n_pop, "universe", len(sel), sel.stratum.value_counts().to_dict(), flush=True)
    genes = pickle.load(open(a.gtf_cache, "rb"))
    ex = read_expr(a.expr, cfg["truth"]["runs"])
    L, min_len = cfg["short_read_length"], cfg["long_reads"]["min_len"]
    jobs = []
    for gid in sel.gene_id:
        g = genes[gid]
        tids, isos = [], []
        for t, iso in g["isoforms"].items():
            if sum(e - s for s, e in iso) >= L:
                tids.append(t)
                isos.append(iso)
        base = [t.split(".")[0] for t in tids]
        c = {k: [ex[k].get(t, 0.0) for t in base] for k in ("rep3", "rep4", "rep5")}
        jobs.append((gid, tids, isos, c["rep3"], c["rep4"], c["rep5"], L, min_len))
    with Pool(4) as p:
        res = p.map(build_gene, jobs, chunksize=8)
    pickle.dump(res, open(os.path.join(a.out_dir, "universe.pkl"), "wb"))
    tab = sel.set_index("gene_id").loc[[r["gene_id"] for r in res]].reset_index()
    tab["T_sim"] = [r["T"] for r in res]
    tab["rank_A"] = [r["rank_A"] for r in res]
    tab["K_note2"] = [r["K_note2"] for r in res]
    for k in ("rep3", "rep4", "rep5"):
        tab[f"nS_{k}"] = [r[f"nS_{k}"] for r in res]
    tab["max_theta"] = [float(r["theta_rep3"].max()) for r in res]
    keep = ["gene_id", "gene_name", "stratum", "tbin", "kbin", "ebin", "pop_weight", "T_sim", "rank_A", "K_mq_code",
            "K_note2", "nS_rep3", "nS_rep4", "nS_rep5", "max_theta", "rd_ours", "rd_code", "sdr_expr", "voi1_expr", "R0_expr"]
    tab[keep].to_csv(os.path.join(ROOT, "results", "sim", "universe.tsv"), sep="\t", index=False)
    print("done", len(res))


if __name__ == "__main__":
    main()
