"""Why does the Fisher-form design at the true usage (`oracle`) do worse than the same design at the estimated usage
(`voi_capacity`)?   Post hoc diagnostics on stored shards and one new variant (design_indep).

  python sim/diag_oracle.py --universe DIR/universe.pkl --main DIR/main --indep DIR/design_indep --out results/sim/diag_oracle

Tables (all in --out):
  panel_overlap.tsv        panel size, overlap of the oracle and VoI panels, share of dominant-isoform genes
  selection_on_noise.tsv   realised short-read-only error of each policy's panel genes against the Fisher expectation
  error_decomposition.tsv  mean error (x all genes) by gene class: VoI-only, oracle-only, both, neither; dominant or not
  fisher_gain_at_truth.tsv Fisher-form panel gain at the true design, and the realised gain on the panel genes
  design_indep.tsv         VoI with the same short reads, VoI with independent short reads, oracle (same replicates)
  model_check_dominant.tsv simulated against Fisher-predicted gain by dominant status (results/sim/model_check.tsv)
"""
import argparse
import glob
import os
import pickle
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "sim"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import run_sim as RS  # noqa: E402
from voilr import policies as P  # noqa: E402

B_REF = 108100


def load(d, n=None):
    fs = sorted(glob.glob(os.path.join(d, "rep_*.pkl")))[:n]
    return [pickle.load(open(f, "rb")) for f in fs]


def panel_gain_true(d, S, B_on):
    return float(P.panel_gain(d, np.asarray(S, int), B_on)) if hasattr(P, "panel_gain") else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--universe", required=True)
    ap.add_argument("--main", required=True)
    ap.add_argument("--indep", default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cfg = RS.load_config("main")
    RS.init(a.universe, cfg)
    G = RS.META["G"]
    eta = cfg["capture"]["on_target_fraction"]
    tab = RS.META["tab"]
    dom = (tab.max_theta.values >= 0.99)
    th = [g["theta"] for g in RS.UNI]
    nS = np.array([g["nS"] for g in RS.UNI])
    d_or = RS.design_arrays(th, nS, RS.META["rho_true"], RS.META["cap_true"], RS.META["K"], cfg["prior_a"])
    reps = load(a.main)
    pols = ["voi_capacity", "oracle", "oracle_mc", "invvar", "K_expr50"]
    r1, r2, r3, r4 = [], [], [], []
    for k in (50, 200, 500):
        key = lambda p: (p, k, B_REF)
        for p in pols:
            S_all = [r["panel"][key(p)] for r in reps]
            ov = np.mean([len(set(S) & set(r["panel"][key("oracle")])) / k for S, r in zip(S_all, reps)])
            ovv = np.mean([len(set(S) & set(r["panel"][key("voi_capacity")])) / k for S, r in zip(S_all, reps)])
            r1.append(dict(panel=k, policy=p, overlap_with_oracle=ov, overlap_with_voi=ovv,
                           share_dominant=np.mean([dom[S].mean() for S in S_all]),
                           median_nS_rep3=np.mean([np.median(RS.META["tab"].nS_rep3.values[S]) for S in S_all]),
                           mean_err_all_x1e3=1000 * np.mean([r["err_sq"][key(p)].mean() for r in reps])))
            # selection on noise: realised short-only error of panel genes against the Fisher expectation at the truth
            real = np.mean([r["err_sq"]["short"][S].mean() for S, r in zip(S_all, reps)])
            exp = np.mean([d_or.R0[S].mean() for S in S_all])
            r2.append(dict(panel=k, policy=p, realised_short_only_error_panel_genes=real, fisher_R0_at_truth_panel_genes=exp,
                           ratio=real / exp))
            # Fisher panel gain at the true design and realised gain on panel genes
            w = RS.META["cap_true"] * RS.META["rho_true"]
            gt, gr = [], []
            for S, r in zip(S_all, reps):
                S = np.asarray(S, int)
                n = eta * B_REF * w[S] / w[S].sum()
                gt.append((d_or.R0[S] - d_or.risk(n, S)).sum() / G)
                gr.append((r["err_sq"]["short"][S] - r["err_sq"][key(p)][S]).sum() / G)
            r3.append(dict(panel=k, policy=p, fisher_gain_true_design_x1e3=1000 * np.mean(gt),
                           realised_gain_on_panel_genes_x1e3=1000 * np.mean(gr), ratio=np.mean(gr) / np.mean(gt)))
        # decomposition of error(oracle) - error(voi) by membership
        cls = {}
        for r in reps:
            So, Sv = set(r["panel"][("oracle", k, B_REF)]), set(r["panel"][("voi_capacity", k, B_REF)])
            lab = np.array(["neither"] * G, dtype=object)
            for g in So & Sv:
                lab[g] = "both"
            for g in So - Sv:
                lab[g] = "oracle_only"
            for g in Sv - So:
                lab[g] = "voi_only"
            eo, ev, en = r["err_sq"][("oracle", k, B_REF)], r["err_sq"][("voi_capacity", k, B_REF)], r["err_sq"][("none", 0, B_REF)]
            for c in ("both", "oracle_only", "voi_only", "neither"):
                for dd, dn in ((True, "dominant"), (False, "not dominant")):
                    m = (lab == c) & (dom == dd)
                    cls.setdefault((c, dn), []).append((m.sum(), eo[m].sum() / G, ev[m].sum() / G, en[m].sum() / G))
        for (c, dn), v in cls.items():
            v = np.array(v)
            r4.append(dict(panel=k, gene_class=c, dominant=dn, mean_n_genes=v[:, 0].mean(),
                           oracle_x1e3=1000 * v[:, 1].mean(), voi_x1e3=1000 * v[:, 2].mean(), no_panel_x1e3=1000 * v[:, 3].mean(),
                           oracle_minus_voi_x1e3=1000 * (v[:, 1] - v[:, 2]).mean()))
    # gap oracle - VoI split by dominant status, per replicate, with standard errors
    rg = []
    for k in (50, 200, 500):
        for B in (21620, 108100, 540500):
            eo = np.array([r["err_sq"][("oracle", k, B)] for r in reps], float)
            ev = np.array([r["err_sq"][("voi_capacity", k, B)] for r in reps], float)
            for dd, dn in ((None, "all genes"), (True, "dominant-isoform genes"), (False, "other genes")):
                m = np.ones(G, bool) if dd is None else (dom == dd)
                df_ = 1000 * (eo[:, m].sum(1) - ev[:, m].sum(1)) / G
                rg.append(dict(panel=k, reads=B, genes=dn, n_genes=int(m.sum()), oracle_minus_voi_x1e3=df_.mean(),
                               se=df_.std(ddof=1) / np.sqrt(len(df_)), reps=len(df_)))
    # contribution to the all-gene mean error (x1e3) by dominant status, every policy, 108,100 reads
    rc = []
    for k in (50, 200, 500):
        for p_ in ("none", "K_expr50", "invvar", "voi_first", "voi_capacity", "oracle", "oracle_mc"):
            kk = (p_, 0 if p_ == "none" else k, B_REF)
            e = np.array([r["err_sq"][kk] for r in reps], float)
            rc.append(dict(panel=k, policy=p_, dominant_genes_x1e3=1000 * e[:, dom].sum(1).mean() / G,
                           other_genes_x1e3=1000 * e[:, ~dom].sum(1).mean() / G, all_x1e3=1000 * e.sum(1).mean() / G))
    pd.DataFrame(rc).to_csv(os.path.join(a.out, "error_by_dominance.tsv"), sep="\t", index=False)
    pd.DataFrame(rg).to_csv(os.path.join(a.out, "gap_by_dominance.tsv"), sep="\t", index=False)
    pd.DataFrame(r1).to_csv(os.path.join(a.out, "panel_overlap.tsv"), sep="\t", index=False)
    pd.DataFrame(r2).to_csv(os.path.join(a.out, "selection_on_noise.tsv"), sep="\t", index=False)
    pd.DataFrame(r3).to_csv(os.path.join(a.out, "fisher_gain_at_truth.tsv"), sep="\t", index=False)
    pd.DataFrame(r4).to_csv(os.path.join(a.out, "error_decomposition.tsv"), sep="\t", index=False)
    # baseline: realised short-only error against Fisher R0 over all genes, by dominant status
    base = []
    for dd, dn in ((True, "dominant"), (False, "not dominant"), (None, "all")):
        m = np.ones(G, bool) if dd is None else (dom == dd)
        base.append(dict(genes=dn, n=int(m.sum()), realised_short_only=np.mean([r["err_sq"]["short"][m].mean() for r in reps]),
                         fisher_R0_true=float(d_or.R0[m].mean())))
    pd.DataFrame(base).to_csv(os.path.join(a.out, "baseline_short_only.tsv"), sep="\t", index=False)
    # design_indep: same replicates 0..n-1
    if a.indep and glob.glob(os.path.join(a.indep, "rep_*.pkl")):
        ri = load(a.indep)
        n = len(ri)
        rows = []
        for k in (50, 200, 500):
            for B in (21620, 108100, 540500):
                def m(rs, p, kk=k, BB=B):
                    return 1000 * np.array([r["err_sq"][(p, kk, BB)].mean() for r in rs])
                vs, vi, orc = m(reps[:n], "voi_capacity"), m(ri, "voi_capacity"), m(ri, "oracle")
                nn = 1000 * np.array([r["err_sq"][("none", 0, B)].mean() for r in ri])
                kf = m(ri, "K_expr50")
                iv_s, iv_i = m(reps[:n], "invvar"), m(ri, "invvar")
                domv = lambda rs, p: 1000 * np.array([r["err_sq"][(p, k, B)][dom].sum() / G for r in rs])
                rows.append(dict(panel=k, reads=B, reps=n, no_panel=nn.mean(), K_expr50=kf.mean(),
                                 voi_same_short_reads=vs.mean(), voi_independent_short_reads=vi.mean(), oracle=orc.mean(),
                                 invvar_same=iv_s.mean(), invvar_indep=iv_i.mean(),
                                 voi_indep_minus_same=(vi - vs).mean(), se_indep_minus_same=(vi - vs).std(ddof=1) / np.sqrt(n),
                                 voi_indep_minus_oracle=(vi - orc).mean(), se_of_difference=(vi - orc).std(ddof=1) / np.sqrt(n),
                                 dominant_contribution_voi_same=domv(reps[:n], "voi_capacity").mean(),
                                 dominant_contribution_voi_indep=domv(ri, "voi_capacity").mean(),
                                 dominant_contribution_oracle=domv(ri, "oracle").mean(),
                                 dominant_contribution_no_panel=1000 * np.mean([r["err_sq"][("none", 0, B)][dom].sum() / G for r in ri])))
        pd.DataFrame(rows).to_csv(os.path.join(a.out, "design_indep.tsv"), sep="\t", index=False)
    # model check by dominant status
    mc = pd.read_csv(os.path.join(ROOT, "results", "sim", "model_check.tsv"), sep="\t")
    mc["dominant"] = mc.gene_id.map(dict(zip(tab.index, dom)))
    rows = []
    for dd, dn in ((True, "dominant"), (False, "not dominant")):
        q = mc[mc.dominant == dd]
        rows.append(dict(genes=dn, n=len(q), realised_over_fisher_short_only=q.mse0.sum() / q.R0_pred.sum(),
                         sim_gain_over_fisher_gain_10=q.gain10_sim.sum() / q.gain10_pred.sum(),
                         sim_gain_over_fisher_gain_100=q.gain100_sim.sum() / q.gain100_pred.sum(),
                         sim_gain_over_fisher_gain_1000=q.gain1000_sim.sum() / q.gain1000_pred.sum(),
                         median_sdr=q.sdr.median()))
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "model_check_dominant.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main()
