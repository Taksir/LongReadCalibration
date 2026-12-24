"""Tables from simulation shards.

  python sim/analyze.py --run DIR --variant NAME --out results/sim/NAME

Reads DIR/rep_*.pkl (run_sim.py) and results/sim/universe.tsv. Writes, in OUT:
  scenarios.tsv        mean error per scenario (policy, panel size, budget) with 95% interval over replicates:
                       all genes (equal weight), all genes reweighted to the expressed-gene population (popw),
                       and panel genes only; squared error of usage and relative abundance error
  paired.tsv           paired differences between policies (same replicates, same short reads)
  errors_by_group.tsv  mean squared usage error inside gene groups (depth tercile, stratum, isoform bin)
  scenarios_by_metric.tsv, paired_by_metric.tsv  the same comparisons in the three metric versions (equal weight,
                       each depth third, expression weighted)
  bootstrap_check.tsv  bootstrap against t interval for voi_capacity vs K_expr50
  panel_gene_gain.tsv  error of panel genes without and with the long reads, by gene group
  gain_by_stratum.tsv  where the difference voi_capacity vs K_expr50 comes from (gene strata)
  panels.tsv           what the panels contain
Every error is a mean over genes with equal weight, then a mean over replicates. Intervals are t intervals over
replicates (paired differences use the per-replicate difference).
"""
import argparse
import glob
import os
import pickle

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
MEAS = {"sq": "err_sq", "wre": "err_wre"}


def ci(x):
    x = np.asarray(x, float)
    n = len(x)
    m = x.mean()
    if n < 2:
        return m, np.nan, np.nan
    se = x.std(ddof=1) / np.sqrt(n)
    h = stats.t.ppf(0.975, n - 1) * se
    return m, m - h, m + h


def load(run):
    reps = []
    for f in sorted(glob.glob(os.path.join(run, "rep_*.pkl"))):
        reps.append(pickle.load(open(f, "rb")))
    return reps


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--variant", default="main")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    reps = load(a.run)
    nrep = len(reps)
    tab = pd.read_csv(os.path.join(ROOT, "results", "sim", "universe.tsv"), sep="\t")
    ph2 = pd.read_csv(os.path.join(ROOT, "results", "rankings", "ensembl91_k562rep3_expression.tsv.gz"), sep="\t",
                      usecols=["gene_id", "trunc_sensitive"])
    tab = tab.merge(ph2, on="gene_id", how="left")
    G = len(tab)
    popw = tab.pop_weight.values / tab.pop_weight.values.sum()
    keys = [k for k in reps[0]["err_sq"] if k != "short"]
    # ---- scenarios
    rows = []
    perrep = {}
    for key in keys:
        name, k, B = key
        for meas, field in MEAS.items():
            all_g = np.array([r[field][key].mean() for r in reps])
            row = dict(variant=a.variant, policy=name, panel_size=k, budget=B, measure=meas, n_reps=nrep)
            m, lo, hi = ci(all_g)
            row.update(mean_all=m, lo_all=lo, hi_all=hi)
            m, lo, hi = ci([r[field][key] @ popw for r in reps])
            row.update(mean_popw=m, lo_popw=lo, hi_popw=hi)
            if key in reps[0]["panel"]:
                pan = np.array([r[field][key][r["panel"][key]].mean() for r in reps])
                base = np.array([r[field]["short"][r["panel"][key]].mean() for r in reps])
                m, lo, hi = ci(pan)
                row.update(mean_panel=m, lo_panel=lo, hi_panel=hi, short_only_panel=base.mean())
            perrep[(key, meas)] = all_g
            rows.append(row)
    short = {meas: np.array([r[field]["short"].mean() for r in reps]) for meas, field in MEAS.items()}
    shortw = {meas: np.array([r[field]["short"] @ popw for r in reps]) for meas, field in MEAS.items()}
    for row in rows:
        row["short_only_all"] = short[row["measure"]].mean()
        row["short_only_popw"] = shortw[row["measure"]].mean()
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "scenarios.tsv"), sep="\t", index=False)
    # ---- paired differences
    pairs = []
    pols = sorted({k[0] for k in keys})
    ref_list = [p for p in pols if p in ("K_expr50", "K", "none", "expr", "invvar", "voi_first", "uniform",
                                          "K_expr25", "K_expr75", "voi_capacity", "voi_capacity_mc", "oracle",
                                          "oracle_mc", "oracle_free")]
    for (k, B) in sorted({(k[1], k[2]) for k in keys if k[1] > 0}):
        for meas in MEAS:
            for p in ("voi_capacity", "voi_capacity_mc", "voi_first", "invvar", "K", "K_expr50", "oracle_mc"):
                if (p, k, B) not in {kk for kk in keys}:
                    continue
                for q in ref_list:
                    kq = (q, k, B) if (q, k, B) in keys else (q, 0, B)
                    if q == p or kq not in keys:
                        continue
                    d = perrep[(kq, meas)] - perrep[((p, k, B), meas)]   # positive: p has lower error
                    m, lo, hi = ci(d)
                    rel = d / perrep[(kq, meas)]
                    mr, rlo, rhi = ci(rel)
                    pairs.append(dict(variant=a.variant, policy=p, versus=q, panel_size=k, budget=B, measure=meas,
                                      n_reps=nrep, mean_reduction=m, lo=lo, hi=hi, rel_reduction=mr, rel_lo=rlo,
                                      rel_hi=rhi, ties=int((d == 0).sum())))
    pd.DataFrame(pairs).to_csv(os.path.join(a.out, "paired.tsv"), sep="\t", index=False)
    # ---- gain by stratum and panel membership (voi_capacity vs K_expr50), squared error of usage
    out = []
    pan_rows = []
    for (k, B) in sorted({(k[1], k[2]) for k in keys if k[1] > 0}):
        kv, kk = ("voi_capacity", k, B), ("K_expr50", k, B)
        if kv in keys and kk in keys:
            diff = np.mean([r["err_sq"][kk] - r["err_sq"][kv] for r in reps], axis=0)    # per gene, mean over reps
            memb = {}
            for r in reps:
                for nm, key in (("v", kv), ("k", kk)):
                    m = memb.setdefault(nm, np.zeros(G))
                    m[r["panel"][key]] += 1.0 / nrep
            sel = lambda name, mask: out.append(dict(  # noqa: E731
                variant=a.variant, panel_size=k, budget=B, group=name, n_genes=int(mask.sum()),
                total_reduction=float(diff[mask].sum() / G), share_of_total=float(diff[mask].sum() / diff.sum())
                if diff.sum() != 0 else np.nan))
            sel("all", np.ones(G, bool))
            for s in ("grid", "rankdef_ours", "rankdef_code_only"):
                sel(f"stratum={s}", (tab.stratum == s).values)
            for e in range(3):
                sel(f"depth_tercile={e}", (tab.ebin == e).values)
            for t in range(5):
                sel(f"isoform_bin={t}", (tab.tbin == t).values)
            sel("trunc_sensitive=True", (tab.trunc_sensitive.astype(str) == "True").values)
            sel("trunc_sensitive=False", (tab.trunc_sensitive.astype(str) != "True").values)
            vm, km = memb["v"] > 0.5, memb["k"] > 0.5
            sel("in_voi_panel_only", vm & ~km)
            sel("in_K_expr50_panel_only", ~vm & km)
            sel("in_both_panels", vm & km)
            sel("in_neither_panel", ~vm & ~km)
    pd.DataFrame(out).to_csv(os.path.join(a.out, "gain_by_stratum.tsv"), sep="\t", index=False)
    # ---- mean error inside gene groups (all genes of the group, panel or not)
    groups = {"all": np.ones(G, bool)}
    for e in range(3):
        groups[f"depth_tercile={e}"] = (tab.ebin == e).values
    for st in ("grid", "rankdef_ours", "rankdef_code_only"):
        groups[f"stratum={st}"] = (tab.stratum == st).values
    for t in range(5):
        groups[f"isoform_bin={t}"] = (tab.tbin == t).values
    groups["trunc_sensitive=True"] = (tab.trunc_sensitive.astype(str) == "True").values
    groups["dominant_isoform (max usage>=0.99)"] = (tab.max_theta >= 0.99).values
    gr = []
    for key in keys + [("short", 0, 0)]:
        for gname, mask in groups.items():
            if key[0] == "short":
                v = [r["err_sq"]["short"][mask].mean() for r in reps]
            else:
                v = [r["err_sq"][key][mask].mean() for r in reps]
            m, lo, hi = ci(v)
            gr.append(dict(variant=a.variant, policy=key[0], panel_size=key[1], budget=key[2], group=gname,
                           n_genes=int(mask.sum()), mean_sq=m, lo=lo, hi=hi))
    pd.DataFrame(gr).to_csv(os.path.join(a.out, "errors_by_group.tsv"), sep="\t", index=False)
    # ---- the three metric versions: equal weight per gene, depth thirds, expression weighted (weight = Rep3 short reads)
    expw = tab.nS_rep3.values / tab.nS_rep3.values.sum()
    vers = {"equal": np.ones(G) / G, "exprw": expw}
    for e in range(3):
        m = (tab.ebin == e).values
        vers[f"depth{e}"] = m / m.sum()
    VN = list(vers)
    WM = np.array([vers[v] for v in VN])
    sc_rows, pr_rows = [], []
    pv = {}
    for key in keys:
        for meas, field in MEAS.items():
            pv[(key, meas)] = np.array([WM @ r[field][key] for r in reps])    # reps x versions
    for key in keys:
        for meas in MEAS:
            for j, vn in enumerate(VN):
                m, lo, hi = ci(pv[(key, meas)][:, j])
                sc_rows.append(dict(variant=a.variant, policy=key[0], panel_size=key[1], budget=key[2], measure=meas,
                                    metric=vn, mean=m, lo=lo, hi=hi, n_reps=nrep))
    for meas in MEAS:
        for (k, B) in sorted({(kk[1], kk[2]) for kk in keys if kk[1] > 0}):
            for p_ in ("voi_capacity", "invvar", "K_expr50", "K"):
                kp = (p_, k, B)
                if kp not in keys:
                    continue
                for q in ("K_expr50", "K", "none", "invvar", "voi_first", "uniform", "expr", "voi_capacity", "oracle", "oracle_mc"):
                    kq = (q, k, B) if (q, k, B) in keys else (q, 0, B)
                    if q == p_ or kq not in keys:
                        continue
                    for j, vn in enumerate(VN):
                        rel = 1 - pv[(kp, meas)][:, j] / pv[(kq, meas)][:, j]
                        m, lo, hi = ci(rel)
                        pr_rows.append(dict(variant=a.variant, policy=p_, versus=q, panel_size=k, budget=B,
                                            measure=meas, metric=vn, n_reps=nrep, rel_reduction=m, rel_lo=lo,
                                            rel_hi=hi))
    pd.DataFrame(sc_rows).to_csv(os.path.join(a.out, "scenarios_by_metric.tsv"), sep="\t", index=False)
    pd.DataFrame(pr_rows).to_csv(os.path.join(a.out, "paired_by_metric.tsv"), sep="\t", index=False)
    # ---- bootstrap check of the interval for the key difference (voi_capacity vs K_expr50, squared error)
    bs = []
    brng = np.random.default_rng(2026)
    for (k, B) in sorted({(kk[1], kk[2]) for kk in keys if kk[1] > 0}):
        kv, kk_ = ("voi_capacity", k, B), ("K_expr50", k, B)
        if kv in keys and kk_ in keys:
            rel = 1 - perrep[(kv, "sq")] / perrep[(kk_, "sq")]
            bm = np.array([rel[brng.integers(0, nrep, nrep)].mean() for _ in range(4000)])
            lo_t, hi_t = ci(rel)[1:]
            bs.append(dict(variant=a.variant, panel_size=k, budget=B, mean=rel.mean(), t_lo=lo_t, t_hi=hi_t,
                           boot_lo=np.percentile(bm, 2.5), boot_hi=np.percentile(bm, 97.5)))
    pd.DataFrame(bs).to_csv(os.path.join(a.out, "bootstrap_check.tsv"), sep="\t", index=False)
    # ---- gain inside panels: error of panel genes with and without the long reads, by gene group
    pg = []
    for pol in ("voi_capacity", "K_expr50", "invvar"):
        for (k, B) in sorted({(kk[1], kk[2]) for kk in keys if kk[1] > 0}):
            key = (pol, k, B)
            if key not in keys:
                continue
            for gname, mask in groups.items():
                s0 = s1 = 0.0
                cnt = 0
                for r in reps:
                    S = r["panel"][key]
                    S = S[mask[S]]
                    s0 += r["err_sq"]["short"][S].sum()
                    s1 += r["err_sq"][key][S].sum()
                    cnt += len(S)
                if cnt:
                    pg.append(dict(variant=a.variant, policy=pol, panel_size=k, budget=B, group=gname,
                                   panel_genes_per_rep=cnt / nrep, short_only=s0 / cnt, with_long_reads=s1 / cnt,
                                   relative_reduction=1 - s1 / s0 if s0 > 0 else np.nan))
    pd.DataFrame(pg).to_csv(os.path.join(a.out, "panel_gene_gain.tsv"), sep="\t", index=False)
    # ---- panel contents
    for key in keys:
        if key not in reps[0]["panel"]:
            continue
        name, k, B = key
        st = {s: np.mean([(tab.stratum.values[r["panel"][key]] == s).mean() for r in reps])
              for s in ("grid", "rankdef_ours", "rankdef_code_only")}
        pan_rows.append(dict(variant=a.variant, policy=name, panel_size=k, budget=B,
                             share_dominant_isoform=float(np.mean([(tab.max_theta.values[r["panel"][key]] >= 0.99).mean()
                                                                    for r in reps])),
                             share_rankdef_ours=st["rankdef_ours"], share_rankdef_code_only=st["rankdef_code_only"],
                             median_isoforms=float(np.median(np.concatenate([tab["T_sim"].values[r["panel"][key]]
                                                                              for r in reps]))),
                             median_short_reads=float(np.median(np.concatenate([tab["nS_rep3"].values[r["panel"][key]]
                                                                                 for r in reps]))),
                             median_K=float(np.median(np.concatenate([tab["K_mq_code"].values[r["panel"][key]]
                                                                      for r in reps]))),
                             overlap_with_voi_capacity=(np.mean([len(np.intersect1d(r["panel"][key],
                                                                                    r["panel"][("voi_capacity", k, B)]))
                                                                 / k for r in reps])
                                                        if ("voi_capacity", k, B) in reps[0]["panel"] else np.nan),
                             overlap_with_K_expr50=(np.mean([len(np.intersect1d(r["panel"][key],
                                                                                r["panel"][("K_expr50", k, B)])) / k
                                                             for r in reps])
                                                    if ("K_expr50", k, B) in reps[0]["panel"] else np.nan)))
    pd.DataFrame(pan_rows).to_csv(os.path.join(a.out, "panels.tsv"), sep="\t", index=False)
    print("replicates", nrep, "scenarios", len(keys))


if __name__ == "__main__":
    main()
