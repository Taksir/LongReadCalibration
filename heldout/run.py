"""Held-out test of panels chosen from short-read bias (rules: heldout/PROTOCOL.md).

  python -m heldout.run reference              # bias and usage learned in the training lines -> results/heldout/reference.tsv.gz
  python -m heldout.run prep  --line A549      # genes, class counts and long-read truth of one line
  python -m heldout.run test  --line A549      # all hypotheses for one line -> results/heldout/<line>_*.tsv
  python -m heldout.run summary                # pass or fail per hypothesis -> results/heldout/summary.tsv

A training line can be given to `test`: its own column is then left out of the reference (used to check the code).
"""
import argparse
import json
import os
import pickle
import re
import sys
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import poisson, spearmanr  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path[:0] = [os.path.join(ROOT, "src"), ROOT]
from sgnex import experiment as X  # noqa: E402
from voilr import policies as P  # noqa: E402
from voilr.bias import bias_value, capacity_panel, panel_depth, temper  # noqa: E402
from voilr.design import gene_design  # noqa: E402
from voilr.estimate import estimate_gene  # noqa: E402

CFG = json.load(open(os.path.join(HERE, "config.json")))
OUT = os.environ.get("HELDOUT_OUT", os.path.join(ROOT, "results", "heldout"))
EXT = os.environ.get("HELDOUT_EXTERNAL", os.path.join(X.WORK, "external"))
REFERENCE = os.path.join(ROOT, "results", "heldout", "reference.tsv.gz")
FIRST = len(X.CFG["tests"])
LINES = {**CFG["training"], **{t["line"]: FIRST + i for i, t in enumerate(CFG["tests"])}}
D = {}   # data of the current line, shared with the worker processes


def sq(a, b):
    return float(((a - b) ** 2).sum())


def load_prep(line):
    with open(os.path.join(X.WORK, "exp", f"prep_{LINES[line]}.pkl"), "rb") as f:
        return [g for g in pickle.load(f)["genes"] if not g["is_spike"]]


# ---------------------------------------------------------------------------------------------------------------
# reference

def make_reference():
    rows = {}
    for line in CFG["training"]:
        for g in load_prep(line):
            for t, lo, sh in zip(g["tids"], g["theta_truth"], g["theta_short"]):
                rows.setdefault((g["gid"], t), {}).update({f"long_{line}": lo, f"short_{line}": sh})
    df = pd.DataFrame([dict(gene=k[0], transcript=k[1], **v) for k, v in rows.items()])
    cols = ["gene", "transcript"] + [f"{r}_{ln}" for ln in CFG["training"] for r in ("long", "short")]
    os.makedirs(OUT, exist_ok=True)
    df[cols].to_csv(REFERENCE, sep="\t", index=False, float_format="%.5f", compression={"method": "gzip", "mtime": 0})
    print("reference", df.gene.nunique(), "genes", len(df), "transcripts")


def load_reference(genes, leave_out):
    """Per gene: mean squared short-read error, mean long-read usage and mean short-read usage in the training lines."""
    ref = pd.read_csv(REFERENCE, sep="\t")
    lines = [ln for ln in CFG["training"] if ln != leave_out]
    by_gene = {k: v.set_index("transcript") for k, v in ref.groupby("gene")}
    out = []
    for g in genes:
        r = by_gene.get(g["gid"])
        use = [] if r is None else [ln for ln in lines if np.isfinite(r[f"long_{ln}"]).all()]
        if not use:
            out.append(None)
            continue
        r = r.reindex(g["tids"])
        lo, sh = (r[[f"{k}_{ln}" for ln in use]].values.T for k in ("long", "short"))
        out.append(dict(b=float(((lo - sh) ** 2).sum(1).mean()), long=lo.mean(0), short=sh.mean(0)))
    return out


# ---------------------------------------------------------------------------------------------------------------
# usage from other tools

def external_usage(line, genes, protocol, method, rep=None):
    runs = pd.read_csv(os.path.join(EXT, "runs.tsv"), sep="\t").drop_duplicates()
    r = runs[(runs.cellLine.str.lower() == line.lower()) & (runs.protocol == protocol) & (runs.method == method)].runname
    ids = [f"{x}|{method}" for x in r if rep is None or re.search(rf"[Rr]ep(licate)?{rep}\D", x)]
    if not ids:
        return [None] * len(genes), np.zeros(len(genes)), 0
    v = pd.read_csv(os.path.join(EXT, "expr.tsv.gz"), sep="\t", usecols=["tx_name"] + ids).set_index("tx_name")
    v = v.fillna(0).mean(axis=1)
    x = [v.reindex(g["tids"]).fillna(0).values for g in genes]
    return [u / u.sum() if u.sum() > 0 else None for u in x], np.array([u.sum() for u in x]), len(ids)


# ---------------------------------------------------------------------------------------------------------------
# estimators; all start from one gene, a vector of long-read class counts and give usage

def em(B, z, pseudo, start):
    keep = z > 0
    Bk, c, th = B[keep], z[keep], start.copy()
    for _ in range(CFG["estimator"]["maxit"]):
        t = th * (Bk.T @ (c / np.maximum(Bk @ th, 1e-300))) + pseudo
        t /= t.sum()
        if np.abs(t - th).max() < CFG["estimator"]["tol"]:
            return t
        th = t
    return th


def estimate(i, z, how):
    g = D["genes"][i]
    if how == "reference":
        m = D["ref"][i]["long"] + CFG["reference_floor"]
        m = m / m.sum()
        return em(g["B"], z, CFG["kappa_reference"] * m, m) if z.sum() else m
    if how == "long":
        T = g["T"]
        return em(g["B"], z, np.full(T, CFG["prior_a"]), np.full(T, 1.0 / T)) if z.sum() else g["theta_short"]
    y = g["y"] if how == "full" else temper(g["y"], CFG["kappa_short"])
    return estimate_gene(g["A"], g["eff"], g["B"], y, z.astype(float), CFG["prior_a"], g["theta_short"],
                         CFG["estimator"]["maxit"], CFG["estimator"]["tol"])[0]


def draw(i, n, stream):
    z = D["genes"][i]["z_test"].astype(np.int64)
    n = min(int(n), int(z.sum()))
    if n == 0:
        return np.zeros(len(z))
    return np.random.default_rng([CFG["seed"], stream, i, n]).multivariate_hypergeometric(z, n).astype(float)


def losses(i, th):
    return [sq(th, t[i]) if t[i] is not None else np.nan for t in D["truths"]]


def _curve(i):
    """Mean squared error [estimator, reads per gene, truth] of one gene."""
    est = ["tempered", "full", "long"] + (["reference"] if D["ref"][i] else [])
    out = np.full((4, len(CFG["curve_reads"]), len(D["truths"])), np.nan)
    for j, n in enumerate(CFG["curve_reads"]):
        zs = [draw(i, n, 1000 + r) for r in range(CFG["curve_draws"] if n else 1)]
        for e, how in enumerate(est):
            out[e, j] = np.mean([losses(i, estimate(i, z, how)) for z in zs], axis=0)
    return out


def _panel_gene(job):
    """Mean squared error of one gene over the replicate read draws of one panel, [truth]."""
    i, ns, how = job
    return np.mean([losses(i, estimate(i, draw(i, n, r), how)) for r, n in enumerate(ns)], axis=0)


def _paper_design(i):
    g = D["genes"][i]
    d = gene_design(g["A"], g["eff"], g["B"], g["theta_short"], max(g["nS"], 1.0), CFG["prior_a"])
    return d["c"], d["m"], d["R0"], d["delta1"]


# ---------------------------------------------------------------------------------------------------------------
# panels

def make_panels(k, B):
    """Panels of at most k genes for B reads. Every rule sees the design short reads and the reference only."""
    d, G = D["design"], len(D["genes"])
    seen = np.array([r is not None for r in D["ref"]])
    b = np.array([r["b"] if r else np.nan for r in D["ref"]])
    b = np.where(seen, b, np.nanmean(b))

    def learned(lam):
        return bias_value(lam, b, D["gini"], CFG["kappa_short"])

    pan = {"learned": capacity_panel(learned, d.rho, B, k), "none": np.arange(G)}
    if k < G:
        pan.update(learned_top=P._topk(b, k), K=P.pol_K(d, k), K_expr50=P.pol_K_expr(d, k), expr=P.pol_expr(d, k),
                   lowdepth=P.pol_lowdepth(d, k), invvar=P.pol_invvar(d, k), voi_capacity=P.voi_capacity(d, k, B))
    return pan


def make_reference_panels(k, B):
    """Panels for the case in which the reference usage is the prior: genes whose short reads moved, and baselines."""
    d, seen = D["design"], np.array([r is not None for r in D["ref"]])
    shift = np.array([sq(g["theta_short"], r["short"]) if r else 0.0 for g, r in zip(D["genes"], D["ref"])])

    def value(lam):
        return np.where(seen, bias_value(lam, shift + 1e-9, 0.0, CFG["kappa_reference"]), 0.0)

    return {"shift": capacity_panel(value, d.rho, B, k), "none": np.flatnonzero(seen), "K": P._topk(d.K, k, seen),
            "expr": P._topk(d.rho, k, seen), "lowdepth": P._topk(-d.extra["nS"], k, seen),
            "learned": P._topk(np.array([r["b"] if r else 0.0 for r in D["ref"]]), k, seen)}


# ---------------------------------------------------------------------------------------------------------------
# evaluation

def eval_panels(pool, panels, B, how, base):
    """Per-gene error [panel -> gene x truth] with reads drawn from the test replicate, multinomial over the panel."""
    G, R = len(D["genes"]), CFG["replicates"]
    jobs, where = [], []
    for name, (S, reads) in panels.items():
        p = D["w_test"][S] / D["w_test"][S].sum()
        rng = np.random.default_rng([CFG["seed"], 7])
        ns = rng.multinomial(int(reads), p, size=R)
        for j, i in enumerate(S):
            if ns[:, j].any():
                jobs.append((i, ns[:, j], how))
                where.append((name, i))
    res = pool.map(_panel_gene, jobs, chunksize=50)
    out = {name: base.copy() for name in panels}
    for (name, i), r in zip(where, res):
        out[name][i] = r
    assert all(v.shape == (G, len(D["truths"])) for v in out.values())
    return out


def boot_ci(d, rng):
    d = d[np.isfinite(d)]
    m = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(CFG["bootstrap"])]
    return np.quantile(m, [0.025, 0.975])


def compare(err, base, ref, genes_ok, k, B, setting):
    """One row per truth and panel: error, error removed, and the paired difference to panel `ref`."""
    rows = []
    for t, truth in enumerate(D["truth_names"]):
        ok = genes_ok & np.isfinite(base[:, t])
        if ok.sum() < 100:
            continue
        for name, e in err.items():
            rng = np.random.default_rng([CFG["seed"], 9])
            diff = e[ok, t] - err[ref][ok, t]
            lo, hi = boot_ci(diff, rng) if name != ref else (0.0, 0.0)
            rows.append(dict(setting=setting, k=k, B=B, truth=truth, panel=name, genes=int(ok.sum()),
                             error=e[ok, t].mean(), removed=(base[ok, t] - e[ok, t]).mean(),
                             excess_over_ref=diff.mean(), ci_lo=lo, ci_hi=hi))
    return rows


def curve_table(L):
    """Expected error at Poisson mean lam from the per-gene curves (linear in log2(1 + n))."""
    lam = np.concatenate([[0], np.geomspace(0.01, 3000, 120)])
    full = np.arange(6000)
    x = np.log2(1 + np.array(CFG["curve_reads"], float))
    xf = np.log2(1 + np.minimum(full, CFG["curve_reads"][-1]))
    W = np.array([poisson.pmf(full, v) for v in lam])
    tab = np.array([np.interp(xf, x, row) for row in L]) @ W.T

    def expected(lam_g):
        y = np.interp(np.log(np.maximum(lam_g, 1e-9) + 0.01), np.log(lam + 0.01), np.arange(len(lam)))
        i = np.minimum(y.astype(int), len(lam) - 2)
        f, q = y - i, np.arange(len(L))
        return tab[q, i] * (1 - f) + tab[q, i + 1] * f
    return expected


def depth_table(line, sh):
    """Short-read error against long-read truth by fifth of short-read depth, for each short-read tool."""
    nS = D["design"].extra["nS"]
    fifth = np.argsort(np.argsort(nS, kind="stable"), kind="stable") * 5 // len(nS)
    rows = []
    for tool, us in sh.items():
        for t, truth in enumerate(D["truth_names"]):
            e = np.array([sq(u, v) if u is not None and v is not None else np.nan
                          for u, v in zip(us, D["truths"][t])])
            for q in range(5):
                ok = (fifth == q) & np.isfinite(e)
                if ok.any():
                    rows.append(dict(line=line, tool=tool, truth=truth, fifth=q + 1, genes=int(ok.sum()),
                                     median_reads=float(np.median(nS[ok])), mean_inverse_reads=float((1 / nS[ok]).mean()),
                                     error=e[ok].mean()))
            ok = np.isfinite(e)
            if ok.any():
                rows.append(dict(line=line, tool=tool, truth=truth, fifth=0, genes=int(ok.sum()),
                                 median_reads=float(np.median(nS[ok])), mean_inverse_reads=float((1 / nS[ok]).mean()),
                                 error=e[ok].mean(), spearman_depth=spearmanr(nS[ok], e[ok])[0]))
    return rows


def write(rows, line, name):
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, f"{line}_{name}.tsv"), sep="\t", index=False, float_format="%.6g")


def test(line, workers):
    genes = load_prep(line)
    rna, _, n_rna = external_usage(line, genes, "directRNA", "NanoCount_lr")
    keep = [i for i, u in enumerate(rna) if u is not None]
    genes, rna = [genes[i] for i in keep], [rna[i] for i in keep]
    pb, pb_cpm, n_pb = external_usage(line, genes, "PacBio-SMRTcell", "bambu_lr")
    pb = [u if c >= CFG["min_pacbio_cpm"] else None for u, c in zip(pb, pb_cpm)]
    rep = (X.CFG["tests"] + CFG["tests"])[LINES[line]]["design_illumina_rep"]
    D.update(genes=genes, ref=load_reference(genes, line), truth_names=["direct_cDNA", "direct_RNA", "PacBio"],
             truths=[[g["theta_truth"] for g in genes], rna, pb],
             w_test=np.array([g["z_test"].sum() for g in genes], float),
             gini=np.array([1 - (g["theta_short"] ** 2).sum() for g in genes]))
    seen = np.array([r is not None for r in D["ref"]])
    rho = np.array([g["nS"] / (g["eff"] @ g["theta_short"]) for g in genes])
    everyone = np.ones(len(genes), bool)
    print(f"{line} rep{rep}: {len(genes)} genes, {seen.sum()} with a reference; direct-RNA runs {n_rna}, PacBio runs {n_pb}",
          flush=True)
    with Pool(workers) as pool:
        r = pool.map(_paper_design, range(len(genes)), chunksize=20)
        L = np.array(pool.map(_curve, range(len(genes)), chunksize=10))
    C, M = P.pack_curves([a[0] for a in r], [a[1] for a in r])
    D["design"] = P.Design(K=np.array([g["K"] for g in genes]), rho=rho / rho.sum(), cap=everyone.astype(float),
                           R0=np.array([a[2] for a in r]), c=C, m=M, delta1=np.array([a[3] for a in r]),
                           extra=dict(nS=np.array([g["nS"] for g in genes])))

    # error against reads per gene
    rows = []
    for e, how in enumerate(["tempered", "full", "long", "reference"]):
        for t, truth in enumerate(D["truth_names"]):
            for subset, ok in (("all", everyone), ("with_reference", seen)):
                if how == "reference" and subset == "all":
                    continue
                o = ok & np.isfinite(L[:, e, 0, t])
                rows += [dict(line=line, estimator=how, truth=truth, subset=subset, reads=n, genes=int(o.sum()),
                              error=L[o, e, j, t].mean()) for j, n in enumerate(CFG["curve_reads"]) if o.any()]
    write(rows, line, "curves")

    # main comparison with drawn reads
    k, B = CFG["panel_size"], CFG["budget"]
    pan = make_panels(k, B)
    free = make_panels(len(genes), B)["learned"]
    base, base_ref = L[:, 0, 0], L[:, 3, 0]
    jobs = {n: (S, B) for n, S in pan.items()}
    jobs["learned_free"] = (free, B)
    jobs["learned_free_half_on_target"] = (free, B * CFG["off_target_share"])
    rp = {n: (S, B) for n, S in make_reference_panels(k, B).items()}
    with Pool(workers) as pool:
        err = eval_panels(pool, jobs, B, "tempered", base)
        err_ref = eval_panels(pool, rp, B, "reference", base_ref)
    rows = compare(err, base, "learned", everyone, k, B, "short_prior")
    rows += compare({n: err[n] for n in ("none", "learned_free", "learned_free_half_on_target")}, base, "learned_free",
                    everyone, len(genes), B, "short_prior_free")
    rows += compare(err_ref, base_ref, "shift", seen, k, B, "reference_prior")
    for row in rows:
        S = {**jobs, **(rp if row["setting"] == "reference_prior" else {})}[row["panel"]][0]
        row.update(line=line, panel_genes=len(S))
    write(rows, line, "panels")
    np.savez_compressed(os.path.join(X.WORK, "exp", f"heldout_{line}.npz"), L=L, gid=[g["gid"] for g in genes],
                        **{f"err_{n}": v for n, v in err.items()}, **{f"ref_{n}": v for n, v in err_ref.items()})

    # secondary: other panel sizes, budgets and estimators, from the curves
    rows = []
    for e, how in enumerate(["tempered", "full", "long"]):
        for t, truth in enumerate(D["truth_names"]):
            ok = np.isfinite(L[:, e, 0, t])
            if ok.sum() < 100:
                continue
            f = curve_table(np.nan_to_num(L[:, e, :, t]))
            for kk in CFG["panel_sizes"] + [len(genes)]:
                for BB in CFG["budgets"]:
                    key = (kk, BB)
                    if key not in D.setdefault("cache", {}):
                        D["cache"][key] = make_panels(kk, BB)
                    for name, S in D["cache"][key].items():
                        x = f(panel_depth(S, BB, D["w_test"], len(genes)))
                        rows.append(dict(line=line, estimator=how, truth=truth, k=kk if kk < len(genes) else "free", B=BB,
                                         panel=name, panel_genes=len(S), error=x[ok].mean(),
                                         removed=(L[ok, e, 0, t] - x[ok]).mean()))
    write(rows, line, "grid")

    # short-read error by depth
    sh = {"this_paper": [g["theta_short"] for g in genes]}
    for tool, m in (("Salmon", "salmon_sr"), ("RSEM", "rsem_sr")):
        sh[tool] = external_usage(line, genes, "Illumina", m, rep)[0]
    write(depth_table(line, sh), line, "depth")
    print(line, "done", flush=True)


# ---------------------------------------------------------------------------------------------------------------
# pass or fail

def summary(lines):
    """Hypotheses H1 to H5 of heldout/PROTOCOL.md, one row per line and truth, then one row per hypothesis."""
    rows = []

    def add(h, line, truth, value, passed, detail):
        rows.append(dict(hypothesis=h, line=line, truth=truth, value=value, passed=bool(passed), detail=detail))

    comparators = ["K", "K_expr50", "expr", "lowdepth", "invvar", "voi_capacity"]
    for line in lines:
        p, c, d = (pd.read_csv(os.path.join(OUT, f"{line}_{n}.tsv"), sep="\t") for n in ("panels", "curves", "depth"))
        for truth in ("direct_cDNA", "direct_RNA"):
            q = p[(p.setting == "short_prior") & (p.truth == truth)].set_index("panel")
            add("H1a", line, truth, q.excess_over_ref["K"], q.ci_lo["K"] > 0,
                f"removed learned {q.removed['learned']:.4f} K {q.removed['K']:.4f}")
            best = q.removed[comparators].idxmax()
            add("H1b", line, truth, q.excess_over_ref[best], q.ci_lo[best] > 0,
                f"best other {best}: removed {q.removed[best]:.4f}")
            q = p[(p.setting == "short_prior_free") & (p.truth == truth)].set_index("panel")
            add("H2", line, truth, q.excess_over_ref["none"], q.ci_lo["none"] > 0,
                f"removed learned_free {q.removed['learned_free']:.4f} none {q.removed['none']:.4f}")
            for tool in ("Salmon", "RSEM"):
                q = d[(d.tool == tool) & (d.truth == truth) & (d.fifth > 0)].set_index("fifth")
                add("H3", line, truth, q.error[5] / q.error[1], q.error[5] / q.error[1] >= 0.5,
                    f"{tool} error {q.error[1]:.3f} to {q.error[5]:.3f}, "
                    f"1/n ratio {q.mean_inverse_reads[5] / q.mean_inverse_reads[1]:.3f}")
            q = c[(c.truth == truth) & (c.subset == "all")].pivot(index="reads", columns="estimator", values="error")
            for n in (2, 8):
                add("H4", line, truth, min(q.full[n], q.long[n]) - q.tempered[n],
                    q.tempered[n] < min(q.full[n], q.long[n]),
                    f"n={n}: tempered {q.tempered[n]:.4f} full {q.full[n]:.4f} long {q.long[n]:.4f}")
            q = c[(c.truth == truth) & (c.subset == "with_reference")].pivot(index="reads", columns="estimator", values="error")
            enough = [n for n in q.index if q.tempered[n] <= q.reference[0]]
            add("H5a", line, truth, q.full[0] - q.reference[0], q.reference[0] < q.full[0],
                f"no new reads: reference {q.reference[0]:.4f} short {q.full[0]:.4f}; own long reads per gene to match "
                f"{enough[0] if enough else 'more than 256'}")
        q = p[(p.setting == "reference_prior") & (p.truth == "direct_cDNA")].set_index("panel")
        for other in ("none", "K"):
            add("H5b", line, "direct_cDNA", q.excess_over_ref[other], q.ci_lo[other] > 0,
                f"removed shift {q.removed['shift']:.5f} {other} {q.removed[other]:.5f}")
    df = pd.DataFrame(rows)
    tot = df.groupby("hypothesis").passed.agg(["sum", "size"]).reset_index()
    for r in tot.itertuples():
        add(r.hypothesis, "ALL", "both", r.sum / r.size, r.sum == r.size, f"{r.sum} of {r.size}")
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "summary.tsv"), sep="\t", index=False, float_format="%.6g")
    print(pd.DataFrame(rows).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["reference", "prep", "test", "summary"])
    ap.add_argument("--line")
    ap.add_argument("--lines", default=",".join(t["line"] for t in CFG["tests"]))
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    if a.step == "reference":
        make_reference()
    elif a.step == "prep":
        X.CFG["tests"] = X.CFG["tests"] + CFG["tests"]
        X.prep(LINES[a.line])
    elif a.step == "test":
        test(a.line, a.workers)
    else:
        summary(a.lines.split(","))


if __name__ == "__main__":
    main()
