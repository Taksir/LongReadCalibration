"""Does the result hold when Salmon or RSEM gives the short-read estimate, and do two simpler uses of the training lines do as well?

  python -m heldout.other_tools --line A549     # one test line (checkpoint in SGNEX_WORK/exp)
  python -m heldout.other_tools --collect       # -> results/heldout/other_tools*.tsv, usage_change.tsv

Post hoc: written after the held-out test had been scored, in answer to a reader's report, with no pass rule. Lines, genes,
read draws, panel size, budget and the weight of 10 long reads are those of the test.

1. Panels. The usage that a tool reports for the panel replicate is the short-read estimate of every gene. It enters the
   final estimate as a prior guess that weighs 10 long reads. The learned bias of a gene is the mean squared distance
   between the usage of the same tool and direct cDNA usage in the training lines. `this_paper` puts the estimate of this
   paper into the same prior, so the three tools differ in the short-read estimate only.
2. Signed correction. The mean difference between long-read and short-read usage in the training lines is added to the
   short-read usage of the new line. Negative values are set to zero and the usage is scaled to sum to one.
3. Genes that change. The change of a gene is the distance between its long-read usage in the test line and its mean
   long-read usage in the training lines, measured with one long-read type. The errors in each group are measured against
   the other long-read type, so that noise in the first cannot create an error in the second.
"""
import argparse
import os
import pickle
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

TOOLS = {"this_paper": None, "Salmon": "salmon_sr", "RSEM": "rsem_sr"}
TRAIN_EXT = os.environ.get("HELDOUT_EXTERNAL_TRAIN", os.path.join(H.X.WORK, "external_train"))
RULES = ["K", "K_expr50", "expr", "lowdepth", "invvar", "voi_capacity"]
PRIOR = {}   # tool -> prior usage per gene, shared with the worker processes


def floored(u):
    m = u + H.CFG["reference_floor"]
    return m / m.sum()


# ---------------------------------------------------------------------------------------------------------------
# training lines

def training_usage():
    """gene -> list of dicts (one per training line) with transcripts, long-read usage and short-read usage per tool."""
    cache = os.path.join(H.X.WORK, "exp", "other_tools_training.pkl")
    if os.path.exists(cache):
        return pickle.load(open(cache, "rb"))
    test_ext, H.EXT = H.EXT, TRAIN_EXT
    out = {}
    for line, i in H.CFG["training"].items():
        genes = H.load_prep(line)
        rep = H.X.CFG["tests"][i]["design_illumina_rep"]
        short = {"this_paper": [g["theta_short"] for g in genes]}
        for tool, method in list(TOOLS.items())[1:]:
            short[tool], _, runs = H.external_usage(line, genes, "Illumina", method, rep)
            assert runs == 1, (line, tool, runs)
        rna = H.external_usage(line, genes, "directRNA", "NanoCount_lr")[0]
        for j, g in enumerate(genes):
            out.setdefault(g["gid"], []).append(dict(line=line, tids=list(g["tids"]), long=g["theta_truth"], rna=rna[j],
                                                     **{f"short_{t}": s[j] for t, s in short.items()}))
    H.EXT = test_ext
    pickle.dump(out, open(cache, "wb"))
    return out


def learned(training, genes, tool):
    """Mean squared error and mean signed difference (long minus short) of one tool, None without a training line."""
    out = []
    for g in genes:
        use = [r for r in training.get(g["gid"], []) if r[f"short_{tool}"] is not None]
        if not use:
            out.append(None)
            continue
        d = np.array([pd.Series(r["long"] - r[f"short_{tool}"], r["tids"]).reindex(g["tids"]).values for r in use])
        out.append(dict(b=float((d ** 2).sum(1).mean()), delta=d.mean(0)))
    return out


def corrected(u, r):
    m = np.maximum(u + r["delta"], 0.0)
    return m / m.sum() if m.sum() > 0 else u


# ---------------------------------------------------------------------------------------------------------------
# panels

def _panel_gene(job):
    i, ns, tool = job
    g, m = H.D["genes"][i], PRIOR[tool][i]
    return np.mean([H.losses(i, H.em(g["B"], H.draw(i, n, r), H.CFG["kappa_short"] * m, m) if n else m)
                    for r, n in enumerate(ns)], axis=0)


def eval_panels(pool, panels, tool, base):
    """Per-gene error per panel, with the read draws of the held-out test."""
    jobs, where = [], []
    for name, S in panels.items():
        p = H.D["w_test"][S] / H.D["w_test"][S].sum()
        ns = np.random.default_rng([H.CFG["seed"], 7]).multinomial(H.CFG["budget"], p, size=H.CFG["replicates"])
        for j, i in enumerate(S):
            if ns[:, j].any() and PRIOR[tool][i] is not None:
                jobs.append((i, ns[:, j], tool))
                where.append((name, i))
    out = {name: base.copy() for name in panels}
    for (name, i), r in zip(where, pool.map(_panel_gene, jobs, chunksize=50)):
        out[name][i] = r
    return out


def tool_panels(ref, usage):
    """The panels of the held-out test, with the learned bias and the read variance taken from one tool."""
    b = [r["b"] if r else np.nan for r in ref]
    H.D["ref"] = [None if r is None else dict(b=r["b"]) for r in ref]
    H.D["gini"] = np.array([0.0 if u is None else 1 - (u ** 2).sum() for u in usage])
    pan = H.make_panels(H.CFG["panel_size"], H.CFG["budget"])
    pan["learned_free"] = H.make_panels(len(usage), H.CFG["budget"])["learned"]
    return np.array(b), pan


def run_line(line, workers):
    training = training_usage()
    genes = load_line(line)
    D, k, B = H.D, H.CFG["panel_size"], H.CFG["budget"]
    D["truth_names"] = TRUTHS
    rep = next(t["design_illumina_rep"] for t in H.CFG["tests"] if t["line"] == line)
    npz = np.load(os.path.join(H.X.WORK, "exp", f"heldout_{line}.npz"))
    assert list(npz["gid"]) == [g["gid"] for g in genes]
    gini, reference = D["gini"], D["ref"]
    rng = np.random.default_rng([H.CFG["seed"], 17])
    main_learned = H.make_panels(k, B)["learned"]          # the learned panel of the test

    usage = {"this_paper": [g["theta_short"] for g in genes]}
    for tool, method in list(TOOLS.items())[1:]:
        usage[tool], _, runs = H.external_usage(line, genes, "Illumina", method, rep)
        assert runs == 1, (line, tool, runs)
    ref = {tool: learned(training, genes, tool) for tool in TOOLS}
    assert all((a is None) == (b is None) and (a is None or np.isclose(a["b"], b["b"], atol=1e-4))
               for a, b in zip(ref["this_paper"], reference))
    for tool in TOOLS:
        PRIOR[tool] = [None if u is None else floored(u) for u in usage[tool]]

    def err(us):
        return np.array([H.losses(i, u) if u is not None else [np.nan] * len(TRUTHS) for i, u in enumerate(us)])

    start = {tool: err(usage[tool]) for tool in TOOLS}
    cap = npz["L"][:, 0, 0]

    # panels
    panels, scores, per_gene = [], [], {}
    for tool in TOOLS:
        b, pan = tool_panels(ref[tool], usage[tool])
        pan["learned_this_paper"] = main_learned
        base = err(PRIOR[tool])
        with Pool(workers) as pool:
            e = eval_panels(pool, pan, tool, base)
        per_gene[tool] = e["learned"]
        for j, truth in enumerate(TRUTHS):
            ok = np.isfinite(base[:, j])
            if ok.sum() < 100:
                continue
            for name, x in e.items():
                row = dict(line=line, tool=tool, truth=truth, panel=name, panel_genes=len(pan[name]), genes=int(ok.sum()),
                           short_read_error=base[ok, j].mean(), error=x[ok, j].mean(),
                           removed=(base[ok, j] - x[ok, j]).mean(),
                           removed_share=(base[ok, j] - x[ok, j]).sum() / base[ok, j].sum())
                for other in ("learned", "learned_free"):
                    d = x[ok, j] - e[other][ok, j]
                    lo, hi = H.boot_ci(d, np.random.default_rng([H.CFG["seed"], 9])) if name != other else (0.0, 0.0)
                    row.update({f"excess_over_{other}": d.mean(), f"lo_{other}": lo, f"hi_{other}": hi})
                panels.append(row)
            ok &= np.isfinite(b) & np.isfinite(start[tool][:, j])
            for name, s in (("learned_bias", b), ("K", D["design"].K)):
                r, lo, hi = boot_spearman(s[ok], start[tool][ok, j], rng)
                scores.append(dict(line=line, tool=tool, truth=truth, score=name, genes=int(ok.sum()), spearman=r, ci_lo=lo,
                                   ci_hi=hi))
        print(line, tool, "panels done", flush=True)

    # estimates that need no new long reads
    copied = [r["long"] if r else None for r in reference]
    fixed = {tool: [corrected(u, r) if u is not None and r else None for u, r in zip(usage[tool], ref[tool])]
             for tool in TOOLS}
    arms = {"copied": err(copied)}
    for tool in TOOLS:
        arms[f"short_{tool}"], arms[f"corrected_{tool}"] = start[tool], err(fixed[tool])
    arms.update(capped=cap, learned_panel=npz["err_learned"], no_panel=npz["err_none"], shift_panel=npz["ref_shift"])
    arms.update({f"learned_panel_{t}": per_gene[t] for t in ("Salmon", "RSEM")})

    # change between lines, by long-read type
    def mean_training(key):
        out = []
        for g in genes:
            use = [r for r in training.get(g["gid"], []) if r[key] is not None]
            out.append(np.mean([pd.Series(r[key], r["tids"]).reindex(g["tids"]).values for r in use], axis=0) if use else None)
        return out

    change = []
    for by, j, key in (("direct_RNA", 1, "rna"), ("direct_cDNA", 0, "long")):
        old, new = mean_training(key), D["truths"][j]
        d = np.array([H.sq(o, n) if o is not None else np.nan for o, n in zip(old, new)])
        main = np.array([o is not None and np.argmax(o) != np.argmax(n) for o, n in zip(old, new)])
        use = np.isfinite(d) & np.all([np.isfinite(a[:, 0]) for a in arms.values()], axis=0)
        fifth = np.full(len(d), -1)
        fifth[use] = np.argsort(np.argsort(d[use], kind="stable"), kind="stable") * 5 // use.sum()
        groups = {"all": use, **{f"fifth_{q + 1}": fifth == q for q in range(5)}, "main_isoform_changes": use & main,
                  "main_isoform_kept": use & ~main}
        for t, truth in enumerate(TRUTHS):
            if truth == by:
                continue
            for group, sel in groups.items():
                sel = sel & np.all([np.isfinite(a[:, t]) for a in arms.values()], axis=0)
                if sel.sum() < 20:
                    continue
                row = dict(line=line, change_by=by, truth=truth, group=group, genes=int(sel.sum()), change=d[sel].mean(),
                           in_learned_panel=int(np.isin(np.flatnonzero(sel), main_learned).sum()))
                row.update({name: a[sel, t].mean() for name, a in arms.items()})
                for a, c in (("copied", "short_this_paper"), ("copied", "learned_panel"), ("copied", "corrected_RSEM"),
                             ("copied", "shift_panel")):
                    x = arms[c][sel, t] - arms[a][sel, t]
                    lo, hi = H.boot_ci(x, np.random.default_rng([H.CFG["seed"], 9]))
                    row.update({f"{c}_minus_{a}": x.mean(), f"lo_{c}": lo, f"hi_{c}": hi})
                change.append(row)
    D["gini"], D["ref"] = gini, reference
    pickle.dump(dict(panels=panels, scores=scores, change=change),
                open(os.path.join(H.X.WORK, "exp", f"other_tools_{line}.pkl"), "wb"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--collect", action="store_true")
    a = ap.parse_args()
    if a.line:
        run_line(a.line, a.workers)
    if a.collect:
        parts = [pickle.load(open(os.path.join(H.X.WORK, "exp", f"other_tools_{t['line']}.pkl"), "rb"))
                 for t in H.CFG["tests"]]
        for key, name in (("panels", "other_tools"), ("scores", "other_tools_scores"), ("change", "usage_change")):
            pd.DataFrame([r for p in parts for r in p[key]]).to_csv(os.path.join(H.OUT, f"{name}.tsv"), sep="\t", index=False,
                                                                   float_format="%.6g")


if __name__ == "__main__":
    main()
