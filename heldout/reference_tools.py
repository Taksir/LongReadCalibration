"""How far the long-read reference depends on the quantification tool, and what that does to the learned bias.

  python -m heldout.reference_tools --compare      # -> results/heldout/reference_tools_{distance,transfer}.tsv
  python -m heldout.reference_tools --line A549    # panels of one SG-NEx test line (checkpoint in SGNEX_WORK/exp)
  python -m heldout.reference_tools --collect      # -> results/heldout/reference_tools_panels.tsv

Post hoc: written to explain why the SG-NEx values chose no better panels in LongBench. No pass rule.

1. Distance. Mean squared distance between the long-read references of one line, on genes with every reference.
2. Transfer. Spearman correlation between a gene's bias (mean squared distance between Salmon and one long-read reference
   over the training lines) and the error of Salmon in a line that did not train it, for every pair of references within
   and between the two studies.
3. Panels. The panels of the SG-NEx test scored against direct RNA quantified with bambu as well as NanoCount, with the
   bias learned from this paper's direct cDNA fit or from direct RNA with bambu.
"""
import argparse
import os
import pickle
import sys
from itertools import combinations
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import longbench as B  # noqa: E402
from heldout import run as H  # noqa: E402
from heldout.crossline import load_line  # noqa: E402
from heldout.other_tools import TRAIN_EXT  # noqa: E402

TEST_EXT = H.EXT
SGNEX = {"own_cDNA": None, "NanoCount_dRNA": ("directRNA", "NanoCount_lr"), "bambu_dRNA": ("directRNA", "bambu_lr"),
         "NanoCount_PacBio": ("PacBio-SMRTcell", "NanoCount_lr"), "bambu_PacBio": ("PacBio-SMRTcell", "bambu_lr")}
LONGBENCH = {"Oarfish_cDNA": "ont", "Oarfish_dRNA": "dRNA", "Oarfish_PacBio": "pb"}
MIN_LONG = 20        # CPM of a gene for an SG-NEx reference, as for PacBio in the test
MIN_SHORT = 10       # TPM of a gene for the Salmon estimate in SG-NEx


# ---------------------------------------------------------------------------------------------------------------
# usage of both studies on the transcript groups of GENCODE v44

def both_studies():
    """(study, line) -> dict with Salmon usage and one entry per reference; NaN rows where a gene is not covered."""
    models, group = pickle.load(open(os.path.join(B.WORK, "models.pkl"), "rb"))
    n, g = len(models), pd.factorize(models.gene)[0]
    start = np.flatnonzero(np.r_[True, np.diff(g) > 0])
    size = np.diff(np.r_[start, n])

    def usage(x, least):
        s = np.repeat(np.add.reduceat(x, start), size)
        return np.where(s >= least, np.divide(x, s, out=np.zeros(n), where=s > 0), np.nan)

    def place(v):
        x, at = np.zeros(n), v.index.map(lambda t: group.get(t, -1)).values.astype(int)
        np.add.at(x, at[at >= 0], v.values[at >= 0])
        return x

    out = {}
    for line in B.CFG["lines"]:
        x, _, _ = B.load_line(line, models, group)
        tpm = np.where(np.repeat(np.add.reduceat(x["ill"]["reads"], start), size) >= B.CFG["min_short_reads"], x["ill"]["tpm"], 0)
        out["LongBench", line] = dict(Salmon=usage(tpm, 1e-9),
                                      **{k: usage(x[t]["reads"], B.CFG["min_long_reads"]) for k, t in LONGBENCH.items()})
    for ext, lines in ((TRAIN_EXT, H.CFG["training"]), (TEST_EXT, [t["line"] for t in H.CFG["tests"]])):
        runs = pd.read_csv(os.path.join(ext, "runs.tsv"), sep="\t").drop_duplicates()
        expr = pd.read_csv(os.path.join(ext, "expr.tsv.gz"), sep="\t").set_index("tx_name")
        for line in lines:
            r = runs[runs.cellLine.str.lower() == line.lower()]

            def get(protocol, method):
                ids = [f"{q}|{method}" for q in r[(r.protocol == protocol) & (r.method == method)].runname]
                return place(expr[ids].fillna(0).mean(axis=1)) if ids else None

            own = {t: v for q in H.load_prep(line) for t, v in zip(q["tids"], q["theta_truth"])}
            d = dict(Salmon=usage(get("Illumina", "salmon_sr"), MIN_SHORT), own_cDNA=usage(place(pd.Series(own)), 0.5))
            for name, how in SGNEX.items():
                x = get(*how) if how else None
                if x is not None:
                    d[name] = usage(x, MIN_LONG)
            out["SG-NEx", line] = d
    return out, start


def compare():
    use, start = both_studies()

    def dist(a, b):
        return np.add.reduceat((a - b) ** 2, start)

    rows = []
    for (study, line), d in use.items():
        ok = np.all([np.isfinite(v[start]) for v in d.values()], axis=0)
        for a, b in combinations(d, 2):
            e = dist(d[a], d[b])[ok]
            rows.append(dict(study=study, line=line, a=a, b=b, genes=int(ok.sum()), distance=e.mean(), median=np.median(e)))
    pd.DataFrame(rows).to_csv(os.path.join(H.OUT, "reference_tools_distance.tsv"), sep="\t", index=False, float_format="%.6g")

    err = {(s, ln, k): dist(d["Salmon"], v) for (s, ln), d in use.items() for k, v in d.items() if k != "Salmon"}
    train = {"SG-NEx": list(H.CFG["training"]), "LongBench": B.CFG["lines"]}
    test = {"SG-NEx": [t["line"] for t in H.CFG["tests"]], "LongBench": B.CFG["lines"]}
    refs = {"SG-NEx": list(SGNEX), "LongBench": list(LONGBENCH)}
    size = np.diff(np.r_[start, len(next(iter(use.values()))["Salmon"])])

    def corrected(q, delta):
        u = np.maximum(q + delta, 0.0)
        total = np.repeat(np.add.reduceat(u, start), size)
        return np.where(total > 0, np.divide(u, total, out=np.zeros(len(u)), where=total > 0), q)

    rows = []
    for s in train:
        for k in refs[s]:
            for s2 in test:
                for line in test[s2]:
                    b = [err[s, o, k] for o in train[s] if o != line and (s, o, k) in err]
                    n = np.isfinite(b).sum(0)
                    b = np.divide(np.nansum(b, axis=0), n, out=np.full(len(start), np.nan), where=n > 0)
                    delta = [use[s, o][k] - use[s, o]["Salmon"] for o in train[s] if o != line and (s, o, k) in err]
                    seen = np.isfinite(delta).sum(0)
                    delta = np.divide(np.nansum(delta, axis=0), seen, out=np.full(len(seen), np.nan), where=seen > 0)
                    fixed = corrected(use[s2, line]["Salmon"], delta)
                    for k2 in refs[s2]:
                        if (s2, line, k2) not in err:
                            continue
                        e = err[s2, line, k2]
                        ok = np.isfinite(b) & np.isfinite(e)
                        if ok.sum() >= 100:
                            rows.append(dict(learned_in=s, learned_from=k, tested_in=s2, line=line, truth=k2, genes=int(ok.sum()),
                                             spearman=spearmanr(b[ok], e[ok])[0], mean_error=e[ok].mean(),
                                             corrected_error=dist(fixed, use[s2, line][k2])[ok].mean()))
    pd.DataFrame(rows).to_csv(os.path.join(H.OUT, "reference_tools_transfer.tsv"), sep="\t", index=False, float_format="%.6g")


# ---------------------------------------------------------------------------------------------------------------
# panels of the SG-NEx test

def bias_from(protocol, method, genes):
    """Mean squared distance between this paper's short-read estimate and an external reference in the training lines."""
    H.EXT, acc = TRAIN_EXT, {}
    for line in H.CFG["training"]:
        g = H.load_prep(line)
        usage, cpm, _ = H.external_usage(line, g, protocol, method)
        for q, u, c in zip(g, usage, cpm):
            if u is not None and c >= MIN_LONG:
                acc.setdefault(q["gid"], []).append(H.sq(q["theta_short"], u))
    H.EXT = TEST_EXT
    return [dict(b=float(np.mean(acc[q["gid"]]))) if q["gid"] in acc else None for q in genes]


def run_line(line, workers):
    genes = load_line(line)
    D, k, budget = H.D, H.CFG["panel_size"], H.CFG["budget"]
    names, truths = ["own_cDNA"], [D["truths"][0]]
    for name, how in list(SGNEX.items())[1:]:
        u, cpm, runs = H.external_usage(line, genes, *how)
        if runs:
            names.append(name)
            truths.append([v if c >= MIN_LONG else None for v, c in zip(u, cpm)])
    D["truths"], D["truth_names"] = truths, names
    panels = {n: S for n, S in H.make_panels(k, budget).items() if n != "learned_top"}
    panels["learned_free"] = H.make_panels(len(genes), budget)["learned"]
    reference = D["ref"]
    D["ref"] = bias_from("directRNA", "bambu_lr", genes)
    known = sum(r is not None for r in D["ref"])
    panels["learned_bambu"] = H.make_panels(k, budget)["learned"]
    panels["learned_bambu_free"] = H.make_panels(len(genes), budget)["learned"]
    D["ref"] = reference
    with Pool(workers) as pool:
        base = np.array(pool.map(_start, range(len(genes)), chunksize=50))
        err = H.eval_panels(pool, {n: (S, budget) for n, S in panels.items()}, budget, "tempered", base)
    rules = ["K", "K_expr50", "expr", "lowdepth", "invvar", "voi_capacity"]
    rows = []
    for t, truth in enumerate(names):
        ok = np.isfinite(base[:, t])
        if ok.sum() < 100:
            continue
        best = min(rules, key=lambda n: err[n][ok, t].mean())
        for name in panels:
            row = dict(line=line, truth=truth, panel=name, panel_genes=len(panels[name]), genes=int(ok.sum()), known_bambu=known,
                       short_read_error=base[ok, t].mean(), removed_share=(base[ok, t] - err[name][ok, t]).sum() / base[ok, t].sum())
            for ref, n in (("none", "none"), ("K", "K"), ("best_rule", best)):
                d = err[n][ok, t] - err[name][ok, t]
                lo, hi = H.boot_ci(d, np.random.default_rng([H.CFG["seed"], 9])) if n != name else (0.0, 0.0)
                row.update({f"gain_over_{ref}": d.mean(), f"lo_{ref}": lo, f"hi_{ref}": hi})
            rows.append(dict(row, best_rule=best))
    pickle.dump(rows, open(os.path.join(H.X.WORK, "exp", f"reference_tools_{line}.pkl"), "wb"))
    print(line, "done", flush=True)


def _start(i):
    return H.losses(i, H.estimate(i, np.zeros(len(H.D["genes"][i]["z_test"])), "tempered"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--compare", action="store_true")
    ap.add_argument("--line")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--collect", action="store_true")
    a = ap.parse_args()
    if a.compare:
        compare()
    if a.line:
        run_line(a.line, a.workers)
    if a.collect:
        rows = [r for t in H.CFG["tests"]
                for r in pickle.load(open(os.path.join(H.X.WORK, "exp", f"reference_tools_{t['line']}.pkl"), "rb"))]
        pd.DataFrame(rows).to_csv(os.path.join(H.OUT, "reference_tools_panels.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
