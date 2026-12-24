"""New long reads on top of a short-read estimate that has already been corrected (SG-NEx test lines, Salmon).

  python -m heldout.correct_first --line A549     # one test line (checkpoint in SGNEX_WORK/exp)
  python -m heldout.correct_first --collect       # -> results/heldout/correct_first.tsv, correct_first_main.tsv

Post hoc, with no pass rule. The training lines that rank genes for a panel can also correct the short-read usage of a new
line without any new read (heldout/other_tools.py). Here the corrected usage is the starting estimate, and 5,000 long
reads go to the genes whose error stays largest after the correction. That error is measured in the training lines, each
corrected with the other two. `correct_first_main.tsv` gives the share of genes whose main isoform is the one that a
long-read type reports, before and after the correction. LongBench: heldout/longbench_followup.py.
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
from heldout import other_tools as O  # noqa: E402
from heldout import run as H  # noqa: E402
from heldout.crossline import TRUTHS, load_line  # noqa: E402
from voilr.bias import bias_value, capacity_panel  # noqa: E402

TOOL = "Salmon"
PRIOR = []


def residual(training, genes):
    """Mean squared error of the corrected training lines, each corrected with the others; None without two lines."""
    out = []
    for g in genes:
        use = [r for r in training.get(g["gid"], []) if r[f"short_{TOOL}"] is not None]
        e = []
        for r in use:
            d = [pd.Series(o["long"] - o[f"short_{TOOL}"], o["tids"]).reindex(r["tids"]).values for o in use if o is not r]
            if d:
                e.append(H.sq(O.corrected(r[f"short_{TOOL}"], dict(delta=np.mean(d, axis=0))), r["long"]))
        out.append(np.mean(e) if e else np.nan)
    return np.array(out)


def _gene(job):
    i, ns, kappa = job
    g, m = H.D["genes"][i], PRIOR[i]
    return np.mean([H.losses(i, H.em(g["B"], H.draw(i, n, r), kappa * m, m) if n else m) for r, n in enumerate(ns)], axis=0)


def run_line(line, workers):
    training = O.training_usage()
    genes = load_line(line)
    D, k = H.D, H.CFG["panel_size"]
    rep = next(t["design_illumina_rep"] for t in H.CFG["tests"] if t["line"] == line)
    short = H.external_usage(line, genes, "Illumina", O.TOOLS[TOOL], rep)[0]
    ref = O.learned(training, genes, TOOL)
    has = np.array([u is not None and r is not None for u, r in zip(short, ref)])
    fixed = [O.corrected(u, r) if h else u for u, r, h in zip(short, ref, has)]
    copied = [r["long"] if r else None for r in D["ref"]]

    def top(us):
        return np.array([-1 if u is None else int(np.argmax(u)) for u in us])

    rows, names = [], {"short": short, "corrected": fixed, "copied": copied, "own_direct_cDNA": D["truths"][0]}
    best = {n: top(u) for n, u in names.items()}
    for j, truth in enumerate(TRUTHS):
        t = top(D["truths"][j])
        ok = has & (t >= 0)
        if ok.sum() >= 100:
            err = {n: np.mean([H.sq(u[i], D["truths"][j][i]) for i in np.flatnonzero(ok)]) for n, u in names.items()}
            rows.append(dict(line=line, truth=truth, genes=int(ok.sum()), **{f"error_{n}": e for n, e in err.items()},
                             **{f"main_isoform_right_{n}": float((best[n] == t)[ok].mean()) for n in names}))

    PRIOR[:] = [None if u is None else O.floored(u) for u in fixed]
    start = np.array([H.losses(i, u) if u is not None else [np.nan] * len(TRUTHS) for i, u in enumerate(PRIOR)])
    raw = np.array([H.losses(i, O.floored(u)) if u is not None else [np.nan] * len(TRUTHS) for i, u in enumerate(short)])
    left = residual(training, genes)
    left = np.where(np.isfinite(left), left, np.nanmean(left))
    v = np.array([0.0 if u is None else 1 - (u ** 2).sum() for u in PRIOR])
    out = []
    for kappa in (H.CFG["kappa_short"], H.CFG["kappa_reference"]):
        for budget in (5000, 30000):
            def value(lam):
                return bias_value(lam, left, v, kappa)
            sets = {"residual": capacity_panel(value, D["design"].rho, budget, k),
                    "residual_free": capacity_panel(value, D["design"].rho, budget, len(genes)), "none": np.arange(len(genes))}
            for name, S in sets.items():
                p = D["w_test"][S] / D["w_test"][S].sum()
                ns = np.random.default_rng([H.CFG["seed"], 7]).multinomial(budget, p, size=H.CFG["replicates"])
                jobs = [(i, ns[:, j], kappa) for j, i in enumerate(S) if ns[:, j].any() and PRIOR[i] is not None]
                e = start.copy()
                with Pool(workers) as pool:
                    for (i, _, _), r in zip(jobs, pool.map(_gene, jobs, chunksize=50)):
                        e[i] = r
                for j, truth in enumerate(TRUTHS):
                    ok = np.isfinite(start[:, j])
                    if ok.sum() < 100:
                        continue
                    d = (start - e)[ok, j]
                    lo, hi = H.boot_ci(d, np.random.default_rng([H.CFG["seed"], 9]))
                    out.append(dict(line=line, truth=truth, weight=kappa, budget=budget, panel=name, panel_genes=len(S),
                                    genes=int(ok.sum()), short_read_error=raw[ok, j].mean(), corrected_error=start[ok, j].mean(),
                                    error=e[ok, j].mean(), removed_by_correction=1 - start[ok, j].mean() / raw[ok, j].mean(),
                                    removed_by_reads=d.mean() / start[ok, j].mean(), gain=d.mean(), ci_lo=lo, ci_hi=hi))
    pickle.dump((out, rows), open(os.path.join(H.X.WORK, "exp", f"correct_first_{line}.pkl"), "wb"))
    print(line, "done", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--collect", action="store_true")
    a = ap.parse_args()
    if a.line:
        run_line(a.line, a.workers)
    if a.collect:
        parts = [pickle.load(open(os.path.join(H.X.WORK, "exp", f"correct_first_{t['line']}.pkl"), "rb")) for t in H.CFG["tests"]]
        for j, name in enumerate(("correct_first", "correct_first_main")):
            pd.DataFrame([r for p in parts for r in p[j]]).to_csv(os.path.join(H.OUT, f"{name}.tsv"), sep="\t", index=False,
                                                                 float_format="%.6g")


if __name__ == "__main__":
    main()
