"""Bias learned inside LongBench: does calibration on other lines of the same study choose better panels?

  python -m heldout.longbench_followup            # -> results/heldout/longbench_same_study_*.tsv

Post hoc: written after the outside test of heldout/LONGBENCH.md had been scored and had failed two of its five criteria.
There is no pass rule here. Genes, read draws, budgets, panel sizes and prior weight are those of the outside test. The
arm that learns the bias from the other seven lines was listed in LONGBENCH.md without a criterion; the paired
intervals, the arms with one training line, the estimates without new long reads and the panels that start from the
corrected estimate were added afterwards.

The bias is learned from ONT cDNA reads, the library type of the added reads, and never from the scored line. Panels are
scored against direct RNA and PacBio. All long-read counts of LongBench come from one tool (Oarfish).
"""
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
from heldout import longbench as B  # noqa: E402

CFG = B.CFG
TRUTHS = ["dRNA", "pb"]
LINES = {}       # line -> Line
N = 0            # transcript groups in the annotation


def load(line):
    models, group = pickle.load(open(os.path.join(B.WORK, "models.pkl"), "rb"))
    x, _, _ = B.load_line(line, models, group)
    return line, B.Line(models, x["ill"]["tpm"], x["ill"]["reads"], {t: x[t]["reads"] for t in B.LONG})


def learn(train, test):
    """Per-gene bias, and per-transcript mean difference and mean ONT cDNA usage, from the lines in `train`."""
    acc = {k: np.zeros(N) for k in ("b", "delta", "long", "n")}
    for o in train:
        M = LINES[o]
        i = np.flatnonzero(M.keep)
        acc["b"][i] += np.repeat(M.err(M.q, "ont"), M.size)
        acc["delta"][i] += M.usage["ont"] - M.q
        acc["long"][i] += M.usage["ont"]
        acc["n"][i] += 1
    L = LINES[test]
    out = {k: np.divide(v, acc["n"], out=np.full(N, np.nan), where=acc["n"] > 0)[L.keep] for k, v in acc.items() if k != "n"}
    out["b"] = out["b"][L.start]
    return out


def residual_bias(train, test):
    """Mean squared error left after the correction, each training line corrected with the other training lines."""
    total, seen = np.zeros(N), np.zeros(N)
    for o in train:
        M = LINES[o]
        i = np.flatnonzero(M.keep)
        left = corrected(M, learn([x for x in train if x != o], o)["delta"])
        total[i] += np.repeat(M.err(left, "ont"), M.size)
        seen[i] += 1
    L = LINES[test]
    b = np.divide(total, seen, out=np.full(N, np.nan), where=seen > 0)[L.keep][L.start]
    return np.where(np.isfinite(b), b, np.nanmean(b))


def panel_error(L, prior, S, budget, kappa):
    """B.panel_error with a given prior usage and prior weight."""
    keep, old = L.prior, CFG["kappa_short"]
    L.prior, CFG["kappa_short"] = prior, kappa
    try:
        return B.panel_error(L, S, budget, TRUTHS)
    finally:
        L.prior, CFG["kappa_short"] = keep, old


def main_isoform(L, u):
    return np.array([np.argmax(u[s:s + z]) for s, z in zip(L.start, L.size)])


def interval(d):
    return B.boot_mean(d, np.random.default_rng([CFG["seed"], 9]))


def corrected(L, delta):
    u = np.maximum(L.q + np.nan_to_num(delta), 0.0)
    empty = np.repeat(np.add.reduceat(u, L.start) <= 0, L.size)
    return np.where(empty, L.q, B.share(u, L.start, L.size))


def run_line(line):
    L, others = LINES[line], [o for o in CFG["lines"] if o != line]
    seven = learn(others, line)
    rng = np.random.default_rng([CFG["seed"], 17])
    scores, rows, single, est, first = [], [], [], [], []

    ok = np.isfinite(seven["b"]) & np.isfinite(L.K)
    for t in TRUTHS:
        e = L.err(L.q, t)
        for r in B.spearman_rows({"same_study_bias": seven["b"][ok], "K": L.K[ok]}, e[ok], rng):
            scores.append(dict(line=line, truth=B.NAMES[t], short_read_error=e[ok].mean(), **r))

    kept = {}
    for budget in CFG["budgets"]:
        sets = {n: S for n, S in B.panels(L, seven["b"], CFG["panel_size"], budget).items()}
        sets = {"same_study": sets.pop("learned"), **sets, "none": np.arange(L.G),
                "same_study_free": B.panels(L, seven["b"], L.G, budget)["learned"]}
        res = {n: B.panel_error(L, S, budget, TRUTHS) for n, S in sets.items()}
        base = res["none"][0]
        for t in TRUTHS:
            e = {n: r[1][t] for n, r in res.items()}
            best = min(B.RULES, key=lambda n: e[n].mean())
            for name in ("same_study", "same_study_free"):
                for ref in ("none", "K", best):
                    d = e[ref] - e[name]
                    lo, hi = interval(d)
                    rows.append(dict(line=line, truth=B.NAMES[t], budget=budget, panel=name, panel_genes=len(sets[name]),
                                     against="best_rule" if ref == best else ref, rule=ref, genes=L.G,
                                     removed_share=(base[t] - e[name]).sum() / base[t].sum(),
                                     removed_share_against=(base[t] - e[ref]).sum() / base[t].sum(),
                                     gain=d.mean(), ci_lo=lo, ci_hi=hi))
        if budget == CFG["budget"]:
            kept = {n: r[1] for n, r in res.items()}

    # one training line at a time, main budget
    for o in others:
        one = learn([o], line)
        for name, k in (("one_line", CFG["panel_size"]), ("one_line_free", L.G)):
            S = B.panels(L, one["b"], k, CFG["budget"])["learned"]
            base, e = B.panel_error(L, S, CFG["budget"], TRUTHS)
            for t in TRUTHS:
                best = min(B.RULES, key=lambda n: kept[n][t].mean())
                row = dict(line=line, training_line=o, truth=B.NAMES[t], panel=name, panel_genes=len(S),
                           with_learned_bias=int(np.isfinite(one["b"][S]).sum()),
                           removed_share=(base[t] - e[t]).sum() / base[t].sum())
                for ref, n in (("none", "none"), ("K", "K"), ("best_rule", best)):
                    d = kept[n][t] - e[t]
                    lo, hi = interval(d)
                    row.update({f"gain_over_{ref}": d.mean(), f"lo_{ref}": lo, f"hi_{ref}": hi})
                single.append(row)

    # estimates that need no long reads of the new line
    sel = np.isfinite(seven["b"])
    fixed, copied = corrected(L, seven["delta"]), np.nan_to_num(seven["long"])
    alone = [learn([o], line)["delta"] for o in others]
    known = [np.isfinite(d[L.start]) for d in alone]
    alone = [corrected(L, d) for d in alone]
    usage = {"short": L.q, "corrected": fixed, "copied": copied, "own_ONT_cDNA": L.usage["ont"]}
    top = {n: main_isoform(L, u) for n, u in {**usage, **L.usage}.items()}
    for by, t in (("dRNA", "pb"), ("pb", "dRNA")):
        # main isoform in the other seven lines (ONT cDNA) against the main isoform of this line in the type `by`
        same = top["copied"] == top[by]
        e = {n: L.err(u, t) for n, u in usage.items()}
        e["corrected_one_line"] = np.nanmean([np.where(k, L.err(u, t), np.nan) for k, u in zip(known, alone)], axis=0)
        e["same_study_free_panel"], e["no_panel"] = kept["same_study_free"][t], kept["none"][t]
        for group, g in (("all", sel), ("main_isoform_kept", sel & same), ("main_isoform_differs", sel & ~same)):
            row = dict(line=line, truth=B.NAMES[t], grouped_by=B.NAMES[by], group=group, genes=int(g.sum()),
                       **{n: np.nanmean(x[g]) for n, x in e.items()})
            row.update({f"main_isoform_right_{n}": float((top[n] == top[t])[g].mean()) for n in usage})
            for n in ("short", "copied", "own_ONT_cDNA"):
                d = e[n][g] - e["corrected"][g]
                lo, hi = interval(d)
                row.update({f"{n}_minus_corrected": d.mean(), f"lo_{n}": lo, f"hi_{n}": hi})
            est.append(row)

    # new long reads on top of the corrected estimate
    prior = B.share(fixed + CFG["reference_floor"], L.start, L.size)
    left, v = residual_bias(others, line), 1 - B.rows_sq(prior, L.start)
    for kappa in (CFG["kappa_short"], 30):
        for budget in (5000, 30000):
            sets = {"residual": B.capacity_panel(lambda lam: B.bias_value(lam, left, v, kappa), L.rho, budget, CFG["panel_size"]),
                    "residual_free": B.capacity_panel(lambda lam: B.bias_value(lam, left, v, kappa), L.rho, budget, L.G),
                    "none": np.arange(L.G)}
            for name, S in sets.items():
                base, e = panel_error(L, prior, S, budget, kappa)
                for t in TRUTHS:
                    d = base[t] - e[t]
                    lo, hi = interval(d)
                    start = L.err(L.prior, t)
                    first.append(dict(line=line, truth=B.NAMES[t], weight=kappa, budget=budget, panel=name, panel_genes=len(S),
                                      genes=L.G, short_read_error=start.mean(), corrected_error=base[t].mean(), error=e[t].mean(),
                                      removed_by_correction=1 - base[t].mean() / start.mean(),
                                      removed_by_reads=d.mean() / base[t].mean(), gain=d.mean(), ci_lo=lo, ci_hi=hi))
    print(line, "done", flush=True)
    return scores, rows, single, est, first


def main():
    global N
    with Pool(4) as pool:
        LINES.update(pool.map(load, CFG["lines"]))
    N = len(next(iter(LINES.values())).keep)
    with Pool(4) as pool:
        parts = pool.map(run_line, CFG["lines"], chunksize=1)
    for j, name in enumerate(("scores", "panels", "one_line", "estimates", "correct_first")):
        pd.DataFrame([r for p in parts for r in p[j]]).to_csv(
            os.path.join(B.OUT, f"longbench_same_study_{name}.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
