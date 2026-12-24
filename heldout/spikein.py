"""Spike-in check with a known isoform mix (rules: heldout/SPIKEIN.md) -> results/heldout/spikein_*.tsv

  python -m heldout.spikein
"""
import itertools
import os
import pickle

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from heldout import run as H
from sgnex import experiment as X
from voilr.bias import bias_value
from voilr.policies import _topk

SETS = [0, 1, 2, 3, 4]                       # HCT116 replicates 3, 4, 5 and MCF7 replicates 3, 4 in sgnex/experiment.py
OTHER = {"Hct116": 3, "MCF7": 1}             # data set of the other line from which the bias is learned
READS = [1, 2, 4, 8, 16, 32]
DRAWS, PANEL, BUDGET = 200, 8, 80
KAPPA = H.CFG["kappa_short"]


def load(t):
    with open(os.path.join(X.WORK, "exp", f"prep_{t}.pkl"), "rb") as f:
        return [g for g in pickle.load(f)["genes"] if g["theta_known"] is not None]


def gap(g):
    return H.sq(g["theta_short"], g["theta_truth"])


def error(i, ns, how):
    """Mean squared error against the known mix over read draws of the given sizes."""
    known = H.D["genes"][i]["theta_known"]
    return np.mean([H.sq(H.estimate(i, H.draw(i, n, r), how), known) for r, n in enumerate(ns)])


def best_set(b, v, w):
    """Exhaustive search over all panels of PANEL genes; value and read sharing as in voilr.bias."""
    S = np.array(list(itertools.combinations(range(len(b)), PANEL)))
    lam = BUDGET * w[S] / w[S].sum(1, keepdims=True)
    return S[bias_value(lam, b[S], v[S], KAPPA).sum(1).argmax()]


def panel_errors(S, base):
    w = np.array([g["z_test"].sum() for g in H.D["genes"]], float)[S]
    ns = np.random.default_rng([H.CFG["seed"], 7]).multinomial(BUDGET, w / w.sum(), size=DRAWS)
    e = base.copy()
    for j, i in enumerate(S):
        e[i] = error(i, ns[:, j], "tempered")
    return e


def main():
    curves, panels = [], []
    for t in SETS:
        genes, line = load(t), X.CFG["tests"][t]["line"]
        H.D.update(genes=genes, ref=[None] * len(genes))
        base = np.array([error(i, [0], "tempered") for i in range(len(genes))])
        for i, g in enumerate(genes):
            row = dict(set=t, line=line, gene=g["gid"], short_to_long=gap(g), short=H.sq(g["theta_short"], g["theta_known"]),
                       pooled_long=H.sq(g["theta_truth"], g["theta_known"]), capped_0=base[i])
            for n in READS:
                row.update({f"{how}_{n}": error(i, [n] * DRAWS, how) for how in ("tempered", "full", "long")})
            curves.append(row)
        ref = {g["gid"]: gap(g) for g in load(OTHER[line])}
        b = np.array([ref.get(g["gid"], np.nan) for g in genes])
        b = np.where(np.isfinite(b), b, np.nanmean(b))
        v = np.array([1 - (g["theta_short"] ** 2).sum() for g in genes])
        w = np.array([g["nS"] / (g["eff"] @ g["theta_short"]) for g in genes])
        sets = dict(learned=best_set(b, v, w / w.sum()), K=_topk(np.array([g["K"] for g in genes]), PANEL),
                    none=np.arange(len(genes)))
        err = {name: panel_errors(np.sort(S), base) for name, S in sets.items()}
        panels += [dict(set=t, line=line, gene=g["gid"], no_long_reads=base[i], in_learned=int(i in sets["learned"]),
                        in_K=int(i in sets["K"]), **{f"error_{k}": e[i] for k, e in err.items()}) for i, g in enumerate(genes)]
    curves, panels = pd.DataFrame(curves), pd.DataFrame(panels)
    curves.to_csv(os.path.join(H.OUT, "spikein_curves.tsv"), sep="\t", index=False, float_format="%.6g")
    panels.to_csv(os.path.join(H.OUT, "spikein_panels.tsv"), sep="\t", index=False, float_format="%.6g")

    c, p = (d.groupby("gene").mean(numeric_only=True) for d in (curves, panels))
    rng = np.random.default_rng([H.CFG["seed"], 9])
    rows = []

    def add(code, what, d, rule=True):
        lo, hi = H.boot_ci(np.asarray(d), rng)
        rows.append(dict(code=code, statement=what, genes=len(d), value=np.mean(d), ci_lo=lo, ci_hi=hi,
                         passed=bool(lo > 0) if rule else ""))

    x, y = c.short_to_long.values, c.short.values
    boot = [spearmanr(x[i], y[i])[0] for i in rng.integers(0, len(x), (H.CFG["bootstrap"], len(x)))]
    lo, hi = np.nanquantile(boot, [0.025, 0.975])
    rows.append(dict(code="S1", statement="Spearman, short-to-long distance and short-read error", genes=len(x),
                     value=spearmanr(x, y)[0], ci_lo=lo, ci_hi=hi, passed=bool(lo > 0)))
    add("info", "short-read error minus pooled long-read error", c.short - c.pooled_long, False)
    for n in READS:
        add("S2" if n in (2, 8) else "info", f"short alone minus capped, {n} reads", c.short - c[f"tempered_{n}"], n in (2, 8))
        for how in ("full", "long"):
            add("S3" if n in (2, 8) else "info", f"{how} minus capped, {n} reads", c[f"{how}_{n}"] - c[f"tempered_{n}"], n in (2, 8))
    add("S4", "K panel minus learned panel", p.error_K - p.error_learned)
    add("info", "no panel minus learned panel", p.error_none - p.error_learned, False)
    add("info", "no long reads minus learned panel", p.no_long_reads - p.error_learned, False)
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(H.OUT, "spikein_summary.tsv"), sep="\t", index=False, float_format="%.4g")
    print(s.to_string())


if __name__ == "__main__":
    main()
