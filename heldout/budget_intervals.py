"""Intervals for the budget comparison, overlap of the learned panels, and one fixed panel for every line.

  python -m heldout.budget_intervals     # -> results/heldout/budget_intervals.tsv, panel_overlap.tsv, fixed_panel.tsv

Descriptive tables, written after the held-out test had been scored. They choose no setting and have no pass rule.
- budget_intervals.tsv: paired differences (other design minus learned panel) at each read budget, from the per-gene error
  curves behind the <line>_grid.tsv tables, and for the case in which half of the reads miss the panel, from the drawn reads.
- panel_overlap.tsv: genes that the learned panels of two test lines share.
- fixed_panel.tsv: a panel chosen from the training lines alone. Bias, usage and abundance are means over the three
  training lines, so the same genes are used in every test line and no read of the new line is needed.
"""
import os
import sys
from itertools import combinations

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import crossline as X  # noqa: E402
from heldout import run as H  # noqa: E402

TRUTHS = ["direct_cDNA", "direct_RNA", "PacBio"]


def interval(d):
    """Mean of a paired difference with the bootstrap interval of the test."""
    lo, hi = H.boot_ci(d, np.random.default_rng([H.CFG["seed"], 9]))
    return dict(genes=len(d), difference=d.mean(), ci_lo=lo, ci_hi=hi)


def training_panel(k, B):
    """Gene identifiers of the learned panel built from training-line means."""
    acc = {}
    for line in H.CFG["training"]:
        genes = H.load_prep(line)
        rho = np.array([g["nS"] / (g["eff"] @ g["theta_short"]) for g in genes])
        for g, w in zip(genes, rho / rho.sum()):
            a = acc.setdefault(g["gid"], [0.0, [], []])
            a[0] += w / len(H.CFG["training"])
            a[1].append(H.sq(g["theta_short"], g["theta_truth"]))
            a[2].append(1 - (np.asarray(g["theta_short"]) ** 2).sum())
    gid = list(acc)
    w = np.array([acc[g][0] for g in gid])
    b = np.array([np.mean(acc[g][1]) for g in gid])
    v = np.array([np.mean(acc[g][2]) for g in gid])
    S = H.capacity_panel(lambda lam: H.bias_value(lam, b, v, H.CFG["kappa_short"]), w / w.sum(), B, k)
    return {gid[i] for i in S}, len(gid)


def main():
    k, B = H.CFG["panel_size"], H.CFG["budget"]
    fixed, n_train = training_panel(k, B)
    fixed_free, _ = training_panel(n_train, B)
    rows, fixed_rows, held = [], [], {}
    for t in H.CFG["tests"]:
        line = t["line"]
        genes = X.load_line(line)
        n, gid = len(genes), [g["gid"] for g in genes]
        z = np.load(os.path.join(H.X.WORK, "exp", f"heldout_{line}.npz"))
        assert list(z["gid"]) == gid
        L = z["L"][:, 0]                                                   # capped estimate, [gene, reads, truth]
        w = H.D["w_test"]
        panels = {(size, BB): H.make_panels(kk, BB) for BB in H.CFG["budgets"] for size, kk in (("500", k), ("free", n))}
        held[line] = {gid[i] for i in panels["500", B]["learned"]}
        for j, truth in enumerate(TRUTHS):
            ok = np.isfinite(L[:, 0, j])
            if ok.sum() < 100:
                continue
            f = H.curve_table(np.nan_to_num(L[:, :, j]))

            def err(S, reads):
                return f(H.panel_depth(S, reads, w, n))[ok]

            base = L[ok, 0, j]
            for BB in H.CFG["budgets"]:
                none = err(np.arange(n), BB)
                kval = err(panels["500", BB]["K"], BB)
                for size in ("500", "free"):
                    S = panels[size, BB]["learned"]
                    e = err(S, BB)
                    for other, o in (("none", none), ("K", kval)):
                        rows.append(dict(line=line, truth=truth, reads=BB, panel=size, panel_genes=len(S), against=other,
                                         removed_share=1 - e.mean() / base.mean(), against_share=1 - o.mean() / base.mean(),
                                         **interval(o - e)))
            half, none = z["err_learned_free_half_on_target"][ok, j], z["err_none"][ok, j]
            rows.append(dict(line=line, truth=truth, reads=B, panel="free_half_on_target",
                             panel_genes=len(panels["free", B]["learned"]), against="none",
                             removed_share=1 - half.mean() / base.mean(), against_share=1 - none.mean() / base.mean(),
                             **interval(none - half)))
            own = {"500": err(panels["500", B]["learned"], B), "free": err(panels["free", B]["learned"], B)}
            for size, genes_in in (("500", fixed), ("free", fixed_free)):
                S = np.array([i for i, g in enumerate(gid) if g in genes_in])
                e = err(S, B)
                for other, o in (("own_panel", own[size]), ("none", err(np.arange(n), B)), ("K", err(panels["500", B]["K"], B))):
                    fixed_rows.append(dict(line=line, truth=truth, reads=B, panel=size, panel_genes=len(genes_in),
                                           evaluated=len(S), against=other, removed_share=1 - e.mean() / base.mean(),
                                           against_share=1 - o.mean() / base.mean(), **interval(o - e)))
        print(line, flush=True)
    overlap = [dict(line_1=a, line_2=b, genes=k, shared=len(held[a] & held[b])) for a, b in combinations(held, 2)]
    overlap += [dict(line_1=a, line_2="training", genes=k, shared=len(held[a] & fixed)) for a in held]
    for name, r in (("budget_intervals", rows), ("panel_overlap", overlap), ("fixed_panel", fixed_rows)):
        pd.DataFrame(r).to_csv(os.path.join(H.OUT, f"{name}.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
