"""Checks of the calibration of heldout/calibration.py that were added after its results were known. No pass rule.

  python -m heldout.calibration_checks     # -> results/heldout/calibration_{coverage,protocols,noise,spikein,spikein_mean}.tsv

calibration_coverage.tsv   error over all evaluated genes, with the short-read usage left as it is in genes that no
                           calibration line covers
calibration_protocols.tsv  the split of calibration_offset.tsv for pairs of long-read types: does the disagreement of two
                           long-read protocols repeat from line to line as well?
calibration_noise.tsv      LongBench: sampling variance of the usage from each library, a quarter of the squared distance
                           between two disjoint halves of its reads
calibration_spikein.tsv    calibrated usage of spike-in genes against their known amounts. SIRV: each LongBench line from the
                           other seven, with each long-read type as the calibration library. Sequins: HCT116 data sets from
                           MCF7 and the reverse, with pooled direct cDNA
calibration_spikein_mean.tsv   the same averaged over lines and genes, with bootstrap intervals over genes
"""
import os
import pickle
import sys
from itertools import combinations

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import calibration as C  # noqa: E402
from heldout import longbench as B  # noqa: E402
from heldout import run as H  # noqa: E402
from heldout import spikein as K  # noqa: E402
from sgnex import experiment as X  # noqa: E402
from voilr.calibrate import WEIGHT, calibrated_usage  # noqa: E402

HALVES = 5      # random splits of a library


def coverage(S):
    rows = []
    for line in C.test_lines(S):
        lines = C.calibration_lines(S, line)
        covered = S.covered(line, lines)
        filled = np.where(covered, S.calibrate(line, lines), S.short[line])
        for t in S.types:
            if line not in S.usage[t]:
                continue
            truth = S.usage[t][line]
            every = (np.isfinite(S.short[line]) & np.isfinite(truth))[S.start]
            ok = every & covered[S.start]
            if ok.sum() < 100:
                continue
            e0, e1 = S.err(S.short[line], truth), S.err(filled, truth)
            rows.append(dict(study=S.name, line=line, truth=t, genes=int(every.sum()), covered_genes=int(ok.sum()),
                             covered_share=ok.sum() / every.sum(), short_covered=e0[ok].mean(), calibrated_covered=e1[ok].mean(),
                             removed_covered=1 - e1[ok].sum() / e0[ok].sum(), short_all=e0[every].mean(),
                             calibrated_all=e1[every].mean(), removed_all=1 - e1[every].sum() / e0[every].sum()))
    return rows


def protocols(S):
    """C.offset with one long-read type in the place of the short reads."""
    rows = []
    for a, b in combinations(S.types, 2):
        lines = [ln for ln in S.usage[a] if ln in S.usage[b]]
        pair = C.Study(S.name, S.g, {o: S.usage[a][o] for o in lines}, {b: {o: S.usage[b][o] for o in lines}}, b, [b])
        rows += [dict(study=r.pop("study"), type_a=a, type_b=r.pop("truth"), **r) for r in C.offset(pair)]
    return rows


def noise():
    rows = []
    for line in B.CFG["lines"]:
        _, L = C.F.load(line)
        for t in B.LONG:
            x = np.rint(L.reads[t]).astype(np.int64)
            v = []
            for r in range(HALVES):
                a = np.random.default_rng([B.CFG["seed"], 41, r, B.CFG["lines"].index(line), B.LONG.index(t)]).binomial(x, 0.5)
                v.append(B.rows_sq(B.share(a, L.start, L.size) - B.share(x - a, L.start, L.size), L.start) / 4)
            rows.append(dict(line=line, data=B.NAMES[t], genes=L.G, median_reads=np.median(np.add.reduceat(x, L.start)),
                             sampling_variance=np.mean(v)))
    return rows


def spike_rows(kit, line, cal, lib, start, est, known):
    err = {n: np.add.reduceat((u - known) ** 2, start) for n, u in est.items()}
    return [dict(kit=kit, line=line, calibration=cal, library=lib, gene=g, **{f"error_{n}": e[g] for n, e in err.items()})
            for g in range(len(start))]


def sirv():
    """SIRV Set 4: the isoforms of each of seven genes in equal amounts."""
    models, group = pickle.load(open(os.path.join(B.WORK, "models.pkl"), "rb"))
    amount = {}
    for line in B.CFG["lines"]:
        _, _, table = B.load_line(line, models, group)
        for data, x in table.groupby("data"):
            amount[data, line] = x.set_index(["gene", "tx"]).amount
    index = sorted(set().union(*(x.index for x in amount.values())))
    gene = pd.factorize(np.array([g for g, _ in index]))[0]
    start = np.flatnonzero(np.r_[True, np.diff(gene) > 0])
    size = np.diff(np.r_[start, len(gene)])
    use = {k: B.share(x.reindex(index).fillna(0).values, start, size) for k, x in amount.items()}
    known, rows = 1 / np.repeat(size, size), []
    for line in B.CFG["lines"]:
        others = [o for o in B.CFG["lines"] if o != line]
        for lib in B.LONG:
            u = calibrated_usage(use["ill", line], np.array([use["ill", o] for o in others]),
                                 np.array([use[lib, o] for o in others]), start, WEIGHT)
            rows += spike_rows("SIRV", line, "the other seven lines", B.NAMES[lib], start,
                               dict(short=use["ill", line], calibrated=u, own_library=use[lib, line]), known)
    return rows


def sequins():
    """Sequin genes with two isoforms and mixture A, in two cell lines."""
    sets = {t: {g["gid"]: g for g in K.load(t)} for t in K.SETS}
    line = {t: X.CFG["tests"][t]["line"] for t in K.SETS}
    rows = []
    for t in K.SETS:
        cal = [o for o in K.SETS if line[o] != line[t]]
        genes = [g for g in sets[t] if all(g in sets[o] for o in cal)]
        flat = lambda s, key: np.concatenate([sets[s][g][key] for g in genes])  # noqa: E731
        start = np.cumsum([0, *(len(sets[t][g]["theta_known"]) for g in genes[:-1])])
        u = calibrated_usage(flat(t, "theta_short"), np.array([flat(o, "theta_short") for o in cal]),
                             np.array([flat(o, "theta_truth") for o in cal]), start, WEIGHT)
        r = spike_rows("Sequins", f"{line[t]} set {t}", line[cal[0]], "direct_cDNA", start,
                       dict(short=flat(t, "theta_short"), calibrated=u, own_library=flat(t, "theta_truth")), flat(t, "theta_known"))
        rows += [dict(x, gene=genes[x["gene"]]) for x in r]
    return rows


def spike_mean(rows):
    out = []
    for (kit, lib), x in pd.DataFrame(rows).groupby(["kit", "library"]):
        e = x.groupby("gene")[["error_short", "error_calibrated", "error_own_library"]].mean()
        row = dict(kit=kit, library=lib, lines=x.line.nunique(), genes=len(e), **e.mean())
        for n in ("short", "own_library"):
            d = (e[f"error_{n}"] - e.error_calibrated).values
            lo, hi = C.interval(d)
            row.update({f"{n}_minus_calibrated": d.mean(), f"lo_{n}": lo, f"hi_{n}": hi})
        out.append(row)
    return out


def main():
    studies = [C.sgnex(), C.longbench()]
    out = {"coverage": [r for S in studies for r in coverage(S)], "protocols": [r for S in studies for r in protocols(S)],
           "noise": noise(), "spikein": sirv() + sequins()}
    out["spikein_mean"] = spike_mean(out["spikein"])
    for name, rows in out.items():
        pd.DataFrame(rows).to_csv(os.path.join(H.OUT, f"calibration_{name}.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
