"""Calibration of short-read isoform usage with a few lines of the same study that have both read types.

  python -m heldout.calibration       # -> results/heldout/calibration_*.tsv

Post hoc, with no pass rule: written after the tests of heldout/PROTOCOL.md and heldout/LONGBENCH.md had been scored.

The calibrated usage of a new line is the mean long-read usage of the calibration lines plus half of the difference
between the short-read usage of the new line and the mean short-read usage of the calibration lines. The weight 1/2 has
no fitted part (statement S6.7). Weight 0 copies the usage of the calibration lines and weight 1 is the signed
correction of heldout/other_tools.py. calibration_weight.tsv has the error at every weight from 0 to 1. Negative values
are set to zero and each gene is scaled to sum to one. A gene that no calibration line covers keeps its short-read usage.

Calibration lines and library: SG-NEx test lines, the three training lines with direct cDNA; LongBench, the other seven
lines with ONT cDNA. Short-read tool: Salmon. The estimate itself is voilr.calibrate.calibrated_usage.

calibration_offset.tsv    share of the short-to-long disagreement that is the same in every line of a study, and the variance of
                          long-read usage between the lines
calibration_changes.tsv   differences between two lines of a study: short reads and the cDNA library against a third type
calibration_error.tsv     error of the calibrated usage, of weights 0 and 1 and of the line's own cDNA library
calibration_weight.tsv    error by weight, for the test lines and for each calibration line from the others
calibration_lines.tsv     the same by number of calibration lines, over every subset of the lines
calibration_reads.tsv     LongBench by reads per cDNA library, for the calibration lines and for the new line itself
"""
import os
import pickle
import sys
from itertools import combinations
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import longbench as B  # noqa: E402
from heldout import longbench_followup as F  # noqa: E402
from heldout import other_tools as O  # noqa: E402
from heldout import run as H  # noqa: E402
from heldout.crossline import TRUTHS, load_line  # noqa: E402
from voilr.calibrate import WEIGHT, calibrated_usage  # noqa: E402

READS = [30000, 100000, 300000, 1000000, 3000000, 10000000]     # reads per ONT cDNA library
THINNINGS = 3
KAPPA = B.CFG["kappa_short"]     # weight of the short reads, in long reads
GRID = [round(0.1 * i, 1) for i in range(11)]
CHANGED = 0.18                   # squared change of usage of a changed gene: 30 points from one isoform to another
STUDIES = {}


# ---------------------------------------------------------------------------------------------------------------
# one study: usage per line and transcript, nan for genes that are not evaluated in the line

class Study:
    def __init__(self, name, gene, short, usage, library, types, reads=None, transcripts=None):
        self.name, self.short, self.usage, self.library, self.types, self.reads = name, short, usage, library, types, reads
        self.gene, self.transcripts = np.asarray(gene), transcripts
        self.g = pd.factorize(gene)[0]
        self.start = np.flatnonzero(np.r_[True, np.diff(self.g) > 0])
        self.size = np.diff(np.r_[self.start, len(self.g)])

    def per_gene(self, x):
        return np.add.reduceat(x, self.start)

    def err(self, a, b):
        return self.per_gene((a - b) ** 2)

    def top(self, u):
        return np.array([-1 if np.isnan(u[s]) else int(np.argmax(u[s:s + z])) for s, z in zip(self.start, self.size)])

    def covered(self, line, lines):
        """Transcripts of genes that `line` and at least one calibration line cover."""
        ok = [np.isfinite(self.short[o]) & np.isfinite(self.usage[self.library][o]) for o in lines]
        return np.any(ok, axis=0) & np.isfinite(self.short[line])

    def calibrate(self, line, lines, w=WEIGHT, long=None):
        """Calibrated usage of `line` from the short and long reads of the calibration lines."""
        long = self.usage[self.library] if long is None else long
        return calibrated_usage(self.short[line], np.array([self.short[o] for o in lines]), np.array([long[o] for o in lines]),
                                self.start, w)


def sgnex():
    """All seven SG-NEx lines: direct cDNA (library), direct RNA and PacBio."""
    rows = []
    for gid, recs in O.training_usage().items():
        for r in recs:
            if r["short_Salmon"] is not None:
                rna = r["rna"] if r["rna"] is not None else np.full(len(r["tids"]), np.nan)
                rows += [(r["line"], gid, *x, np.nan) for x in zip(r["tids"], r["short_Salmon"], r["long"], rna)]
    for t in H.CFG["tests"]:
        genes = load_line(t["line"])
        short = H.external_usage(t["line"], genes, "Illumina", O.TOOLS["Salmon"], t["design_illumina_rep"])[0]
        for i, g in enumerate(genes):
            if short[i] is not None:
                u = [x[i] if x[i] is not None else np.full(len(g["tids"]), np.nan) for x in H.D["truths"]]
                rows += [(t["line"], g["gid"], *x) for x in zip(g["tids"], short[i], *u)]
    d = pd.DataFrame(rows, columns=["line", "gene", "tid", "short", *TRUTHS]).set_index(["gene", "tid"])
    index = d.index.unique().sort_values()
    get = lambda c: {ln: x[c].reindex(index).values for ln, x in d.groupby("line")}  # noqa: E731
    usage = {t: get(t) for t in TRUTHS}
    enough = {t: [ln for ln, u in x.items() if np.isfinite(u).any()] for t, x in usage.items()}
    return Study("SG-NEx", index.get_level_values(0), get("short"), {t: {ln: usage[t][ln] for ln in enough[t]} for t in TRUTHS},
                 "direct_cDNA", TRUTHS, transcripts=index.get_level_values(1).values)


def longbench():
    with Pool(4) as pool:
        lines = dict(pool.map(F.load, B.CFG["lines"]))
    models, _ = pickle.load(open(os.path.join(B.WORK, "models.pkl"), "rb"))

    def full(L, x):
        y = np.full(len(L.keep), np.nan)
        y[L.keep] = x
        return y

    return Study("LongBench", models.gene.values, {ln: full(L, L.q) for ln, L in lines.items()},
                 {B.NAMES[t]: {ln: full(L, L.usage[t]) for ln, L in lines.items()} for t in B.LONG}, B.NAMES["ont"],
                 [B.NAMES[t] for t in B.LONG], {ln: full(L, np.rint(L.reads["ont"])) for ln, L in lines.items()},
                 models.transcripts.values)


def calibration_lines(S, line):
    return [o for o in (H.CFG["training"] if S.name == "SG-NEx" else S.short) if o != line]


def test_lines(S):
    return [t["line"] for t in H.CFG["tests"]] if S.name == "SG-NEx" else list(S.short)


def interval(d):
    return B.boot_mean(d, np.random.default_rng([B.CFG["seed"], 9]))


# ---------------------------------------------------------------------------------------------------------------
# what is shared between lines and what changes

def offset(S):
    """Split of the mean squared disagreement into a part shared by the lines and a part that differs between them.

    line_specific and between_lines estimate E and C of S6.6: the variance of short minus long usage and the variance of
    long-read usage over the lines."""
    rows = []
    for t in S.types:
        lines = list(S.usage[t])
        if len(lines) < 3:
            continue
        e = np.array([S.short[o] - S.usage[t][o] for o in lines])
        long = np.where(np.isfinite(e), [S.usage[t][o] for o in lines], np.nan)
        n = np.isfinite(e).sum(0)
        ok = n[S.start] >= 2
        total = S.per_gene(np.nansum(e ** 2, 0) / np.maximum(n, 1))[ok]
        within, between = (S.per_gene(np.nansum((x - np.nansum(x, 0) / np.maximum(n, 1)) ** 2, 0) / np.maximum(n - 1, 1))[ok]
                           for x in (e, long))
        shared = total - within
        i = np.random.default_rng([B.CFG["seed"], 9]).integers(0, len(total), (1000, len(total)))
        lo, hi = np.quantile(shared[i].sum(1) / total[i].sum(1), [0.025, 0.975])
        rows.append(dict(study=S.name, truth=t, lines=len(lines), genes=int(ok.sum()), disagreement=total.mean(),
                         shared=shared.mean(), line_specific=within.mean(), shared_share=shared.sum() / total.sum(),
                         ci_lo=lo, ci_hi=hi, between_lines=between.mean()))
    return rows


def changes(S):
    """Difference between two lines, by short reads and by the cDNA library, against direct RNA or PacBio."""
    rows = []
    for t in S.types:
        if t == S.library or len(S.usage[t]) < 2:
            continue
        # the type that picks the changed genes is never the type that scores them
        by = next(x for x in S.types if x not in (t, S.library)) if S.name == "LongBench" else S.library
        for a, b in combinations(S.usage[t], 2):
            d = {"short": S.short[a] - S.short[b], "library": S.usage[S.library][a] - S.usage[S.library][b],
                 "truth": S.usage[t][a] - S.usage[t][b], "by": S.usage[by][a] - S.usage[by][b]}
            ok = np.all([np.isfinite(x) for x in d.values()], axis=0)[S.start]
            level = 0.5 * (S.err(S.short[a], S.usage[t][a]) + S.err(S.short[b], S.usage[t][b]))
            size = S.per_gene(d["truth"] ** 2)
            big = ok & (S.per_gene(d["by"] ** 2) >= CHANGED)
            for group, g in (("all", ok), ("changed", big)):
                rows.append(dict(study=S.name, line_a=a, line_b=b, truth=t, changed_by=by, group=group, genes=int(g.sum()),
                                 level_error_short=level[g].mean(), change_size=size[g].mean(),
                                 change_error_short=S.err(d["short"], d["truth"])[g].mean(),
                                 change_error_library=S.err(d["library"], d["truth"])[g].mean()))
    return rows


# ---------------------------------------------------------------------------------------------------------------
# calibrated usage

def error_rows(S):
    rows = []
    for line in test_lines(S):
        lines = calibration_lines(S, line)
        covered = S.covered(line, lines)
        est = {"short": S.short[line], "calibrated": S.calibrate(line, lines), "copied": S.calibrate(line, lines, 0.0),
               "corrected": S.calibrate(line, lines, 1.0), "own_library": S.usage[S.library][line]}
        top = {n: S.top(x) for n, x in est.items()}
        for t in S.types:
            if line not in S.usage[t]:
                continue
            truth = S.usage[t][line]
            ok = (covered & np.isfinite(truth))[S.start]
            if ok.sum() < 100:
                continue
            e, tt = {n: S.err(x, truth) for n, x in est.items()}, S.top(truth)
            # main isoform of the calibration lines against the main isoform of this line in a type that does not score
            by = next(x for x in S.types if x not in (t, S.library)) if S.name == "LongBench" else S.library
            same = top["copied"] == S.top(S.usage[by][line])
            for group, g in (("all", ok), ("main_isoform_kept", ok & same), ("main_isoform_differs", ok & ~same)):
                if t == S.library and group != "all":
                    continue
                row = dict(study=S.name, line=line, truth=t, group=group, calibration_lines=len(lines),
                           genes=int(g.sum()), **{f"error_{n}": x[g].mean() for n, x in e.items()},
                           **{f"main_isoform_{n}": (x == tt)[g].mean() for n, x in top.items()})
                for n in ("short", "copied", "corrected", "own_library"):
                    d = (e[n] - e["calibrated"])[g]
                    lo, hi = interval(d)
                    row.update({f"{n}_minus_calibrated": d.mean(), f"lo_{n}": lo, f"hi_{n}": hi})
                rows.append(row)
    return rows


def weight_rows(S):
    """Error by weight: test lines from their calibration lines, and each SG-NEx calibration line from the other two."""
    rows = []
    for line in dict.fromkeys([*test_lines(S), *calibration_lines(S, None)]):
        lines = calibration_lines(S, line)
        covered = S.covered(line, lines)
        us = {w: S.calibrate(line, lines, w) for w in GRID}
        for t in S.types:
            if line not in S.usage[t]:
                continue
            ok = (covered & np.isfinite(S.usage[t][line]))[S.start]
            if ok.sum() >= 100:
                rows += [dict(study=S.name, line=line, role="test" if line in test_lines(S) else "calibration", truth=t,
                              calibration_lines=len(lines), genes=int(ok.sum()), weight=w,
                              error=S.err(u, S.usage[t][line])[ok].mean()) for w, u in us.items()]
    return rows


def line_rows(job):
    name, line = job
    S, rows = STUDIES[name], []
    lines = calibration_lines(S, line)
    covered = S.covered(line, lines)
    for k in range(len(lines) + 1):
        for sub in combinations(lines, k):
            u = S.calibrate(line, sub) if k else S.short[line]
            top = S.top(u)
            for t in S.types:
                if t == S.library or line not in S.usage[t]:
                    continue
                ok = (covered & np.isfinite(S.usage[t][line]))[S.start]
                if ok.sum() >= 100:
                    rows.append(dict(study=name, line=line, truth=t, calibration_lines=k, subset=",".join(sub) or "none",
                                     genes=int(ok.sum()), error=S.err(u, S.usage[t][line])[ok].mean(),
                                     main_isoform=(top == S.top(S.usage[t][line]))[ok].mean()))
    return rows


def thinned(S, line, reads, r, total):
    """Usage of a line from its short reads and `reads` reads of its cDNA library; None keeps the whole library."""
    x = S.reads[line]
    if reads is not None:
        rng = np.random.default_rng([B.CFG["seed"], 31, r, list(S.short).index(line), reads])
        x = np.where(np.isfinite(x), rng.binomial(np.nan_to_num(x).astype(np.int64), reads / total), np.nan)
    n = np.repeat(S.per_gene(x), S.size)
    return (KAPPA * S.short[line] + x) / (KAPPA + n)


def read_rows(job):
    line, total = job
    S, rows = STUDIES["LongBench"], []
    lines = calibration_lines(S, line)
    covered = S.covered(line, lines)
    ok = covered[S.start]

    def add(estimate, k, reads, us):
        for t in S.types[1:]:
            truth = S.usage[t][line]
            rows.append(dict(line=line, truth=t, estimate=estimate, calibration_lines=k, reads_per_library=reads or "all",
                             genes=int(ok.sum()), error=np.mean([S.err(u, truth)[ok].mean() for u in us]),
                             main_isoform=np.mean([(S.top(u) == S.top(truth))[ok].mean() for u in us])))

    for reads in READS + [None]:
        draws = range(1 if reads is None else THINNINGS)
        est = [{o: thinned(S, o, reads, r, total[o]) for o in (*lines, line)} for r in draws]
        add("own_library", 0, reads, [e[line] for e in est])
        for k in (1, 3, len(lines)):
            add("calibrated", k, reads, [S.calibrate(line, s, long=e) for e in est for s in combinations(lines, k)])
        add("copied", len(lines), reads, [S.calibrate(line, lines, 0.0, long=e) for e in est])
    return rows


def main():
    STUDIES["SG-NEx"] = sgnex()
    STUDIES["LongBench"] = longbench()
    files = pd.read_csv(os.path.join(B.OUT, "longbench_files.tsv"), sep="\t")
    total = files[files.data == "ont"].set_index("line").all_reads.to_dict()
    out = {"offset": [r for S in STUDIES.values() for r in offset(S)],
           "changes": [r for S in STUDIES.values() for r in changes(S)],
           "error": [r for S in STUDIES.values() for r in error_rows(S)],
           "weight": [r for S in STUDIES.values() for r in weight_rows(S)]}
    with Pool(4) as pool:
        jobs = [(n, ln) for n, S in STUDIES.items() for ln in test_lines(S)]
        out["lines"] = [r for p in pool.map(line_rows, jobs, chunksize=1) for r in p]
        out["reads"] = [r for p in pool.map(read_rows, [(ln, total) for ln in B.CFG["lines"]], chunksize=1) for r in p]
    for name, rows in out.items():
        pd.DataFrame(rows).to_csv(os.path.join(H.OUT, f"calibration_{name}.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
