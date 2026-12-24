"""Corrected short reads against usage copied from the other lines of the study, gene by gene.

  python -m heldout.copied_usage       # -> results/heldout/copied_usage.tsv

Post hoc, with no pass rule. Copied usage is the mean long-read usage of the other lines (SG-NEx: the three training
lines, direct cDNA; LongBench: the other seven lines, ONT cDNA). Corrected usage is the Salmon usage of the line plus the
mean long-minus-short difference of the same lines. The two differ by the change of Salmon usage between the lines, so
their plain average keeps half of that change. Genes, references and errors are those of heldout/correct_first.py and
heldout/longbench_followup.py.
"""
import os
import sys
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

TOOL = "Salmon"


def row(study, line, truth, short, corrected, copied, average):
    """Mean errors over genes, and the share of genes in which the copy is closer (ties count as half)."""
    d = corrected - average
    lo, hi = H.boot_ci(d, np.random.default_rng([H.CFG["seed"], 9]))
    return dict(study=study, line=line, truth=truth, genes=len(short), error_short=short.mean(),
                error_corrected=corrected.mean(), error_copied=copied.mean(), error_average=average.mean(),
                share_copied_closer=(copied < corrected).mean() + 0.5 * (copied == corrected).mean(),
                corrected_minus_average=d.mean(), ci_lo=lo, ci_hi=hi)


def sgnex_line(line):
    training, genes = O.training_usage(), load_line(line)
    rep = next(t["design_illumina_rep"] for t in H.CFG["tests"] if t["line"] == line)
    short = H.external_usage(line, genes, "Illumina", O.TOOLS[TOOL], rep)[0]
    ref, copy = O.learned(training, genes, TOOL), H.D["ref"]
    out = []
    for j, truth in enumerate(TRUTHS):
        e = []
        for i, t in enumerate(H.D["truths"][j]):
            if t is None or short[i] is None or ref[i] is None:
                continue
            c, k = O.corrected(short[i], ref[i]), copy[i]["long"]
            e.append([H.sq(u, t) for u in (short[i], c, k, (c + k) / 2)])
        if len(e) >= 100:
            out.append(row("SG-NEx", line, truth, *np.array(e).T))
    return out


def longbench_line(line):
    L = F.LINES[line]
    ref = F.learn([o for o in B.CFG["lines"] if o != line], line)
    sel = np.isfinite(ref["b"])
    fixed, copied = F.corrected(L, ref["delta"]), np.nan_to_num(ref["long"])
    return [row("LongBench", line, B.NAMES[t], *(L.err(u, t)[sel] for u in (L.q, fixed, copied, (fixed + copied) / 2)))
            for t in F.TRUTHS]


def main():
    parts = [sgnex_line(t["line"]) for t in H.CFG["tests"]]      # load_line starts its own workers
    with Pool(4) as pool:
        F.LINES.update(pool.map(F.load, B.CFG["lines"]))
    F.N = len(next(iter(F.LINES.values())).keep)
    with Pool(4) as pool:
        parts += pool.map(longbench_line, B.CFG["lines"], chunksize=1)
    pd.DataFrame([r for p in parts for r in p]).to_csv(os.path.join(H.OUT, "copied_usage.tsv"), sep="\t", index=False,
                                                       float_format="%.6g")


if __name__ == "__main__":
    main()
