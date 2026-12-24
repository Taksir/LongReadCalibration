"""How the learned panel depends on the number of training lines.

  python -m heldout.reference_size       # -> results/heldout/reference_size.tsv

Descriptive table, written after the held-out test had been scored. It chooses no setting and has no pass rule. For each
subset of the three training lines the bias is learned from that subset only, the panel is built by the rule of the test,
and the error removed is read from the per-gene error curves, as in the <line>_grid.tsv tables.
"""
import os
import sys
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import crossline as X  # noqa: E402
from heldout import run as H  # noqa: E402

TRUTHS = ["direct_cDNA", "direct_RNA"]


def main():
    train, k, B = list(H.CFG["training"]), H.CFG["panel_size"], H.CFG["budget"]
    subsets = [s for m in range(1, len(train) + 1) for s in combinations(train, m)]
    rows = []
    for t in H.CFG["tests"]:
        line = t["line"]
        genes = X.load_line(line)
        n = len(genes)
        z = np.load(os.path.join(H.X.WORK, "exp", f"heldout_{line}.npz"))
        assert list(z["gid"]) == [g["gid"] for g in genes]
        L = z["L"][:, 0]                                                   # capped estimate, [gene, reads, truth]
        f = [H.curve_table(np.nan_to_num(L[:, :, j])) for j in range(len(TRUTHS))]
        for s in subsets:
            H.D["ref"] = H.load_reference(genes, None) if len(s) == len(train) else subset_reference(genes, s)
            seen = np.array([r is not None for r in H.D["ref"]])
            b = np.array([r["b"] if r else np.nan for r in H.D["ref"]])
            for size in (k, n):
                S = H.make_panels(size, B)["learned"]
                for j, truth in enumerate(TRUTHS):
                    x = f[j](H.panel_depth(S, B, H.D["w_test"], n))
                    rows.append(dict(line=line, truth=truth, training="+".join(s), training_lines=len(s),
                                     genes_with_reference=int(seen.sum()), share_with_reference=seen.mean(),
                                     spearman=spearmanr(b[seen], L[seen, 0, j])[0], k=k if size == k else "free",
                                     B=B, panel_genes=len(S), removed=(L[:, 0, j] - x).mean()))
        print(line, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(H.OUT, "reference_size.tsv"), sep="\t", index=False, float_format="%.6g")


def subset_reference(genes, lines):
    """H.load_reference with the training lines cut to `lines`."""
    full = H.CFG["training"]
    H.CFG["training"] = {ln: full[ln] for ln in lines}
    try:
        return H.load_reference(genes, None)
    finally:
        H.CFG["training"] = full


if __name__ == "__main__":
    main()
