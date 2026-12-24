"""Share of a long-read library that falls on the evaluated genes, per test line.

  python -m heldout.library_share       # -> results/heldout/library_share.tsv

Descriptive table, written after the held-out test had been scored. The panel comparison counts reads on the evaluated
genes only. This table gives the share of all primary alignments of the panel replicate that these genes hold, and so
how many reads a run without a panel would need in total for the same number on the evaluated genes.
"""
import glob
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import crossline as C  # noqa: E402
from heldout import run as H  # noqa: E402


def main():
    rows = []
    for t in H.CFG["tests"]:
        line = t["line"]
        genes = C.load_line(line)
        tids = {x.split(".")[0] for g in genes for x in g["tids"]}
        files = sorted(glob.glob(os.path.join(H.X.REDUCE, f"SGNex_{line}_directcDNA_replicate{t['test_rep']}_run*.tx.tsv.gz")))
        d = pd.concat([pd.read_csv(f, sep="\t") for f in files])
        on = d.tid.str.split(".").str[0].isin(tids)
        rows.append(dict(line=line, genes=len(genes), runs=len(files), primary=d.n_primary.sum(),
                         primary_on_genes=d.n_primary[on].sum(), share=d.n_primary[on].sum() / d.n_primary.sum(),
                         reads_used=int(sum(g["z_test"].sum() for g in genes))))
    df = pd.DataFrame(rows)
    print(df.to_string(index=False))
    df.to_csv(os.path.join(H.OUT, "library_share.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
