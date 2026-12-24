"""How often the short reads name another main isoform than the long reads.

  python -m heldout.main_isoform         # -> results/heldout/main_isoform.tsv

Descriptive table, written after the held-out test had been scored, with no pass rule. `shorter` is the share of the
differing genes in which the short-read main isoform is shorter than the long-read one. `random_shorter` is its
control: the mean share of the gene's other isoforms that are shorter than the long-read main isoform, which is what a
random pick among the other isoforms would give.
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import run as H  # noqa: E402

TOOLS = {"this_paper": None, "Salmon": "salmon_sr", "RSEM": "rsem_sr"}


def main():
    rows = []
    for t in H.CFG["tests"]:
        line = t["line"]
        genes = H.load_prep(line)
        rna = H.external_usage(line, genes, "directRNA", "NanoCount_lr")[0]
        genes, rna = zip(*[(g, u) for g, u in zip(genes, rna) if u is not None])
        pb, cpm, _ = H.external_usage(line, genes, "PacBio-SMRTcell", "bambu_lr")
        truths = {"direct_cDNA": [g["theta_truth"] for g in genes], "direct_RNA": rna,
                  "PacBio": [u if c >= H.CFG["min_pacbio_cpm"] else None for u, c in zip(pb, cpm)]}
        for tool, method in TOOLS.items():
            short = ([g["theta_short"] for g in genes] if method is None else
                     H.external_usage(line, genes, "Illumina", method, t["design_illumina_rep"])[0])
            for truth, T in truths.items():
                use = [(g["eff"], s, v) for g, s, v in zip(genes, short, T) if s is not None and v is not None]
                if len(use) < 100:
                    continue
                err = np.array([H.sq(s, v) for _, s, v in use])
                main_s, main_l = (np.array([np.argmax(u[k]) for u in use]) for k in (1, 2))
                differ = main_s != main_l
                e = [(u[0], a, b) for u, a, b, d in zip(use, main_s, main_l, differ) if d]
                rows.append(dict(line=line, tool=tool, truth=truth, genes=len(use), error=err.mean(),
                                 main_isoform_differs=differ.mean(), genes_differ=int(differ.sum()),
                                 error_share_of_these=err[differ].sum() / err.sum(),
                                 shorter=np.mean([x[a] < x[b] for x, a, b in e]),
                                 random_shorter=np.mean([(x < x[b]).sum() / (len(x) - 1) for x, a, b in e])))
    pd.DataFrame(rows).to_csv(os.path.join(H.OUT, "main_isoform.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
