"""Build (or load) the stratified GENCODE v50 sample. Cache in $VOI_DATA_DIR, ids in results/theory_check/."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from lib import genes  # noqa: E402

CACHE = os.path.join(genes.DATA_DIR, "real_sample_v50.json")
IDS = os.path.join(HERE, "..", "..", "..", "results", "theory_check", "real_gene_sample.tsv")


def load():
    if not os.path.exists(CACHE):
        build()
    with open(CACHE) as fh:
        return json.load(fh)


def build():
    sample = genes.real_sample()
    os.makedirs(genes.DATA_DIR, exist_ok=True)
    with open(CACHE, "w") as fh:
        json.dump(sample, fh)
    os.makedirs(os.path.dirname(IDS), exist_ok=True)
    with open(IDS, "w") as fh:
        fh.write("gene_id\tn_isoforms\tmean_isoform_length\n")
        for g in sample:
            L = [sum(e - s for s, e in iso) for iso in g["isoforms"]]
            fh.write(f"{g['id']}\t{len(L)}\t{sum(L)/len(L):.0f}\n")
    return sample


if __name__ == "__main__":
    s = build()
    print(len(s), "genes")
