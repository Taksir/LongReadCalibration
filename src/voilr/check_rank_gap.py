"""Check that the numerical-rank threshold (1e-9 relative) is not near any singular value: sample genes, bin the
smallest of the T leading singular values of A (relative to the largest). Writes results/rankings/rank_gap_check.tsv.
  python -m voilr.check_rank_gap CACHE.pkl OUT.tsv"""
import pickle
import random
import sys

import numpy as np

from .matrices import short_region_matrix

cache, out = sys.argv[1], sys.argv[2]
g = pickle.load(open(cache, "rb"))
items = [v for v in g.values() if len(v["isoforms"]) >= 2]
random.Random(3).shuffle(items)
edges = [(0, 1e-13), (1e-13, 1e-9), (1e-9, 1e-6), (1e-6, 1e-4), (1e-4, np.inf)]
cnt = [0] * len(edges)
n = 0
for v in items[:1500]:
    isos = [x for x in v["isoforms"].values() if sum(e - s for s, e in x) >= 150]
    if len(isos) < 2:
        continue
    A, _, _ = short_region_matrix(isos, 150)
    s = np.linalg.svd(A, compute_uv=False)
    sm = (s / s[0])[:A.shape[1]][-1]
    n += 1
    for i, (lo, hi) in enumerate(edges):
        if lo <= sm < hi:
            cnt[i] += 1
with open(out, "w") as f:
    f.write("lo\thi\tn_genes\tof_sampled\n")
    for (lo, hi), c in zip(edges, cnt):
        f.write(f"{lo}\t{hi}\t{c}\t{n}\n")
