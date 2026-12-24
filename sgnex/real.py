"""Load reduced SG-NEx counts into per-gene vectors that match the class matrices of sgnex.mats."""
import gzip
import pickle

import numpy as np


def load_mats(path="/tmp/work/mats.pkl"):
    return pickle.load(open(path, "rb"))


def load_long(path, mats):
    """-> (z, nfull, missing): z[gid] = counts over rows of B (full + truncated reads), nfull[gid] = full-length reads."""
    z, nfull = {}, {}
    missing = 0
    with gzip.open(path, "rt") as f:
        next(f)
        for line in f:
            gid, key, full, n = line.rstrip("\n").split("\t")
            m = mats.get(gid)
            if m is None:
                missing += int(n)
                continue
            r = m["bmap"].get(tuple(int(x) for x in key.split(",")))
            if r is None:
                missing += int(n)
                continue
            v = z.get(gid)
            if v is None:
                v = z[gid] = np.zeros(m["Bf"].shape[0])
                nfull[gid] = 0
            v[r] += int(n)
            if full == "1":
                nfull[gid] += int(n)
    return z, nfull, missing


def load_short(path, mats):
    y = {}
    missing = 0
    with gzip.open(path, "rt") as f:
        next(f)
        for line in f:
            gid, key, n = line.rstrip("\n").split("\t")
            m = mats.get(gid)
            if m is None:
                missing += int(n)
                continue
            r = m["rmap"].get(tuple(int(x) for x in key.split("-")))
            if r is None:
                missing += int(n)
                continue
            v = y.get(gid)
            if v is None:
                v = y[gid] = np.zeros(m["A"].shape[0])
            v[r] += int(n)
    return y, missing
