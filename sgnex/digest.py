"""Checksums of the class maps and of the reduced class counts.

  python -m sgnex.digest models MODELS.pkl     -> sha256 over gene ids, transcript ids, long-read keys, short-read fragment ids
  python -m sgnex.digest mats MATS.pkl         -> sha256 over per-gene A, B_full, B_trunc and the key -> row maps
  python -m sgnex.digest reduced DIR           -> one line per file: sha256 of the decompressed content (stats.json: without "seconds")
The digests do not depend on the pickle protocol or the Python hash seed. Reference values:
`results/sgnex/class_map_digests.tsv`.
"""
import gzip
import hashlib
import json
import os
import pickle
import sys

import numpy as np


def _upd(h, x):
    h.update(repr(x).encode())
    h.update(b"\n")


def digest_models(path):
    h = hashlib.sha256()
    M = pickle.load(open(path, "rb"))
    _upd(h, (M["L"], M["min_len"], len(M["models"])))
    for m in M["models"]:
        _upd(h, (m["gid"], m["spike"], m["tids"], m["lens"]))
        _upd(h, [[tuple(map(int, e)) for e in iso] for iso in m["isos"]])
        _upd(h, [tuple(int(i) for i in k) for k in m["lkeys"]])
        for lo, ki in m["lsteps"]:
            h.update(np.asarray(lo, dtype=np.int64).tobytes())
            h.update(np.asarray(ki, dtype=np.int64).tobytes())
        for ids, c in m["sstruct"]:
            h.update(np.asarray(ids, dtype=np.int64).tobytes())
            h.update(np.asarray(c, dtype=np.int64).tobytes())
    return h.hexdigest(), len(M["models"])


def digest_mats(path):
    h = hashlib.sha256()
    D = pickle.load(open(path, "rb"))
    for gid in sorted(D):
        d = D[gid]
        _upd(h, (gid, d["tids"]))
        for k in ("A", "eff", "Bf", "Bt"):
            a = np.ascontiguousarray(np.asarray(d[k], dtype=np.float64))
            _upd(h, (k, a.shape))
            h.update(a.tobytes())
        _upd(h, sorted(d["rmap"].items()))
        _upd(h, sorted(d["bmap"].items()))
    return h.hexdigest(), len(D)


def digest_reduced(d):
    out = {}
    for f in sorted(os.listdir(d)):
        p = os.path.join(d, f)
        if f.endswith(".tsv.gz"):
            with gzip.open(p, "rb") as fh:
                out[f] = hashlib.sha256(fh.read()).hexdigest()
        elif f.endswith(".stats.json"):
            j = json.load(open(p))
            j.pop("seconds", None)
            out[f] = hashlib.sha256(json.dumps(j, sort_keys=True).encode()).hexdigest()
    return out


if __name__ == "__main__":
    what, path = sys.argv[1], sys.argv[2]
    if what == "models":
        print("models\t%s\t%d" % digest_models(path))
    elif what == "mats":
        print("mats\t%s\t%d" % digest_mats(path))
    else:
        for f, x in digest_reduced(path).items():
            print(f"{f}\t{x}")
