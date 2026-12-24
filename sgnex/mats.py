"""Class matrices of every model gene (A: short-read regions, B_full and B_trunc: long-read classes) with the maps from
the read-reduction keys to matrix rows. Built once and pickled; restartable by gene shard."""
import os
import pickle
import sys
from multiprocessing import Pool

import numpy as np

from voilr.matrices import long_read_components, short_region_matrix

from .models import L_SHORT, MIN_LEN

_M = None


def _gene(i):
    m = _M["models"][i]
    isos = m["isos"]
    A, eff, rkeys = short_region_matrix(isos, L_SHORT)
    Bf, Bt, bkeys = long_read_components(isos, MIN_LEN)
    # isoforms with no truncated start positions give all mass to the full-length component (design._combine rule)
    for t in range(Bt.shape[1]):
        if Bt[:, t].sum() == 0:
            Bt[:, t] = Bf[:, t]
    return i, dict(gid=m["gid"], tids=m["tids"], A=A, eff=eff, rmap={k: r for r, k in enumerate(rkeys)},
                   Bf=Bf, Bt=Bt, bmap={k: r for r, k in enumerate(bkeys)})


def _init(path):
    global _M
    _M = pickle.load(open(path, "rb"))


def build(models_pkl, out_pkl, workers=4):
    _init(models_pkl)
    n = len(_M["models"])
    out = {}
    with Pool(workers, initializer=_init, initargs=(models_pkl,)) as pool:
        for i, d in pool.imap_unordered(_gene, range(n), chunksize=20):
            out[d["gid"]] = d
    tmp = out_pkl + ".tmp"
    with open(tmp, "wb") as f:
        pickle.dump(out, f, protocol=4)
    os.replace(tmp, out_pkl)
    return len(out)


if __name__ == "__main__":
    print(build(sys.argv[1], sys.argv[2]))
