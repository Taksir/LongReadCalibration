"""Gene models for read reduction (Ensembl 91, the annotation of the SG-NEx transcriptome BAM files).

A gene is kept when at least two of its transcripts are at least L bases long (L = 150, as in the rankings and the simulation).
`isos` is the list of kept transcripts in GTF order; every isoform index below refers to this list, so the keys
written by the reduction match the rows of `long_read_components` and `short_region_matrix` of the same list.

Long reads (3'-anchored model of the theory and the rankings): a read that starts at transcript coordinate u (0 = 5' end) and runs
to the 3' end has the class "set of kept isoforms that contain the path contiguously". `long_start_keys` returns,
for every transcript t, the step function u -> class key, built with the same code path as
`voilr.matrices.long_read_components`.

Short reads: a read with leftmost transcript coordinate p covers the window [p, p+L); its class is the tuple of
fragment ids that the window traverses (`short_region_matrix` uses the same tuple as the region key).
"""
import pickle
import re
from bisect import bisect_right

import numpy as np

from voilr.gtf import read_gtf_exons
from voilr.matrices import _suffix_match, _exon_len

L_SHORT = 150
MIN_LEN = 100
SPIKE_GENE = re.compile(r"^R[12]_")


def long_start_keys(isos, min_len=MIN_LEN):
    """Return (keys, steps). keys: list of tuples of isoform indices (sorted). steps[t] = (u_lo, key_idx), two
    int arrays: for 0 <= u < n_t the class of a read that starts at u is key_idx[searchsorted(u_lo, u, 'right')-1].
    The full-length class (u = 0) is the first step of every transcript."""
    T = len(isos)
    j_by_end = [{e: j for j, (s, e) in enumerate(vex)} for vex in isos]
    keys, kid = [], {}
    steps = []
    for t, ex in enumerate(isos):
        off = 0
        lo_list, key_list = [], []
        for k, (s, e) in enumerate(ex):
            ln = e - s
            m = _suffix_match(isos, t, k, j_by_end)
            thr = {}
            for v, vs in m.items():
                thr.setdefault(max(vs - s, 0), []).append(v)
            cuts = sorted(thr)
            bounds = sorted(set([0, ln] + [c for c in cuts if 0 < c < ln]))
            for lo, hi in zip(bounds[:-1], bounds[1:]):
                members = {t} | {v for d, vs_ in thr.items() if d <= lo for v in vs_}
                key = tuple(sorted(members))
                i = kid.get(key)
                if i is None:
                    i = kid[key] = len(keys)
                    keys.append(key)
                lo_list.append(off + lo)
                key_list.append(i)
            off += ln
        steps.append((np.array(lo_list, dtype=np.int64), np.array(key_list, dtype=np.int64)))
    return keys, steps


def short_structure(isos):
    """Per transcript: (ids, c) with fragment ids along the transcript and cumulative lengths c (len m+1).
    Same construction as `voilr.matrices.short_region_matrix`."""
    bp = sorted({x for iso in isos for ex in iso for x in ex})
    idx = {x: i for i, x in enumerate(bp)}
    out = []
    for iso in isos:
        ids, lens = [], []
        for s, e in iso:
            for i in range(idx[s], idx[e]):
                ids.append(i)
                lens.append(bp[i + 1] - bp[i])
        c = np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)
        out.append((np.array(ids, dtype=np.int64), c))
    return out


def short_window_key(struct, p, L=L_SHORT):
    """Region key (tuple of fragment ids) of a read whose window starts at transcript coordinate p."""
    ids, c = struct
    a = int(np.searchsorted(c, p, side="right")) - 1
    b = int(np.searchsorted(c, p + L - 1, side="right")) - 1
    return tuple(int(x) for x in ids[a:b + 1])


def build(gtf, out_pkl, L=L_SHORT, min_len=MIN_LEN, extra_gtf=None):
    """Parse the GTF, keep genes with >= 2 transcripts of length >= L, precompute the lookup tables, pickle.
    extra_gtf: GTF of spike-in genes (sequins); its genes are marked spike=True. Only genes whose id matches
    SPIKE_GENE (sequin genes R1_*, R2_*) are taken from it, so the full SG-NEx spike-in GTF (human genes plus
    sequins, SIRV, ERCC) gives the same models as the filtered sequin file `sgnex.inputs` writes. A spike gene
    with the id of an Ensembl gene is an error (an earlier version of this function let it replace the Ensembl
    gene silently)."""
    genes = read_gtf_exons(gtf, min_isoforms=2)
    spike_ids = set()
    if extra_gtf:
        sp = {g: v for g, v in read_gtf_exons(extra_gtf, min_isoforms=2).items() if SPIKE_GENE.match(g)}
        clash = set(sp) & set(genes)
        if clash:
            raise ValueError(f"spike-in gene ids overlap the main annotation: {sorted(clash)[:5]}")
        spike_ids = set(sp)
        genes.update(sp)
    models = []
    tx = {}
    for gid, g in genes.items():
        tids = [t for t, iso in g["isoforms"].items() if _exon_len(iso) >= L]
        if len(tids) < 2:
            continue
        isos = [g["isoforms"][t] for t in tids]
        keys, steps = long_start_keys(isos, min_len)
        struct = short_structure(isos)
        gi = len(models)
        models.append(dict(gid=gid, spike=gid in spike_ids, name=g["name"], chrom=g["chrom"], tids=tids, isos=isos, lens=[_exon_len(i) for i in isos],
                           lkeys=keys, lsteps=steps, sstruct=struct))
        for ti, t in enumerate(tids):
            tx[t] = (gi, ti)
    with open(out_pkl, "wb") as f:
        pickle.dump(dict(models=models, tx=tx, L=L, min_len=min_len), f, protocol=4)
    return len(models), len(tx)


if __name__ == "__main__":
    import sys
    print(build(sys.argv[1], sys.argv[2], extra_gtf=sys.argv[3] if len(sys.argv) > 3 else None))
