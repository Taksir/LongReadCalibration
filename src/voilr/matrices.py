"""Class matrices of one gene.

Isoforms are lists of exons (start, end), half-open, ascending in transcript orientation (see gtf.py).

short_region_matrix: miniQuant regions (Supplementary Note 2). The gene is cut at every exon start and end of
  every isoform into fragments. A read start site that covers the same set of fragments belongs to the same
  region. A[s, t] = (number of start sites of isoform t in region s) / (l_t - L + 1).
long_read_components: 3'-anchored long reads (model statement M3). A read from isoform t runs from a start
  position u to the 3' end of t. u = 0 (full length) is one component; u uniform on 1..l_t - min_len is the other.
  The class of a read is the set of isoforms that contain its path contiguously. The matrix for a full-length
  share f is f * B_full + (1 - f) * B_trunc.
"""
from bisect import bisect_right

import numpy as np


def _exon_len(iso):
    return sum(e - s for s, e in iso)


def short_region_matrix(isos, L):
    """Return (A, eff, region_keys). Every isoform must have length >= L (callers drop shorter ones)."""
    T = len(isos)
    bp = sorted({x for iso in isos for ex in iso for x in ex})
    idx = {x: i for i, x in enumerate(bp)}
    counts = {}
    eff = np.zeros(T)
    for t, iso in enumerate(isos):
        ids, lens = [], []
        for s, e in iso:
            for i in range(idx[s], idx[e]):
                ids.append(i)
                lens.append(bp[i + 1] - bp[i])
        c = [0]
        for ln in lens:
            c.append(c[-1] + ln)
        n = c[-1]
        eff[t] = n - L + 1
        if n < L:
            raise ValueError("isoform shorter than read length")
        top = n - L + 1
        pts = {0, top}
        for ci in c:
            for p in (ci, ci - L + 1):
                if 0 < p < top:
                    pts.add(p)
        pts = sorted(pts)
        for p0, p1 in zip(pts[:-1], pts[1:]):
            a = bisect_right(c, p0) - 1
            b = bisect_right(c, p0 + L - 1) - 1
            key = tuple(ids[a:b + 1])
            v = counts.get(key)
            if v is None:
                v = counts[key] = np.zeros(T)
            v[t] += p1 - p0
    keys = sorted(counts)
    A = np.array([counts[k] for k in keys]) / eff
    return A, eff, keys


def _suffix_match(isos, t, k, j_by_end):
    """For isoform t and exon index k of t: dict v -> start of the exon of v that carries the read start,
    for every isoform v (other than t) that contains the suffix path of t beginning inside exon k."""
    ex = isos[t]
    m = len(ex)
    out = {}
    last_s, last_e = ex[m - 1]
    for v, vex in enumerate(isos):
        if v == t:
            continue
        if k == m - 1:
            # read lies inside the last exon: v needs one exon covering [x, last_e)
            for js, je in vex:
                if je >= last_e and js < last_e:
                    out[v] = js
                    break
            continue
        j = j_by_end[v].get(ex[k][1])
        if j is None or j + (m - 1 - k) >= len(vex):
            continue
        ok = True
        for i in range(1, m - 1 - k):
            if vex[j + i] != ex[k + i]:
                ok = False
                break
        if not ok:
            continue
        ls, le = vex[j + m - 1 - k]
        if ls == last_s and le >= last_e:
            out[v] = vex[j][0]
    return out


def long_read_components(isos, min_len=100):
    """Return (B_full, B_trunc, keys): class-by-isoform matrices for the full-length and truncated components."""
    T = len(isos)
    j_by_end = [{e: j for j, (s, e) in enumerate(vex)} for vex in isos]
    full, trunc = {}, {}
    for t, ex in enumerate(isos):
        n = _exon_len(ex)
        nst = n - min_len  # number of truncated start positions 1..nst
        off = 0
        for k, (s, e) in enumerate(ex):
            ln = e - s
            m = _suffix_match(isos, t, k, j_by_end)
            thr = {}
            for v, vs in m.items():
                thr.setdefault(max(vs - s, 0), []).append(v)
            cuts = sorted(thr)
            # u index inside exon: 0..ln-1; a v with offset d>0 joins for u_in_exon >= d
            bounds = sorted(set([0, ln] + [c for c in cuts if 0 < c < ln]))
            for lo, hi in zip(bounds[:-1], bounds[1:]):
                members = {t} | {v for d, vs_ in thr.items() if d <= lo for v in vs_}
                key = tuple(sorted(members))
                if k == 0 and lo == 0:
                    full.setdefault(key, np.zeros(T))[t] += 1.0
                if nst >= 1:
                    # truncated positions u in [off + lo, off + hi) intersected with [1, nst]
                    a, b = max(off + lo, 1), min(off + hi - 1, nst)
                    if b >= a:
                        trunc.setdefault(key, np.zeros(T))[t] += (b - a + 1) / nst
            off += ln
        if nst < 1:  # no truncated positions: all mass is full length
            pass
    keys = sorted(set(full) | set(trunc))
    Bf = np.array([full.get(k, np.zeros(T)) for k in keys])
    Bt = np.array([trunc.get(k, np.zeros(T)) for k in keys])
    return Bf, Bt, keys


def long_read_matrix(isos, full_frac=0.5, min_len=100):
    Bf, Bt, keys = long_read_components(isos, min_len)
    for t, ex in enumerate(isos):
        if _exon_len(ex) - min_len < 1:  # no truncated positions for this isoform: mass goes to full length
            Bt[:, t] = Bf[:, t]
    B = full_frac * Bf + (1 - full_frac) * Bt
    return B, keys
