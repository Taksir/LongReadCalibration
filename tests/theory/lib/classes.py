"""Class matrices A_S (short reads) and A_L (long reads, 5' truncation).

Model choices (ours)
-----------------------------------------------------------------------------
* Parameter: theta = fraction of *fragments* that come from each isoform (read-origin
  fractions, sum 1). Then the class probabilities are linear: p = A theta.
  (Molecule usage pi is theta_t ~ pi_t * length_t / normaliser; see `usage_to_theta`.)
* Elementary segments: the partition of the gene into intervals between all exon
  boundaries that lie inside at least one exon. An isoform is a path of segments.
* A read is observed only through the ordered tuple of elementary segments it touches
  (partial coverage of the end segments counts as touching). This coarsening is a
  legitimate multinomial class model; A is exact for it.
* Short reads, paired-end: fragment length f ~ truncated normal, support [r, f_max],
  restricted to f <= L_t per isoform (renormalised); start uniform over L_t - f + 1 positions.
  Mates are windows of r bases at both ends. Class = (signature of left mate, signature of
  right mate). Single-end option: class = signature of one r-window.
* Long reads (cDNA, 3'-anchored): the read covers the transcript from the 3' end back to
  position u. With probability phi it is full length (u = 0); otherwise u is uniform on
  [1, L_t - lmin] ('uniform') or the covered length is exponential ('exp'). Class = tuple
  of elementary segments from the one containing u to the 3' end.
* Isoforms shorter than r (short) or lmin (long) get a zero short-read column / a full-length-only
  long-read column. Such zero columns are reported by `rank_info`.
"""
from __future__ import annotations

import numpy as np


def _segments(isoforms):
    bnd = sorted({x for iso in isoforms for e in iso for x in e})
    segs = []
    for a, b in zip(bnd[:-1], bnd[1:]):
        if any(s <= a and b <= e for iso in isoforms for s, e in iso):
            segs.append((a, b))
    return segs


def _iso_paths(isoforms):
    """For each isoform: path (tuple of segment ids), pidx array (path index at every transcript position)."""
    segs = _segments(isoforms)
    sid = {a: i for i, (a, _) in enumerate(segs)}
    out = []
    for iso in isoforms:
        path, lens = [], []
        for s, e in iso:
            for i, (a, b) in enumerate(segs):
                if s <= a and b <= e:
                    path.append(i)
                    lens.append(b - a)
        pidx = np.repeat(np.arange(len(path)), lens)
        out.append((tuple(path), pidx))
    return out


def frag_pmf(f_mean=250.0, f_sd=50.0, r=100, f_max=600):
    f = np.arange(r, f_max + 1)
    p = np.exp(-0.5 * ((f - f_mean) / f_sd) ** 2)
    return f, p / p.sum()


def short_matrix(isoforms, r=100, paired=True, f_mean=250.0, f_sd=50.0, f_max=600):
    """Return A_S (n_classes x T) and class labels."""
    paths = _iso_paths(isoforms)
    T = len(isoforms)
    sig_id: dict = {}
    sig_arrays = []
    for path, pidx in paths:
        L = len(pidx)
        if L < r:
            sig_arrays.append(None)
            continue
        a = pidx[: L - r + 1]
        b = pidx[r - 1:]
        pairs, inv = np.unique(np.stack([a, b], 1), axis=0, return_inverse=True)
        ids = np.empty(len(pairs), dtype=np.int64)
        for k, (aa, bb) in enumerate(pairs):
            key = path[aa: bb + 1]
            ids[k] = sig_id.setdefault(key, len(sig_id))
        sig_arrays.append(ids[inv.reshape(-1)])
    NS = len(sig_id)
    cols = []
    f_all, pf_all = frag_pmf(f_mean, f_sd, r, f_max)
    for t in range(T):
        sig = sig_arrays[t]
        if sig is None:
            cols.append(({}, 0.0))
            continue
        L = len(sig) + r - 1
        if not paired:
            keys = sig
            w = np.full(len(sig), 1.0 / len(sig))
        else:
            fs = f_all[f_all <= L]
            pf = pf_all[: len(fs)]
            pf = pf / pf.sum()
            ks, ws = [], []
            for f, p in zip(fs, pf):
                n = L - f + 1
                ks.append(sig[:n].astype(np.int64) * NS + sig[f - r: f - r + n])
                ws.append(np.full(n, p / n))
            keys, w = np.concatenate(ks), np.concatenate(ws)
        u, inv = np.unique(keys, return_inverse=True)
        col = np.bincount(inv.reshape(-1), weights=w)
        cols.append((dict(zip(u.tolist(), col.tolist())), 1.0))
    all_keys = sorted({k for c, _ in cols for k in c})
    kidx = {k: i for i, k in enumerate(all_keys)}
    A = np.zeros((len(all_keys), T))
    for t, (c, _) in enumerate(cols):
        for k, v in c.items():
            A[kidx[k], t] = v
    return A


def long_matrix(isoforms, phi=0.5, trunc="uniform", lmin=200, exp_mean=1500.0):
    """Return A_L (n_classes x T) for 3'-anchored reads with 5' truncation."""
    paths = _iso_paths(isoforms)
    T = len(isoforms)
    sig_id: dict = {}
    cols = []
    for path, pidx in paths:
        L = len(pidx)
        lm = min(lmin, L - 1)
        us = np.arange(0, L - lm + 1)  # u = 0 full length
        q = np.zeros(len(us))
        if len(us) > 1:
            if trunc == "uniform":
                q[1:] = 1.0 / (len(us) - 1)
            elif trunc == "exp":
                cov = L - us[1:]
                q[1:] = np.exp(-cov / exp_mean)
                q[1:] /= q[1:].sum()
            else:
                raise ValueError(trunc)
            w = (1 - phi) * q
            w[0] = phi
        else:
            w = np.array([1.0])
        a_idx = pidx[us]
        col: dict = {}
        for a in np.unique(a_idx):
            key = path[a:]
            k = sig_id.setdefault(key, len(sig_id))
            col[k] = col.get(k, 0.0) + float(w[a_idx == a].sum())
        cols.append(col)
    A = np.zeros((len(sig_id), T))
    for t, c in enumerate(cols):
        for k, v in c.items():
            A[k, t] = v
    return A


def usage_to_theta(pi, lengths):
    """Molecule usage pi -> fragment-origin fractions theta ~ pi * length."""
    w = np.asarray(pi) * np.asarray(lengths, float)
    return w / w.sum()


def theta_to_usage(theta, lengths):
    w = np.asarray(theta) / np.asarray(lengths, float)
    return w / w.sum()
