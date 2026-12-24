"""Small exact gene model for the theory checks.

Toy genes only. This is not the ranking pipeline of `src/voilr/pipeline.py`. It builds, for a gene given as exon lists:
  - the short-read region-by-isoform matrix A (miniQuant style: start sites grouped by the combination of
    fragments they cover; A[s, t] = (#starts of isoform t in region s) / l~_t),
  - the short-read compatibility-class matrix (start sites grouped by the set of compatible isoforms),
  - a truncation-aware long-read class matrix Bmat (3'-anchored reads; class = set of compatible isoforms),
  - Fisher information matrices in tangent coordinates of the simplex, for theta (molecule usage).
All matrices have columns that sum to 1.
"""
import numpy as np
from itertools import groupby


def tangent_basis(T):
    """Orthonormal basis U (T x T-1) of {v : 1^T v = 0}."""
    M = np.eye(T) - np.ones((T, T)) / T
    u, s, _ = np.linalg.svd(M)
    return u[:, : T - 1]


def transcript_coords(exons):
    """Genomic coordinate of each transcript position. exons: list of (start, end), end exclusive, sorted."""
    return np.concatenate([np.arange(a, b) for a, b in exons])


def fragments(isoforms):
    """Breakpoints at all exon starts and ends of all isoforms."""
    bp = sorted({x for iso in isoforms for (a, b) in iso for x in (a, b)})
    return bp


def _frag_ids(coords, bp):
    return np.searchsorted(bp, coords, side="right") - 1


def _window_key(coords):
    """Exact genomic path of a window: tuple of (block start, block end) runs."""
    runs = []
    start = coords[0]
    prev = coords[0]
    for c in coords[1:]:
        if c != prev + 1:
            runs.append((int(start), int(prev) + 1))
            start = c
        prev = c
    runs.append((int(start), int(prev) + 1))
    return tuple(runs)


def _contains(coords_t, key):
    """Does transcript (genomic coords array) contain the path `key` contiguously?"""
    first = key[0][0]
    idx = np.where(coords_t == first)[0]
    if len(idx) == 0:
        return False
    i = idx[0]
    length = sum(b - a for a, b in key)
    if i + length > len(coords_t):
        return False
    return _window_key(coords_t[i : i + length]) == key


def short_read_matrices(isoforms, L):
    """Return (A_regions, A_classes, region_keys, class_keys, eff_len).

    A_regions: miniQuant-style regions (fragment combination). A_classes: compatibility classes."""
    T = len(isoforms)
    coords = [transcript_coords(e) for e in isoforms]
    bp = fragments(isoforms)
    eff = np.array([len(c) - L + 1 for c in coords], dtype=float)
    reg_counts = {}
    cls_counts = {}
    for t, c in enumerate(coords):
        fid = _frag_ids(c, bp)
        for i in range(len(c) - L + 1):
            w = c[i : i + L]
            key = _window_key(w)
            # region: fragment combination plus exact path (paths that differ are different regions)
            rkey = (tuple(sorted(set(fid[i : i + L].tolist()))), key)
            comp = tuple(u for u in range(T) if _contains(coords[u], key))
            reg_counts.setdefault(rkey, np.zeros(T))[t] += 1
            cls_counts.setdefault(comp, np.zeros(T))[t] += 1
    # merge region keys by fragment combination only (miniQuant definition)
    reg2 = {}
    for (fc, key), v in reg_counts.items():
        reg2.setdefault(fc, np.zeros(T))
        reg2[fc] += v
    rkeys = sorted(reg2)
    A = np.array([reg2[k] for k in rkeys]) / eff
    ckeys = sorted(cls_counts)
    C = np.array([cls_counts[k] for k in ckeys]) / eff
    return A, C, rkeys, ckeys, eff


def long_read_matrix(isoforms, full_frac=0.5, min_len=100):
    """3'-anchored long reads. With prob full_frac the read is full length; otherwise its start is uniform on
    positions 1..len-min_len. Class = set of isoforms that contain the read path contiguously."""
    T = len(isoforms)
    coords = [transcript_coords(e) for e in isoforms]
    counts = {}
    for t, c in enumerate(coords):
        n = len(c)
        starts = list(range(1, n - min_len + 1))
        probs = [full_frac] + [(1 - full_frac) / len(starts)] * len(starts)
        for u, pr in zip([0] + starts, probs):
            key = _window_key(c[u:])
            comp = tuple(v for v in range(T) if _contains(coords[v], key))
            counts.setdefault(comp, np.zeros(T))[t] += pr
    keys = sorted(counts)
    return np.array([counts[k] for k in keys]), keys


def phi_from_theta(theta, eff):
    x = theta * eff
    return x / x.sum()


def dphi_dtheta(theta, eff):
    """Jacobian of phi(theta) = D theta / (l~^T theta), as a T x T matrix."""
    D = np.diag(eff)
    Lbar = eff @ theta
    phi = phi_from_theta(theta, eff)
    return (np.eye(len(theta)) - np.outer(phi, np.ones(len(theta)))) @ D / Lbar


def fisher_linear(M, x, U):
    """Per-read Fisher information, tangent coordinates, for class probs p = M x (x on simplex)."""
    p = M @ x
    G = M @ U
    keep = p > 0
    return G[keep].T @ (G[keep] / p[keep, None])


def fisher_short_theta(A, theta, eff, U):
    """Per-read short-read Fisher information in theta-tangent coordinates."""
    phi = phi_from_theta(theta, eff)
    p = A @ phi
    G = A @ dphi_dtheta(theta, eff) @ U
    keep = p > 0
    return G[keep].T @ (G[keep] / p[keep, None])


def kvalue(A, tol=1e-10):
    s = np.linalg.svd(A, compute_uv=False)
    s = s[s > tol * s[0]]
    return s[0] / s[-1]


def k_tangent(A, tol=1e-10):
    U = tangent_basis(A.shape[1])
    s = np.linalg.svd(A @ U, compute_uv=False)
    s = s[s > tol * s[0]]
    return s[0] / s[-1]


def risk(J, W):
    return float(np.trace(W @ np.linalg.inv(J)))


def voi_derivative(J, IL, W):
    Ji = np.linalg.inv(J)
    return float(np.trace(W @ Ji @ IL @ Ji))


def voi_one_read(J, Bmat, x, U, W):
    """Expected one-read decrement under the Gaussian working model (Sherman-Morrison), linear long-read model."""
    p = Bmat @ x
    G = Bmat @ U
    Ji = np.linalg.inv(J)
    M = Ji @ W @ Ji
    tot = 0.0
    for c in range(len(p)):
        if p[c] <= 0:
            continue
        h = G[c] / p[c]
        tot += p[c] * (h @ M @ h) / (1 + h @ Ji @ h)
    return tot
