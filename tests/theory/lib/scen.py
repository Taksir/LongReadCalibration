"""Cached class matrices for the gene sets and the abundance / depth scenarios."""
from __future__ import annotations

import os
import pickle

import numpy as np

from . import classes, genes, realsample

CACHE_DIR = os.path.join(genes.DATA_DIR, "cache")

SETTINGS = {
    # name: kwargs for (short_matrix, long_matrix)
    "default": dict(short=dict(r=100, paired=True), long=dict(phi=0.5, trunc="uniform")),
    "single_end": dict(short=dict(r=50, paired=False), long=dict(phi=0.5, trunc="uniform")),
    "phi0.1": dict(short=dict(r=100, paired=True), long=dict(phi=0.1, trunc="exp")),
    "phi0.9": dict(short=dict(r=100, paired=True), long=dict(phi=0.9, trunc="uniform")),
}


def gene_set(kind: str):
    if kind == "random":
        return genes.random_genes(80, seed=1)
    if kind == "real":
        return realsample.load()
    raise ValueError(kind)


def matrices(kind: str, setting: str = "default"):
    """List of dicts with A_S, A_L, lengths for every gene in the set (cached on disk)."""
    os.makedirs(CACHE_DIR, exist_ok=True)
    path = os.path.join(CACHE_DIR, f"{kind}_{setting}.pkl")
    if os.path.exists(path):
        with open(path, "rb") as fh:
            return pickle.load(fh)
    cfg = SETTINGS[setting]
    out = []
    for g in gene_set(kind):
        iso = g["isoforms"]
        out.append(dict(
            id=g["id"], T=len(iso), lengths=np.array([genes.iso_length(i) for i in iso]),
            A_S=classes.short_matrix(iso, **cfg["short"]), A_L=classes.long_matrix(iso, **cfg["long"]),
        ))
    with open(path, "wb") as fh:
        pickle.dump(out, fh)
    return out


def theta_profile(T: int, kind: str, rng: np.random.Generator):
    """Fragment-origin fractions: flat, skewed (geometric 0.5^rank, random order), near_zero
    (flat with one isoform at relative 1e-3)."""
    if kind == "flat":
        th = np.ones(T)
    elif kind == "skewed":
        th = 0.5 ** rng.permutation(T).astype(float)
    elif kind == "near_zero":
        th = np.ones(T)
        th[rng.integers(T)] = 1e-3
    else:
        raise ValueError(kind)
    return th / th.sum()


PROFILES = ["flat", "skewed", "near_zero"]
DEPTHS = [10, 100, 1000, 10000, 100000]
