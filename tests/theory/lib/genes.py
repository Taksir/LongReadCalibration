"""Gene structures for the theory check (independent of the theory).

A gene is a dict {"id": str, "isoforms": [[(start, end), ...], ...]}.
Exons are half-open intervals in 5'->3' transcript orientation: coordinates increase
along the transcript, so for a minus-strand gene the genomic coordinates are negated.
"""
from __future__ import annotations

import gzip
import hashlib
import os
import re
import subprocess

import numpy as np

GENCODE_URL = ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/"
               "gencode.v50.annotation.gtf.gz")
GENCODE_MD5 = "2d273848c6068682fabea72fae4896a9"  # data_manifest.tsv, row gencode_v50_gtf
DATA_DIR = os.environ.get("VOI_DATA_DIR", "/tmp/voi_data")


def iso_length(iso):
    return sum(e - s for s, e in iso)


# ---------------------------------------------------------------- random structures
def random_gene(rng: np.random.Generator, n_iso: int | None = None, gid: str = "rand"):
    """Random gene with 2..12 isoforms from a master exon chain.

    Events: skipped exons, alternative first/last exons (alt 5'/3' ends), retained introns,
    alternative 5'/3' splice sites. Isoforms are distinct and at least 300 nt long.
    """
    if n_iso is None:
        n_iso = int(rng.integers(2, 13))
    for _attempt in range(200):
        n_ex = int(rng.integers(max(3, n_iso // 2 + 2), 11))
        lens = np.clip(rng.lognormal(np.log(150), 0.6, n_ex), 40, 1500).astype(int)
        gaps = rng.integers(150, 3000, n_ex - 1)
        starts = [0]
        for i in range(n_ex - 1):
            starts.append(starts[-1] + int(lens[i]) + int(gaps[i]))
        master = [(starts[i], starts[i] + int(lens[i])) for i in range(n_ex)]
        alt_first = (master[0][0] - 300 - int(rng.integers(60, 400)), master[0][0] - 300)
        alt_last = (master[-1][1] + 300, master[-1][1] + 300 + int(rng.integers(60, 600)))
        isos, seen = [], set()
        for _ in range(60 * n_iso):
            if len(isos) == n_iso:
                break
            exons = [list(e) for e in master]
            first = alt_first if rng.random() < 0.25 else None
            last = alt_last if rng.random() < 0.25 else None
            keep = [True] + [bool(rng.random() < 0.7) for _ in range(n_ex - 2)] + [True]
            ex = [exons[i] for i in range(n_ex) if keep[i]]
            # alternative splice sites on internal exons
            for e in ex[1:-1]:
                if rng.random() < 0.15:
                    d = int(rng.integers(15, max(16, (e[1] - e[0]) // 2)))
                    if rng.random() < 0.5:
                        e[0] += d
                    else:
                        e[1] -= d
            # retained introns: merge consecutive kept exons
            merged = [ex[0]]
            for e in ex[1:]:
                if rng.random() < 0.08:
                    merged[-1] = [merged[-1][0], e[1]]
                else:
                    merged.append(e)
            if first is not None:
                merged[0] = list(first)
            if last is not None:
                merged[-1] = list(last)
            iso = tuple((int(s), int(e)) for s, e in merged)
            if iso in seen or iso_length(iso) < 300:
                continue
            seen.add(iso)
            isos.append(list(iso))
        if len(isos) >= 2 and (n_iso is None or len(isos) == n_iso or _attempt > 150):
            return {"id": gid, "isoforms": isos}
    raise RuntimeError("could not build a random gene")


def random_genes(n: int, seed: int):
    rng = np.random.default_rng(seed)
    return [random_gene(rng, gid=f"rand{seed}_{i}") for i in range(n)]


# ---------------------------------------------------------------- GENCODE v50
def fetch_gencode(path: str | None = None) -> str:
    """Download GENCODE v50 (not committed) and verify the md5 from data_manifest.tsv."""
    os.makedirs(DATA_DIR, exist_ok=True)
    path = path or os.path.join(DATA_DIR, "gencode.v50.annotation.gtf.gz")
    if not os.path.exists(path):
        # urllib downloads can be cut off on some networks; curl with retries works
        subprocess.run(["curl", "-sS", "-L", "--retry", "4", "--retry-all-errors", "-o", path + ".part", GENCODE_URL], check=True)
        os.replace(path + ".part", path)
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    if h.hexdigest() != GENCODE_MD5:
        raise RuntimeError(f"md5 mismatch for {path}: {h.hexdigest()} != {GENCODE_MD5}")
    return path


_attr = re.compile(r'(\w+) "([^"]*)"')


def parse_gencode(path: str, gene_type: str = "protein_coding"):
    """Return {gene_id: {"strand": +/-, "chr": str, "tx": {tid: [(s,e),...]}}} for exon lines."""
    genes: dict = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "exon":
                continue
            a = dict(_attr.findall(f[8]))
            if a.get("gene_type") != gene_type:
                continue
            g = genes.setdefault(a["gene_id"], {"strand": f[6], "chr": f[0], "tx": {}})
            g["tx"].setdefault(a["transcript_id"], []).append((int(f[3]) - 1, int(f[4])))
    return genes


def to_gene(gid, g, min_len=250, max_len=15000):
    """5'->3' coordinates; drops duplicate isoforms and isoforms outside [min_len, max_len]."""
    isos, seen = [], set()
    for tid in sorted(g["tx"]):
        ex = sorted(g["tx"][tid])
        if g["strand"] == "-":
            ex = sorted((-e, -s) for s, e in ex)
        iso = tuple(ex)
        L = iso_length(iso)
        if iso in seen or L < min_len or L > max_len:
            continue
        seen.add(iso)
        isos.append(list(iso))
    return {"id": gid, "isoforms": isos}


STRATA = [(2, 2), (3, 3), (4, 4), (5, 6), (7, 9), (10, 12), (13, 20)]


def real_sample(n_total: int = 300, seed: int = 20261210, path: str | None = None):
    """Stratified sample of multi-isoform protein-coding GENCODE v50 genes by isoform count."""
    path = fetch_gencode(path)
    genes = parse_gencode(path)
    cand = {k: [] for k in range(len(STRATA))}
    for gid in sorted(genes):
        g = to_gene(gid, genes[gid])
        T = len(g["isoforms"])
        for k, (lo, hi) in enumerate(STRATA):
            if lo <= T <= hi:
                cand[k].append(g)
    rng = np.random.default_rng(seed)
    per = n_total // len(STRATA)
    out = []
    for k in range(len(STRATA)):
        idx = rng.permutation(len(cand[k]))[:per]
        out += [cand[k][i] for i in sorted(idx)]
    return out
