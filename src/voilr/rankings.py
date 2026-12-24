"""Genome-wide ranking driver. Sharded, restartable: a finished shard is skipped on restart.

  python -m voilr.rankings run --annotation GTF --cache PKL --work DIR [--expr TSV --sample RUN]
"""
import argparse
import gzip
import os
import pickle
import random
import sys
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import pandas as pd  # noqa: E402

from .gtf import read_gtf_exons  # noqa: E402
from .pipeline import compute_gene  # noqa: E402

SHARD = 150


def _work(args):
    path, items = args
    if os.path.exists(path):
        return path
    rows = []
    for gid, meta, tids, isos, expr in items:
        r = compute_gene(gid, tids, isos, expr)
        r.update(meta)
        rows.append(r)
    tmp = path + ".tmp"
    with open(tmp, "wb") as f:
        pickle.dump(rows, f)
    os.replace(tmp, path)
    return path


def load_expr(path, sample):
    """tx_name, gene_name, estimates, runname, ntotal, cellLine -> {tx: count} for one run (version suffix removed)."""
    d = {}
    df = pd.read_csv(path, usecols=["tx_name", "estimates", "runname"])
    df = df[df.runname == sample]
    for tx, c in zip(df.tx_name.values, df.estimates.values):
        d[str(tx).split(".")[0]] = float(c)
    return d


def run(a):
    os.makedirs(a.work, exist_ok=True)
    if a.cache and os.path.exists(a.cache):
        genes = pickle.load(open(a.cache, "rb"))
    else:
        genes = read_gtf_exons(a.annotation)
        if a.cache:
            pickle.dump(genes, open(a.cache, "wb"))
    expr = load_expr(a.expr, a.sample) if a.expr else None
    items = []
    for gid, g in genes.items():
        if len(g["isoforms"]) < 2:
            continue
        tids = list(g["isoforms"])
        isos = [g["isoforms"][t] for t in tids]
        e = None
        if expr is not None:
            e = {t: expr.get(t.split(".")[0], 0.0) for t in tids}
        meta = dict(gene_name=g["name"], chrom=g["chrom"], strand=g["strand"], biotype=g["biotype"])
        items.append((gid, meta, tids, isos, e))
    random.Random(1).shuffle(items)
    jobs = [(os.path.join(a.work, f"shard_{i // SHARD:04d}.pkl"), items[i:i + SHARD]) for i in range(0, len(items), SHARD)]
    print(f"{len(items)} genes, {len(jobs)} shards", flush=True)
    with Pool(a.workers) as p:
        for k, path in enumerate(p.imap_unordered(_work, jobs)):
            print(k + 1, "/", len(jobs), path, flush=True)


def collect(a):
    rows = []
    for fn in sorted(os.listdir(a.work)):
        if fn.startswith("shard_") and fn.endswith(".pkl"):
            rows += pickle.load(open(os.path.join(a.work, fn), "rb"))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--annotation")
    r.add_argument("--cache")
    r.add_argument("--work", required=True)
    r.add_argument("--expr")
    r.add_argument("--sample")
    r.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(argv)
    if a.cmd == "run":
        run(a)


if __name__ == "__main__":
    main()
