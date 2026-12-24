"""Calibration tables of nine GTEx tissues, and their use on every short-read sample of these tissues in release v8.

  python -m heldout.gtex_cohort --download     # after heldout.gtex --download; keeps the samples of the nine tissues
  python -m heldout.gtex_cohort --run          # -> results/heldout/gtex_calibration/*.tsv.gz, gtex_cohort.tsv, gtex_main_isoform.tsv.gz

Written after the test in heldout/gtex.py and without a criterion: these samples have no long reads, so nothing is scored.
The rule, its weight and the filters of the calibration samples are those of the test.
"""
import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import gtex as G  # noqa: E402
from voilr.calibrate import calibrated_usage, gene_start, learned_bias, usage  # noqa: E402

COHORT = os.path.join(G.WORK, "cohort_tpm.npy")
NAMES = os.path.join(G.WORK, "cohort_samples.tsv")
TABLES = os.path.join(G.OUT, "gtex_calibration")
SHARE = 0.9         # share of the samples that must agree before the main isoform of a gene counts as consistent


def fetch(i):
    r, p = G.manifest().loc[i], G.path(i)
    subprocess.run(["curl", "-sS", "--fail", "--retry", "8", "--retry-all-errors", "-C", "-", "-o", p, r.url], check=True)
    assert G.md5(p) == r.checksum and os.path.getsize(p) == int(r.size_bytes), i
    return p


def download():
    """TPM of all short-read samples of the nine tissues, one row per merged transcript."""
    tested = pd.read_csv(os.path.join(G.OUT, "gtex_samples.tsv"), sep="\t")
    tissues = sorted(tested[tested.role == "tissue"].tissue.unique())
    p = fetch("gtex_v8_sample_attributes")
    s = pd.read_csv(p, sep="\t", usecols=["SAMPID", "SMTSD", "SMAFRZE"], dtype=str, compression=None)
    os.remove(p)
    s = s[(s.SMAFRZE == "RNASEQ") & s.SMTSD.isin(tissues)]
    gene, group = G.make_models(G.path("gtex_gencode_v26_gtf"))
    p = fetch("gtex_v8_rsem_tpm")
    pipe = subprocess.Popen(f"zcat '{p}' | tail -n +3", shell=True, stdout=subprocess.PIPE)
    names = pipe.stdout.readline().decode().rstrip("\r\n").split("\t")
    where = {n: i for i, n in enumerate(names)}
    s = s[s.SAMPID.isin(where)].sort_values(["SMTSD", "SAMPID"])
    at = np.array([where[x] - 2 for x in s.SAMPID])
    x = np.zeros((len(gene), len(at)), np.float32)
    for line in pipe.stdout:
        t, _, values = line.split(b"\t", 2)
        t = t.decode()
        g = group.get(G.base(t))
        if g is not None and not t.endswith("_PAR_Y"):
            x[g] += np.fromstring(values, np.float32, sep="\t")[at]
    assert pipe.wait() == 0
    np.save(COHORT, x)
    s.rename(columns=dict(SAMPID="short", SMTSD="tissue"))[["tissue", "short"]].to_csv(NAMES, sep="\t", index=False)
    os.remove(p)
    print(s.groupby("SMTSD").size().to_string())


def write_table(d, group, by, tissue):
    """Mean usage of the calibration samples of a tissue by read type, for the covered genes."""
    short, long = d.short[by], d.long[by]
    n = np.isfinite(short).sum(0)
    keep = n > 0
    names = pd.Series(list(group)).groupby(np.array(list(group.values()))).agg(",".join)
    size = d.size
    t = pd.DataFrame(dict(gene=d.gene, transcript=names.reindex(range(len(d.gene))).values, short=np.nanmean(np.where(keep, short, 0), 0),
                          long=np.nanmean(np.where(keep, long, 0), 0), samples=n, bias=np.repeat(learned_bias(short, long, d.start), size)))[keep]
    os.makedirs(TABLES, exist_ok=True)
    t.to_csv(os.path.join(TABLES, tissue.replace(" - ", "_").replace(" ", "_").replace("(", "").replace(")", "") + ".tsv.gz"), sep="\t",
             index=False, float_format="%.4g", compression=dict(method="gzip", mtime=0))


def run():
    d = G.load()
    gene, group = G.make_models(G.path("gtex_gencode_v26_gtf"))
    x, s = np.load(COHORT, mmap_mode="r"), pd.read_csv(NAMES, sep="\t")
    rows, main = [], []
    for tissue in d.tissues:
        by = np.flatnonzero((d.s.tissue == tissue) & d.use)
        write_table(d, group, by, tissue)
        new = np.flatnonzero((s.tissue == tissue) & ~s.short.isin(d.s.short))
        covered = np.isfinite(d.short[by]).any(0)[d.start]
        top = np.zeros((2, len(new), len(d.start)), int)
        for j, i in enumerate(new):
            q = usage(x[:, i], d.start)
            u = calibrated_usage(q, d.short[by], d.long[by], d.start, G.CFG["weight"])
            top[0, j], top[1, j] = d.top(q), d.top(u)
        has = (top[0] >= 0) & covered
        changed = np.where(has, top[0] != top[1], False).sum(1) / has.sum(1)
        g = np.flatnonzero(has.sum(0) >= len(new) / 2)
        mode = np.zeros((2, len(g)), int)
        share = np.zeros((2, len(g)))
        for k in range(2):
            for m, c in enumerate(g):
                v, n = np.unique(top[k, has[:, c], c], return_counts=True)
                mode[k, m], share[k, m] = v[n.argmax()], n.max() / n.sum()
        renamed = (share >= SHARE).all(0) & (mode[0] != mode[1])
        rows.append(dict(tissue=tissue, calibration_samples=len(by), samples=len(new), genes_covered=int(covered.sum()), genes=has.sum(1).mean(),
                         main_isoform_changed=changed.mean(), changed_min=changed.min(), changed_max=changed.max(), genes_in_half_of_samples=len(g),
                         consistent_short=int((share[0] >= SHARE).sum()), consistent_calibrated=int((share[1] >= SHARE).sum()),
                         consistently_renamed=int(renamed.sum())))
        name = pd.Series(list(group)).groupby(np.array(list(group.values()))).agg(",".join)
        main.append(pd.DataFrame(dict(tissue=tissue, gene=gene[d.start[g]], short_main=name[mode[0]].values, short_share=share[0],
                                      calibrated_main=name[mode[1]].values, calibrated_share=share[1]))[mode[0] != mode[1]])
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(G.OUT, "gtex_cohort.tsv"), sep="\t", index=False, float_format="%.6g")
    pd.concat(main).to_csv(os.path.join(G.OUT, "gtex_main_isoform.tsv.gz"), sep="\t", index=False, float_format="%.3f",
                           compression=dict(method="gzip", mtime=0))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--download", action="store_true")
    p.add_argument("--run", action="store_true")
    a = p.parse_args()
    if a.download:
        download()
    if a.run:
        run()
