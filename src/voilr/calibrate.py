"""Calibrate short-read isoform usage with samples of the same study that have both read types, and choose long-read panels.

  python -m voilr.calibrate --short short.tsv --long long.tsv --out usage.tsv [--panel panel.tsv --reads 5000 --genes 500]
  python -m voilr.calibrate --short short.tsv --means results/heldout/gtex_calibration/Lung.tsv.gz --out usage.tsv

Both inputs are tab-separated tables with the columns gene and transcript and one column per sample: TPM in the short-read
table and read counts in the long-read table. Samples in both tables are the calibration samples. Every other sample of
the short-read table gets a calibrated usage per transcript in --out. With --panel, the genes of a targeted long-read run
are listed for each of these samples. Transcripts that one table lacks are dropped, and a gene without short reads in a
sample has no usage there.

Calibrated usage is the mean long-read usage of the calibration samples plus half of the difference between the
short-read usage of the new sample and the mean short-read usage of the calibration samples. Negative values are set to
zero and each gene is scaled to sum to one. A gene that no calibration sample covers keeps its short-read usage.
Calibration samples must come from the same study, with the same library protocols and quantification tools.

With --means, a table made in advance replaces the calibration samples: columns gene, transcript, short, long (mean usage by read
type) and bias. Transcripts with identical exons share a row, with their names separated by commas, and versions of names are
ignored. Every sample of the short-read table is then calibrated.
"""
import argparse

import numpy as np
import pandas as pd

from voilr.bias import bias_value, capacity_panel

WEIGHT = 0.5
KAPPA = 10          # weight of the short-read usage in the panel search, in long reads


def gene_start(gene):
    """Index of the first transcript of each gene. The rows of a gene must be adjacent."""
    codes = pd.factorize(np.asarray(gene))[0]
    start = np.flatnonzero(np.r_[True, codes[1:] != codes[:-1]])
    if len(start) != codes.max() + 1:
        raise ValueError("rows of a gene are not adjacent")
    return start


def per_transcript(x, start, length):
    """Gene values repeated for each transcript."""
    return np.repeat(x, np.diff(np.r_[start, length]))


def usage(x, start, least=0.0):
    """Share of each transcript in its gene; nan for genes whose total is zero or below `least`."""
    total = per_transcript(np.add.reduceat(np.asarray(x, float), start), start, len(x))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((total > 0) & (total >= least), x / total, np.nan)


def calibrated_usage(q, short, long, start, w=WEIGHT):
    """Calibrated usage of a sample with short-read usage q.

    short, long: usage of the calibration samples by read type (samples x transcripts), nan where a gene is not covered.
    w = 0 copies the calibration samples, w = 1 adds their mean long-minus-short difference to q.
    """
    ok = np.isfinite(short) & np.isfinite(long)
    n = ok.sum(0)
    m, s = (np.divide(np.where(ok, x, 0.0).sum(0), n, out=np.zeros(len(n)), where=n > 0) for x in (long, short))
    u = np.where(n > 0, np.maximum(m + w * (q - s), 0.0), q)
    total = per_transcript(np.add.reduceat(u, start), start, len(u))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(total > 0, u / total, q)


def learned_bias(short, long, start):
    """Mean squared distance between short-read and long-read usage per gene; nan for genes that no sample covers."""
    d = np.add.reduceat((np.asarray(short) - np.asarray(long)) ** 2, start, axis=1)
    n = np.isfinite(d).sum(0)
    return np.divide(np.nansum(d, 0), n, out=np.full(len(n), np.nan), where=n > 0)


def panel(q, abundance, bias, start, reads, genes):
    """Genes (indices) whose long reads are expected to lower the usage error most, for `reads` on-target reads."""
    v = 1 - np.add.reduceat(q ** 2, start)
    ok = np.flatnonzero(np.isfinite(bias) & np.isfinite(v) & (abundance > 0))
    S = capacity_panel(lambda n: bias_value(n, bias[ok], v[ok], KAPPA), abundance[ok], reads, min(genes, len(ok)))
    return ok[S]


def read_tables(short, long):
    a, b = (pd.read_csv(p, sep="\t", index_col=["gene", "transcript"]).sort_index() for p in (short, long))
    both = a.index.intersection(b.index)
    a, b = a.loc[both], b.loc[both]
    size = a.groupby(level=0).transform("size")
    return a[size > 1], b[size > 1]


def read_means(short, means):
    """Short-read table summed over the rows of a table of calibration means, and this table."""
    m, a = pd.read_csv(means, sep="\t"), pd.read_csv(short, sep="\t").drop(columns="gene").set_index("transcript")
    names = m.transcript.str.split(",").explode()
    row = a.index.str.split(".").str[0].map(pd.Series(names.index, index=names.str.split(".").str[0]))
    a = a[row.notna()].groupby(row[row.notna()].astype(int)).sum().reindex(range(len(m)), fill_value=0.0)
    return a.set_axis(pd.MultiIndex.from_frame(m[["gene", "transcript"]])), m


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--short", required=True)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--long")
    source.add_argument("--means")
    p.add_argument("--out", required=True)
    p.add_argument("--weight", type=float, default=WEIGHT)
    p.add_argument("--min-long", type=float, default=100, help="long reads that a gene needs in a calibration sample")
    p.add_argument("--panel")
    p.add_argument("--reads", type=float, default=5000, help="on-target long reads of the panel run")
    p.add_argument("--genes", type=int, default=500, help="largest number of panel genes")
    a = p.parse_args(argv)
    if a.means:
        tpm, means = read_means(a.short, a.means)
        new, gene = list(tpm), tpm.index.get_level_values(0)
        start = gene_start(gene)
        short, long, bias = means.short.values[None], means.long.values[None], means.bias.values[start]
    else:
        tpm, counts = read_tables(a.short, a.long)
        cal, new = [s for s in tpm if s in counts], [s for s in tpm if s not in counts]
        if not cal or not new:
            p.error("need at least one sample in both tables and one sample in the short-read table only")
        gene = tpm.index.get_level_values(0)
        start = gene_start(gene)
        short = np.array([usage(tpm[s].values, start) for s in cal])
        long = np.array([usage(counts[s].values, start, a.min_long) for s in cal])
        bias = learned_bias(short, long, start)
    q = {s: usage(tpm[s].values, start) for s in new}
    out = pd.DataFrame({s: calibrated_usage(q[s], short, long, start, a.weight) for s in new}, index=tpm.index)
    out.to_csv(a.out, sep="\t", float_format="%.6g")
    if a.panel:
        rows = []
        for s in new:
            abundance = np.add.reduceat(tpm[s].values.astype(float), start)
            S = panel(q[s], abundance, bias, start, a.reads, a.genes)
            depth = a.reads * abundance[S] / abundance[S].sum()
            rows += [(s, gene[start[g]], bias[g], d) for g, d in zip(S, depth)]
        pd.DataFrame(rows, columns=["sample", "gene", "bias", "expected_reads"]).to_csv(a.panel, sep="\t", index=False,
                                                                                       float_format="%.6g")


if __name__ == "__main__":
    main()
