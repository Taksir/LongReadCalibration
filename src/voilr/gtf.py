"""GTF parser. Keeps exon lines only.

Coordinates are returned half-open [start, end) and in transcript orientation: for a minus-strand gene every
coordinate c is mapped to -c, so exons ascend along the transcript from the 5' end to the 3' end on both strands.
"""
import gzip
import re
from collections import OrderedDict

_ATTR = re.compile(r'(\w+) "([^"]*)"')


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_gtf_exons(path, min_isoforms=1):
    """Return OrderedDict gene_id -> dict(name, chrom, strand, biotype, isoforms={tid: [(s, e), ...]}).

    Genes with fewer than `min_isoforms` transcripts that have exons are left out."""
    genes = OrderedDict()
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            a = dict(_ATTR.findall(f[8]))
            gid, tid = a.get("gene_id"), a.get("transcript_id")
            if gid is None or tid is None:
                continue
            g = genes.get(gid)
            if g is None:
                g = genes[gid] = dict(name=a.get("gene_name", ""), chrom=f[0], strand=f[6],
                                      biotype=a.get("gene_type", a.get("gene_biotype", "")), isoforms={})
            s, e = int(f[3]) - 1, int(f[4])
            if f[6] == "-":
                s, e = -e, -s
            g["isoforms"].setdefault(tid, []).append((s, e))
    for gid in list(genes):
        iso = genes[gid]["isoforms"]
        for tid in iso:
            iso[tid] = sorted(iso[tid])
        if len(iso) < min_isoforms:
            del genes[gid]
    return genes
