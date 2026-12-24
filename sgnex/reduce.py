"""Reduce one transcriptome BAM to per-gene class counts. Restartable: finished outputs are skipped.

  python -m sgnex.reduce long  --bam B --models M.pkl --sample S --out DIR [--tau5 25 --tau3 50 --min-aln-frac 0.5]
  python -m sgnex.reduce short --bam B --models M.pkl --sample S --out DIR

Long reads (ONT, primary alignments to Ensembl 91 transcripts, minimap2 -ax map-ont):
  keep a read if its transcript is in a kept gene, its alignment covers >= min_len bases of the transcript, at least
  min_aln_frac of the read bases are aligned, and the alignment ends within tau3 bases of the transcript 3' end
  (the 3'-anchored model of the class matrices of the rankings). A read that starts within tau5 bases of the 5' end is
  full length (u = 0); otherwise u is its first aligned transcript coordinate and must be <= n - min_len.
  The class is the isoform set of `models.long_start_keys`.
Short reads (Illumina, STAR transcriptome BAM): first mates (R1) of the primary alignment only, window
  [p, p + L) with p the leftmost aligned coordinate, class = tuple of fragment ids (`models.short_window_key`).
Output: SAMPLE.long.tsv.gz (gene_id, key, full, n) or SAMPLE.short.tsv.gz (gene_id, key, n);
  SAMPLE.tx.tsv.gz per transcript counts (also spike-in contigs); SAMPLE.stats.json drop reasons.
"""
import argparse
import gzip
import json
import os
import pickle
import re
import sys
import time
from collections import Counter
from multiprocessing import Pool

import numpy as np
import pysam

_M = None
SPIKE = re.compile(r"^(R[12]_|SIRV|ERCC|DQ|EF)")


def _load(path):
    global _M
    if _M is None:
        _M = pickle.load(open(path, "rb"))
    return _M


def _long_chunk(args):
    bam, models_pkl, contigs, tau5, tau3, min_frac, min_len = args
    M = _load(models_pkl)
    models, tx = M["models"], M["tx"]
    st = Counter()
    cls = Counter()      # (gene idx, key idx, full) -> n
    txc = {}             # contig -> [n_primary, n_3c, n_full]
    pos_hist = np.zeros(10, dtype=np.int64)
    with pysam.AlignmentFile(bam, "rb") as af:
        for ctg in contigs:
            n_t = af.get_reference_length(ctg)
            hit = tx.get(ctg)
            spike = bool(SPIKE.match(ctg))
            if hit is None and not spike:
                continue
            u_l, e_l, f_l = [], [], []
            n_prim = 0
            for r in af.fetch(ctg):
                if r.flag & 0x904:
                    st["skip_secondary_supp_unmapped"] += 1
                    continue
                n_prim += 1
                u, e = r.reference_start, r.reference_end
                ql = r.query_length
                u_l.append(u)
                e_l.append(e)
                f_l.append(r.query_alignment_length / ql if ql else 0.0)
            if n_prim == 0:
                continue
            u = np.array(u_l)
            e = np.array(e_l)
            fr = np.array(f_l)
            ok = ((e - u) >= min_len) & (fr >= min_frac)
            c3 = ok & (e >= n_t - tau3)
            full = c3 & (u <= tau5)
            txc[ctg] = [n_prim, int(c3.sum()), int(full.sum())]
            if hit is None:
                st["spike_primary"] += n_prim
                continue
            gi, ti = hit
            m = models[gi]
            nt = m["lens"][ti]
            if nt != n_t:
                st["length_mismatch_contigs"] += 1
                continue
            st["primary_in_kept_genes"] += n_prim
            st["drop_short_or_low_aln_frac"] += int((~ok).sum())
            st["drop_3prime_incomplete"] += int((ok & ~c3).sum())
            lo, ki = m["lsteps"][ti]
            nst = nt - min_len
            use = c3 & (full | (u <= nst))
            st["drop_start_too_late"] += int((c3 & ~full & (u > nst)).sum())
            uu = np.where(full, 0, u)[use]
            ff = full[use]
            if len(uu) == 0:
                continue
            kidx = ki[np.searchsorted(lo, uu, side="right") - 1]
            comb = kidx * 2 + ff.astype(np.int64)
            vals, cnts = np.unique(comb, return_counts=True)
            for v, c in zip(vals, cnts):
                cls[(gi, int(v // 2), int(v % 2))] += int(c)
            st["used"] += int(use.sum())
            st["used_full"] += int(ff.sum())
            h, _ = np.histogram(uu / nt, bins=10, range=(0, 1))
            pos_hist += h
    return dict(st=st, cls=cls, txc=txc, pos_hist=pos_hist)


def _short_chunk(args):
    bam, models_pkl, contigs, L = args
    M = _load(models_pkl)
    models, tx = M["models"], M["tx"]
    st = Counter()
    cls = Counter()
    txc = {}
    with pysam.AlignmentFile(bam, "rb") as af:
        for ctg in contigs:
            hit = tx.get(ctg)
            spike = bool(SPIKE.match(ctg))
            if hit is None and not spike:
                continue
            p_l = [r.reference_start for r in af.fetch(ctg) if (r.flag & 0x940) == 0x40]
            if not p_l:
                continue
            txc[ctg] = [len(p_l)]
            if hit is None:
                st["spike_R1"] += len(p_l)
                continue
            gi, ti = hit
            ids, c = models[gi]["sstruct"][ti]
            nt = int(c[-1])
            p = np.array(p_l)
            st["R1_in_kept_genes"] += len(p)
            ok = p + L <= nt
            st["drop_window_past_3prime"] += int((~ok).sum())
            p = p[ok]
            if len(p) == 0:
                continue
            a = np.searchsorted(c, p, side="right") - 1
            b = np.searchsorted(c, p + L - 1, side="right") - 1
            comb = a * (len(c) + 1) + b
            vals, cnts = np.unique(comb, return_counts=True)
            for v, k in zip(vals, cnts):
                aa, bb = divmod(int(v), len(c) + 1)
                key = "-".join(str(int(x)) for x in ids[aa:bb + 1])
                cls[(gi, key)] += int(k)
            st["used"] += int(ok.sum())
    return dict(st=st, cls=cls, txc=txc)


def _chunks(bam, models_pkl, nchunk):
    M = _load(models_pkl)
    keep = []
    for line in pysam.idxstats(bam).splitlines():
        f = line.split("\t")
        if f[0] == "*":
            continue
        n = int(f[2])
        if n > 0 and (f[0] in M["tx"] or SPIKE.match(f[0])):
            keep.append((f[0], n))
    tot = sum(n for _, n in keep)
    per = max(tot // nchunk, 1)
    out, cur, acc = [], [], 0
    for c, n in keep:
        cur.append(c)
        acc += n
        if acc >= per:
            out.append(cur)
            cur, acc = [], 0
    if cur:
        out.append(cur)
    return out, tot


def _write_gz(path, header, rows):
    tmp = path + ".tmp"
    with gzip.open(tmp, "wt") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    os.replace(tmp, path)


def run(kind, bam, models_pkl, sample, out, workers=4, tau5=25, tau3=50, min_frac=0.5, min_len=100, L=150):
    os.makedirs(out, exist_ok=True)
    final = os.path.join(out, f"{sample}.stats.json")
    if os.path.exists(final):
        print("skip", sample, flush=True)
        return
    t0 = time.time()
    M = _load(models_pkl)
    models = M["models"]
    chunks, tot = _chunks(bam, models_pkl, 6 * workers)
    if kind == "long":
        jobs = [(bam, models_pkl, c, tau5, tau3, min_frac, min_len) for c in chunks]
        fn = _long_chunk
    else:
        jobs = [(bam, models_pkl, c, L) for c in chunks]
        fn = _short_chunk
    st, cls, txc = Counter(), Counter(), {}
    pos_hist = np.zeros(10, dtype=np.int64)
    with Pool(workers) as pool:
        for r in pool.imap_unordered(fn, jobs):
            st.update(r["st"])
            cls.update(r["cls"])
            txc.update(r["txc"])
            if kind == "long":
                pos_hist += r["pos_hist"]
    if kind == "long":
        rows = sorted((models[g]["gid"], ",".join(map(str, models[g]["lkeys"][k])), f, n) for (g, k, f), n in cls.items())
        _write_gz(os.path.join(out, f"{sample}.long.tsv.gz"), ["gene_id", "key", "full", "n"], rows)
        _write_gz(os.path.join(out, f"{sample}.tx.tsv.gz"), ["tid", "n_primary", "n_3c", "n_full"],
                  sorted((t, *v) for t, v in txc.items()))
    else:
        rows = sorted((models[g]["gid"], k, n) for (g, k), n in cls.items())
        _write_gz(os.path.join(out, f"{sample}.short.tsv.gz"), ["gene_id", "key", "n"], rows)
        _write_gz(os.path.join(out, f"{sample}.tx.tsv.gz"), ["tid", "n_R1"], sorted((t, *v) for t, v in txc.items()))
    info = dict(sample=sample, kind=kind, bam=os.path.basename(bam), idx_reads_in_scanned_contigs=tot,
                counts=dict(st), params=dict(tau5=tau5, tau3=tau3, min_aln_frac=min_frac, min_len=min_len, L=L),
                seconds=round(time.time() - t0, 1), n_class_rows=len(rows))
    if kind == "long":
        info["start_pos_hist_10bins"] = pos_hist.tolist()
    with open(final + ".tmp", "w") as f:
        json.dump(info, f, indent=1, sort_keys=True)
    os.replace(final + ".tmp", final)
    print("done", sample, info["counts"], info["seconds"], flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["long", "short"])
    ap.add_argument("--bam", required=True)
    ap.add_argument("--models", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--tau5", type=int, default=25)
    ap.add_argument("--tau3", type=int, default=50)
    ap.add_argument("--min-aln-frac", type=float, default=0.5)
    a = ap.parse_args()
    run(a.kind, a.bam, a.models, a.sample, a.out, a.workers, a.tau5, a.tau3, a.min_aln_frac)
