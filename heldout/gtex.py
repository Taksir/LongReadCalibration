"""Calibration test on GTEx tissue samples. Rules and pass criteria: heldout/GTEX.md.

  python -m heldout.gtex --samples      # matched samples from the two header lines -> heldout/gtex_samples.tsv
  python -m heldout.gtex --download     # md5 against data_manifest.tsv, keeps the columns of the matched samples only
  python -m heldout.gtex --run          # -> results/heldout/gtex_*.tsv

The data are open-access tables of the GTEx portal: RSEM transcript TPM and expected counts of release v8 for the short
reads, and FLAIR read counts per GENCODE v26 transcript for the nanopore cDNA libraries of the same tissue samples.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from itertools import combinations
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path[:0] = [os.path.join(ROOT, "src"), ROOT]
from voilr.calibrate import calibrated_usage, gene_start, usage  # noqa: E402
from voilr.gtf import read_gtf_exons  # noqa: E402

CFG = json.load(open(os.path.join(HERE, "gtex.json")))
SAMPLES = os.path.join(HERE, "gtex_samples.tsv")
WORK = os.path.join(os.environ.get("SGNEX_WORK", "/tmp/work"), "gtex_raw")
OUT = os.path.join(ROOT, "results", "heldout")
GRID = [round(0.1 * i, 1) for i in range(11)]
ESTIMATES = ["short", "calibrated", "copied", "full_offset"]
D = None


# ---------------------------------------------------------------------------------------------------------------
# files

def manifest():
    m = pd.read_csv(os.path.join(ROOT, "data_manifest.tsv"), sep="\t", dtype=str).set_index("id")
    return m[m.index.str.startswith("gtex_")]


def path(i, cut=False):
    return os.path.join(WORK, i + (".cut.tsv.gz" if cut else ".gz"))


def header(url, lines):
    """First lines of a remote gzip file."""
    out = subprocess.run(f"curl -sS --range 0-3000000 '{url}' | zcat 2>/dev/null | head -n {lines}", shell=True,
                         stdout=subprocess.PIPE, text=True).stdout
    return out.split("\n")[lines - 1].rstrip("\r").split("\t")


def match_samples(long, short, tissue):
    """Long-read libraries of GTEx tissue samples and the short-read library of the same tissue sample.

    Both sides are matched on donor and tissue site, the part of the sample name before "-SM-". Names with _ctrl or _exp are
    the libraries of a knockdown experiment and are left out, like the K562 libraries. The library without a suffix is the
    long-read library of a sample; _rep and _rep2 are repeats, _direct is a direct cDNA library."""
    def site(x):
        return x.split("-SM-")[0].upper()
    at = {}
    for s in short:
        if s.startswith("GTEX-"):
            at.setdefault(site(s), []).append(s)
    rows = {}
    for c in long:
        if not c.startswith("GTEX-") or "_ctrl" in c or "_exp" in c:
            continue
        name, _, suffix = c.partition("_")
        r = rows.setdefault(name, dict(sample=site(name), tissue=tissue.get(at[site(name)][0]), long=None, repeats=[], direct=None,
                                       short=at[site(name)]))
        if not suffix:
            r["long"] = c
        elif suffix == "direct":
            r["direct"] = c
        else:
            r["repeats"].append(c)
    d = pd.DataFrame(rows.values())
    assert d.long.notna().all() and d.tissue.notna().all() and d.short.map(len).eq(1).all() and d["sample"].is_unique
    d["short"], d["repeats"] = d.short.str[0], d.repeats.str.join(",")
    return d.sort_values(["tissue", "sample"])[["tissue", "sample", "short", "long", "repeats", "direct"]]


def make_samples():
    m = manifest().url
    attributes = pd.read_csv(m["gtex_v8_sample_attributes"], sep="\t", usecols=["SAMPID", "SMTSD"], dtype=str)
    d = match_samples(header(m["gtex_v9_long_counts"], 1), header(m["gtex_v8_rsem_tpm"], 3),
                      attributes.set_index("SAMPID").SMTSD)
    d.to_csv(SAMPLES, sep="\t", index=False)
    print(d.groupby("tissue").size().to_string())


def samples():
    return pd.read_csv(SAMPLES, sep="\t", dtype=str, keep_default_na=False)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        while b := f.read(1 << 24):
            h.update(b)
    return h.hexdigest()


def cut_columns(src, dst, skip, wanted):
    """Keep the first column and the wanted columns of a large gzip table. `skip` lines stand before the header."""
    head = subprocess.run(f"zcat '{src}' | sed -n '{skip + 1}p;{skip + 1}q'", shell=True, stdout=subprocess.PIPE, text=True).stdout
    names = head.rstrip("\r\n").split("\t")
    at = sorted(names.index(w) + 1 for w in wanted)
    subprocess.run(f"zcat '{src}' | tail -n +{skip + 1} | tr -d '\\r' | cut -f1,{','.join(map(str, at))} | gzip -n > '{dst}.part'",
                   shell=True, check=True)
    os.replace(dst + ".part", dst)


def download():
    os.makedirs(WORK, exist_ok=True)
    s = samples()
    long = [c for r in s.itertuples() for c in (r.long, *r.repeats.split(","), r.direct) if c]
    for i, r in manifest().iterrows():
        if i == "gtex_v8_sample_attributes" or os.path.exists(path(i, True)):
            continue
        p = path(i)
        if not os.path.exists(p) or os.path.getsize(p) != int(r.size_bytes):
            subprocess.run(["curl", "-sS", "--fail", "--retry", "8", "--retry-all-errors", "-C", "-", "-o", p, r.url], check=True)
        assert md5(p) == r.checksum and os.path.getsize(p) == int(r.size_bytes), i
        if i == "gtex_gencode_v26_gtf":
            continue
        cut_columns(p, path(i, True), 0 if i == "gtex_v9_long_counts" else 2, long if i == "gtex_v9_long_counts" else list(s.short))
        os.remove(p)
        print("checked and cut", i, flush=True)


# ---------------------------------------------------------------------------------------------------------------
# usage tables

def base(t):
    return t.split(".")[0]


def make_models(gtf):
    """Genes with at least two transcripts that differ in their exons, and the row of every transcript name."""
    group, gene = {}, []
    for gid, g in read_gtf_exons(gtf, min_isoforms=2).items():
        if gid.endswith("_PAR_Y"):
            continue
        same = {}
        for t, exons in g["isoforms"].items():
            same.setdefault(tuple(exons), []).append(base(t))
        if len(same) < 2:
            continue
        for ts in same.values():
            group.update(dict.fromkeys(ts, len(gene)))
            gene.append(base(gid))
    return np.array(gene), group


def read_table(p, group, n):
    """Values per transcript group (columns: libraries). Also the share of all counts that the groups hold."""
    t = pd.read_csv(p, sep="\t", index_col=0)
    keep = ~t.index.str.endswith("_PAR_Y")
    at = t.index.map(base).map(group)
    hit = np.asarray(at.notna() & keep)
    x = np.zeros((n, t.shape[1]))
    np.add.at(x, np.asarray(at[hit], int), t.values[hit].astype(float))
    assert t.index.str.startswith("ENST").mean() > 0.99, "unexpected transcript names"
    return pd.DataFrame(x, columns=t.columns), t.sum()


class Data:
    """Usage per sample and transcript; nan for the genes that are not evaluated in the sample."""

    def __init__(self, s, gene, tpm, expected, long):
        self.gene, self.start = gene, gene_start(gene)
        self.size = np.diff(np.r_[self.start, len(gene)])
        q = np.array([usage(tpm[c].values, self.start) for c in s.short])
        enough = np.array([usage(expected[c].values, self.start, CFG["min_short_reads"]) for c in s.short])
        x = np.array([usage(long[c].values, self.start, CFG["min_long_reads"]) for c in s.long])
        ok = np.isfinite(enough) & np.isfinite(x) & np.isfinite(q)
        self.short, self.long = np.where(ok, q, np.nan), np.where(ok, x, np.nan)
        self.evaluated = ok[:, self.start].sum(1)
        self.reads = long
        s = s.assign(donor=s["sample"].str.split("-").str[1], evaluated=self.evaluated)
        self.use = (s.evaluated >= CFG["min_genes"]).values
        n = s[self.use].groupby("tissue").size()
        self.tissues = sorted(n[n >= CFG["min_samples"]].index)
        s["role"] = np.where(~self.use, "too few genes", np.where(s.tissue.isin(self.tissues), "tissue", "single sample"))
        self.s = s.reset_index(drop=True)

    def err(self, a, b):
        return np.add.reduceat((a - b) ** 2, self.start, axis=-1)

    def top(self, u):
        """Main transcript per gene (index within the table), -1 where the gene has no usage."""
        v = np.where(np.isfinite(u), u, -1.0)
        best = np.maximum.reduceat(v, self.start)
        first = np.flatnonzero(v == np.repeat(best, self.size))
        g = np.repeat(np.arange(len(self.start)), self.size)[first]
        out = np.full(len(self.start), -1)
        out[g[::-1]] = first[::-1]
        return np.where(best >= 0, out, -1)

    def library(self, column):
        """Usage of another library of a sample, with the same read filter."""
        return usage(self.reads[column].values, self.start, CFG["min_long_reads"])

    def calibrators(self, i, source):
        """Samples that calibrate sample i. source: "same", "other" (all other tissues) or the name of one tissue."""
        s = self.s
        t = s.tissue == s.tissue[i]
        pick = t if source == "same" else (~t & s.tissue.isin(self.tissues)) if source == "other" else s.tissue == source
        return np.flatnonzero(pick & self.use & (s.donor != s.donor[i]))

    def estimates(self, i, by, weights=(CFG["weight"], 0.0, 1.0)):
        """Usage from the short reads alone and calibrated with the samples `by` at each weight."""
        q = self.short[i]
        return [q] + [calibrated_usage(q, self.short[by], self.long[by], self.start, w) for w in weights]

    def covered(self, i, by):
        return (np.isfinite(self.short[i]) & np.isfinite(self.short[by]).any(0))[self.start]


def load():
    s = samples()
    gene, group = make_models(path("gtex_gencode_v26_gtf"))
    (tpm, _), (expected, a), (long, b) = (read_table(path(i, True), group, len(gene))
                                          for i in ("gtex_v8_rsem_tpm", "gtex_v8_rsem_expected_count", "gtex_v9_long_counts"))
    d = Data(s, gene, tpm, expected, long)
    d.s = d.s.assign(short_reads=d.s.short.map(a), long_reads=d.s.long.map(b), short_reads_used=d.s.short.map(expected.sum()),
                     long_reads_used=d.s.long.map(long.sum()))
    return d


# ---------------------------------------------------------------------------------------------------------------
# intervals: 95% bootstrap over genes

def boot_sample(x, seed):
    """Interval of the mean of each column of x (genes x quantities)."""
    rng, m = np.random.default_rng([CFG["seed"], seed]), []
    for k in range(0, CFG["bootstrap"], 100):
        n = min(100, CFG["bootstrap"] - k)
        m.append(x[rng.integers(0, len(x), (n, len(x)))].mean(1))
    return np.quantile(np.concatenate(m), [0.025, 0.975], axis=0)


def boot_tissue(x, seed):
    """Mean over samples of the mean over genes, and its interval. x: samples x genes, nan where a gene is not scored."""
    x = x[:, np.isfinite(x).any(0)]
    ok, v = np.isfinite(x).astype(float), np.nan_to_num(x)
    rng, m, g = np.random.default_rng([CFG["seed"], seed]), [], x.shape[1]
    for k in range(0, CFG["bootstrap"], 100):
        n = min(100, CFG["bootstrap"] - k)
        w = np.array([np.bincount(rng.integers(0, g, g), minlength=g) for _ in range(n)], float)
        m.append(((w @ v.T) / (w @ ok.T)).mean(1))
    return np.nanmean(x, 1).mean(), *np.quantile(np.concatenate(m), [0.025, 0.975])


# ---------------------------------------------------------------------------------------------------------------
# results

def sample_rows(job):
    """One target sample with one source of calibration samples; also the gene errors for the tissue means."""
    i, source = job
    by = D.calibrators(i, source)
    if len(by) == 0:
        return None
    s, est, truth = D.s.loc[i], D.estimates(i, by), D.long[i]
    ok = D.covered(i, by)
    e = np.array([D.err(u, truth) for u in est])
    top = np.array([D.top(u) for u in est]) == D.top(truth)
    x = np.array([e[0] - e[1], e[2] - e[1], e[3] - e[1]])
    lo, hi = boot_sample(x[:, ok].T, i)
    every = np.isfinite(truth[D.start])
    row = dict(tissue=s.tissue, sample=s["sample"], source=source, calibration_samples=len(by), genes_evaluated=int(every.sum()),
               genes=int(ok.sum()), **{f"error_{n}": v[ok].mean() for n, v in zip(ESTIMATES, e)},
               **{f"main_isoform_{n}": v[ok].mean() for n, v in zip(ESTIMATES, top)},
               error_short_all_genes=e[0][every].mean(), error_calibrated_all_genes=np.where(ok, e[1], e[0])[every].mean())
    for n, v, a, b in zip(("short", "copied", "full_offset"), x, lo, hi):
        row.update({f"{n}_minus_calibrated": v[ok].mean(), f"lo_{n}": a, f"hi_{n}": b})
    return row, np.where(ok, x, np.nan)


def tissue_row(job):
    k, target, source, parts = job
    row = dict(tissue=target, source=source, samples=len(parts))
    x = np.array([p[1] for p in parts])
    for n in ("genes", *(f"error_{e}" for e in ESTIMATES), *(f"main_isoform_{e}" for e in ESTIMATES)):
        row[n] = np.mean([p[0][n] for p in parts])
    for j, n in enumerate(("short", "copied", "full_offset")):
        row[f"{n}_minus_calibrated"], row[f"lo_{n}"], row[f"hi_{n}"] = boot_tissue(x[:, j], 1000 + k)
    return row


def offset_row(name, index):
    """Split of the mean squared short-to-long disagreement of a set of samples into a shared and a sample-specific part."""
    e = D.short[index] - D.long[index]
    n = np.isfinite(e).sum(0)
    ok = n[D.start] >= 2

    def spread(x):
        x = np.where(np.isfinite(e), x, np.nan)
        m = np.nansum(x, 0) / np.maximum(n, 1)
        return (np.add.reduceat(np.nansum((x - m) ** 2, 0) / np.maximum(n - 1, 1), D.start))[ok]
    total = np.add.reduceat(np.nansum(e ** 2, 0) / np.maximum(n, 1), D.start)[ok]
    within = spread(e)
    i = np.random.default_rng([CFG["seed"], 9]).integers(0, len(total), (1000, len(total)))
    lo, hi = np.quantile(1 - within[i].sum(1) / total[i].sum(1), [0.025, 0.975])
    return dict(tissue=name, samples=len(index), genes=int(ok.sum()), disagreement=total.mean(), sample_specific=within.mean(),
                shared_share=1 - within.sum() / total.sum(), ci_lo=lo, ci_hi=hi, between_samples=spread(D.long[index]).mean())


def weight_rows(job):
    i, source = job
    by = D.calibrators(i, source)
    if len(by) == 0:
        return []
    ok = D.covered(i, by)
    return [dict(tissue=D.s.tissue[i], sample=D.s["sample"][i], source=source, weight=w, genes=int(ok.sum()),
                 error=D.err(u, D.long[i])[ok].mean()) for w, u in zip(GRID, D.estimates(i, by, GRID)[1:])]


def number_rows(i):
    """Error by number of same-tissue calibration samples, mean over every subset, on the genes that all of them cover."""
    by, rows = D.calibrators(i, "same"), []
    ok = D.covered(i, by)
    for k in range(len(by) + 1):
        e = [D.err(D.estimates(i, np.array(c))[1] if k else D.short[i], D.long[i])[ok].mean() for c in combinations(by, k)]
        rows.append(dict(tissue=D.s.tissue[i], sample=D.s["sample"][i], calibration_samples=k, subsets=len(e), genes=int(ok.sum()),
                         error=np.mean(e)))
    return rows


def library_rows(i):
    """A second library of the same sample: distance between the two libraries, and the estimates scored by the second one.

    The groups compare the main isoform of the calibration samples with that of the second library; the first library scores."""
    s, by = D.s.loc[i], D.calibrators(i, "same")
    if len(by) == 0:
        return []
    est, ok0, rows = D.estimates(i, by), D.covered(i, by), []
    for kind, c in [("repeat", c) for c in s.repeats.split(",") if c] + [("direct_cDNA", s.direct)] * bool(s.direct):
        u = D.library(c)
        ok = ok0 & np.isfinite(u[D.start])
        same = D.top(est[2]) == D.top(u)
        for scored_by, truth, groups in (("second", u, {"all": ok}),
                                         ("first", D.long[i], {"all": ok, "main_isoform_kept": ok & same, "main_isoform_differs": ok & ~same})):
            e = [D.err(x, truth) for x in est]
            other = D.err(D.long[i], u)
            for g, k in groups.items():
                rows.append(dict(tissue=s.tissue, sample=s["sample"], library=c, kind=kind, scored_by=scored_by, group=g, genes=int(k.sum()),
                                 between_libraries=other[k].mean(), **{f"error_{n}": x[k].mean() for n, x in zip(ESTIMATES, e)}))
    return rows


def criteria(error, tissue, offset):
    """Codes and statements as in heldout/GTEX.md."""
    same, cross = tissue[tissue.source == "same"], tissue[~tissue.source.isin(["same", "other"])]
    rows = [("G1", "same-tissue calibration lowers the error, per sample", error[error.source == "same"].lo_short > 0),
            ("G2", "the shared offset is more than half of the disagreement, per tissue",
             offset[~offset.tissue.isin(["all samples", "all tissues"])].ci_lo > 0.5),
            ("G3", "calibration with another tissue lowers the error, per pair of tissues", cross.lo_short > 0),
            ("G4a", "calibrated usage beats copied usage, same tissue", same.lo_copied > 0),
            ("G4b", "calibrated usage beats copied usage, another tissue", cross.lo_copied > 0)]
    return pd.DataFrame([dict(code=c, statement=t, passed=int(x.sum()), cells=len(x), result="pass" if x.all() else "fail")
                         for c, t, x in rows])


def run(out=OUT):
    global D
    D = load()
    s = D.s
    members = {t: list(np.flatnonzero((s.tissue == t) & D.use)) for t in D.tissues}
    target = np.flatnonzero(D.use)
    jobs = [(i, src) for i in target for src in (["same"] if s.tissue[i] in D.tissues else []) + [t for t in D.tissues if t != s.tissue[i]] + ["other"]]
    with Pool(4) as pool:
        parts = [p for p in pool.map(sample_rows, jobs, chunksize=4) if p]
        cells = {}
        for p in parts:
            if p[0]["tissue"] in D.tissues:
                cells.setdefault((p[0]["tissue"], p[0]["source"]), []).append(p)
        tissue = pd.DataFrame([tissue_row((k, *c, p)) for k, (c, p) in enumerate(cells.items())])
        weight = [r for p in pool.map(weight_rows, [(i, x) for i in target for x in ("same", "other")]) for r in p]
        number = [r for p in pool.map(number_rows, [i for t in D.tissues for i in members[t]], chunksize=1) for r in p]
        library = [r for p in pool.map(library_rows, target) for r in p]
    error = pd.DataFrame([p[0] for p in parts])
    offset = pd.DataFrame([offset_row(t, m) for t, m in members.items()] + [offset_row("all samples", list(target))])
    tables = dict(samples=s.drop(columns="donor"), error=error, tissue=tissue, offset=offset, weight=pd.DataFrame(weight),
                  number=pd.DataFrame(number), library=pd.DataFrame(library), criteria=criteria(error, tissue, offset))
    for n, t in tables.items():
        t.to_csv(os.path.join(out, f"gtex_{n}.tsv"), sep="\t", index=False, float_format="%.6g")
    print(tables["criteria"].to_string(index=False))
    return tables


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("samples", "download", "run"):
        p.add_argument("--" + a, action="store_true")
    a = p.parse_args()
    if a.samples:
        make_samples()
    if a.download:
        download()
    if a.run:
        run()


if __name__ == "__main__":
    main()
