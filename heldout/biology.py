"""Isoform features that carry the short-to-long offset, and changes of the predicted protein. Rules: heldout/BIOLOGY.md.

  python -m heldout.biology --run       # -> results/heldout/biology_*.tsv; needs the inputs of heldout.calibration, heldout.gtex
                                        #    and heldout.gtex_cohort

biology_product.tsv         share of protein-coding genes whose main isoforms have different predicted products, by estimate
biology_library.tsv         the same for a repeat library of a GTEx sample
biology_features.tsv        long minus short usage of the isoforms with a feature
biology_pairs.tsv           where two different main isoforms differ
biology_unanimous.tsv       lines with three long-read types: genes in which all three name one main isoform
biology_gene_features.tsv   rank correlation of the offset per gene with gene features
biology_across.tsv          genes whose product differs in all three studies, against independent studies
biology_genes.tsv           genes with the same pair of main isoforms in all three studies
biology_cohort.tsv          GTEx samples without long reads: genes whose main isoform and product change with calibration
biology_criteria.tsv        criteria B1 to B4
"""
import argparse
import gzip
import json
import os
import re
import sys
from collections import Counter
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path[:0] = [os.path.join(ROOT, "src"), ROOT]
from heldout import calibration as C  # noqa: E402
from heldout import gtex as G  # noqa: E402
from heldout import gtex_cohort as T  # noqa: E402
from voilr.calibrate import calibrated_usage, usage  # noqa: E402

CFG = json.load(open(os.path.join(HERE, "biology.json")))
WORK = os.environ.get("SGNEX_WORK", "/tmp/work")
OUT = os.path.join(ROOT, "results", "heldout")
GTF = {"SG-NEx": os.path.join(WORK, "ref", "Homo_sapiens.GRCh38.91.gtf"),
       "LongBench": os.path.join(WORK, "lb", "ref", "gencode.v44.annotation.gtf.gz"),
       "GTEx": os.path.join(WORK, "gtex_raw", "gtex_gencode_v26_gtf.gz")}
CLASSES = ["same_isoform", "same_protein", "other_protein", "undetermined", "coding_by_short_only", "coding_by_long_only", "neither_coding"]
DIFFERS = [2, 4, 5]
FEATURES = ["length", "coding", "retained_intron", "nmd", "lacks_5prime", "lacks_3prime"]
PARTS = ["transcript_ends", "first_introns", "last_introns", "first_and_last_introns", "internal_introns", "one_unspliced"]
ESTIMATES = ["short", "calibrated", "copied", "library"]
ATTR = re.compile(r'(\w+) "([^"]*)"')


# ---------------------------------------------------------------------------------------------------------------
# annotation

def base(x):
    return x.split(".")[0]


def read_annotation(path):
    """Transcript name without version -> gene, gene type, transcript type, exons, coding intervals, complete coding sequence.

    Coordinates are half-open and in transcript orientation, as in voilr.gtf."""
    out = {}
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("exon", "CDS"):
                continue
            a = dict(ATTR.findall(f[8]))
            if a["gene_id"].endswith("_PAR_Y") or a["transcript_id"].endswith("_PAR_Y"):
                continue
            t = out.get(base(a["transcript_id"]))
            if t is None:
                t = out[base(a["transcript_id"])] = dict(
                    gene=base(a["gene_id"]), name=a.get("gene_name", ""), where=(f[0], f[6]), exon=[], CDS=[], complete=True,
                    gene_type=a.get("gene_type", a.get("gene_biotype")), type=a.get("transcript_type", a.get("transcript_biotype")))
            s, e = int(f[3]) - 1, int(f[4])
            t[f[2]].append((-e, -s) if f[6] == "-" else (s, e))
            if '"cds_start_NF"' in f[8] or '"cds_end_NF"' in f[8]:
                t["complete"] = False
    for t in out.values():
        t["exon"], t["CDS"] = tuple(sorted(t["exon"])), tuple(sorted(t["CDS"]))
        t["coding"] = t["type"] == "protein_coding" and len(t["CDS"]) > 0
    return out


def introns(exons):
    return tuple((a[1], b[0]) for a, b in zip(exons, exons[1:]))


def spliced(exons):
    return sum(e - s for s, e in exons)


def lacks_part(t, o):
    """Whether isoform t looks like isoform o without its 5' part, and like o without its 3' part (exon lists)."""
    if len(t) >= len(o) or spliced(t) >= spliced(o):
        return False, False
    a, b = introns(t), introns(o)
    k = len(a)
    five, three = o[len(o) - len(t)], o[len(t) - 1]
    return (b[len(b) - k:] == a and five[0] <= t[0][0] < five[1]), (b[:k] == a and three[0] < t[-1][1] <= three[1])


def part(a, b):
    """Index in PARTS: where the introns of two isoforms differ."""
    a, b = introns(a), introns(b)
    if a == b:
        return 0
    if not a or not b:
        return 5
    first, last = a[0] != b[0], a[-1] != b[-1]
    return 3 if first and last else 1 if first else 2 if last else 4


class Isoforms:
    """Annotation of the rows of a usage table. A row holds one transcript or several with identical exons, separated by commas."""

    def __init__(self, gene, transcripts, annotation):
        self.gene, self.transcripts = np.asarray(gene), np.asarray(transcripts)
        self.start = np.flatnonzero(np.r_[True, self.gene[1:] != self.gene[:-1]])
        self.size = np.diff(np.r_[self.start, len(self.gene)])
        rows = []
        for names in self.transcripts:
            ts = [annotation[base(n)] for n in names.split(",")]
            rows.append(next((t for t in ts if t["coding"] and t["complete"]), next((t for t in ts if t["coding"]), ts[0])))
        self.exons = [t["exon"] for t in rows]
        self.coding, self.complete = (np.array([t[k] for t in rows]) for k in ("coding", "complete"))
        self.cds = pd.factorize(pd.Series([(t["where"], t["CDS"]) for t in rows]))[0]
        self.amino_acids = np.array([spliced(t["CDS"]) // 3 if t["coding"] else 0 for t in rows])
        self.type, self.name = np.array([t["type"] for t in rows]), np.array([t["name"] for t in rows])
        self.length = np.array([spliced(e) for e in self.exons])
        self.protein_coding = np.array([t["gene_type"] == "protein_coding" for t in rows])[self.start]
        lacks = np.zeros((2, len(rows)), bool)
        for s, n in zip(self.start, self.size):
            for i in range(s, s + n):
                for j in range(s, s + n):
                    if i != j:
                        lacks[:, i] |= lacks_part(self.exons[i], self.exons[j])
        self.feature = {"coding": self.coding, "retained_intron": self.type == "retained_intron",
                        "nmd": self.type == "nonsense_mediated_decay", "lacks_5prime": lacks[0], "lacks_3prime": lacks[1]}

    def per_gene(self, x):
        return np.add.reduceat(x, self.start, axis=-1)

    def top(self, u):
        """Row of the main isoform per gene, -1 where the gene has no usage."""
        return G.Data.top(self, u)

    def classes(self, a, b):
        """Index in CLASSES for main isoforms a (short reads or an estimate) and b (long reads), -1 where one is missing."""
        c = np.select([a == b, self.coding[a] & self.coding[b] & (self.cds[a] == self.cds[b]),
                       self.coding[a] & self.coding[b] & self.complete[a] & self.complete[b], self.coding[a] & self.coding[b],
                       self.coding[a], self.coding[b]], range(6), 6)
        return np.where((a >= 0) & (b >= 0), c, -1)

    def shifts(self, q, long):
        """Long minus short usage of the isoforms with each feature, per gene; nan where the feature does not vary in the gene."""
        with np.errstate(invalid="ignore", divide="ignore"):
            out = [np.log2(self.per_gene(long * self.length) / self.per_gene(q * self.length))]
        for f in FEATURES[1:]:
            x = self.feature[f]
            n = self.per_gene(x.astype(int))
            varies = (n > 0) & (n < self.size) & (self.protein_coding if f == "coding" else True)
            out.append(np.where(varies, self.per_gene((long - q) * x), np.nan))
        return np.array(out)


# ---------------------------------------------------------------------------------------------------------------
# samples: one short-read estimate and one long-read reference each

def study_units(S):
    """One unit per line and long-read type; every estimate scores the same genes."""
    for line in C.test_lines(S):
        lines = C.calibration_lines(S, line)
        covered = S.covered(line, lines)
        est = [S.short[line], S.calibrate(line, lines), S.calibrate(line, lines, 0.0), S.usage[S.library][line]]
        for t in S.types:
            if line in S.usage[t]:
                truth = S.usage[t][line]
                yield dict(study=S.name, cell=line, truth=t, sample=line, ok=(covered & np.isfinite(truth))[S.start],
                           est=est[:3] + [None if t == S.library else est[3]], long=truth)


def gtex_units(d):
    """One unit per sample of the nine tissues, calibrated with the other samples of the tissue."""
    for i in np.flatnonzero(d.use & d.s.tissue.isin(d.tissues)):
        by = d.calibrators(i, "same")
        yield dict(study="GTEx", cell=d.s.tissue[i], truth="nanopore_cDNA", sample=d.s["sample"][i], ok=d.covered(i, by),
                   est=d.estimates(i, by, (G.CFG["weight"], 0.0)) + [None], long=d.long[i], index=i)


def score(A, u):
    """Main isoforms, classes and shifts of one unit. Genes that are not scored are nan or -1."""
    top = [A.top(x) if x is not None else None for x in u["est"]]
    ref = A.top(u["long"])
    ok, coding = u["ok"], u["ok"] & A.protein_coding
    cls = [np.where(coding, A.classes(t, ref), -1) if t is not None else None for t in top]
    differs = np.array([np.where(c >= 0, np.isin(c, DIFFERS), np.nan) if c is not None else np.full(len(ok), np.nan) for c in cls])
    main = np.array([np.where(coding, t != ref, np.nan) if t is not None else np.full(len(ok), np.nan) for t in top])
    q = u["est"][0]
    use = lambda t, x: np.where(t >= 0, x[t], 0.0)  # noqa: E731
    clear = coding & (use(top[0], q) >= CFG["clear_usage"]) & (use(ref, u["long"]) >= CFG["clear_usage"])
    shift = np.where(ok, A.shifts(np.nan_to_num(q), np.nan_to_num(u["long"])), np.nan)
    return dict({k: u[k] for k in ("study", "cell", "truth", "sample")}, ok=ok, coding=coding, top=top[0], ref=ref, cls=cls, differs=differs,
                main=main, clear=clear, shift=shift, error=np.where(ok, A.per_gene((q - u["long"]) ** 2), np.nan))


def cells(units):
    out = {}
    for r in units:
        out.setdefault((r["study"], r["cell"], r["truth"]), []).append(r)
    return out


def mean_interval(x, seed):
    """Mean over samples of the mean over genes, with its interval. x: samples x genes."""
    return G.boot_tissue(np.asarray(x, float), seed)


# ---------------------------------------------------------------------------------------------------------------
# tables

def product_row(job):
    k, (study, cell, truth), rs = job
    row = dict(study=study, cell=cell, truth=truth, samples=len(rs), genes=np.mean([r["coding"].sum() for r in rs]))
    x = np.array([r["differs"] for r in rs])
    for j, n in enumerate(ESTIMATES):
        if np.isfinite(x[:, j]).any():
            row[f"main_differs_{n}"] = np.mean([np.nanmean(r["main"][j]) for r in rs])
            row[f"product_differs_{n}"], row[f"lo_{n}"], row[f"hi_{n}"] = mean_interval(x[:, j], 5000 + k)
            row[f"other_protein_{n}"] = np.mean([(r["cls"][j][r["coding"]] == 2).mean() for r in rs])
            if j:
                row[f"short_minus_{n}"], row[f"lo_minus_{n}"], row[f"hi_minus_{n}"] = mean_interval(x[:, 0] - x[:, j], 6000 + k)
    for c, n in enumerate(CLASSES):
        row[f"short_{n}"] = np.mean([(r["cls"][0][r["coding"]] == c).mean() for r in rs])
    row["genes_clear"] = np.mean([r["clear"].sum() for r in rs])
    row["product_differs_clear"] = np.mean([r["differs"][0][r["clear"]].mean() for r in rs])
    return row


def library_rows(A, d):
    """GTEx samples with repeat libraries: short reads and the repeat library against the first library."""
    rows = []
    for i in np.flatnonzero(d.use & d.s.tissue.isin(d.tissues)):
        for c in [c for c in d.s.repeats[i].split(",") if c]:
            u = d.library(c)
            ok = d.covered(i, d.calibrators(i, "same")) & np.isfinite(u[A.start]) & A.protein_coding
            ref = A.top(d.long[i])
            x = np.array([np.isin(A.classes(A.top(e), ref), DIFFERS)[ok] for e in (d.short[i], u)], float)
            lo, hi = G.boot_sample((x[0] - x[1])[:, None], 7000 + len(rows))
            rows.append(dict(tissue=d.s.tissue[i], sample=d.s["sample"][i], library=c, genes=int(ok.sum()), product_differs_short=x[0].mean(),
                             product_differs_library=x[1].mean(), short_minus_library=(x[0] - x[1]).mean(), lo=lo[0], hi=hi[0]))
    return rows


def feature_rows(job):
    k, (study, cell, truth), rs = job
    rows = []
    for j, f in enumerate(FEATURES):
        x = np.array([r["shift"][j] for r in rs])
        m, lo, hi = mean_interval(x, 8000 + 10 * k + j)
        rows.append(dict(study=study, cell=cell, truth=truth, feature=f, genes=np.isfinite(x).sum(1).mean(), shift=m, ci_lo=lo, ci_hi=hi))
    return rows


def pair_rows(A, key, rs):
    """Genes with two different main isoforms: place of the difference, share of the disagreement and which isoform is longer."""
    parts = []
    for r in rs:
        g = np.flatnonzero(r["ok"] & (r["top"] != r["ref"]))
        d = pd.DataFrame(dict(part=[PARTS[part(A.exons[a], A.exons[b])] for a, b in zip(r["top"][g], r["ref"][g])],
                              longer=A.length[r["ref"][g]] > A.length[r["top"][g]], error=r["error"][g] / np.nansum(r["error"])))
        all_genes = pd.DataFrame([dict(part="all", genes=len(d), share=1.0, long_main_longer=d.longer.mean(), disagreement=d.error.sum())])
        by = d.groupby("part").agg(genes=("error", "size"), long_main_longer=("longer", "mean"), disagreement=("error", "sum"))
        by = by.reindex(PARTS).assign(share=lambda x: x.genes / len(d)).fillna(dict(genes=0, share=0, disagreement=0)).reset_index()  # noqa: B023
        parts.append(pd.concat([all_genes, by]))
    m = pd.concat(parts).groupby("part", sort=False).mean().reset_index()
    return m.assign(study=key[0], cell=key[1], truth=key[2])[["study", "cell", "truth", "part", "genes", "share", "disagreement", "long_main_longer"]]


def unanimous_rows(A, scored):
    """Lines with three long-read types: do all three name one main isoform, and do short reads name another?"""
    rows, by = [], {}
    for r in scored:
        by.setdefault((r["study"], r["cell"]), []).append(r)
    for (study, line), rs in by.items():
        if len(rs) < 3:
            continue
        ok = np.all([r["coding"] for r in rs], axis=0)
        one = ok & np.all([r["ref"] == rs[0]["ref"] for r in rs], axis=0)
        c = A.classes(rs[0]["top"], rs[0]["ref"])
        rows.append(dict(study=study, line=line, genes=int(ok.sum()), long_types_agree=one.sum() / ok.sum(),
                         short_differs=(one & (rs[0]["top"] != rs[0]["ref"])).sum() / ok.sum(),
                         product_differs=(one & np.isin(c, DIFFERS)).sum() / ok.sum(), other_protein=(one & (c == 2)).sum() / ok.sum()))
    return rows


def gene_feature_rows(name, A, offsets):
    """offsets: samples x transcripts, long minus short usage of the library that calibrates."""
    n = np.isfinite(offsets).sum(0)
    m = np.divide(np.nansum(offsets, 0), n, out=np.zeros(len(n)), where=n > 0)
    ok = n[A.start] >= 2
    size = A.per_gene(m ** 2)[ok]
    x = {"isoforms": A.size, "longest_isoform": np.maximum.reduceat(A.length, A.start),
         "share_lacking_5prime": A.per_gene(A.feature["lacks_5prime"].astype(float)) / A.size,
         "share_lacking_3prime": A.per_gene(A.feature["lacks_3prime"].astype(float)) / A.size}
    big = np.sort(size)[::-1]
    share = big[:int(np.ceil(CFG["top_genes"] * len(big)))].sum() / big.sum()
    return [dict(study=name, genes=int(ok.sum()), quantity=f"spearman_{k}", value=spearmanr(v[ok], size)[0]) for k, v in x.items()] + [
        dict(study=name, genes=int(ok.sum()), quantity="offset_in_top_tenth_of_genes", value=share)]


def gene_table(A, scored):
    """Per gene of one study: cells, share of cells whose product differs, and the most frequent pair of main isoforms."""
    c = np.array([r["coding"] for r in scored])
    x = np.array([r["differs"][0] for r in scored])
    n = c.sum(0)
    keep = np.flatnonzero(n >= CFG["consistent_cells"] * len(scored))
    pairs = [Counter((r["top"][g], r["ref"][g]) for r in scored if r["coding"][g]).most_common(1)[0][0] for g in keep]
    a, b = (np.array([p[i] for p in pairs], int) for i in (0, 1))
    return pd.DataFrame(dict(gene=A.gene[A.start[keep]], name=A.name[A.start[keep]], cells=n[keep], differs=np.nanmean(x[:, keep], 0),
                             short_main=A.transcripts[a], long_main=A.transcripts[b], short_aa=A.amino_acids[a],
                             long_aa=A.amino_acids[b], product=np.array(CLASSES)[A.classes(a, b)])).set_index("gene")


def across_studies(tables, tpm):
    """Genes whose product differs in most cells of every study, against independent studies, and the list with one pair of isoforms."""
    common = sorted(set.intersection(*(set(t.index) for t in tables.values())))
    f = np.array([(t.differs.reindex(common) >= CFG["consistent_share"]).values for t in tables.values()])
    rng = np.random.default_rng([G.CFG["seed"], 77])
    rows = []
    names = list(tables)
    for use in [(0, 1, 2), (0, 1), (0, 2), (1, 2)]:
        drawn = [np.all([rng.permutation(f[i]) for i in use], axis=0).sum() for _ in range(CFG["permutations"])]
        rows.append(dict(studies=" and ".join(names[i] for i in use), genes=len(common), observed=int(f[list(use)].all(0).sum()),
                         expected=np.mean(drawn), largest_permuted=int(max(drawn)), **{f"differs_{names[i]}": int(f[i].sum()) for i in use}))

    def same(g, column):
        return bool(set.intersection(*({base(x) for x in t.at[g, column].split(",")} for t in tables.values())))
    keep = [g for g, x in zip(common, f.all(0)) if x and same(g, "short_main") and same(g, "long_main")]
    last = tables["GTEx"].loc[keep]
    out = last[["name", "product", "short_main", "long_main", "short_aa", "long_aa"]].assign(gtex_tpm=tpm.reindex(keep).values)
    for n, t in tables.items():
        out[f"cells_{n}"], out[f"differs_{n}"] = t.cells.reindex(keep).values, t.differs.reindex(keep).values
    return rows, out.sort_values("gtex_tpm", ascending=False).reset_index()


def cohort_row(tissue):
    """GTEx samples without long reads: genes whose main isoform and product change with calibration."""
    d, A = D, ISO
    x, s = np.load(T.COHORT, mmap_mode="r"), pd.read_csv(T.NAMES, sep="\t")
    by = np.flatnonzero((d.s.tissue == tissue) & d.use)
    covered = np.isfinite(d.short[by]).any(0)[d.start] & A.protein_coding
    parts = []
    for i in np.flatnonzero((s.tissue == tissue) & ~s.short.isin(d.s.short)):
        q = usage(x[:, i], d.start)
        a, b = A.top(q), A.top(calibrated_usage(q, d.short[by], d.long[by], d.start, G.CFG["weight"]))
        has = covered & (a >= 0)
        c = A.classes(a, b)[has]
        parts.append((has.sum(), (c != 0).mean(), np.isin(c, DIFFERS).mean(), (c == 2).mean()))
    p = np.array(parts)
    return dict(tissue=tissue, samples=len(p), genes=p[:, 0].mean(), main_isoform_changed=p[:, 1].mean(), product_changed=p[:, 2].mean(),
                product_changed_min=p[:, 2].min(), product_changed_max=p[:, 2].max(), other_protein=p[:, 3].mean())


def criteria(product, library, features):
    low = product.dropna(subset=["lo_minus_library"])
    rows = [("B1", "different predicted products in more than a tenth of protein-coding genes", product.lo_short > CFG["min_share"]),
            ("B2", "more than between two long-read libraries of the sample", pd.concat([low.lo_minus_library, library.lo]) > 0),
            ("B3", "calibration lowers the share", product.lo_minus_calibrated > 0)]
    for f in FEATURES:
        x = features[features.feature == f]
        up = (x["shift"] > 0).mean() >= 0.5
        rows.append(("B4", f"{f}: {'more' if up else 'less'} usage in long reads" if f != "length" else
                     f"length: {'longer' if up else 'shorter'} isoforms in long reads", x.ci_lo > 0 if up else x.ci_hi < 0))
    return pd.DataFrame([dict(code=c, statement=t, passed=int(x.sum()), cells=len(x), result="pass" if x.all() else "fail") for c, t, x in rows])


# ---------------------------------------------------------------------------------------------------------------

def analyse(studies, d, names, annotation, tpm, tissues, out=OUT):
    """studies: SG-NEx and LongBench; d: GTEx data; names: transcripts per GTEx row; annotation: study -> transcripts."""
    global D, ISO
    iso = {S.name: Isoforms(S.gene, S.transcripts, annotation[S.name]) for S in studies}
    iso["GTEx"] = Isoforms(d.gene, names, annotation["GTEx"])
    D, ISO = d, iso["GTEx"]
    scored = {S.name: [score(iso[S.name], u) for u in study_units(S)] for S in studies}
    scored["GTEx"] = [score(iso["GTEx"], u) for u in gtex_units(d)]
    by = {k: v for n in scored for k, v in cells(scored[n]).items()}
    jobs = [(k, *x) for k, x in enumerate(by.items())]
    with Pool(4) as pool:
        product = pd.DataFrame(pool.map(product_row, jobs, chunksize=1))
        features = pd.DataFrame([r for p in pool.map(feature_rows, jobs, chunksize=1) for r in p])
        cohort = pd.DataFrame(pool.map(cohort_row, tissues, chunksize=1))
    library = pd.DataFrame(library_rows(iso["GTEx"], d))
    offsets = {S.name: np.array([S.usage[S.library][o] - S.short[o] for o in S.short if o in S.usage[S.library]]) for S in studies}
    offsets["GTEx"] = d.long[d.use] - d.short[d.use]
    across, genes = across_studies({n: gene_table(iso[n], r) for n, r in scored.items()}, tpm)
    tables = dict(product=product, library=library, features=features, pairs=pd.concat([pair_rows(iso[k[0]], k, r) for k, r in by.items()]),
                  unanimous=pd.DataFrame([r for S in studies for r in unanimous_rows(iso[S.name], scored[S.name])]),
                  gene_features=pd.DataFrame([r for n, o in offsets.items() for r in gene_feature_rows(n, iso[n], o)]),
                  across=pd.DataFrame(across), genes=genes, cohort=cohort, criteria=criteria(product, library, features))
    for n, t in tables.items():
        t.to_csv(os.path.join(out, f"biology_{n}.tsv"), sep="\t", index=False, float_format="%.6g")
    print(tables["criteria"].to_string(index=False))
    return tables


def run():
    with Pool(3) as pool:
        annotation = dict(zip(GTF, pool.map(read_annotation, GTF.values())))
    studies, d = [C.sgnex(), C.longbench()], G.load()
    gene, group = G.make_models(G.path("gtex_gencode_v26_gtf"))
    names = pd.Series(list(group)).groupby(np.array(list(group.values()))).agg(",".join).reindex(range(len(gene))).values
    tpm, _ = G.read_table(G.path("gtex_v8_rsem_tpm", True), group, len(gene))
    use = d.s[d.use & d.s.tissue.isin(d.tissues)].short
    analyse(studies, d, names, annotation, tpm[use].groupby(gene).sum().mean(axis=1), d.tissues)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run", action="store_true")
    if p.parse_args().run:
        run()
