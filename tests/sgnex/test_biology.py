"""heldout/biology.py on made-up genes: annotation, classes of isoform pairs, features and a planted change of the protein."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from heldout import biology as Y  # noqa: E402
from heldout import biology_spread as W  # noqa: E402
from heldout import calibration as C  # noqa: E402
from heldout import gtex as G  # noqa: E402


def lines(gid, tid, exons, cds=(), kind="protein_coding", strand="+", gene_type="protein_coding", tag=""):
    a = f'gene_id "{gid}"; transcript_id "{tid}"; gene_type "{gene_type}"; gene_name "{gid[-3:]}"; transcript_type "{kind}"; tag "basic";{tag}'
    return [f"chr1\tX\t{f}\t{s + 1}\t{e}\t.\t{strand}\t.\t{a}\n" for f, x in (("exon", exons), ("CDS", cds)) for s, e in x]


def write(path, rows):
    path.write_text("#x\n" + "".join(rows))
    return str(path)


FULL = [(0, 100), (200, 300), (400, 500), (600, 900)]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_annotation_and_classes(tmp_path, strand):
    def m(x):                           # the same gene on the minus strand
        return sorted((1000 - e, 1000 - s) for s, e in x) if strand == "-" else x
    iso = [("T1.3", FULL, [(50, 100), (200, 300), (400, 450)], "protein_coding", ""),            # full length
           ("T2.1", [(250, 300), *FULL[2:]], [(250, 300), (400, 450)], "protein_coding", ' tag "cds_start_NF";'),    # lacks the 5' part
           ("T3.1", [*FULL[:2], (400, 480)], [(50, 100), (200, 300), (400, 450)], "protein_coding", ""),             # lacks the 3' part
           ("T4.1", [(0, 100), *FULL[2:]], [(50, 100), (400, 450)], "protein_coding", ""),       # skips an internal exon
           ("T5.1", [(0, 100), (200, 500), (600, 900)], [], "retained_intron", ""),
           ("T6.1", [(0, 100), (200, 300), (440, 500), (600, 900)], [(50, 100), (200, 300), (440, 450)], "nonsense_mediated_decay", ""),
           ("T7.1", [(650, 900)], [], "processed_transcript", "")]
    rows = [x for t, e, c, k, tag in iso for x in lines("ENSG1.1", t, m(e), m(c), k, strand, tag=tag)]
    a = Y.read_annotation(write(tmp_path / "a.gtf", rows + lines("ENSG1.1_PAR_Y", "T9.1_PAR_Y", FULL)))
    assert set(a) == {f"T{i}" for i in range(1, 8)}
    A = Y.Isoforms(["ENSG1"] * 7, [f"T{i}" for i in range(1, 8)], a)
    assert list(A.coding) == [True] * 4 + [False] * 3 and list(A.complete) == [True, False] + [True] * 5
    assert list(A.length) == [600, 450, 280, 500, 700, 560, 250] and A.amino_acids[0] == 200 // 3
    # T6 shares its last introns with nobody: the 5' end of its third exon differs from the others
    assert list(A.feature["lacks_5prime"]) == [False, True, False, False, False, False, True]
    assert list(A.feature["lacks_3prime"]) == [False, False, True, False, False, False, False]
    assert list(A.feature["retained_intron"]).index(True) == 4 and list(A.feature["nmd"]).index(True) == 5
    names = lambda i, j: Y.CLASSES[A.classes(np.array([i]), np.array([j]))[0]]  # noqa: E731
    assert names(0, 0) == "same_isoform" and names(0, 2) == "same_protein" and names(0, 3) == "other_protein"
    assert names(0, 1) == "undetermined" and names(0, 4) == "coding_by_short_only" and names(5, 3) == "coding_by_long_only"
    assert names(4, 5) == "neither_coding" and A.classes(np.array([-1]), np.array([0]))[0] == -1
    where = lambda i, j: Y.PARTS[Y.part(A.exons[i], A.exons[j])]  # noqa: E731
    assert [where(0, j) for j in (0, 1, 2, 3, 6)] == ["transcript_ends", "first_introns", "last_introns", "first_introns", "one_unspliced"]
    assert where(0, 5) == "internal_introns"


def test_merged_row_takes_the_complete_coding_transcript(tmp_path):
    rows = (lines("G1", "A", FULL, kind="processed_transcript") + lines("G1", "B", FULL, [(0, 90)], tag=' tag "cds_end_NF";')
            + lines("G1", "C", FULL, [(0, 60)]) + lines("G1", "E", FULL[:2], [(0, 60)]))
    A = Y.Isoforms(["G1", "G1"], ["A,B,C", "E"], Y.read_annotation(write(tmp_path / "a.gtf", rows)))
    assert list(A.amino_acids) == [20, 20] and A.complete.all() and A.classes(np.array([0]), np.array([1]))[0] == 1


def test_shifts(tmp_path):
    rows = (lines("G1", "A", FULL, [(0, 60)]) + lines("G1", "B", FULL[1:], kind="retained_intron")
            + lines("G2", "C", FULL, [(0, 60)]) + lines("G2", "E", FULL[:3], [(0, 60)]))
    A = Y.Isoforms(["G1", "G1", "G2", "G2"], list("ABCE"), Y.read_annotation(write(tmp_path / "a.gtf", rows)))
    x = A.shifts(np.array([0.2, 0.8, 0.5, 0.5]), np.array([0.7, 0.3, 0.5, 0.5]))
    f = {n: x[i] for i, n in enumerate(Y.FEATURES)}
    assert np.isclose(f["length"][0], np.log2((0.7 * 600 + 0.3 * 500) / (0.2 * 600 + 0.8 * 500))) and f["length"][1] == 0
    assert np.isclose(f["coding"][0], 0.5) and np.isnan(f["coding"][1]) and np.isclose(f["retained_intron"][0], -0.5)
    assert np.isclose(f["lacks_5prime"][0], -0.5) and np.isnan(f["lacks_5prime"][1]) and np.isclose(f["lacks_3prime"][1], 0)


def test_even_spread(tmp_path):
    rows = (lines("G1", "A", FULL, [(0, 60)]) + lines("G1", "B", FULL[1:], kind="retained_intron")
            + lines("G2", "C", FULL, [(0, 60)]) + lines("G2", "E", FULL[:3], [(0, 60)]) + lines("G2", "F", FULL[:2], kind="retained_intron"))
    A = Y.Isoforms(["G1", "G1", "G2", "G2", "G2"], list("ABCEF"), Y.read_annotation(write(tmp_path / "a.gtf", rows)))
    long, even = np.array([0.9, 0.1, 0.8, 0.1, 0.1]), np.array([1 / 2] * 2 + [1 / 3] * 3)
    short = 0.7 * long + 0.3 * even
    unit = dict(study="x", cell="y", truth="z", est=[short], long=long, ok=np.array([True, True]))
    r = pd.DataFrame(W.unit_rows(A, unit)).set_index("feature")
    assert np.allclose(r.spread_weight, 0.3) and np.allclose(r.spread, r.observed, equal_nan=True)     # the planted spread is found
    assert r.observed["length"] > 0 and r.observed["coding"] > 0 and r.observed["retained_intron"] < 0
    assert (r.concentration_short < r.concentration_long).all() and (r.focused_share == 0).all()
    g = np.array([1])
    assert W.others(A, g, np.array([0, 2]), False) == 1 and W.others(A, g, np.array([0, 3]), True) == 0.5
    r = pd.DataFrame(W.unit_rows(A, {**unit, "est": [np.array([0.9, 0.1, 0.0, 0.0, 1.0])]})).set_index("feature")
    assert (r.focused_share == 1).all() and np.allclose(r.focused, r.observed, equal_nan=True) and np.allclose(r.random_longer, 1)


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """240 genes with 3 isoforms. In every third gene short reads prefer isoform 2, which encodes another protein.

    Isoform 3 is a retained intron or marked for decay. The offset is the same in all samples and studies."""
    work = tmp_path_factory.mktemp("biology")
    rng = np.random.default_rng(5)
    n, rows, gene, tid = 240, [], [], []
    for i in range(n):
        at = lambda x: [(s + 2000 * i, e + 2000 * i) for s, e in x]  # noqa: E731, B023
        g, ts = f"ENSG{i:05d}", [f"ENST{3 * i + j:05d}" for j in range(3)]
        rows += lines(g, ts[0], at(FULL), at([(50, 100), (200, 260)])) + lines(g, ts[1], at(FULL[1:]), at([(210, 300), (400, 420)]))
        rows += lines(g, ts[2], at([(0, 300), *FULL[2:]]), kind=["retained_intron", "nonsense_mediated_decay"][i % 2])
        gene, tid = gene + [g] * 3, tid + ts
    annotation = Y.read_annotation(write(work / "a.gtf", rows))
    swap = np.arange(n) % 3 == 0
    centre = np.tile([0.75, 0.15, 0.10], (n, 1))
    offset = np.where(swap[:, None], [0.6, -0.5, -0.1], [0.05, -0.05, 0.0])

    def draw(x):
        x = np.maximum(x + rng.normal(0, 0.02, (n, 3)), 0.001)
        return (x / x.sum(1, keepdims=True)).ravel()

    def study(name, names, library, types):
        long = {t: {o: draw(centre) for o in names} for t in types}
        return C.Study(name, np.array(gene), {o: draw(centre - offset) for o in names}, long, library, types, transcripts=np.array(tid))
    studies = [study("SG-NEx", [*C.H.CFG["training"], *(t["line"] for t in C.H.CFG["tests"])], "direct_cDNA", ["direct_cDNA", "direct_RNA", "PacBio"]),
               study("LongBench", list("abcd"), "ONT_cDNA", ["ONT_cDNA", "ONT_direct_RNA", "PacBio"])]
    s, tpm, long, cohort = [], {}, {}, []
    for t in ("Liver", "Lung"):
        for k in range(4):
            name = f"GTEX-{t}{k}-1"
            s.append(dict(tissue=t, sample=name, short=name + "-S", long=name + "-L", repeats=name + "-R" if k == 0 else "", direct=""))
            tpm[name + "-S"] = 1000 * draw(centre - offset)
            long[name + "-L"], long[name + "-R"] = 1000 * draw(centre), 1000 * draw(centre)
        cohort += [(t, f"{t}-new{k}", 1000 * draw(centre - offset)) for k in range(5)]
    p = pytest.MonkeyPatch()
    p.setattr(G, "CFG", {**G.CFG, "min_genes": 50, "bootstrap": 300})
    p.setattr(Y, "CFG", {**Y.CFG, "permutations": 50})
    d = G.Data(pd.DataFrame(s), np.array(gene), pd.DataFrame(tpm), pd.DataFrame(tpm), pd.DataFrame(long))
    np.save(work / "c.npy", np.array([x for _, _, x in cohort], np.float32).T)
    pd.DataFrame([x[:2] for x in cohort], columns=["tissue", "short"]).to_csv(work / "c.tsv", sep="\t", index=False)
    p.setattr(Y.T, "COHORT", str(work / "c.npy"))
    p.setattr(Y.T, "NAMES", str(work / "c.tsv"))
    out = work / "out"
    out.mkdir()
    r = Y.analyse(studies, d, np.array(tid), dict.fromkeys(["SG-NEx", "LongBench", "GTEx"], annotation),
                  pd.Series(np.arange(n), index=gene[::3]), d.tissues, str(out))
    yield r, out, swap
    p.undo()


def test_finds_the_planted_change(world):
    r, out, swap = world
    assert sorted(os.listdir(out)) == sorted(f"biology_{n}.tsv" for n in r)
    p = r["product"]
    assert len(p) == 12 + 12 + 2 and np.allclose(p.product_differs_short, 1 / 3) and np.allclose(p.short_other_protein, 1 / 3)
    assert (p.product_differs_calibrated == 0).all() and p.product_differs_library.notna().sum() == 16
    assert np.allclose(p[[f"short_{c}" for c in Y.CLASSES]].sum(axis=1), 1)
    assert len(r["library"]) == 2 and np.allclose(r["library"].short_minus_library, 1 / 3)
    c = r["criteria"].set_index("statement")
    assert (c.result[:3] == "pass").all() and list(c.cells[:3]) == [26, 18, 26]
    f = r["features"].groupby("feature")["shift"].mean()
    assert f["lacks_5prime"] < -0.15 and f["retained_intron"] < 0 and f["coding"] > 0 and f["nmd"] < 0


def test_other_tables(world):
    r, _, swap = world
    u = r["unanimous"]
    assert len(u) == 8 and np.allclose(u.long_types_agree, 1) and np.allclose(u.product_differs, 1 / 3)
    a = r["across"]
    assert a.observed[0] == swap.sum() and a.expected[0] < swap.sum() / 3
    g = r["genes"]
    assert len(g) == swap.sum() and g.gtex_tpm.is_monotonic_decreasing and set(g["product"]) == {"other_protein"}
    assert np.allclose(r["cohort"].product_changed, 1 / 3) and list(r["cohort"].samples) == [5, 5]
    w = r["pairs"][r["pairs"].part == "first_introns"]
    assert np.allclose(w.share, 1) and (w.long_main_longer == 1).all()
    assert (r["gene_features"].genes == 240).all()
