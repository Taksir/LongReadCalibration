"""heldout/gtex.py on made-up genes: sample matching, table cutting, merged transcripts and recovery of a planted offset."""
import gzip
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from heldout import gtex as G  # noqa: E402

TISSUES = ["Liver", "Lung", "Muscle"]


def exon(gid, tid, s, e, chrom="chr1"):
    return f'{chrom}\tX\texon\t{s}\t{e}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{tid}"; gene_name "g";\n'


def test_match_samples():
    long = ["transcript", "GTEX-AB1-0011-R10A-SM-1", "GTEX-AB1-0011-R10A-SM-1_rep", "GTEX-CD2-0008-SM-2_direct", "GTEX-CD2-0008-SM-2",
            "GTEX-EF3-0008-SM-3_ctrl", "GTEX-EF3-0008-SM-3_exp", "K562_ampure"]
    short = ["transcript_id", "gene_id", "GTEX-AB1-0011-R10a-SM-9", "GTEX-CD2-0008-SM-8", "GTEX-EF3-0008-SM-7"]
    d = G.match_samples(long, short, {"GTEX-AB1-0011-R10a-SM-9": "Brain", "GTEX-CD2-0008-SM-8": "Cells"}).set_index("tissue")
    assert list(d.index) == ["Brain", "Cells"]
    assert d.short["Brain"] == "GTEX-AB1-0011-R10a-SM-9" and d.repeats["Brain"] == "GTEX-AB1-0011-R10A-SM-1_rep"
    assert d.long["Cells"] == "GTEX-CD2-0008-SM-2" and d.direct["Cells"] == "GTEX-CD2-0008-SM-2_direct"


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """160 genes with 3 isoforms (isoform 3 has a duplicate), 13 samples in 3 tissues and one single sample.

    Short-read usage is the true usage minus an offset that is the same in every sample, plus noise."""
    work = tmp_path_factory.mktemp("gtex")
    rng = np.random.default_rng(3)
    n, gtf, tid = 160, [], []
    for i in range(n):
        gid, a, b = f"ENSG{i:011d}.2", 1000 * i + 1, 1000 * i + 900
        ts = [f"ENST{10 * i + j:011d}.4" for j in range(4)]
        gtf += [exon(gid, t, a, e) for t, e in zip(ts, (b, b - 100, b - 200, b - 200))]
        tid += ts
    gtf += [exon("ENSG09999999999.1", "ENST09999999999.1", 5, 90), exon("ENSG00000000000.2_PAR_Y", "ENST00000000000.4_PAR_Y", 1, 900, "chrY"),
            exon("ENSG00000000000.2_PAR_Y", "ENST00000000001.4_PAR_Y", 1, 800, "chrY")]
    offset = rng.normal(0, 0.15, (n, 3))
    offset -= offset.mean(1, keepdims=True)
    centre = rng.dirichlet([4, 4, 4], n)
    names, tables = [], dict(tpm={}, expected={}, long={})
    for t in [*TISSUES, "Pancreas"]:
        tissue = centre + rng.normal(0, 0.03, (n, 3))
        for k in range(4 if t != "Pancreas" else 1):
            u = np.maximum(tissue + rng.normal(0, 0.02, (n, 3)), 0.001)
            u /= u.sum(1, keepdims=True)
            q = np.maximum(u - offset + rng.normal(0, 0.02, (n, 3)), 0.001)
            q /= q.sum(1, keepdims=True)
            depth = rng.lognormal(6.5, 0.8, n)[:, None]
            split = lambda x: np.c_[x[:, :2], x[:, 2] / 2, x[:, 2] / 2].ravel()  # noqa: E731, B023
            s = f"GTEX-D{len(names)}-0{k}26"
            r = dict(tissue=t, sample=s, short=s + "-SM-A", long=s + "-SM-B", repeats=s + "-SM-B_rep" if k == 0 else "", direct="")
            names.append(r)
            tables["tpm"][r["short"]], tables["expected"][r["short"]] = split(q * depth) / 7, split(q * depth) * 3
            tables["long"][r["long"]] = np.rint(split(u * depth))
            if r["repeats"]:
                tables["long"][r["repeats"]] = rng.poisson(split(u * depth))
    pd.DataFrame(names).to_csv(work / "samples.tsv", sep="\t", index=False)
    index = [*tid, "ENST09999999999.1", "ENST00000000000.4_PAR_Y"]
    ids = dict(tpm="gtex_v8_rsem_tpm", expected="gtex_v8_rsem_expected_count", long="gtex_v9_long_counts")
    for k, x in tables.items():
        d = pd.DataFrame({c: np.r_[v, 5, 1e6] for c, v in x.items()}, index=index)
        if k == "long":
            d = d.drop(index=[tid[5]])                # a transcript without a row counts as zero reads
        with gzip.open(work / (ids[k] + ".gz"), "wt") as f:
            if k != "long":
                f.write(f"#1.2\n{len(d)}\t{d.shape[1]}\n")
                d.insert(0, "gene_id", "x")
            f.write(d.assign(other=1).to_csv(sep="\t", index_label="transcript", lineterminator="\r\n" if k == "long" else "\n"))
    with gzip.open(work / "gtex_gencode_v26_gtf.gz", "wt") as f:
        f.write("".join(gtf))
    p = pytest.MonkeyPatch()
    p.setattr(G, "WORK", str(work))
    p.setattr(G, "SAMPLES", str(work / "samples.tsv"))
    p.setattr(G, "CFG", {**G.CFG, "min_genes": 50, "bootstrap": 300})
    for k, i in ids.items():
        G.cut_columns(G.path(i), G.path(i, True), 0 if k == "long" else 2, list(tables[k]))
    out = work / "out"
    out.mkdir()
    r = G.run(str(out))
    yield r, G.D, tables, out
    p.undo()


def test_tables(world):
    _, d, tables, _ = world
    assert len(d.gene) == 160 * 3                      # duplicates merged, single-isoform and PAR_Y genes left out
    assert list(d.s.role[-4:]) != ["tissue"] * 4 and (d.s.role == "single sample").sum() == 1
    i = 0
    x = tables["long"][d.s.long[i]].reshape(-1, 4).copy()
    x[1, 1] = 0                                        # the missing row
    x[:, 2] += x[:, 3]
    x = x[:, :3]
    ok = np.isfinite(d.long[i][d.start])
    assert ok.sum() > 100 and (x.sum(1)[ok] >= 100).all()
    assert np.allclose(d.long[i].reshape(-1, 3)[ok], (x / x.sum(1, keepdims=True))[ok])
    q = tables["tpm"][d.s.short[i]].reshape(-1, 4)
    assert np.allclose(d.short[i].reshape(-1, 3)[ok][:, 0], (q[:, 0] / q.sum(1))[ok])


def test_recovers_planted_offset(world):
    r, d, _, out = world
    e = r["error"]
    assert (e.calibration_samples[e.source == "same"] == 3).all() and (e.calibration_samples[e.source == "other"] >= 8).all()
    assert (e.error_calibrated < 0.4 * e.error_short).all() and (e.genes <= e.genes_evaluated).all()
    assert r["offset"].set_index("tissue").shared_share.loc[TISSUES].min() > 0.8
    assert list(r["criteria"].result[:3]) == ["pass"] * 3 and list(r["criteria"].cells) == [12, 3, 6, 3, 6]
    assert sorted(os.listdir(out)) == sorted(f"gtex_{n}.tsv" for n in r)
    same = e[(e.source == "same") & (e.tissue == "Liver")]
    row = r["tissue"].set_index(["tissue", "source"]).loc[("Liver", "same")]
    assert np.isclose(row.short_minus_calibrated, same.short_minus_calibrated.mean())
    assert row.lo_short < row.short_minus_calibrated < row.hi_short


def test_weights_numbers_and_libraries(world):
    r, _, _, _ = world
    w = r["weight"].pivot_table(index=["sample", "source"], columns="weight", values="error")
    e = r["error"][r["error"].source.isin(["same", "other"])].set_index(["sample", "source"])
    for name, k in (("copied", 0.0), ("calibrated", 0.5), ("full_offset", 1.0)):
        assert np.allclose(w[k], e[f"error_{name}"].reindex(w.index))
    k = r["number"].pivot_table(index="sample", columns="calibration_samples", values="error")
    s = e.xs("same", level=1).reindex(k.index)
    assert np.allclose(k[0], s.error_short) and np.allclose(k[3], s.error_calibrated) and (k[1] < k[0]).all()
    lib = r["library"]
    assert set(lib.kind) == {"repeat"} and lib["sample"].nunique() == 3 and (lib.between_libraries < lib.error_short)[lib.group == "all"].all()


def test_main_transcript(world):
    _, d, _, _ = world
    u = np.full(len(d.gene), np.nan)
    u[:3], u[6:9] = [0.2, 0.5, 0.3], [0.4, 0.4, 0.2]
    assert list(d.top(u)[:3]) == [1, -1, 6]
