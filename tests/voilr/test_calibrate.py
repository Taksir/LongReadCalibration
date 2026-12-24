import numpy as np
import pandas as pd
import pytest

from voilr import calibrate as C

GENE = np.array(["a", "a", "b", "b", "b"])


def test_shared_offset_is_removed():
    """Short reads that carry the same offset in every sample give back the change of the new sample."""
    start, offset = C.gene_start(GENE), np.array([0.2, -0.2, 0.1, 0.1, -0.2])
    long = np.array([[0.4, 0.6, 0.3, 0.2, 0.5], [0.5, 0.5, 0.2, 0.3, 0.5]])
    new = np.array([0.35, 0.65, 0.3, 0.3, 0.4])
    assert np.allclose(C.calibrated_usage(new + offset, long + offset, long, start, 1.0), new)
    assert np.allclose(C.calibrated_usage(new + offset, long + offset, long, start, 0.0), long.mean(0))
    assert np.allclose(C.calibrated_usage(new + offset, long + offset, long, start), (new + long.mean(0)) / 2)
    d = offset ** 2
    assert np.allclose(C.learned_bias(long + offset, long, start), [d[:2].sum(), d[2:].sum()])


def test_uncovered_gene_keeps_short_reads_and_usage_sums_to_one():
    start = C.gene_start(GENE)
    long, q = np.array([[np.nan, np.nan, 0.0, 0.1, 0.9]]), np.array([0.7, 0.3, 0.1, 0.8, 0.1])
    u = C.calibrated_usage(q, np.array([[0.5, 0.5, 0.8, 0.1, 0.1]]), long, start)
    assert np.allclose(u[:2], q[:2]) and np.isclose(u[2:].sum(), 1) and u.min() >= 0


def test_rows_of_a_gene_must_be_adjacent():
    with pytest.raises(ValueError):
        C.gene_start(["a", "b", "a"])


def test_command_line(tmp_path):
    rng, rows = np.random.default_rng(1), []
    for g in range(60):
        bias = 0.4 if g < 20 else 0.0
        for t, sign in (("1", 1), ("2", -1)):
            u = 0.5 + sign * bias
            rows.append((f"g{g:02d}", f"g{g:02d}.{t}", 10 * u, 10 * u, *rng.binomial(1000, 0.5, 1)))
    d = pd.DataFrame(rows, columns=["gene", "transcript", "cal", "new", "long"])
    d[["gene", "transcript", "cal", "new"]].to_csv(tmp_path / "s.tsv", sep="\t", index=False)
    d[["gene", "transcript", "long"]].rename(columns={"long": "cal"}).to_csv(tmp_path / "l.tsv", sep="\t", index=False)
    C.main(["--short", str(tmp_path / "s.tsv"), "--long", str(tmp_path / "l.tsv"), "--out", str(tmp_path / "u.tsv"),
            "--panel", str(tmp_path / "p.tsv"), "--reads", "400", "--genes", "20"])
    u, p = pd.read_csv(tmp_path / "u.tsv", sep="\t"), pd.read_csv(tmp_path / "p.tsv", sep="\t")
    assert list(u.columns) == ["gene", "transcript", "new"] and np.allclose(u.groupby("gene").new.sum(), 1)
    assert (u.new - 0.5).abs().max() < 0.1
    assert set(p.gene) <= {f"g{g:02d}" for g in range(20)} and len(p) > 0


def test_table_of_means_gives_the_same_usage(tmp_path):
    """Means made from the calibration samples replace them, also when two transcripts share a row."""
    short = pd.DataFrame(dict(gene=["a", "a", "b", "b", "b"], transcript=["a1.2", "a2.1", "b1.1", "b2.1", "b3.4"], cal=[6.0, 4, 5, 3, 2], new=[7.0, 3, 1, 5, 4]))
    long = pd.DataFrame(dict(gene=short.gene, transcript=short.transcript, cal=[300, 700, 100, 200, 700]))
    q, m = short.groupby("gene").cal.transform(lambda x: x / x.sum()), long.groupby("gene").cal.transform(lambda x: x / x.sum())
    means = pd.DataFrame(dict(gene=short.gene, transcript=["a1", "a2", "b1", "b2", "b3"], short=q, long=m))
    means["bias"] = ((q - m) ** 2).groupby(means.gene).transform("sum")
    for name, t in (("s", short), ("l", long), ("m", means)):
        t.to_csv(tmp_path / f"{name}.tsv", sep="\t", index=False)
    run = ["--short", str(tmp_path / "s.tsv"), "--out", str(tmp_path / "u.tsv"), "--panel", str(tmp_path / "p.tsv"), "--reads", "20", "--genes", "2"]
    C.main(run + ["--long", str(tmp_path / "l.tsv")])
    u, p = pd.read_csv(tmp_path / "u.tsv", sep="\t"), pd.read_csv(tmp_path / "p.tsv", sep="\t")
    C.main(run + ["--means", str(tmp_path / "m.tsv")])
    v, w = pd.read_csv(tmp_path / "u.tsv", sep="\t"), pd.read_csv(tmp_path / "p.tsv", sep="\t")
    assert np.allclose(u.new, v.new) and p.equals(w[w["sample"] == "new"].reset_index(drop=True))
    two = pd.DataFrame(dict(gene=["b", "b"], transcript=["b1,b2", "b3"], short=[0.8, 0.2], long=[0.3, 0.7], bias=0.5))
    two.to_csv(tmp_path / "m.tsv", sep="\t", index=False)
    C.main(run[:4] + ["--means", str(tmp_path / "m.tsv")])
    assert np.allclose(pd.read_csv(tmp_path / "u.tsv", sep="\t").new, [0.3 + 0.5 * (0.6 - 0.8), 0.7 + 0.5 * (0.4 - 0.2)])
