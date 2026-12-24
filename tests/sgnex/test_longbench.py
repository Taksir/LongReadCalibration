"""heldout/longbench.py on made-up genes: names, merged transcripts, and recovery of a planted bias."""
import gzip
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from heldout import longbench as LB  # noqa: E402


def exon(gid, tid, s, e, chrom="chr1"):
    return f'{chrom}\tX\texon\t{s}\t{e}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{tid}"; gene_name "g";\n'


@pytest.fixture()
def world(tmp_path, monkeypatch):
    """120 genes with 3 isoforms (isoform 3 has a duplicate with the same exons), one single-isoform and one PAR_Y gene."""
    rng = np.random.default_rng(1)
    gtf, ref, k, tid, truth, seen, rho = [], [], [], [], [], [], []
    for i in range(120):
        gid = f"ENSG{i:011d}"
        a, b = 1000 * i + 1, 1000 * i + 900
        ts = [f"ENST{10 * i + j:011d}" for j in range(4)]
        for j, (s, e) in enumerate([(a, b), (a, b - 100), (a, b - 200), (a, b - 200)]):
            gtf.append(exon(gid + ".3", ts[j] + ".1", s, e))
        u = rng.dirichlet([2, 2, 2])
        d = np.array([1, -1, 0]) * (0.3 if i % 3 == 0 else 0.02) * min(1, u[0] / 0.3)       # long minus short usage
        d[1] = -d[0]
        ref += [(gid, ts[j], 3, (d ** 2).sum(), d[j], u[j]) for j in range(3)]               # duplicate not in SG-NEx
        k.append((gid + ".3", float(rng.uniform(1, 50))))
        tid += [t + ".1" for t in ts]
        truth += [u[0], u[1], u[2], 0]
        seen += list(np.maximum(u - d, 0)) + [0]
        rho += [rng.lognormal(0, 1)] * 4
    gtf += [exon("ENSG09999999999.1", "ENST09999999999.1", 5, 90), exon("ENSG00000000000.3_PAR_Y", "ENST00000000000.1_PAR_Y", 1, 900, "chrY"),
            exon("ENSG00000000000.3_PAR_Y", "ENST00000000001.1_PAR_Y", 1, 800, "chrY")]
    (tmp_path / "a.gtf").write_text("".join(gtf))
    pd.DataFrame(ref, columns=["gene", "transcript", "lines", "bias", "delta", "long"]).to_csv(tmp_path / "r.tsv.gz", sep="\t", index=False)
    pd.DataFrame(k, columns=["Gene", "SR_generalized_condition_number"]).to_csv(tmp_path / "k.tsv.gz", sep="\t", index=False)
    rho = np.array(rho) / np.sum(rho[::4])
    names = [f"{t}|G|x|" for t in tid] + ["ENST00000000000.1_PAR_Y|G|", "SIRV101", "SIRV102", "SIRV4001", "R1_11_1"]
    os.makedirs(tmp_path / "lb" / "raw")

    def put(kind, usage, depth):
        x = np.r_[np.array(usage) * rho * depth, 7, 30, 30, 9, 9]
        cols = dict(Name=names, Length=1, EffectiveLength=1, TPM=x, NumReads=x) if kind == "ill" else dict(tname=names, len=1, num_reads=x)
        with gzip.open(tmp_path / "lb" / "raw" / f"longbench_{kind}_bulk_X.tsv.gz", "wt") as f:
            pd.DataFrame(cols).to_csv(f, sep="\t", index=False)
    put("ill", seen, 3e6)
    for t in LB.LONG:
        put(t, truth, 1e6)
    monkeypatch.setattr(LB, "WORK", str(tmp_path / "lb"))
    monkeypatch.setattr(LB, "CFG", {**LB.CFG, "panel_size": 20, "budget": 200, "budgets": [200], "bootstrap": 400, "bootstrap_rank": 100})
    models, group = LB.make_models(tmp_path / "a.gtf", tmp_path / "k.tsv.gz", tmp_path / "r.tsv.gz")
    x, info, sirv = LB.load_line("X", models, group)
    return models, group, x, info, sirv


def line(world):
    models, _, x, _, _ = world
    return LB.Line(models, x["ill"]["tpm"], x["ill"]["reads"], {t: x[t]["reads"] for t in LB.LONG})


def test_models_merge_identical_transcripts_and_drop_par_y(world):
    models, group, x, info, _ = world
    assert models.gene.nunique() == 120 and (models.groupby("gene").size() == 3).all()
    assert group["ENST00000000002"] == group["ENST00000000003"] and "ENST00000000000.1_PAR_Y" not in group
    assert "ENST09999999999" not in group and models.shared.all() and models.K.notna().all()
    assert info[0]["matched_rows"] == 480 and info[0]["human_rows"] == 481
    assert np.isclose(info[0]["human_reads"] - info[0]["matched_reads"], 7)


def test_usage_and_correction(world):
    L = line(world)
    assert L.G == 120 and np.allclose(np.add.reduceat(L.q, L.start), 1)
    assert np.allclose(L.err(L.q, "pb"), L.bias, atol=1e-9)
    assert np.allclose(L.err(L.corrected(), "pb"), 0, atol=1e-9)


def test_panels_and_criteria(world):
    L = line(world)
    t = LB.analyse(L, "X", others=L.bias)
    s = t["scores"].set_index(["truth", "score"]).spearman
    assert s["PacBio", "learned_bias"] > 0.95 > 0.5 > s["PacBio", "K"]      # planted values have many ties
    p = t["panels"].query("truth == 'PacBio'").set_index("panel")
    assert p.at["learned", "error"] < p.loc[LB.RULES].error.min()
    assert np.isclose(p.at["same_study", "error"], p.at["learned", "error"]) and p.at["none", "panel_genes"] == 120
    c = LB.criteria(t)
    assert c.groupby("criterion").size().to_dict() == {"X1": 3, "X2a": 2, "X2b": 2, "X3": 2, "X4": 3}
    assert c[c.criterion.isin(["X1", "X2a", "X4"])].passed.all()


def test_panel_error_matches_the_formula(world):
    """With exact usage as truth the simulated error of a gene follows bias (k/(k+n))^2 + v n/(k+n)^2."""
    L = line(world)
    LB.CFG["replicates"] = 400
    S = np.array([int(np.argmax(L.reads["ont"][L.start]))])
    base, out = LB.panel_error(L, S, 30, ["pb"])
    a = slice(L.start[S[0]], L.start[S[0]] + 3)
    u = L.usage["pb"][a]
    want = base["pb"][S[0]] * (10 / 40) ** 2 + (1 - (u ** 2).sum()) * 30 / 40 ** 2
    assert np.isclose(out["pb"][S[0]], want, rtol=0.15)
    assert np.allclose(np.delete(out["pb"], S), np.delete(base["pb"], S))


def test_sirv(world):
    s = LB.sirv_table(world[4])
    assert set(s.gene) == {"SIRV1"} and np.allclose(s.error, 0) and (s.isoforms == 2).all()


def test_learning_inside_the_study(world, monkeypatch):
    """A second line with the same planted difference: the learned bias is the real one, and the correction removes it."""
    from heldout import longbench_followup as F
    L = line(world)
    monkeypatch.setattr(F, "LINES", {"a": L, "b": line(world), "c": line(world)})
    monkeypatch.setattr(F, "N", len(L.keep))
    one = F.learn(["a"], "b")
    assert np.allclose(one["b"], L.err(L.q, "ont")) and np.allclose(one["long"], L.usage["ont"])
    assert np.allclose(L.err(F.corrected(L, one["delta"]), "ont"), 0, atol=1e-9)
    assert np.allclose(F.residual_bias(["a", "c"], "b"), 0, atol=1e-9)
    assert np.allclose(F.corrected(L, np.full(len(L.q), np.nan)), L.q)
    old = L.prior.copy()
    F.panel_error(L, F.corrected(L, one["delta"]), np.arange(3), 30, 30)
    assert np.allclose(L.prior, old) and LB.CFG["kappa_short"] == 10
