"""The extra (spike-in) GTF may not replace Ensembl genes."""
import pytest

from sgnex.models import build
import pickle


def _gtf(path, rows):
    with open(path, "w") as f:
        for gid, tid, s, e in rows:
            f.write(f'1\tx\texon\t{s}\t{e}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{tid}";\n')


MAIN = [("G1", "T1", 1, 300), ("G1", "T2", 1, 200), ("G1", "T2", 400, 600)]


def test_only_sequin_genes_are_added(tmp_path):
    _gtf(tmp_path / "main.gtf", MAIN)
    # the extra file holds a reordered copy of G1 (other isoform order), a sequin gene and a SIRV gene
    _gtf(tmp_path / "extra.gtf", [("G1", "T2", 1, 200), ("G1", "T2", 400, 600), ("G1", "T1", 1, 300),
                                  ("R1_1", "R1_1_1", 1, 300), ("R1_1", "R1_1_2", 1, 250),
                                  ("SIRV1", "SIRV101", 1, 300), ("SIRV1", "SIRV102", 1, 250)])
    build(str(tmp_path / "main.gtf"), str(tmp_path / "m.pkl"), extra_gtf=str(tmp_path / "extra.gtf"))
    M = pickle.load(open(tmp_path / "m.pkl", "rb"))["models"]
    assert [m["gid"] for m in M] == ["G1", "R1_1"]
    assert M[0]["tids"] == ["T1", "T2"] and M[1]["spike"] and not M[0]["spike"]


def test_clash_with_main_annotation_is_an_error(tmp_path):
    _gtf(tmp_path / "main.gtf", MAIN + [("R1_1", "A", 1, 300), ("R1_1", "B", 1, 250)])
    _gtf(tmp_path / "extra.gtf", [("R1_1", "R1_1_1", 1, 300), ("R1_1", "R1_1_2", 1, 250)])
    with pytest.raises(ValueError):
        build(str(tmp_path / "main.gtf"), str(tmp_path / "m.pkl"), extra_gtf=str(tmp_path / "extra.gtf"))
