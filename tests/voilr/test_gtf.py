import gzip
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from voilr import read_gtf_exons  # noqa: E402

GTF = (
    '##comment\n'
    'chr1\tT\tgene\t1\t900\t.\t-\t.\tgene_id "G1"; gene_type "protein_coding";\n'
    'chr1\tT\texon\t101\t200\t.\t-\t.\tgene_id "G1"; transcript_id "T1"; gene_type "protein_coding"; gene_name "A";\n'
    'chr1\tT\texon\t501\t600\t.\t-\t.\tgene_id "G1"; transcript_id "T1"; gene_type "protein_coding"; gene_name "A";\n'
    'chr1\tT\texon\t501\t600\t.\t-\t.\tgene_id "G1"; transcript_id "T2"; gene_type "protein_coding"; gene_name "A";\n'
    'chr1\tT\texon\t1001\t1100\t.\t+\t.\tgene_id "G2"; transcript_id "T3"; gene_type "lncRNA"; gene_name "B";\n'
)


def test_parse_and_orientation(tmp_path):
    p = tmp_path / "x.gtf.gz"
    with gzip.open(p, "wt") as f:
        f.write(GTF)
    g = read_gtf_exons(p)
    assert set(g) == {"G1", "G2"}
    assert g["G1"]["isoforms"]["T1"] == [(-600, -500), (-200, -100)]
    assert g["G2"]["isoforms"]["T3"] == [(1000, 1100)]
    assert g["G1"]["biotype"] == "protein_coding" and g["G2"]["biotype"] == "lncRNA"
    assert set(read_gtf_exons(p, min_isoforms=2)) == {"G1"}
