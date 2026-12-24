"""Fetch and prepare the SG-NEx annotation inputs of the SG-NEx pipeline, with checksums.

  python -m sgnex.inputs --work DIR

Writes in DIR/ref and DIR/spk (skips files that already pass their checksum):
  ref/Homo_sapiens.GRCh38.91.gtf   Ensembl 91 annotation (the annotation of the SG-NEx transcriptome BAM files)
  ref/spikein_corrected.gtf        SG-NEx GTF with human genes plus sequin, SIRV, ERCC (downloaded, checked, kept)
  ref/sequin.gtf                   lines of the file above whose transcript_id starts with R1_ or R2_ (sequin genes)
  spk/spike_in.rds, spk/spike_in.tsv   SG-NEx spike-in table and its conversion to a TSV (pyreadr)
Expected checksums are in config.json ("inputs"). The sequin file is the only extra input of `sgnex.models`.
this step was not scripted before; the filter below is the command that produced the committed
`results/sgnex/reduced/` (`grep -E 'transcript_id "(R[12]_)'`).
"""
import argparse
import hashlib
import json
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
SEQUIN_LINE = re.compile(r'transcript_id "R[12]_')


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def fetch(url, dest, md5):
    if os.path.exists(dest) and md5_of(dest) == md5:
        return
    for _ in range(4):
        subprocess.run(["curl", "-sS", "--fail", "-C", "-", "-o", dest, url], check=False)
        if os.path.exists(dest) and md5_of(dest) == md5:
            return
        if os.path.exists(dest):
            os.remove(dest)
    raise RuntimeError(f"checksum mismatch or download failed: {url}")


def filter_sequins(src, dest):
    h = hashlib.md5()
    with open(src) as f, open(dest, "w") as o:
        for line in f:
            if SEQUIN_LINE.search(line):
                o.write(line)
    return md5_of(dest)


def convert_spike_rds(rds, tsv):
    import pyreadr
    df = list(pyreadr.read_r(rds).values())[0]
    df.to_csv(tsv, sep="\t", index=False)


def prepare(work):
    cfg = json.load(open(os.path.join(HERE, "config.json")))["inputs"]
    ref, spk = os.path.join(work, "ref"), os.path.join(work, "spk")
    os.makedirs(ref, exist_ok=True)
    os.makedirs(spk, exist_ok=True)
    fetch(cfg["ensembl91_gtf"]["url"], os.path.join(ref, "Homo_sapiens.GRCh38.91.gtf"), cfg["ensembl91_gtf"]["md5"])
    full = os.path.join(ref, "spikein_corrected.gtf")
    fetch(cfg["spikein_gtf"]["url"], full, cfg["spikein_gtf"]["md5"])
    seq = os.path.join(ref, "sequin.gtf")
    got = filter_sequins(full, seq)
    if got != cfg["sequin_gtf_md5"]:
        raise RuntimeError(f"sequin.gtf md5 {got} differs from the expected {cfg['sequin_gtf_md5']}")
    rds = os.path.join(spk, "spike_in.rds")
    fetch(cfg["spike_in_rds"]["url"], rds, cfg["spike_in_rds"]["md5"])
    convert_spike_rds(rds, os.path.join(spk, "spike_in.tsv"))
    got = md5_of(os.path.join(spk, "spike_in.tsv"))
    if got != cfg["spike_in_tsv_md5"]:
        raise RuntimeError(f"spike_in.tsv md5 {got} differs from the expected {cfg['spike_in_tsv_md5']}")
    print("inputs ok in", work)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", default=os.environ.get("SGNEX_WORK", "/tmp/work"))
    prepare(ap.parse_args().work)
