"""Download one BAM at a time, check it, reduce it, delete it. Restartable (finished samples are skipped).

  python -m sgnex.fetch_reduce --line Hct116 [--models M.pkl] [--work DIR] [--manifest data_manifest.tsv]

Manifest: a row is added for each BAM before its first download (S3 ETag, size). After the download the row is
updated with the md5 of the file. The S3 ETag of a multipart upload is md5(concat(md5 of each 8 MiB part))-N, so
the download is also checked against that value.
"""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor

from . import reduce as R

PART = 8 * 1024 * 1024


def head(url):
    out = subprocess.run(["curl", "-sSI", url], capture_output=True, text=True, check=True).stdout
    h = {}
    for line in out.splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            h[k.strip().lower()] = v.strip()
    return int(h["content-length"]), h["etag"].strip('"')


def bam_url(bucket, sample, kind):
    if kind == "ont":
        return f"{bucket}/sequencing_data_ont/bam/transcriptome/{sample}/{sample}.bam"
    return f"{bucket}/sequencing_data_illumina/bam/transcriptome/{sample}/{sample}.bam"


def manifest_rows(path):
    with open(path) as f:
        return list(csv.reader(f, delimiter="\t"))


def manifest_upsert(path, row):
    rows = manifest_rows(path)
    for i, r in enumerate(rows):
        if r and r[0] == row[0]:
            rows[i] = row
            break
    else:
        rows.append(row)
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)
    os.replace(tmp, path)


def seg(url, a, b, dest):
    for attempt in range(5):
        cmd = f"curl -sS --fail -r {a}-{b} '{url}' | dd of='{dest}' bs=1M oflag=seek_bytes seek={a} conv=notrunc status=none"
        if subprocess.run(["bash", "-o", "pipefail", "-c", cmd]).returncode == 0:
            return
    raise RuntimeError(f"segment {a}-{b} failed")


def download(url, size, dest, streams=8):
    with open(dest, "wb") as f:
        f.truncate(size)
    step = max(size // (streams * 4), 64 * 1024 * 1024)
    jobs = [(a, min(a + step, size) - 1) for a in range(0, size, step)]
    with ThreadPoolExecutor(streams) as ex:
        list(ex.map(lambda ab: seg(url, ab[0], ab[1], dest), jobs))


def checksums(path):
    full = hashlib.md5()
    parts = hashlib.md5()
    n = 0
    with open(path, "rb") as f:
        while True:
            b = f.read(PART)
            if not b:
                break
            full.update(b)
            parts.update(hashlib.md5(b).digest())
            n += 1
    return full.hexdigest(), f"{parts.hexdigest()}-{n}"


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    cfg = json.load(open(os.path.join(here, "config.json")))
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", required=True)
    W = os.environ.get("SGNEX_WORK", "/tmp/work")
    ap.add_argument("--models", default=W + "/models.pkl")
    ap.add_argument("--work", default=W)
    ap.add_argument("--manifest", default=os.path.join(here, "..", "data_manifest.tsv"))
    ap.add_argument("--out", default=W + "/reduced")
    ap.add_argument("--only", default=None, help="comma list of samples")
    ap.add_argument("--date", default="2026-12-10", help="date for new manifest rows")
    ap.add_argument("--phase", default="sgnex", help="phase for new manifest rows")
    ap.add_argument("--rows-only", action="store_true", help="add the manifest rows and stop")
    a = ap.parse_args()
    line = cfg["lines"][a.line]
    todo = [(s, "ont") for s in line["ont"]] + [(s, "illumina") for s in line["illumina"]]
    if a.only:
        keep = set(a.only.split(","))
        todo = [t for t in todo if t[0] in keep]
    p = cfg["reduce"]
    os.makedirs(a.work + "/bam", exist_ok=True)
    # manifest rows first
    meta = {}
    for s, kind in todo:
        url = bam_url(cfg["bucket"], s, kind)
        size, etag = head(url)
        meta[s] = (url, size, etag, kind)
        mid = "sgnex_bam_" + s
        if not any(r and r[0] == mid for r in manifest_rows(a.manifest)):
            manifest_upsert(a.manifest, [mid, url, str(size), "s3_etag_multipart" if "-" in etag else "s3_etag", etag,
                                         "see github.com/GoekeLab/sg-nex-data for the terms of use",
                                         a.date, a.phase, "transcriptome BAM; streamed to disk, reduced to class counts, deleted; md5 added after download"])
    if a.rows_only:
        return
    for s, kind in todo:
        url, size, etag, _ = meta[s]
        if os.path.exists(f"{a.out}/{s}.stats.json"):
            print("skip", s, flush=True)
            continue
        dest = f"{a.work}/bam/{s}.bam"
        print("download", s, size, flush=True)
        download(url, size, dest)
        subprocess.run(["curl", "-sS", "--fail", "-o", dest + ".bai", url + ".bai"], check=True)
        md5, et = checksums(dest)
        ok = (et == etag) if "-" in etag else (md5 == etag)
        print("md5", md5, "etag_check", ok, flush=True)
        if not ok:
            os.remove(dest)
            raise RuntimeError("checksum mismatch for " + s)
        mid = "sgnex_bam_" + s
        manifest_upsert(a.manifest, [mid, url, str(size), "md5", md5,
                                     "see github.com/GoekeLab/sg-nex-data for the terms of use",
                                     a.date, a.phase, f"transcriptome BAM; md5 computed after download; S3 multipart ETag {etag} reproduced with 8 MiB parts"])
        R.run("long" if kind == "ont" else "short", dest, a.models, s, a.out, 4, p["tau5"], p["tau3"], p["min_aln_frac"], p["min_len"], p["L"])
        os.remove(dest)
        os.remove(dest + ".bai")
        print("deleted", s, flush=True)


if __name__ == "__main__":
    main()
