# Real-data check on SG-NEx

Question: at an equal long-read budget, does a panel chosen by value of information give lower isoform
quantification error than panels chosen by K, K with an expression filter, expression alone, or at random, on real
SG-NEx reads? Results and limits: `results/sgnex/summary.md`.

## Pipeline

| Step | Code | Output (not in git unless stated) |
| --- | --- | --- |
| Inputs: Ensembl 91 GTF, SG-NEx spike-in GTF (filtered to the 69 sequin genes), `spike_in.rds` to TSV; checksums in `config.json` | `inputs.py` | `$SGNEX_WORK/ref/`, `$SGNEX_WORK/spk/` |
| Gene models, Ensembl 91 plus sequin genes | `models.py` (22,137 Ensembl genes plus 69 sequin genes = 22,206 genes with two or more kept isoforms; 163,791 transcripts) | `$SGNEX_WORK/models.pkl` |
| Class matrices for each gene | `mats.py` (uses `voilr.matrices`) | `$SGNEX_WORK/mats.pkl` |
| Checksums of models, matrices and reduced counts | `digest.py`; reference values in `results/sgnex/class_map_digests.tsv` | |
| Download one BAM, check S3 ETag, reduce, delete | `fetch_reduce.py`, `reduce.py` | `$SGNEX_WORK/reduced/*` (small; copied to `results/sgnex/reduced/`) |
| Per test configuration: universe, truth, design inputs | `experiment.py prep` | `$SGNEX_WORK/exp/prep_N.pkl` |
| Panels and replicate loop | `experiment.py run [--variant V]` | `$SGNEX_WORK/exp/reps_N*/rep_*.pkl` |
| Tables and figures | `analyze.py`, `summarize.py`, `figures.py` | `results/sgnex/*.tsv`, `results/sgnex/figures/` |

`SGNEX_WORK` is the working directory (default `/tmp/work`). `SGNEX_OUT` redirects the tables of `analyze.py` (use it for
any re-run, so that `results/sgnex/` is not overwritten). `bash sgnex/rebuild.sh LINE [SAMPLES]` runs the first five
steps from nothing in a fresh `SGNEX_WORK`.

## Rebuilding the reduced data

The class maps must be built with the sequin-only extra annotation. With the full SG-NEx spike-in GTF as the extra
annotation, the rebuild gives 22,213 gene models and class keys that do not match `results/sgnex/reduced/`. Reason: the
committed run used a sequin-only GTF that was filtered by hand (`grep -E 'transcript_id "(R[12]_)'`) from `hg38_sequins_SIRV_ERCCs_longSIRVs_corrected.gtf`. The filter is given here so that the rebuild can be repeated. With the full file, `models.build` replaced every gene that the extra GTF shared
with Ensembl (5,796 genes, in a different isoform order) and added the 7 SIRV genes. This was an input and interface
problem, not a change in a committed result: the committed models, class maps and reduced counts all come from the
sequin-only file.
Check of the cause: with the full file as the extra GTF, the committed K562 long-read keys fail to map for exactly
these numbers (rep 4 run 2: 1,359 of 11,415 genes and 27,054 of 831,834 reads; rep 1 run 2: 30,373
reads; rep 2 run 1: 4,032; rep 2 run 2: 3,817; rep 3 run 1: 7,491). With the sequin-only file nothing is missing.

Fixes: `inputs.py` downloads, checks and filters the files (md5 of the full file, of the filtered file and of the
TSV are in `config.json`); `models.build` now takes only genes named `R1_*` or `R2_*` from the extra GTF and stops
with an error if one of them has an Ensembl id, so both the full file and the filtered file give the same 22,206
models; `digest.py` writes checksums of the models, the matrices and the reduced files. Two input conversions: `spike_in.rds` is converted by `inputs.py` (pyreadr, now in `env/requirements.txt`); `tx.rds` to the K562
salmon CSV is an input of the simulation only (`sim/run_all.sh`) and is not used by `sgnex/`.

Rebuild check (2026-12-10, fresh directory, scripts only): see "Rebuild check" in `results/sgnex/summary.md`.

Settings are in `config.json` (data reduction, samples) and `experiment.json` (experiment). They were written before
the main runs. `tests/sgnex/` checks that the read-class lookups reproduce the class matrices of `voilr.matrices`.

## Read model used for real reads

- Short reads: first mates of the primary alignment of the Illumina transcriptome BAM (STAR). Class = tuple of
  fragments covered by the 150-base window at the leftmost aligned coordinate (the miniQuant region of the rankings).
- Long reads: primary alignment of the ONT transcriptome BAM (minimap2, `map-ont`). A read is kept when at least 100
  transcript bases and half of the read are aligned, and it ends within 50 bases of the annotated 3' end (the
  3'-anchored model of the theory and the rankings). Start within 25 bases of the 5' end counts as full length. Class = set of
  kept isoforms that contain the read path.
- Reads that fail these filters are counted in `*.stats.json` and not used.
