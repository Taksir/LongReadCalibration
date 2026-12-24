# A few long-read samples calibrate short-read isoform usage across a study

LongReadCalibration holds the analysis code, tests, result tables and test protocols for this study. The manuscript is not in this repository.

Within a study, short-read and long-read isoform usage differ mainly by an offset of each isoform that the samples share.
The offset has one consistent direction: long reads give more usage to longer, protein-coding isoforms with a complete 3'
part. An even spread of ambiguous short reads can account for the shift in coding isoforms and retained introns. The predicted
main protein differs in 14% to 28% of protein-coding genes. A few samples with both read types measure the offset and calibrate the short reads of
the other samples. The claim is agreement with the long-read protocol used, not better accuracy. Targeted panels chosen from
the offset are a secondary result: panels learned in SG-NEx failed in LongBench.

Author: Md Taksir Hasan Majumder, Department of Genetics, University of North Carolina at Chapel Hill (taksir@cs.unc.edu).

## Contents

| Path | Content |
| --- | --- |
| `src/voilr/` | Python package: read model, class matrices, K-value, Fisher information, rankings, estimator, panel policies, stopping rule. `calibrate.py` is the command-line tool for calibration and panel choice, `bias.py` holds the panel rule |
| `heldout/` | Tests of the panel rule in four SG-NEx cell lines and in LongBench, and of the calibration in GTEx tissues, and of the transcript features and predicted proteins behind the offset: rules fixed in advance (`PROTOCOL.md`, `SPIKEIN.md`, `LONGBENCH.md`, `GTEX.md`, `BIOLOGY.md`), settings, code, and the analyses made after the tests |
| `sim/` | Simulation at equal long-read budget and the stopping-rule replay |
| `sgnex/` | Panel experiment on SG-NEx reads (BAM files to class counts, experiment, summaries) |
| `explore/` | Scripts that led to the panel rule, run on the three calibration lines only. No reported number comes from them |
| `theory/` | Statements (`statements.md`), their proof status (`STATUS.md`) and the checks of their authors (`checks/`). The written proofs are part of the manuscript |
| `tests/` | Unit tests and independent numerical checks of the theory (`tests/theory/RESULTS.md` lists them) |
| `results/` | Small result tables and summary figures written by the code. No raw data |
| `figures/` | One script per figure. Each reads files in `results/` and writes a PDF and a PNG next to itself |
| `tables/` | Two scripts that build result tables as LaTeX from files in `results/` |
| `tools/miniquant_k/` | Scripts that run miniQuant's `cal_K_value` on batches of genes (the miniQuant code itself is not included) |
| `env/` | `requirements.txt` and `setup.sh` |
| `data_manifest.tsv` | Every public input file with URL, size and checksum |

## Install and run the tests

You need Python 3 and `curl` (tested with Python 3.13 on Ubuntu 24.04). No R and no root access. Some theory tests
download one public file, the GENCODE v50 annotation (125 MB, from the EBI), check its MD5 and keep it in `/tmp/voi_data`
(set `VOI_DATA_DIR` to use another folder). The other tests run without network access once the packages are installed.
Run these commands in the repository root:

```
python3 -m venv .venv
. .venv/bin/activate
pip install -r env/requirements.txt
export PYTHONPATH=src:.
python -m pytest tests -q
```

A successful run ends with `131 passed` and may list warnings. It took 6 to 16 minutes on 4 cores, nearly all of it
in `tests/theory`.

To run one group only:

| Command | What it tests |
| --- | --- |
| `python -m pytest tests/voilr -q` | the package: GTF reading, panel rule and policies, calibration tool, stopping rule |
| `python -m pytest tests/sgnex -q` | the data helpers for SG-NEx, LongBench and GTEx |
| `python -m pytest tests/theory -q` | numerical checks of the theory statements (needs the download) |

`tests/theory/RESULTS.md` lists each checked statement, its status, the number of cases and the command that repeats it.
The raw tables of these checks are not stored. `python tests/theory/make_results.py` rebuilds the list after the check
scripts that it names have written them (some take about an hour). The checks of the authors of the statements are
separate scripts: `python theory/checks/run_checks.py` and `python theory/checks/stopping_checks.py`.

To check the figure and table code, which also needs no download:

```
bash figures/make_all.sh
python tables/make_heldout_tables.py
python tables/make_supp_tables.py
```

## Set up to rebuild the results

Rebuilding the results from the public reads needs `samtools`, `minimap2` and `bedtools` in addition to the Python
packages. `bash env/setup.sh` installs all of them on Ubuntu (it uses `apt-get` and expects root). The full runs were made
on 4 cores, with 16 GB of memory and at most 30 GB of disk.

## Calibrate your own study

```
python3 -m voilr.calibrate --short short.tsv --long long.tsv --out usage.tsv --panel panel.tsv --reads 5000 --genes 500
```

Both inputs are tab-separated tables with the columns `gene` and `transcript` and one column per sample: TPM in the
short-read table and read counts in the long-read table. Samples in both tables are the calibration samples, and every other
sample of the short-read table gets a calibrated usage per transcript. `--panel` lists the genes of a targeted long-read run
for each of these samples, for `--reads` on-target long reads and at most `--genes` genes. `--weight` sets the weight of the
short-read change (default 0.5) and `--min-long` the long reads that a gene needs in a calibration sample (default 100).
Calibration samples must come from the same study, with the same library protocols and quantification tools.

A sample from one of nine GTEx tissues that has short reads only can use a table made in advance:

```
python3 -m voilr.calibrate --short short.tsv --means results/heldout/gtex_calibration/Lung.tsv.gz --out usage.tsv
```

The tables hold for RSEM values of GTEx release v8 (GENCODE v26 transcripts). Other libraries or tools have other offsets, so
short reads of another study need calibration samples of that study.

## Input data

All inputs are public. `data_manifest.tsv` has one row per file: URL, size, checksum and the part of the project that uses it. No data file is stored in this repository.

- GENCODE v50 annotation from the EBI FTP site.
- SG-NEx annotation, expression tables and BAM files from the public bucket `sg-nex-data` (see github.com/GoekeLab/sg-nex-data for its documentation and terms of use). BAM files are streamed, reduced to class counts and deleted, so the disk never holds more than one at a time.
- LongBench transcript counts (Salmon and Oarfish) from the public bucket `longbench-data`, also in GEO under GSE303762, and the GENCODE v44 annotation.
- GTEx transcript tables from the open-access bucket of the GTEx portal: RSEM values of release v8, long-read counts of release v9, and the GENCODE v26 annotation. No table with protected data is used.
- The miniQuant supplement from Europe PMC (PMC12346831), which contains the miniQuant source and the K-bin table.

## Rebuilding the results

Every step skips work that is already done, so a stopped run can be started again with the same command. Run all commands from the repository root with `PYTHONPATH=src:.`. Time was recorded for two steps only: the stopping-rule replay takes about 46 seconds per replicate on one core, and one SG-NEx test configuration takes about 15 minutes for its replicate loop. The other steps were not timed.

### K-values from miniQuant's own code

`results/rankings/miniquant_code/README.md` describes the run and gives the licence note. The K tables it produced are in `results/rankings/miniquant_code/`. The miniQuant code has its own licence (PolyForm Noncommercial 1.0.0) and is not included here. To repeat the run, take the code from the miniQuant supplement and use `tools/miniquant_k/batch_gtf.py` and `tools/miniquant_k/run_batches.sh`.

### Test in four held-out cell lines

The learned bias and usage of 5,049 genes are in `results/heldout/reference.tsv.gz`. The first block below rebuilds that
file and repeats the spike-in check. The second block is the test, and it can start from the file as given. `EXPR` is the SG-NEx table
`combinedExpressionDataTranscript_19June2023.rds`. `heldout/external.R` needs R with the package `data.table`.

```
export SGNEX_WORK=/path/to/fresh/directory
export PYTHONPATH=src:.
for LINE in Hct116 MCF7 K562; do bash sgnex/rebuild.sh $LINE; done
for N in 0 1 2 3 4 5; do python3 -m sgnex.experiment prep --test $N; done
python3 -m heldout.run reference
python3 -m heldout.spikein
```

```
for LINE in A549 HepG2 H9 HEYA8; do bash sgnex/rebuild.sh $LINE; done
mkdir -p $SGNEX_WORK/external
Rscript heldout/external.R EXPR $SGNEX_WORK/external A549,HepG2,H9,HEYA8
for LINE in A549 HepG2 H9 HEYA8; do
  python3 -m heldout.run prep --line $LINE
  python3 -m heldout.run test --line $LINE
done
python3 -m heldout.run summary
```

The analyses made after the test choose no setting and have no pass rule. Each is one command:

```
for M in crossline bias_model library_share main_isoform misfit reference_size thinning; do python3 -m heldout.$M; done
```

The analyses with Salmon and RSEM, the full offset and the comparison of long-read tools run one line at a time:

```
for M in other_tools correct_first reference_tools; do
  for LINE in A549 HepG2 H9 HEYA8; do python3 -m heldout.$M --line $LINE; done
  python3 -m heldout.$M --collect
done
python3 -m heldout.budget_intervals
```

### Test in LongBench

```
python3 -m heldout.longbench --reference
python3 -m heldout.longbench --models
python3 -m heldout.longbench --download
for LINE in H1975 HCC827 H2228 H211 H526 H69 H146 SHP77; do python3 -m heldout.longbench --line $LINE; done
python3 -m heldout.longbench --collect
python3 -m heldout.longbench_followup
python3 -m heldout.reference_tools --compare
python3 -m heldout.copied_usage
python3 -m heldout.calibration
python3 -m heldout.calibration_checks
```

`--models` reads the GENCODE v44 annotation from `$SGNEX_WORK/ref/gencode.v44.annotation.gtf.gz` (or `--gtf FILE`) and the K-values of GENCODE v44 in `results/rankings/miniquant_code/`. The last five commands are the analyses
made after this test. `heldout.calibration` and `heldout.calibration_checks` write the calibration tables of both studies.

### Test in GTEx tissue

```
python3 -m heldout.gtex --samples
python3 -m heldout.gtex --download
python3 -m heldout.gtex --run
python3 -m heldout.gtex_cohort --download
python3 -m heldout.gtex_cohort --run
```

`--download` streams the open-access tables of the GTEx portal, compares each with its checksum in `data_manifest.tsv` and keeps
only the columns of the samples in use. The two commands of `heldout.gtex_cohort` make the calibration tables of the nine tissues
and apply them to the samples with short reads only.

`heldout/PROTOCOL.md`, `heldout/SPIKEIN.md`, `heldout/LONGBENCH.md`, `heldout/GTEX.md` and `heldout/BIOLOGY.md` are kept as they were written before the scores were computed. Settings:
`heldout/config.json`. Results and limits: `results/heldout/README.md`. Set `HELDOUT_OUT=DIR` to write the tables to
another folder.

### Transcript features and predicted proteins

```
python3 -m heldout.biology --run
```

It uses the usage estimates of the tests above and estimates nothing again. Questions, definitions and criteria are in
`heldout/BIOLOGY.md`. The tables are `results/heldout/biology_*.tsv`.

```
python3 -m heldout.biology_spread --run
```

A check added after these results: the shifts that an even spread of ambiguous reads would give, written to
`results/heldout/biology_spread.tsv`.

### Genome-wide rankings

```
python3 -m voilr.rankings run --annotation gencode.v50.annotation.gtf.gz --cache WORK/gencode_genes.pkl --work WORK/gencode
python3 -m voilr.rankings run --annotation Homo_sapiens.GRCh38.91.gtf --cache WORK/ens91_genes.pkl --work WORK/ens91 \
    --expr WORK/k562_salmon_sr.csv --sample GIS_K562_Illumina_Rep3-Run1
python3 -m voilr.analyze --gencode WORK/gencode --ens91 WORK/ens91 --mq-xlsx MOESM3.xlsx \
    --mq-k results/rankings/miniquant_code/gencode_v50_kvalues_gene.tsv.gz \
    --mq-k-ens results/rankings/miniquant_code/ensembl91_kvalues_gene.tsv.gz --out results/rankings
```

`k562_salmon_sr.csv` has the columns `tx_name, gene_name, estimates, runname, ntotal` of method `salmon_sr` for cell line K562, taken from the SG-NEx table `combinedExpressionDataTranscript_19June2023.rds`. The two K tables are in `results/rankings/miniquant_code/`. The script stops with an error when a named input file is missing, because a missing K table would change the K ranking. Reading the miniQuant spreadsheet needs `openpyxl` (in `env/requirements.txt`). Details and caveats: `results/rankings/summary.md`.

### Simulation at equal budget

`WORKDIR` holds `ens91_genes.pkl` (pickle of `voilr.gtf.read_gtf_exons` on the Ensembl 91 GTF) and `k562_salmon_sr.csv`.

```
bash sim/run_all.sh WORKDIR
```

The settings are in `sim/config.json` (40 replicates for the main run, 16 for each variant). Each replicate is one shard, so the run can be stopped and continued. The script writes the tables into `results/sim/`, including the tables of the fewest-short-reads and matched-size baselines (`results/sim/added/`, from `sim/added_tables.py`) and the diagnostics of the Fisher form at the true usage (`sim/diag_oracle.py`, `sim/diag_oracle_prior.py`). Summary and caveats: `results/sim/summary.md`.

The two added baselines are the last two policies in the main, pilot10, design_rep4 and design_indep lists in `sim/config.json`. Run each simulation variant in a fresh output directory.
Existing shards are skipped. A subset run cannot add arms to a previously written shard.

### SG-NEx experiment

```
export SGNEX_WORK=/path/to/fresh/directory
for LINE in Hct116 MCF7 K562; do bash sgnex/rebuild.sh $LINE; done
for N in 0 1 2 3 4 5; do        # the six test configurations of sgnex/experiment.json
  python3 -m sgnex.experiment prep --test $N
  python3 -m sgnex.experiment run --test $N
  python3 -m sgnex.experiment run --test $N --only lowdepth,invvar_gridsize --tag added
  for V in design_alt ff_est01 ff_est03 ot80; do
    python3 -m sgnex.experiment run --test $N --variant $V
  done
done
python3 -m sgnex.analyze
for V in design_alt ff_est01 ff_est03 ot80; do python3 -m sgnex.analyze --variant $V; done
python3 -m sgnex.summarize
python3 -m sgnex.added_tables
python3 -m sgnex.figures
```

The variants are defined in `sgnex/experiment.json`: `design_alt` designs the panel from another Illumina replicate, `ff_est01` and `ff_est03` give the estimator and the design a full-length share of 0.1 or 0.3, and `ot80` sends 20% of the reads off target. `sgnex.summarize` reads the tables of all four variants. `sgnex.added_tables` writes the tables of the two added baselines and the per-cell-line view into `results/sgnex/added/`.

`sgnex/rebuild.sh` downloads and checks the annotation inputs, builds the gene models and class matrices, downloads each BAM file in turn, reduces it to class counts and deletes it. `sgnex/README.md` explains the inputs, in particular the sequin annotation. Set `SGNEX_OUT=DIR` to write the tables somewhere other than `results/sgnex/`; `sgnex.analyze`, `sgnex.summarize`, `sgnex.added_tables` and `sgnex.figures` all use it. `sgnex.added_tables` also reads the main-run tables `policy_runs.tsv.gz` and `panel_fed.tsv` from the same output directory. Settings: `sgnex/config.json` and `sgnex/experiment.json`. Summary and caveats: `results/sgnex/summary.md`.

### Stopping-rule replay

```
python3 sim/stopping_calibrate.py --universe WORKDIR/universe.pkl --out sim/stopping_lambda.json
python3 sim/run_stopping.py --universe WORKDIR/universe.pkl --out WORKDIR/stopping
python3 sim/analyze_stopping.py --run WORKDIR/stopping --out results/stopping
```

Settings: `sim/stopping_config.json` and `sim/stopping_lambda.json`. Summary and caveats: `results/stopping/summary.md`.

### Figures and tables

`bash figures/make_all.sh` runs the sixteen figure scripts, `make_main1_depth.py` to `make_main6_needs.py` and
`make_fig1_overview.py` to `make_fig10_longbench.py`. `python tables/make_heldout_tables.py` and
`python tables/make_supp_tables.py` write the tables into `tables/`.

## Licence

The code in this repository is under the MIT licence (`LICENSE`). This covers the Python package, the scripts, the tests and
the result tables that the code writes. Tables derived from SG-NEx, GENCODE and Ensembl data keep the terms of their
sources (see `data_manifest.tsv`). The miniQuant code is not included and keeps its own licence.

## How to cite

Md Taksir Hasan Majumder. A few long-read samples calibrate short-read isoform usage across a study.

## Use of AI

The author used AI tools for literature searching, language editing, error checking and code writing.
