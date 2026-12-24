# Test of the calibration rule on GTEx tissue samples

Written and committed on 2026-12-24, before any value of the GTEx count tables was opened. The settings are in
`heldout/gtex.json`, the samples in `heldout/gtex_samples.tsv` and the code in `heldout/gtex.py`.

## Why this test exists

The calibration rule (`src/voilr/calibrate.py`) was written after the results on twelve cell lines were known, and its
weight of 1/2 was set then. It therefore needs data that had no part in it. All twelve lines are cultured cells, mostly
from tumours. GTEx is an independent study of primary human tissue, with other donors, another short-read tool (RSEM),
another long-read tool (FLAIR) and another annotation (GENCODE v26). This test asks three questions. Does the rule work in
tissue samples? Do the calibration samples have to come from the same tissue? Is half the offset still better than copied
usage?

## What was known before this commit

- The bucket listing with file sizes and checksums, the README, and the header lines of the tables.
- The transcript names in the first column of the long-read table (149,837 names) and the first rows of the first two
  columns of the short-read table. No column with values was read.
- The tissue of each sample (`GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt`).
- The text of the GTEx long-read paper (Glinos et al. 2022, doi 10.1038/s41586-022-05035-y). It reports nanopore PCR-cDNA
  libraries from 14 tissues with a median of 6.3 million reads, direct cDNA libraries of two fibroblast samples, and a
  median R2 between nanopore and Illumina of 0.75 for genes and 0.57 for transcripts. Some fibroblast lines had been
  passaged between the two sequencing runs.
- All results on SG-NEx and LongBench, including `results/heldout/calibration_*.tsv`.

## Data

| Item | Choice |
| --- | --- |
| Short reads | GTEx v8, RSEM transcript TPM and expected counts |
| Long reads | GTEx v9 long-read release, FLAIR read counts per GENCODE v26 transcript, nanopore PCR-cDNA |
| Access | open tables of the GTEx portal bucket. No controlled-access file |
| Matching | donor and tissue site, the part of the sample name before `-SM-`. Each long-read sample has one short-read sample |
| Samples | 60: nine tissues with 6 or 7 samples (55 samples) and five tissues with one sample |
| Left out | K562 libraries, and the knockdown experiment (`_ctrl`, `_exp`). Five fibroblast samples exist only there |
| Library of a sample | the one without a suffix. `_rep`, `_rep2` (repeats) and `_direct` (direct cDNA) are used only as described below |
| Annotation | GENCODE v26 comprehensive, genes with at least two transcripts, without the chromosome Y copies of the pseudoautosomal genes |
| Merged transcripts | transcripts of a gene with identical exons count as one |
| Missing rows | an annotated transcript without a row in a table has zero reads there |
| Usage | share of a transcript in its gene: RSEM TPM for the short reads, FLAIR counts for the long reads |
| Gene filter, per sample | at least 100 RSEM expected counts and at least 100 long reads in the gene |

A sample with fewer than 500 genes after the filter is left out. A tissue with fewer than three remaining samples counts as
single samples. Everything that is left out is named.

## Method under test

The rule as it stands: mean long-read usage of the calibration samples plus 1/2 of the difference between the short-read usage
of the new sample and the mean short-read usage of the calibration samples, negative values set to zero, each gene scaled to
one. No quantity is fitted. A calibration sample enters for a gene when the gene passes the filter in it.

- *Same tissue*: all other samples of the tissue calibrate. There is one sample per donor in a tissue.
- *Another tissue*: all samples of one other tissue calibrate, without samples of the same donor.
- *Reference*: the long-read usage of the new sample. It never enters its own calibration.
- *Error of a gene*: squared distance between two usage vectors. Errors are means over the genes that pass the filter in the
  new sample and in at least one calibration sample.
- *Copied usage*: the rule with weight 0. *Full offset*: the rule with weight 1.
- *Intervals*: 95% bootstrap intervals over genes of the paired difference, 5,000 draws. For a tissue, the mean over its
  samples of the mean over genes, with all samples of a drawn gene kept together.

## Criteria

| Code | Statement | A cell passes if | Cells |
| --- | --- | --- | --- |
| G1 | Calibration with the same tissue lowers the short-read error | the interval of short minus calibrated error is above 0 | every sample of the nine tissues, 55 |
| G2 | More than half of the squared short-to-long disagreement is an offset shared by the samples of a tissue | the interval of the shared share is above 0.5 | 9 tissues |
| G3 | Calibration with another tissue lowers the short-read error | as G1, mean over the samples of the new tissue | 72 ordered pairs of tissues |
| G4a | Half the offset beats copied usage within a tissue | the interval of copied minus calibrated error is above 0 | 9 tissues |
| G4b | Half the offset beats copied usage from another tissue | the same | 72 |

**The paper says that calibration works in tissue only if G1 passes in full.** It says that the calibration samples may come from
another tissue only if G3 passes in full. It says that half the offset is better than copied usage in GTEx only for the
criterion, G4a or G4b, that passes in full. The share of cells that pass is reported for every criterion, and cells that fail
are named or counted. Results are reported whatever they show.

Reported with no criterion:

- the errors and the main transcript for all weights, for one to six calibration samples, for calibration with all other
  tissues together, and for the five single samples;
- the error over all evaluated genes, where a gene that no calibration sample covers keeps its short-read usage;
- the shared offset over all samples together, and the variance of long-read usage between samples;
- the distance between two libraries of the same sample (eight samples with repeats), which bounds what any method can reach;
- the error against the direct cDNA library of two fibroblast samples, which no calibration has seen;
- genes whose main transcript differs from the calibration samples. The repeat library picks these genes and the first library
  scores them, so that the choice and the score do not share noise.

No panel is tested, because the panels need K-values and read classes for GENCODE v26.

## Rules of conduct

1. One run. No setting, filter or criterion changes after the first value is opened.
2. A code error that stops the run may be fixed. The fix is described in `results/heldout/README.md`. A fix that changes numbers
   is stated with both results.
3. The code was tested on made-up data only (`tests/sgnex/test_gtex.py`).

## Known limits, stated in advance

- The reference is nanopore cDNA alone. Calibration samples and reference share this read type, so the test measures agreement with
  nanopore cDNA and says nothing about accuracy.
- The two read types come from different aliquots of a tissue sample, and for fibroblasts from different passages. This adds
  sample-specific disagreement, which the rule cannot remove.
- All libraries come from one consortium. The test does not cover calibration across studies.
