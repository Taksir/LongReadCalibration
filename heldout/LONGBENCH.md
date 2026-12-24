# Outside test on eight LongBench cancer cell lines

Written and committed on 2026-12-24, before any LongBench count was opened. The settings are in `heldout/longbench.json`,
the code in `heldout/longbench.py`, and the learned values in `results/heldout/reference_salmon.tsv.gz`.

## Why this test exists

The held-out test (`heldout/PROTOCOL.md`) used seven cell lines of one consortium, SG-NEx: three to learn the short-read
bias of each gene and four to test it. A bias that belongs to the SG-NEx laboratory would pass that test as well.
LongBench is an independent study with its own cell lines, library kits, sequencing and pipeline. This test asks whether
the values learned from SG-NEx still work there. No quantity is learned from LongBench for the criteria below.

## What was known before this commit

- The bucket listing, file sizes and checksums, and the header line of one count file of each type
  (`Name Length EffectiveLength TPM NumReads` for Salmon; `tname len num_reads` for Oarfish).
- The text of the LongBench preprint (doi 10.1101/2025.09.11.675724): eight lines, Illumina TruSeq, ONT PCR cDNA, ONT
  direct RNA, PacBio Kinnex; Salmon 1.10.2 for short reads; minimap2 and Oarfish 0.6.2 for long reads; GENCODE v44 with
  spike-ins. It reports that transcript-level variation follows the protocol more than the cancer type, that PacBio
  undercounts and ONT cDNA overcounts transcripts below 1 kb, and that Illumina has a lower quantification error than
  PacBio on the SIRV spike-ins.
- All results of the SG-NEx test, including the results with Salmon as the short-read tool
  (`results/heldout/other_tools.tsv`, `usage_change.tsv`). The criteria are statements that held there.

## Data

| Item | Choice |
| --- | --- |
| Lines | H1975, H2228, HCC827, H211, H526, H146, H69, SHP77 (all eight of the study) |
| Files | 32 transcript count matrices, one per line and data type (`data_manifest.tsv`, ids `longbench_*`) |
| Short-read usage | Salmon TPM of a transcript over the TPM of its gene |
| Long-read usage | Oarfish read count of a transcript over the read count of its gene, for each long-read type |
| Annotation | GENCODE v44 comprehensive, genes with at least two transcripts, without chromosome Y copies of the pseudoautosomal genes |
| Merged transcripts | Transcripts of a gene with identical exons count as one, because the tools cannot separate them |
| Gene filter, per line | at least 100 Salmon reads, and at least 100 Oarfish reads in each of the three long-read types |
| K-value | miniQuant's own code on GENCODE v44 (`results/rankings/miniquant_code/gencode_v44_kvalues_gene.tsv.gz`) |

A line with fewer than 1,000 genes after the filter is reported as not tested.

## Learned values

For each gene of the SG-NEx training lines (HCT116 replicate 4, MCF7 replicate 3, K562 replicate 4) the difference between
direct cDNA usage and Salmon usage is taken per transcript. The learned bias b is its squared length, averaged over the
lines. The signed correction is its mean over the lines. Genes and transcripts are matched by Ensembl identifier without
the version number. A LongBench gene without a learned value takes the mean b in the panel search and is left out of the
correlation and of the correction. A transcript that the SG-NEx annotation (Ensembl 91) does not have gets a correction
of zero.

## Method under test

- Estimator: usage = (10 q + x) / (10 + n), where q is the Salmon usage of the gene in the line (floor 0.001) and x the
  long-read counts of its transcripts among n reads.
- Learned panel: the capacity search of the held-out test (`voilr.bias.capacity_panel`), same value function, weight of
  10 reads, abundance from Salmon TPM.
- Comparison panels: largest K; largest K among the more abundant half of the genes; most abundant genes; fewest short
  reads. The two noise-based rules of the held-out test need read classes, which published counts do not contain.
- Reads: drawn without replacement from the ONT PCR cDNA counts, 20 draws, 5,000 reads in total, shared among the panel
  genes in proportion to their ONT cDNA reads. Each read is taken as assigned to its transcript, which is optimistic and
  is the same for every panel.
- Error of a panel: squared distance to the PacBio usage and to the direct RNA usage, mean over all genes of the line.
  ONT cDNA is not a reference for panels, because it supplies the reads.
- Every interval is a 95% bootstrap interval over genes of a paired difference.

## Criteria

Main cell: 500 genes and 5,000 long reads.

| Code | Statement | A cell passes if the interval is above 0 | Cells |
| --- | --- | --- | --- |
| X1 | The bias learned in SG-NEx predicts the Salmon error better than K does | Spearman correlation with the error, learned bias minus K | 8 lines x 3 long-read types = 24 |
| X2a | The learned panel has a lower error than the K-value panel | error of the K panel minus the learned panel | 8 x 2 = 16 |
| X2b | The learned panel has a lower error than the best of the four other rules | same, against the best rule of the cell | 16 |
| X3 | The learned panel with no gene limit has a lower error than sequencing without a panel | same, against no panel | 16 |
| X4 | The signed correction lowers the Salmon error with no new long reads | error of Salmon minus the corrected usage, genes with a learned value | 24 |

**The paper says that the finding holds in an outside study only if X1, X2a and X2b pass in full.** It says that the
correction carries over only if X4 passes in full. Any cell that fails is named in the text. Results are reported
whatever they show.

Reported with no criterion: the 500-gene learned panel against no panel; budgets of 1,000 and 30,000 reads; corrected
usage against usage copied from the SG-NEx lines; the same scores on the transcripts that both annotations share; the
short-read error by depth; the distance between the long-read types; a panel whose bias comes from the other seven
LongBench lines instead of SG-NEx.

Spike-ins: the error of each data type on the seven multi-isoform SIRV genes (Set 4, equal amounts of all isoforms) is
reported with no criterion, because seven genes with one amount pattern cannot decide the question. Sequins are left
out: the study names mixes A and B but the text that could be read does not name the version of the mixes. The limit set
in `heldout/SPIKEIN.md` stays: the paper claims agreement with long reads, not better accuracy.

## Rules of conduct

1. One run. No setting, filter or criterion changes after the first count file is opened.
2. A code error that stops the run may be fixed. The fix is described in `results/heldout/README.md`. A fix that changes
   numbers is stated with both results.
3. The code was tested on made-up data only (`tests/sgnex/test_longbench.py`).

## Known limits, stated in advance

- All eight lines are lung cancer lines, and SG-NEx also consists of human cell lines.
- The long-read counts of each line come from one quantifier. The panel comparison does not test read assignment.
- Long-read usage stands in for the true usage.
