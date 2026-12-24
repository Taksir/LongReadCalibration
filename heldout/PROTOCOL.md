# Held-out test of panels chosen from short-read bias

Written and committed on 2026-12-24, before any read file or expression value of the four test lines was opened. Only
file names, file sizes and checksums of these lines were read before this commit.

## Why this test exists

The paper's value search predicts the short-read error from read depth. On the SG-NEx reads of HCT116, MCF7 and K562
that search removed little error and lost to a ranking by posterior variance. Exploratory work on the same three lines
(`explore/`, `results/explore/`) gave a reason and a candidate remedy:

- the short-read usage error does not fall with depth, so it is a bias and not sampling noise;
- the bias of a gene is similar in different cell lines;
- panels chosen by a bias learned in other cell lines removed more error than the K-value panel.

Many designs, estimators and settings were tried on these three lines. The exploratory numbers are therefore not
evidence for the remedy. This test uses four lines that played no part in that work.

## Data

| Line | Test replicate (long reads that a panel can buy) | Design short reads | Long-read truth |
| --- | --- | --- | --- |
| A549 | direct cDNA replicate 3 | Illumina replicate 3 | direct cDNA replicates 1, 2, 5 |
| HepG2 | direct cDNA replicate 4 | Illumina replicate 4 | direct cDNA replicates 1, 5 |
| H9 | direct cDNA replicate 2 | Illumina replicate 2 | direct cDNA replicates 1, 3, 4 |
| HEYA8 | direct cDNA replicate 1 | Illumina replicate 1 | direct cDNA replicates 2, 3 |

The rule for the test replicate is the lowest replicate number that has both read types. Files are listed in
`sgnex/config.json` and `data_manifest.tsv`. Read reduction, gene models, class matrices, gene filters (at least 100
short reads in the design replicate, at least 100 pooled truth reads, full-rank long-read matrix) and the K-value are
those of the paper, with no change. Spike-in genes are left out. Genes also need a direct-RNA estimate.

Two truths are primary: (1) usage from the pooled other direct-cDNA replicates, and (2) usage from the direct-RNA runs
of the same line (NanoCount values of the SG-NEx expression file). Truth 2 shares neither library type nor quantifier
with the test reads. PacBio usage (bambu, genes with at least 20 CPM) is a secondary truth where a line has it.

Learned quantities come from `results/heldout/reference.tsv.gz` (HCT116 replicate 4, MCF7 replicate 3, K562 replicate
4; md5 4a4591bc362e4645facd192153c1e808), which is committed with this file.

## Method under test

- Estimator: joint estimate in which the short reads weigh at most 10 reads per gene.
- `learned` panel: greedy capacity search (`voilr.bias.capacity_panel`) on the value
  b (1 - (10 / (10 + n))^2) - v n / (10 + n)^2, where b is the mean squared short-read error of the gene in the three
  training lines (the mean over genes if the gene has no reference), v = 1 - sum of squared usages, n = expected reads.
- All genes have equal weight. Error is the squared error of the usage vector, averaged over all genes in the universe.
- Reads are drawn without replacement from the test replicate, 20 draws, all on target. All panels get the same budget,
  the same estimator and the same read seeds.

## Hypotheses and pass rules

Main cell: 500 genes, 5,000 long reads. Intervals are 95% bootstrap intervals over genes of the paired difference.

| Code | Statement | Passes if |
| --- | --- | --- |
| H1a | The learned panel removes more error than the K-value panel | interval above 0 in all 4 lines, both truths (8 of 8) |
| H1b | It also beats the best of six other rules: K, K among expressed genes, expression, fewest short reads, posterior variance, the paper's value search | interval above 0 against the best rule of each cell, 8 of 8 |
| H2 | A learned panel with no gene limit beats sequencing without a panel at equal on-target reads | interval above 0, 8 of 8 |
| H3 | Short-read usage error does not fall with depth, for Salmon and RSEM | error of the deepest fifth at least half that of the shallowest fifth, 16 of 16 (sampling noise alone predicts a ratio near 0.1) |
| H4 | The capped estimator beats both the full joint estimate and long reads alone | lower error at 2 and at 8 long reads per gene, 16 of 16 |
| H5a | Usage taken from the training lines beats the line's own short reads, with no new long reads | lower error, 8 of 8 |
| H5b | If that reference is the prior, a panel of genes whose short-read usage moved beats no panel and the K-value panel | interval above 0, 8 of 8 (direct-cDNA truth) |

**The result counts as a clear win only if H1a and H1b both pass in full.** Every other outcome is reported as mixed or
negative. H2 to H5 are reported whatever they show.

Secondary, with no pass rule: PacBio truth; panel sizes 200, 500 and free; budgets 1,000, 5,000 and 30,000; the full
and long-only estimators; half of the reads off target.

## Rules of conduct

1. One run. No setting, filter, sample or rule changes after the first test file is opened.
2. A code error that stops a run may be fixed. The fix is described in `results/heldout/README.md`, and a fix that
   changes numbers is stated with both results.
3. A line that cannot be downloaded or has fewer than 500 genes after filtering is reported as not tested.
4. The earlier results of the paper, including those where the value search loses, stay in the paper.

## Known limits, stated in advance

- The test lines come from the same consortium, library kits and pipeline as the training lines.
- Panel reads are drawn from whole-transcriptome runs. No capture experiment is simulated beyond the off-target case.
- Long-read usage is a proxy for the true usage. The three long-read types differ from each other as well.
- H5a means that a project with a public long-read reference may need few new long reads for average usage. That is a
  limit on the practical value of any panel, and it is reported next to H1.
