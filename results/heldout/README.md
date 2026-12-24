# Held-out test: results

The rules are in `heldout/PROTOCOL.md`. They were written before any read of the four lines was opened.
Each line was scored once. No setting, filter or rule changed, and no code fix was needed.

## Outcome

H1a and H1b pass in full, so the test counts as a clear win under the rule set in advance. The win is about agreement with
long-read usage. The spike-in check below does not confirm better accuracy.

| Code | Statement | Passed |
| --- | --- | --- |
| H1a | The learned panel removes more error than the K-value panel | 8 of 8 |
| H1b | It also beats the best of six other rules in each cell | 8 of 8 |
| H2 | A learned panel with no gene limit beats sequencing without a panel | 8 of 8 |
| H3 | Short-read error does not fall with depth, for Salmon and RSEM | 16 of 16 |
| H4 | The capped estimator beats the full joint estimate and long reads alone, at 2 and 8 long reads per gene | 16 of 16 |
| H5a | Usage copied from the training lines beats the line's own short reads | 8 of 8 |
| H5b | With that copy as the prior, a panel of genes that moved beats no panel and the K-value panel | 8 of 8 |

Line-by-line values are in `summary.tsv`.

## Main cell: 500 genes, 5,000 long reads

"Error" is the squared error of the usage vector, averaged over genes. The panel columns give the error that each panel
removes. Brackets give 95% bootstrap intervals over genes. PacBio is a secondary truth with no pass rule.

| Line | Truth | Genes | Error, short reads | Learned | K | Best other rule | No panel | Learned minus K | Learned minus best other | Learned minus no panel |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A549 | direct cDNA | 1,783 | 0.252 | 0.123 | 0.046 | 0.064 (fewest short reads) | 0.108 | 0.076 (0.064 to 0.089) | 0.058 (0.049 to 0.068) | 0.015 (0.005 to 0.025) |
| A549 | direct RNA | 1,783 | 0.243 | 0.084 | 0.019 | 0.051 (fewest short reads) | 0.067 | 0.065 (0.054 to 0.076) | 0.032 (0.024 to 0.041) | 0.017 (0.007 to 0.025) |
| A549 | PacBio | 807 | 0.346 | 0.061 | 0.036 | 0.048 (K, expressed genes) | 0.067 | 0.025 (0.009 to 0.041) | 0.013 (-0.005 to 0.031) | -0.007 (-0.023 to 0.009) |
| HepG2 | direct cDNA | 1,431 | 0.258 | 0.132 | 0.066 | 0.082 (K, expressed genes) | 0.127 | 0.067 (0.054 to 0.080) | 0.050 (0.036 to 0.065) | 0.005 (-0.006 to 0.015) |
| HepG2 | direct RNA | 1,431 | 0.248 | 0.090 | 0.028 | 0.060 (fewest short reads) | 0.078 | 0.062 (0.050 to 0.075) | 0.030 (0.020 to 0.040) | 0.012 (0.003 to 0.021) |
| HepG2 | PacBio | 749 | 0.334 | 0.079 | 0.055 | 0.065 (K, expressed genes) | 0.095 | 0.024 (0.006 to 0.043) | 0.014 (-0.005 to 0.034) | -0.016 (-0.031 to -0.001) |
| H9 | direct cDNA | 5,813 | 0.240 | 0.046 | 0.010 | 0.017 (expression) | 0.040 | 0.036 (0.031 to 0.041) | 0.028 (0.023 to 0.034) | 0.005 (0.001 to 0.010) |
| H9 | direct RNA | 5,813 | 0.232 | 0.026 | -0.001 | 0.011 (fewest short reads) | 0.023 | 0.027 (0.023 to 0.031) | 0.015 (0.011 to 0.019) | 0.002 (-0.001 to 0.006) |
| HEYA8 | direct cDNA | 4,865 | 0.242 | 0.055 | 0.012 | 0.020 (expression) | 0.044 | 0.043 (0.037 to 0.048) | 0.034 (0.028 to 0.041) | 0.011 (0.006 to 0.017) |
| HEYA8 | direct RNA | 4,865 | 0.242 | 0.032 | 0.000 | 0.015 (fewest short reads) | 0.026 | 0.032 (0.027 to 0.037) | 0.017 (0.013 to 0.022) | 0.007 (0.002 to 0.011) |
| HEYA8 | PacBio | 2,217 | 0.355 | 0.017 | 0.004 | 0.011 (expression) | 0.024 | 0.013 (0.006 to 0.021) | 0.006 (-0.002 to 0.014) | -0.007 (-0.014 to 0.000) |

## Findings that limit the result

- The paper's own value search (`voi_capacity`) removes the least error of the seven
  chosen panels against direct cDNA in all four lines. Against direct RNA it is last in A549 and HepG2, and the K-value
  panel is last in H9 and HEYA8.
- Sequencing without a panel is a strong rival. The learned panel beats it in 6 of 8
  primary cells and ties in 2 (HepG2 against direct cDNA, H9 against direct RNA). Against PacBio the learned panel beats K
  in 3 of 3 lines, ties with no panel in A549 and HEYA8, and loses to it in HepG2.
- With 30,000 long reads, sequencing without a panel removes more error than any
  500-gene panel in all four lines, against both primary truths (`*_grid.tsv`).
- Usage copied from the training lines, with no new long reads, has an error of 0.013 to 0.018 against direct cDNA. The
  line's own short reads have 0.241 to 0.268. After the learned panel the error is still 0.125 to 0.194. A line needs 32
  to 256 long reads per gene to match the copy.
- The learned panel needs the same training lines as the copy. Wherever that panel can be built, copying usage gives a
  smaller error. A panel then helps only for genes whose usage changes between samples.
- When the copy is the prior, a panel of genes that moved (H5b) removes 0.0014 to 0.0032 of error, which is 9% to 19% of
  what is left.
- The long-read types disagree with each other. With 256 direct cDNA reads per gene, the error against PacBio is 0.19 to 0.27. The
  short reads have 0.30 to 0.32.

## Spike-in check

The rules are in `heldout/SPIKEIN.md`, written before scoring. Results are in `spikein_*.tsv`.

| Code | Statement | Result | Passed |
| --- | --- | --- | --- |
| S1 | Genes with a larger short-to-long distance have a larger error against the known mix | Spearman 0.607 (0.254 to 0.807) | yes |
| S2 | A few long reads with the capped estimator improve on short reads alone | gain 0.002 (-0.007 to 0.013) at 2 reads, 0.009 (-0.009 to 0.029) at 8 | no |
| S3 | The capped estimator beats the full joint estimate and long reads alone | one of four intervals is above 0 | no |
| S4 | A panel chosen from learned bias beats the K-value panel | 0.007 (-0.003 to 0.018) | no |

S2 and S4 fail, so the consequence written in advance applies. The four-line test shows agreement with long reads. It does
not show better accuracy. The check has 23 genes, so it is also weak evidence against the method.

## Files

| File | Content |
| --- | --- |
| `<line>_panels.tsv` | Main cell, all panels, three truths, paired intervals |
| `<line>_grid.tsv` | Panel sizes 200, 500 and free, budgets 1,000 to 30,000, three estimators |
| `<line>_curves.tsv` | Error by number of long reads per gene and estimator |
| `<line>_depth.tsv` | Short-read error by fifth of read depth, for Salmon, RSEM and the paper's estimator |
| `summary.tsv` | Pass or fail for each hypothesis, line and truth |
| `reference.tsv.gz` | Learned bias and usage from HCT116, MCF7 and K562 |
| `reference_salmon.tsv.gz` | Per transcript, from the same three lines: learned bias of the gene with Salmon as the short-read tool, mean signed difference (direct cDNA minus Salmon) and mean direct cDNA usage. Input of `heldout/LONGBENCH.md` |

Commands: `python3 -m heldout.run prep --line LINE`, `python3 -m heldout.run test --line LINE`, then
`python3 -m heldout.run summary`. Set `PYTHONPATH=src:.` and `SGNEX_WORK` first.

## Descriptive tables made after the test

These tables were written after the four lines had been scored. They choose no setting and have no pass rule.

| File | Content | Script |
| --- | --- | --- |
| `crossline.tsv` | Spearman correlation of short-read error between the training lines, and of five gene scores with the short-read error of each test line (genes with a reference) | `heldout/crossline.py` |
| `crossline_fifths.tsv` | Short-read error by fifth of each score | `heldout/crossline.py` |
| `panel_profile.tsv` | Genes held by each panel: short reads, K-value, isoforms, share of the total short-read error, share of the line's long reads | `heldout/crossline.py` |
| `bias_model.tsv` | Best weight of the short reads under the bias model (statements S6.x), in long reads per gene, and the share of genes above the two thresholds of S6.3 | `heldout/bias_model.py` |
| `bias_model_curves.tsv` | Mean error after n long reads per gene: observed, predicted with the preset weight of 10, and predicted with the best-fitting weight | `heldout/bias_model.py` |
| `reference_size.tsv` | Error removed by the learned panel when the bias comes from each subset of the three training lines (from the error curves, 5,000 reads) | `heldout/reference_size.py` |
| `main_isoform.tsv` | Share of genes whose main isoform differs between short and long reads, for three short-read tools | `heldout/main_isoform.py` |
| `thinning.tsv` | Short-read error after half, 90% or 97% of the short reads are discarded, and the sampling variance between disjoint halves | `heldout/thinning.py` |
| `misfit.tsv` | Spearman correlation between the short-read error of a gene and the lack of fit of its own short reads, three versions of the score | `heldout/misfit.py` |
| `misfit_panel.tsv` | Panels of the 500 genes with the largest lack of fit (chi-square per read), scored as in the test and compared with the learned and the K-value panel | `heldout/misfit.py` |
| `budget_intervals.tsv` | Learned panels of 500 genes and of free size against no panel and the K-value panel at 1,000, 5,000 and 30,000 reads, with paired intervals over genes, and the free size with half of 5,000 reads lost off target (from the error curves) | `heldout/budget_intervals.py` |
| `panel_overlap.tsv` | Genes shared by the learned 500-gene panels of two lines | `heldout/budget_intervals.py` |
| `fixed_panel.tsv` | One panel for every line, chosen from the training lines' mean bias, usage variance and expression, against the panel chosen for each line | `heldout/budget_intervals.py` |
| `library_share.tsv` | Share of the primary long-read alignments of the panel replicate that fall on the evaluated genes | `heldout/library_share.py` |
| `other_tools.tsv` | The panel comparison with the usage of Salmon, of RSEM or of this paper as the short-read estimate, and the learned bias taken from the same tool | `heldout/other_tools.py` |
| `other_tools_scores.tsv` | Spearman correlation of the learned bias and of the K-value with the short-read error of each tool | `heldout/other_tools.py` |
| `usage_change.tsv` | Error of copied usage, of short-read usage corrected with the mean signed difference of the training lines, and of panels, by change of long-read usage between lines | `heldout/other_tools.py` |

- The learned bias orders the genes of a new line by short-read error with a Spearman correlation of 0.80 to 0.88 (direct
  cDNA) and 0.63 to 0.75 (direct RNA). The K-value reaches 0.25 to 0.32 and posterior variance 0.22 to 0.34. Genes with
  fewer short reads do not have a larger error.
- Discarding 90% of the short reads raises the error by 5% to 11%, and discarding half by 0.3% to 1.4%. Sampling variance
  is 0.9% to 1.9% of the error of the full library.
- The evaluated genes hold 59% (HepG2), 63% (A549) and 85% (H9, HEYA8) of the primary long-read alignments. The budgets
  count reads on these genes only, so a real run without a panel needs 1.2 to 1.7 times as many reads.
- The short reads name another main isoform than direct cDNA in 22% to 33% of genes. These genes hold 61% to 78% of the
  error. The short-read isoform is then the shorter one in 71% to 91% of genes, which is close to what a random pick
  among the other isoforms gives (82% to 86%). The table therefore shows no preference for short isoforms.
- Under the bias model the short reads are worth a median of 2.0 long reads per gene in the reference and 2.8 to 3.5 in
  the four lines, and below 1 in the genes of the learned panel. The weight that fits the mean error curve of each line
  best is 2.4 to 2.6. The preset weight of 10 predicts a slower fall than observed (A549: 0.134 against 0.065 observed at
  4 reads per gene), so the rule understates the gain. The panel test did not use the fitted weight.
- One deep training line can be enough. Bias learned from HCT116 alone removes as much error as bias from all three lines
  (within about 0.001 in every cell). MCF7 alone and K562 alone remove less, because fewer genes have a reference, but still
  more than any of the six other rules in all eight cells. Against direct cDNA each of these two removes less than no panel
  in all four lines.
- The lack of fit of a sample's own short reads, an analogue of the junction coverage compatibility score, has a Spearman
  correlation of 0.30 to 0.34 with the short-read error (0.46 to 0.49 against PacBio). Panels built on it beat the K-value
  panels 8/8 and lose to the learned panels 8/8.

## Outside test on LongBench

The rules are in `heldout/LONGBENCH.md`, committed in `f1f1b3e` before any LongBench count was opened. The K-values for
its annotation were added in `0a84588`. The eight lines were scored once on 2026-12-24, with no code fix and no change of a
setting. Results are in `longbench_*.tsv`.

| Code | Statement | Passed |
| --- | --- | --- |
| X1 | The bias learned in SG-NEx predicts the Salmon error better than K does | 24 of 24 |
| X2a | The learned panel has a lower error than the K-value panel | 16 of 16 |
| X2b | It has a lower error than the best of the four other rules | 0 of 16 |
| X3 | The learned panel of free size has a lower error than sequencing without a panel | 1 of 16 |
| X4 | The signed correction lowers the Salmon error with no new long reads | 24 of 24 |

**X2b and X3 fail, so under the rule set in advance the paper must not say that values learned in SG-NEx choose a better
panel in an outside study.** The correction (X4) carries over.

| File | Content |
| --- | --- |
| `longbench_criteria.tsv` | Pass or fail of X1 to X4 for each line and long-read type |
| `longbench_panels.tsv` | Panels of the outside test at budgets of 1,000, 5,000 and 30,000 reads, incl. the arm that learns inside LongBench |
| `longbench_scores.tsv` | Spearman correlation of each gene score with the Salmon error |
| `longbench_correction.tsv` | Salmon error before and after the correction learned in SG-NEx, and the error of copied usage |
| `longbench_depth.tsv`, `longbench_long_types.tsv`, `longbench_sirv.tsv` | Salmon error by fifth of depth, distance between long-read types, error on the SIRV E0 mix |
| `longbench_files.tsv`, `longbench_universe.tsv` | Rows and reads of each file, evaluated genes of each line |

## Analyses made after the outside test (post hoc, no pass rule)

### Calibration on other lines of the same study (`heldout/longbench_followup.py`)

The bias comes from the ONT cDNA reads of the other seven LongBench lines. Panels are scored against direct RNA and PacBio.

| File | Content |
| --- | --- |
| `longbench_same_study_scores.tsv` | Spearman correlation of the same-study bias with the Salmon error |
| `longbench_same_study_panels.tsv` | Paired comparison of the same-study panels with no panel, the K-value panel and the best simple rule |
| `longbench_same_study_one_line.tsv` | The same with one training line, for all 56 pairs of lines |
| `longbench_same_study_estimates.tsv` | Error and main isoform without new long reads: Salmon, corrected Salmon, copied usage, the line's own ONT cDNA library |
| `longbench_same_study_correct_first.tsv` | Panels that start from the corrected estimate |

- With 5,000 reads the 500-gene panel removes 8.9% to 11.2% of the error. No panel removes 4.7% to 5.3% on average, the
  K-value panel 1.6% to 1.7%. All 16 paired intervals against no panel, K and the best simple rule are above zero. The
  same holds for a panel of free size (11.0% to 13.5%) and for each of the 56 pairs with one training line.
- With 30,000 reads the 500-gene panel does not beat sequencing without a panel. The panel of free size does, 16 of 16.
- The signed correction needs no new long read and removes 52% to 66% of the Salmon error. The corrected short reads are
  as close to direct RNA and PacBio as the line's own ONT cDNA library (mean 0.098 and 0.098, 0.112 and 0.116).
- Copied usage is close behind (0.101 and 0.117). In the 15% to 21% of genes whose main isoform differs from the training
  lines, the correction makes the estimate slightly worse (0.245 to 0.260 and 0.261 to 0.293), and copying does more harm
  (0.296 and 0.336).
- New long reads on top of the corrected estimate change its error by -0.5% to +1.2% at 5,000 reads.

### Calibration rule with weight 1/2 (`heldout/calibration.py`)

A line with short reads only gets the mean long-read usage of the calibration lines plus half of the difference between
its own short-read usage and theirs (`voilr.calibrate`). Statements S6.6 and S6.7 give the error of this rule for any
weight. The weight 1/2 was fixed from S6.7, not fitted.

| File | Content |
| --- | --- |
| `calibration_offset.tsv` | Mean squared disagreement split into an offset shared by the lines of a study and a line-specific part |
| `calibration_error.tsv` | Error and main isoform per line and long-read type: Salmon, calibrated, copied, corrected (weight 1), own cDNA library |
| `calibration_weight.tsv` | Error for the weights 0 to 1 |
| `calibration_lines.tsv` | Error for 0 to 7 calibration lines |
| `calibration_reads.tsv` | Error in LongBench when each long-read library holds 30 thousand to 10 million reads |
| `calibration_changes.tsv` | Usage changes between two lines measured by short reads and by a long-read library |

- The shared offset holds 81% to 92% of the squared disagreement (three long-read types in each study).
- Calibrated usage is closer to direct RNA and PacBio than Salmon and than copied usage in all 23 combinations, every
  interval above zero. It is closer than the correction in 15 of 23 and closer than the line's own cDNA library in 14.
- Against direct RNA it removes 36% to 69% of the disagreement in 12 lines. The main isoform agrees in 82.2% of the genes
  (Salmon 68.2%, own library 82.2%).
- Genes whose main isoform differs from the calibration lines gain in SG-NEx against direct RNA (0.276 to 0.189) and lose
  in LongBench (0.245 to 0.271 and 0.261 to 0.307).
- Three calibration lines with 3 million long reads each give most of the gain.

### Checks of the calibration rule (`heldout/calibration_checks.py`)

Added after the rule and without a criterion.

| File | Content |
| --- | --- |
| `calibration_coverage.tsv` | Error over all evaluated genes, where a gene that no calibration line covers keeps its short-read usage |
| `calibration_protocols.tsv` | Shared offset between two long-read types of the same lines |
| `calibration_noise.tsv` | Sampling variance of the LongBench references |
| `calibration_spikein.tsv`, `calibration_spikein_mean.tsv` | Error of calibrated usage against known Sequin and SIRV amounts, per library and per study |

- Over all evaluated genes the rule removes 27% to 68% of the disagreement with direct RNA (36% to 69% over covered genes).
- Two long-read types also differ mostly by a shared offset (80% to 92% of their squared disagreement).
- On spike-ins the calibrated usage is about as accurate as the long reads that calibrate it. Sequins with direct cDNA:
  0.068 to 0.036. SIRV genes: 0.022 to 0.017 with direct RNA, to 0.102 with nanopore cDNA and to 0.187 with PacBio.

### Copied usage against the correction, gene by gene (`heldout/copied_usage.py`)

`copied_usage.tsv` gives, for each line and long-read type of both studies, the mean error of Salmon, of the corrected
short reads, of usage copied from the other lines and of the plain average of the last two. It also gives the share of
genes in which copied usage is the closer of the two. This comparison was added after the tests.

- In LongBench, copied usage is closer than the correction in 50% to 64% of the genes, but its mean error is higher in 11
  of 16 combinations (direct RNA and PacBio).
- The plain average has a lower mean error than the correction in 12 of 16 LongBench combinations, nine of them with an
  interval above zero, and in six of seven SG-NEx combinations. The two differ by at most 0.008.

### Dependence on the long-read tool (`heldout/reference_tools.py`)

| File | Content |
| --- | --- |
| `reference_tools_distance.tsv` | Distance between the long-read references of a line, by read type and tool |
| `reference_tools_transfer.tsv` | How well a bias learned from one reference orders, and corrects, the Salmon error against another |
| `reference_tools_panels.tsv` | SG-NEx panels scored against direct RNA and PacBio with NanoCount and with bambu |

- NanoCount and bambu disagree on the same direct RNA reads by 0.20 to 0.31. That is as large as the distance between
  Salmon and either tool. In LongBench, where one tool (Oarfish) counts all three read types, the types are 0.05 to 0.14
  apart.
- NanoCount drops alignments that end more than 50 nt before the 3' end of the transcript. With bambu, which has no such
  filter, the learned panels of SG-NEx still beat the K-value panel and the best simple rule in all four lines, and the
  panel of free size beats no panel in all four.

### Correction first, then long reads, in SG-NEx (`heldout/correct_first.py`)

| File | Content |
| --- | --- |
| `correct_first.tsv` | Error after the correction and after new long reads, for two prior weights and two budgets |
| `correct_first_main.tsv` | Share of genes whose main isoform is the one a long-read type reports, before and after the correction |

- With Salmon the correction removes 60% to 84% of the error against direct cDNA, 27% to 55% against direct RNA and 9% to
  34% against PacBio. New reads (5,000) then remove -0.2% to 5.3% of what is left against direct RNA.
- The corrected short reads are as close to direct RNA and PacBio as the line's own direct cDNA library.

## GTEx tissue samples (`heldout/GTEX.md`, `heldout/gtex.py`)

Rules, settings, samples and code were committed (9854f3e) before any value was opened. The test ran once, on 2026-12-24 at
16:26 UTC, without a code error and without a change to the code.

| File | Content |
| --- | --- |
| `gtex_criteria.tsv` | Outcome of the five criteria |
| `gtex_samples.tsv` | Samples with reads, evaluated genes and role in the test |
| `gtex_error.tsv` | Error and main isoform per sample and source of the calibration samples |
| `gtex_tissue.tsv` | The same as means over the samples of a tissue, with intervals |
| `gtex_offset.tsv` | Shared and sample-specific part of the disagreement, and the variance of long-read usage between samples |
| `gtex_weight.tsv` | Error for the weights 0 to 1 |
| `gtex_number.tsv` | Error by number of calibration samples from the same tissue |
| `gtex_library.tsv` | Distance between two libraries of one sample, and the genes whose main isoform differs |

| Code | Statement | Cells that pass | Result |
| --- | --- | --- | --- |
| G1 | calibration with the same tissue lowers the error, per sample | 53 of 53 | pass |
| G2 | more than half of the disagreement is a shared offset, per tissue | 9 of 9 | pass |
| G3 | calibration with another tissue lowers the error, per pair | 72 of 72 | pass |
| G4a | half the offset beats copied usage, same tissue | 0 of 9 | fail |
| G4b | half the offset beats copied usage, another tissue | 71 of 72 | fail |

- Two samples had fewer than 500 evaluated genes and were left out by the preset filter: frontal cortex
  GTEX-T5JC-0011-R10A (8 genes) and liver GTEX-UTHO-2426 (496 genes). So G1 has 53 cells and not 55.
- The one pair that misses in G4b is left ventricle calibrated from atrial appendage (difference 0.000018, interval
  -0.000311 to 0.000382).
- Same tissue: the error falls by 96% to 99% per sample. Copied usage is as good (four tissues) or better by at most 0.0010
  (five tissues).
- Another tissue: the error falls by 86% to 98%, and copied usage is worse by 0.009 on average.

### Calibration tables and the short-read samples of the nine tissues (`heldout/gtex_cohort.py`)

Made after the test and without a criterion. The other samples of release v8 have no long reads, so nothing is scored here.

| File | Content |
| --- | --- |
| `gtex_calibration/<tissue>.tsv.gz` | Mean usage of the calibration samples by read type, number of calibration samples and learned bias, per isoform of the covered genes. Input for `voilr.calibrate --means` |
| `gtex_cohort.tsv` | Per tissue: samples with short reads only, covered genes, share of these genes whose main isoform changes with the calibration, and genes whose main isoform is the same in at least 90% of the samples |
| `gtex_main_isoform.tsv.gz` | Genes whose most frequent main isoform differs before and after the calibration, with the share of samples that have it |

- 3,546 samples of nine tissues have short reads only. The calibration changes the main isoform of 28% to 32% of the covered genes
  (tissue means; 25% to 41% in single samples).
- The main isoform is the same in at least 90% of the samples for 68% to 77% of the genes before the calibration and for 97% to 98% after it.
  Half of the calibrated usage is the mean of the calibration samples, so more agreement between samples is expected and is no evidence of accuracy.

## Transcript features and predicted proteins (`heldout/BIOLOGY.md`, `heldout/biology.py`)

Questions, definitions, criteria, code and tests were committed (e8a9a99) before any value was computed. The analysis ran once, on
2026-12-24 from 19:10 to 19:14 UTC, without a code error and without a change to the code. It uses the usage estimates of the other
tests and estimates nothing again. A cell is one line and one long-read type (11 in SG-NEx, 24 in LongBench) or one GTEx tissue (9).

| File | Content |
| --- | --- |
| `biology_criteria.tsv` | Outcome of the criteria B1 to B4 |
| `biology_features.tsv` | Shift of usage from short to long reads for six transcript features, per cell, with intervals |
| `biology_product.tsv` | Share of protein-coding genes whose main isoforms have different predicted products: short reads, calibrated usage, copied usage and the line's own cDNA library, against the long reads of the cell |
| `biology_library.tsv` | The same for the 13 GTEx samples with two long-read libraries |
| `biology_pairs.tsv` | Place in the transcript where two different main isoforms differ, and the squared disagreement each group holds |
| `biology_unanimous.tsv` | Lines with three long-read types: genes in which all three name one main isoform |
| `biology_gene_features.tsv` | Rank correlation of the offset per gene with gene features |
| `biology_across.tsv`, `biology_genes.tsv` | Genes whose predicted product differs in all three studies |
| `biology_cohort.tsv` | GTEx samples without long reads: genes whose main isoform and predicted product change with calibration |
| `biology_spread.tsv` | Added after these results (`heldout/biology_spread.py`): the shifts that an even spread of ambiguous reads gives, and the shifts in genes with concentrated short-read usage |

| Code | Statement | Cells that pass | Result |
| --- | --- | --- | --- |
| B1 | main isoforms with different predicted products in more than a tenth of protein-coding genes | 44 of 44 | pass |
| B2 | more than between two long-read libraries of the sample | 35 of 36 | fail |
| B3 | calibration lowers the share | 43 of 44 | fail |
| B4 length | longer isoforms in long reads | 44 of 44 | pass |
| B4 coding | more usage of coding isoforms in long reads | 44 of 44 | pass |
| B4 retained_intron | less usage in long reads | 44 of 44 | pass |
| B4 lacks_3prime | less usage in long reads | 44 of 44 | pass |
| B4 nmd | less usage in long reads | 41 of 44 | fail |
| B4 lacks_5prime | less usage in long reads | 42 of 44 | fail |

- By the committed rule, four features may be named as carriers of the offset (length, coding, retained intron, missing 3' part). The predicted
  protein may not be the main biological statement of the paper, because B2 and B3 miss one cell each.
- The one cell that misses B2 and B3 is HEYA8 against PacBio (B3: 0.0085, interval -0.007 to 0.025; B2: 0.0023, -0.014 to 0.019).
- Isoforms marked for nonsense-mediated decay miss in HepG2, H9 and HEYA8 against direct RNA. In H9 and HEYA8 the shift is in the other direction.
  Isoforms that lack a 5' part miss in A549 and HepG2 against PacBio, where the interval includes 0.
- An even spread of long-read usage over the isoforms of a gene gives the observed direction in 44 of 44 comparisons for length, coding isoforms, retained
  introns and a missing 3' part. In genes whose short-read usage is at least as concentrated as the long-read usage, the direction of length and of the
  missing 3' part stays (44 of 44), and that of coding isoforms (10) and retained introns (20) does not. The cause of the direction can therefore lie on
  the short-read side.
- The 3,546 GTEx samples have no long reads. `biology_cohort.tsv` counts changes and does not show that they are right.
