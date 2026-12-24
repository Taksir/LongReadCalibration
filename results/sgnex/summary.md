# Panel policies on SG-NEx reads (summary)

Status: 2026-12-10. Each number names its file in `results/sgnex/`. Code is in `sgnex/`, settings in `sgnex/config.json` and `sgnex/experiment.json` (written before the main runs; the one change, wider budgets after a 2-replicate dry run, is noted inside the file). Class counts of every sample are in `reduced/`. No BAM is stored.

## Short answer

On real reads, a panel chosen by value of information (or by its cheap proxy, the short-read posterior variance) gives about two to three times the error reduction of a K panel at equal budget when each gene counts equally, and nearly all of that gain sits in genes with few short reads. When genes are weighted by expression, the order reverses: K, expression and no-panel all beat the value panel. The capacity-grid form of value of information is not better than ranking by posterior variance or by the first-read value; on these data it is worse.

## Data and design

| Item | Choice | File |
| --- | --- | --- |
| Cell lines | HCT116 (test replicates 3, 4, 5), MCF7 (3, 4), K562 (4). ONT direct-cDNA transcriptome BAM, Illumina transcriptome BAM, Ensembl 91. 20 BAMs, md5 in the manifest | `data_manifest.tsv` (rows `sgnex_bam_*`), `configs.tsv` |
| Reduction | 3'-anchored long reads (end within 50 bases of the annotated end, 25 bases at the 5' end count as full length), 150-base short-read windows (R1 only). About 45% of primary long reads in HCT116 pass; about 38% to 43% in MCF7 and K562 | `reduced/*.stats.json`, `sgnex/reduce.py` |
| Universe | Genes with at least 100 short reads (design replicate), at least 100 pooled truth reads, and a full-rank long-read matrix: 4,724 / 4,732 / 4,788 (HCT116), 2,526 / 1,468 (MCF7), 1,573 (K562). Plus up to 25 sequin genes | `configs.tsv` |
| Design | One Illumina replicate of the same biological replicate as the test ONT replicate. K is miniQuant-code K | `sgnex/experiment.py` |
| Truth | Long-read-only MAP of the pooled other ONT replicates (same class matrices, prior 0.05). Test reads are never in the truth | `truth_quality.tsv` |
| Test reads | Reads of the test ONT replicate, drawn without replacement from the panel genes in natural proportions. Budgets 2,000 to 100,000 reads; panels of 50, 200, 500 genes; 20 draws per cell | `policy_runs.tsv.gz` |
| Estimator | `voilr.estimate.estimate_gene` (joint MAP), shared with the simulation. Full-length share fitted per test (0.14 to 0.21) | `configs.tsv` |
| Fisher form at long-read truth usage (policy name `oracle`; fig 4a "Oracle (true usage)") | The same capacity-grid rule as the value policy (`voilr.policies.voi_capacity`: Fisher-form risk curve, capacity grid, panel-size limit, local search), with two inputs taken from the truth instead of the estimate: the usage of every gene is the pooled-replicate long-read MAP usage (the truth the error is measured against), and the share of reads of each gene is its share in the test replicate's pool of reads. The short-read count per gene is the real one. It is not an upper bound on realised error: it optimises the Fisher form at the truth, and it uses the evaluation truth and the test pool, so it cannot be run on new data. It is the SG-NEx counterpart of the simulation arm `oracle` (`results/sim/summary.md`, "Oracle arms"). In the simulation that arm lost to the value rule because the Fisher form gives dominant-isoform genes almost no value; here it is ahead (9.96 against 6.82 at 500 genes and 5,000 reads), and I did not test why | `sgnex/experiment.py` (`panels_for`, objects `d_or` and `rho_true`), `policy_summary.tsv` and `headline.tsv` (policy `oracle`), drawn in `figures/make_fig4_sgnex.py` |
| Gain | Mean over universe genes of (squared usage error of the short-read-only estimate minus the error with the long reads), against the pooled-replicate truth | `policy_summary.tsv`, `headline.tsv` |

## Key numbers

Gain in squared usage error per gene, times 1000; mean over the 6 test configurations with a 95% t-interval over configurations (`headline.tsv`). The short-read-only error is 0.2588 (mean of `sq_all` plus gain). All cells below are fully fed for every policy except where the last column says otherwise (see "Limits").

| Panel genes | Reads | No panel | Random | K | K, top half by expression | Expression | Posterior variance | Value, first read | Value, capacity grid | Fisher form at truth usage | Value (capacity) fed in |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 50 | 2,000 | 0.93 | 0.73 | 1.15 | 0.68 | 0.10 | 2.73 | 2.79 | 2.58 (1.52, 3.64) | 4.65 | 6 of 6 |
| 200 | 5,000 | 2.29 | 1.80 | 2.72 | 1.86 | 0.49 | 8.28 | 8.17 | 6.67 (5.66, 7.68) | 9.89 | 6 of 6 |
| 500 | 5,000 | 2.29 | 2.05 | 3.32 | 1.99 | 0.84 | 9.61 | 9.46 | 6.82 (5.88, 7.77) | 9.96 | 6 of 6 |
| 500 | 10,000 | 4.46 | 3.80 | 5.62 | 3.48 | 1.59 | 15.29 | 14.99 | 10.49 (9.35, 11.63) | 15.35 | 5 of 6 |

- Key number (value, capacity grid, against K with the expression filter), panel of 500 genes and 5,000 reads: gain 6.82 against 1.99, paired difference 4.83 (95% interval 4.03 to 5.63, across the six configurations; `paired_vs.tsv`, row `across_tests`, metric `gain_sq_all`). As a reduction of the mean squared error it is 1.9% against K with the filter, 1.4% against K and 1.8% against no panel (`headline.tsv`, column `sq_all`). The percentages are small because 500 panel genes and 5,000 reads cover few of the 1,500 to 4,800 universe genes; the simulation used a larger share of genes and reads.
- The same pattern holds in each configuration: value minus K with the filter, panel 500, 5,000 reads, is positive in all six (`paired_vs.tsv`, rows `test0` to `test5`).
- Posterior variance and first-read value beat the capacity-grid form: capacity minus posterior variance is -2.79 (-4.72, -0.86) at 500 genes and 5,000 reads (`paired_vs.tsv`). In the simulation the capacity grid was ahead. One measured difference is in the next section: the capacity-grid panel feeds far fewer genes than the other policies. The panel profile also shows that it picks genes with the fewest short reads (median 707, against 1,101 for posterior variance). Whether the concentration is the cause of the loss is a hypothesis; no run isolates it.
- Figure: `figures/gain_vs_budget.png` (hollow points: at least one test configuration could not give every replicate the full budget).

## How many genes a panel feeds

`panel_fed.tsv` gives, for every policy, panel size k, budget and configuration, the genes on the panel, the genes that received at least one read, and the reads delivered (mean over the 20 draws; the file also holds the minimum and maximum over draws, the reads available in the panel genes, and the share of draws that delivered the full budget). A gene counts as fed when at least one of its reads was drawn.

Genes that received at least one read, k = 500, 5,000 reads, by configuration (HCT116 rep 3, 4, 5, MCF7 rep 3, 4, K562 rep 4):

| Policy | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | --- | --- | --- | --- | --- | --- |
| Posterior variance | 500 | 500 | 499 | 499 | 499 | 496 |
| Value, first read | 499 | 499 | 499 | 498 | 499 | 496 |
| K | 471 | 464 | 467 | 480 | 481 | 473 |
| K, top half by expression | 458 | 452 | 459 | 464 | 472 | 464 |
| Random | 446 | 435 | 449 | 466 | 474 | 456 |
| Expression | 430 | 430 | 433 | 456 | 461 | 453 |
| **Value, capacity grid** | **214** | **230** | **216** | **143** | **70** | **85** |
| Fisher form at truth usage ("oracle") | 214 | 222 | 220 | 140 | 78 | 95 |

- The capacity-grid panel is smaller than k. The rule picks the number of genes from the budget: at k = 500 the panel holds 41 to 143 genes at 2,000 reads, 70 to 230 at 5,000, 102 to 351 at 10,000, 208 to 500 at 30,000 and 362 to 500 at 100,000 (range over configurations, `genes_on_panel`). At 2,000 reads the k = 200 and k = 500 panels have the same size in every configuration; the k = 200 limit binds from 5,000 reads on. So the "500-gene" panel at 5,000 reads holds 70 to 230 genes, and its reads go to those genes (`genes_with_reads` equals `genes_on_panel` for this policy in all cells but one, where the mean is 51.95 against 52). The other policies fill all k genes and then spread 5,000 reads over about 500.
- Posterior variance and first-read value spend about 10 reads per panel gene at 5,000 reads. The capacity-grid panel spends 22 to 71 reads per gene, depending on the configuration. This is measured. What it means for the result is a reading: concentrating the reads pays when the read model is exact, as in the simulation (where the k = 500 value panel at 21,620 reads holds 377.8 genes on average, `results/sim/main/panel_gene_gain.tsv`), and may lose when the real read classes do not follow the model. The data here do not test that reading.
- The panel of the Fisher form at truth usage is as small as the capacity-grid panel (78 to 222 genes), so the small panel is a property of the capacity-grid rule and not of the short-read estimate that feeds it.
- Reads delivered equal the full budget in every cell of the table. The unfed cells are at large budgets; see Limits, item 1.

## Where the gain comes from

From `strata_across_tests.tsv`, panel of 500 genes, 5,000 reads, gain times 1000.

| Genes grouped by short-read depth | Genes (mean) | Short-read-only error | No panel | K | K, top half | Posterior variance | Value (capacity) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Lowest third | 1,100 | 0.248 | 2.7 | 2.8 | 0.6 | 21.8 | 17.9 |
| Middle third | 1,101 | 0.241 | 2.2 | 4.2 | 2.0 | 6.0 | 2.4 |
| Highest third | 1,102 | 0.287 | 2.0 | 3.0 | 3.4 | 1.0 | 0.2 |

- 87% of the value panel's gain is in the lowest depth third (17.9 of 20.5 summed). For K with the filter it is 10%.
- Panels differ in what they pick. Each figure is the mean over the six configurations of the per-configuration median over the panel genes (`panel_profile.tsv`, columns `median_short_reads` and `median_K`, panel of 500 genes, 5,000 reads, first replicate; the panels of all policies but random are the same in every replicate): value panels have median 707 short reads per gene; K has 2,963; K with the filter 4,909; expression 8,951. Median K is 13.8 for value, 30.3 for K.
- Only 7.5 universe genes per configuration have a rank-deficient short-read matrix, so that regime cannot be tested here.
- Gain by isoform count and by K tercile is in `strata_across_tests.tsv`.

## Expression-weighted version

Weights are the share of truth reads (`gain_sq_wexpr` in `headline.tsv`, times 1000). Panel of 500 genes, 5,000 reads: no panel 4.14, K 3.75, K with the filter 4.55, expression 4.59, posterior variance 3.06, value (capacity) 1.58. The value panel is lowest at every cell (`paired_vs.tsv`, metric `gain_sq_wexpr`, negative differences against K, K with the filter, no panel and expression). A panel chosen for shallow genes does not help the genes that carry most of the reads. The headline metric is the equal-weight one, as in the simulation; this one is reported beside it.

## How good is the truth

`truth_quality.tsv`; mean squared usage differences per gene.

| Configuration | Truth half against half (all genes) | Sequin genes: short-read-only against known | Sequin genes: pooled long-read truth against known | Sequin genes: test replicate, all long reads, against known |
| --- | --- | --- | --- | --- |
| HCT116 rep 3 | 0.0094 | 0.066 (22 genes) | 0.054 | 0.040 |
| HCT116 rep 4 | 0.0086 | 0.067 (22) | 0.043 | 0.059 |
| HCT116 rep 5 | 0.0086 | 0.075 (23) | 0.046 | 0.048 |
| MCF7 rep 3 | 0.0248 | 0.071 (19) | 0.034 | 0.042 |
| MCF7 rep 4 | 0.0659 | 0.073 (15) | 0.046 | 0.042 |
| K562 rep 4 | 0.0298 | no sequin gene in the truth pool | | |

- Half against half is the disagreement between two truth replicates (it includes real replicate differences). By depth third, averaged over configurations: lowest 0.019, middle 0.027, highest 0.028 (`truth_quality.tsv`, rows `short reads: * third`). The lowest-third gain of the value panel (0.018) is of the same size as this disagreement averaged over all six configurations, and about twice it for HCT116 (0.009). It is below it for MCF7 rep 4 (0.066). Independent noise in the truth adds a roughly constant amount to every policy's error and cancels in the gain, but it does limit how well any single gene is resolved, so a gain per gene below these values should not be read as a result.
- **Short reads against the long-read truth.** The short-read-only estimate differs from the long-read truth by far more than two long-read halves differ from each other (`truth_quality.tsv`, `short_vs_truth` and `truth_half_vs_half`, all genes; mean squared usage difference per gene):

| Configuration | Short-read-only against truth | Truth half against half | Ratio |
| --- | --- | --- | --- |
| HCT116 rep 3 | 0.237 | 0.0094 | 25 |
| HCT116 rep 4 | 0.241 | 0.0086 | 28 |
| HCT116 rep 5 | 0.239 | 0.0086 | 28 |
| MCF7 rep 3 | 0.305 | 0.0248 | 12 |
| MCF7 rep 4 | 0.274 | 0.0659 | 4 |
| K562 rep 4 | 0.256 | 0.0298 | 9 |

  The gap is 0.24 to 0.30. The simulation had a short-read-only error of 0.029 (`results/sim/summary.md`). So on SG-NEx, most of the "gain" is the estimate moving from the short-read answer toward a long-read answer. The comparison measures agreement with a truth that was built from long reads of the same protocol, read model and estimator. If the long-read model carries a bias, for example in the 3' filter or in the class definition, a shared bias counts as gain here. The sequins (below) can check this only weakly. The gain is real as a statement about agreement between long-read estimates; it is not proof that the long-read estimate is closer to the biological usage.
- Short-read-only and long-read usage differ by 0.26 on average (`short_vs_truth`, mean of the six rows above). In the examples I read (RPL31, HSP90AA1), the short-read estimate puts its mass on an isoform that shares nearly all exons with the one the long reads favour; short reads cannot separate them.
- Sequins (mix A version 1, concentrations from `spike_in.rds` in the SG-NEx bucket, manifest row `sgnex_spike_in_rds`) are 15 to 23 genes per configuration, nearly all with two isoforms. Every estimate is inexact: 0.034 to 0.075. The pooled long-read truth is closer to the known mix than the short-read estimate in all five configurations (0.034 to 0.054 against 0.066 to 0.075), so the truth is the better of the two, but it has a bias floor of about 0.04 that replicates cannot reveal. Which mix each sample carries was inferred from the data (Spearman 0.94 to 0.96 with version 1, 0.13 to 0.22 with version 2).

## Sensitivity

`policy_summary_<variant>.tsv`, `headline_<variant>.tsv`, 10 draws per cell, panel 500, 5,000 reads, gain times 1000 (mean over configurations):

| Variant | K | K, top half | Posterior variance | Value (capacity) |
| --- | --- | --- | --- | --- |
| Main | 3.32 | 1.99 | 9.61 | 6.82 |
| Design from another Illumina replicate | 3.28 | 1.98 | 9.58 | 7.59 |
| Estimator and design with full-length share 0.1 (truth keeps the fitted share) | 3.28 | 2.00 | 9.59 | 6.76 |
| Same, share 0.3 | 3.27 | 1.99 | 9.58 | 6.98 |
| 20% of reads off target | 3.17 | 2.08 | 8.56 | 6.37 |

The ordering does not change. The simulation found that the gain shrinks when the design comes from another replicate; here it does not (design from another replicate of the same line has nearly the same shallow genes). The 10-draw variants cover only 2 budgets and 2 panel sizes.

## Limits

1. **Pool cap.** Subsampling cannot give more reads than the test replicate holds for the panel genes. A panel of low-expression genes holds few reads, so its budget is not fed at large budgets (hollow points in the figure; `fed_share` in `policy_summary.tsv`). Value panels are the ones that hit the cap, so the unfed cells understate them against K. Against no panel, only fed cells count: at 500 genes and 30,000 reads, no panel (12.12) already beats K with the filter (8.16) and is level with K (12.19), and at 100,000 reads it beats panels of 50 and 200 genes outright. I did not compare value against no panel at those budgets, because the value panel is unfed there.
2. **No capture model.** There is no capture efficiency and no off-target bias beyond the 20% variant; reads inside a panel gene come from the real read pool.
3. **Read model.** Only reads ending within 50 bases of the annotated 3' end are used (about 45% of primary long reads). Real truncation is not uniform, and the 3' filter may favour isoforms with an annotated 3' end close to the real one. Truth and estimates share this model, so a shared bias does not show up in the comparison with the replicate truth; only the sequins check it, weakly.
4. **Short-read model.** Only R1 of the primary STAR alignment is used. Multi-mapping reads count once, at the alignment STAR marks primary; reads that map to several genes are not detected.
5. **Truth.** Truth from other replicates; MCF7 rep 4 and K562 have a shallow truth pool (0.9 to 1.6 million usable reads) and a half-against-half disagreement of 0.03 to 0.07.
6. **Universe.** Only multi-isoform genes with enough reads are in the universe, so the no-panel arm draws all reads from them (generous to no panel). Panel sizes are 1% to 34% of the universe, depending on the configuration.
7. **Six configurations, three lines.** Intervals across configurations use 5 degrees of freedom and the HCT116 replicates are three of the six; the intervals within a configuration (`paired_vs.tsv`, rows `test0` to `test5`) cover subsampling only.
8. **Gene-count cap and capacity heuristic.** The capacity-grid panel is a heuristic with no approximation guarantee (simulation note).

## Rebuild check

A first rebuild of `reduced/` failed. Cause and fix are in `sgnex/README.md`: the sequin annotation was a hand-filtered file that was not documented, and the full SG-NEx spike-in GTF, used instead, silently replaced 5,796 Ensembl genes. No committed result changes. What I checked on 2026-12-10, in a fresh directory, with scripts only (`bash sgnex/rebuild.sh`, `python -m sgnex.inputs`):

| Check | Result | File |
| --- | --- | --- |
| Inputs: md5 of Ensembl 91 GTF, spike-in GTF, filtered sequin GTF, `spike_in.rds`, converted TSV | match `sgnex/config.json` | `sgnex/config.json` |
| Gene models (22,206 genes) and class matrices: sha256 | identical to the models and matrices used for the committed reduction | `class_map_digests.tsv` |
| K562: 5 ONT and 1 Illumina BAM downloaded, ETag and md5 checked, reduced again (18 files) | all 18 identical in content (the `seconds` field of `stats.json` is left out) | `reduced_digests.tsv`; the manifest md5 of the six BAMs is unchanged |
| K562 test configuration: `experiment.py prep` and `run`, then `analyze.py` | `configs`, `truth_quality`, `policy_summary` rows and all 2,500 rows of `policy_runs` identical (maximum absolute difference 0) | `sgnex/experiment.py`, `sgnex/analyze.py` |
| `analyze.py` on all six replicate pickles, written to a separate directory | `configs`, `truth_quality`, `policy_summary`, `paired_vs`, `strata`, `panel_profile` and `policy_runs` identical to the committed files | |

So `headline.tsv` does not change: the K562 rebuild reproduces its inputs row by row, and the other five configurations use the same class maps (same digests). I did not download the other 14 BAMs again (about 170 GB); their reduced files are checked only against the committed digests, not rebuilt. For the K562 test the alternative-design Illumina replicate 3 (used by the `design_alt` variant only) was copied from `reduced/`, not rebuilt.

Reference digests: `class_map_digests.tsv`, `reduced_digests.tsv`. `sgnex/digest.py` computes them.

## Reproduce

`bash env/setup.sh`; `python -m sgnex.inputs --work DIR` (downloads and checks the annotation inputs and converts `spike_in.rds`); `python -m sgnex.models REF/Homo_sapiens.GRCh38.91.gtf PKL REF/sequin.gtf`; `python -m sgnex.mats`; `python -m sgnex.fetch_reduce --line X`; `python -m sgnex.experiment prep|run --test N [--variant V]`; `python -m sgnex.analyze [--variant V]`; `python -m sgnex.summarize`; `python -m sgnex.figures`. Set `SGNEX_WORK=DIR` for all steps (default `/tmp/work`) and `SGNEX_OUT=DIR` to write tables elsewhere. `sgnex/rebuild.sh LINE` runs the first four steps. Working files live in `SGNEX_WORK` (gene models, class matrices, replicate pickles); the reduced counts in `reduced/` rebuild them except for the pickles of the replicate loop (about 15 minutes per configuration).
