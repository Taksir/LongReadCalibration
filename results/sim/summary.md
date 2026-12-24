# Simulation of panel policies at equal long-read budget (summary)

Status: 2026-12-10. Every number below names the file it comes from. Code is in `sim/` and `src/voilr/` (`policies.py`, `design.py`, `estimate.py`). Settings and seeds are in `sim/config.json`, committed before the first policy comparison. Rerun with `bash sim/run_all.sh WORKDIR`.

## Short answer

In the simulation, a panel chosen by value of information beats a panel chosen by K with an expression filter at every budget and panel size, but the gain comes from one source: genes with few short reads. The mean squared error of isoform usage falls by 22% (panel of 50 genes) to 75% (500 genes) against K with the filter, and K with the filter does worse than no panel at the same budget in all nine settings (`results/sim/main/paired.tsv`). Almost all of the gain (95% to 100%) sits in the lowest third of genes by short-read depth. An annotation-blind policy that ranks genes by current posterior variance reaches most of the same gain. When the design uses another replicate instead of the same short reads, the gain over K with the filter shrinks to 10% to 49% (`results/sim/design_rep4/paired.tsv`). The size of the gain depends on the metric version. Against K with the filter it is 22% to 75% with equal weight per gene, 27% to 85% in the shallowest third, near zero or negative in the deepest third, and 2% to 22% expression-weighted (`results/sim/main/paired_by_metric.tsv`). Against no panel it holds with equal weight and in the shallowest third only. The order of policies in the shallowest third does not change with the prior or the design replicate (`results/sim/prior_check_shallow.tsv`).

## What was simulated

| Item | Choice | File |
| --- | --- | --- |
| Genes | 2,162 expressed multi-isoform Ensembl 91 genes: 1,904 sampled from 45 cells (isoform count bin by K tercile by expression tercile, up to 50 per cell), plus all 258 genes that are rank deficient by our matrix (75) or by the miniQuant code (183 more) | `results/sim/universe.tsv` |
| Truth | Usage and gene expression of SG-NEx K562 Illumina Rep3 (salmon). This is a plug-in truth for simulation only. Usage floor 0.001 | `sim/config.json`, `sim/build_universe.py` |
| Short reads | Depth Poisson around the real Rep3 count of the gene, classes multinomial on the miniQuant-region matrix (read length 150) | `sim/run_sim.py` |
| Long reads | 3' anchored, 30% full length, others start uniformly with at least 100 bases. Classes multinomial on the truncation-aware matrix | `sim/run_sim.py` |
| Budget | 21,620, 108,100 and 540,500 long reads in total (10, 50 and 250 per gene of the universe). Panel sizes 50, 200 and 500 genes (2%, 9% and 23% of the universe) | `sim/config.json` |
| Capture | 80% of reads on target, split among panel genes by expression times efficiency. 20% off target, split by expression over all genes. Efficiency 1 in the main run. No panel: all reads follow expression | `sim/config.json` |
| Estimator | Joint MAP of usage from short and long counts (EM with SQUAREM), Dirichlet prior with excess 0.05. The same code runs for every policy | `src/voilr/estimate.py` |
| Replicates | 40 in the main run (16 per sensitivity variant), fixed seeds, short reads shared by all policies in a replicate | `sim/config.json` |
| Errors | Squared error of usage per gene (main). Abundance-weighted relative error of isoform abundance (second). Both averaged over all genes with equal weight, and over panel genes only | `results/sim/main/scenarios.tsv` |

The universe is a stratified sample, so panel sizes are scaled: 50, 200 and 500 genes of 2,162 stand in for 100, 500 and 2,000 genes of the 12,498 expressed genes. A reweighting to the population of expressed genes is in the columns `mean_popw` of `scenarios.tsv`. It gives the same ordering of policies.

## Policy ranking

Table 1 trims `results/sim/summary_tables.md` (Table 1 there has all policies). Values are mean squared error of usage times 1000, mean over 40 replicates, 95% interval over replicates. For reference, short reads alone give 29.06 (`results/sim/main/scenarios.tsv`, column `short_only_all`).

| long reads | panel genes | no panel | uniform | K | K + expression filter (top half) | expression only | inferential variance | VoI, first read | VoI, capacity grid | VoI, capacity grid, simulated curves | VoI at true usage (simulated curves) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 21620 | 50 | 28.25 (27.68, 28.82) | 28.56 (28.02, 29.09) | 27.92 (27.34, 28.51) | 28.84 (28.30, 29.38) | 28.91 (28.36, 29.45) | 24.30 (23.77, 24.84) | 22.66 (22.17, 23.14) | 22.45 (21.96, 22.93) | 24.18 (23.69, 24.67) | 20.83 (20.52, 21.14) |
| 21620 | 200 | 28.25 (27.68, 28.82) | 28.34 (27.81, 28.87) | 27.81 (27.30, 28.33) | 28.78 (28.24, 29.32) | 28.90 (28.36, 29.44) | 17.33 (16.88, 17.79) | 18.23 (17.76, 18.70) | 13.87 (13.52, 14.22) | 15.69 (15.29, 16.09) | 13.17 (12.96, 13.39) |
| 21620 | 500 | 28.25 (27.68, 28.82) | 28.20 (27.66, 28.74) | 27.63 (27.14, 28.13) | 28.81 (28.27, 29.35) | 28.87 (28.33, 29.41) | 18.52 (18.14, 18.90) | 17.21 (16.85, 17.57) | 10.80 (10.57, 11.04) | 11.92 (11.67, 12.17) | 10.19 (9.99, 10.40) |
| 108100 | 50 | 25.99 (25.46, 26.52) | 27.72 (27.14, 28.30) | 26.66 (26.08, 27.25) | 28.11 (27.54, 28.68) | 28.22 (27.65, 28.79) | 22.85 (22.35, 23.36) | 22.03 (21.55, 22.51) | 21.87 (21.38, 22.36) | 23.46 (22.98, 23.95) | 20.24 (19.94, 20.55) |
| 108100 | 200 | 25.99 (25.46, 26.52) | 26.92 (26.38, 27.46) | 25.51 (24.92, 26.10) | 27.96 (27.39, 28.53) | 28.20 (27.64, 28.77) | 13.99 (13.56, 14.42) | 14.34 (13.95, 14.74) | 12.93 (12.52, 13.34) | 14.62 (14.22, 15.02) | 12.12 (11.89, 12.35) |
| 108100 | 500 | 25.99 (25.46, 26.52) | 26.17 (25.64, 26.70) | 24.49 (24.00, 24.98) | 27.93 (27.37, 28.49) | 28.15 (27.58, 28.71) | 10.93 (10.64, 11.21) | 10.29 (10.03, 10.54) | 7.32 (7.15, 7.48) | 8.81 (8.59, 9.02) | 6.94 (6.83, 7.06) |
| 540500 | 50 | 19.01 (18.63, 19.40) | 25.39 (24.86, 25.93) | 24.26 (23.71, 24.81) | 25.83 (25.29, 26.36) | 25.94 (25.41, 26.48) | 20.71 (20.22, 21.20) | 20.17 (19.68, 20.65) | 20.05 (19.59, 20.52) | 21.42 (20.92, 21.92) | 18.38 (18.06, 18.71) |
| 540500 | 200 | 19.01 (18.63, 19.40) | 23.98 (23.46, 24.50) | 21.92 (21.37, 22.47) | 25.61 (25.07, 26.15) | 25.92 (25.39, 26.46) | 11.96 (11.59, 12.32) | 12.12 (11.78, 12.47) | 11.58 (11.23, 11.93) | 13.06 (12.68, 13.44) | 10.76 (10.55, 10.98) |
| 540500 | 500 | 19.01 (18.63, 19.40) | 22.20 (21.73, 22.66) | 19.26 (18.79, 19.73) | 25.44 (24.90, 25.97) | 25.83 (25.30, 26.37) | 7.13 (6.91, 7.34) | 6.97 (6.77, 7.17) | 6.32 (6.10, 6.53) | 7.53 (7.24, 7.81) | 5.58 (5.46, 5.70) |

Findings from Table 1 and `results/sim/main/paired.tsv`:

- The two value policies and inferential variance beat every other policy at panel sizes 200 and 500. At panel size 50 the VoI panel gains 21% and 16% against no panel at the two smaller budgets and loses at the largest (`paired.tsv`).
- K alone gains 1% to 6% against no panel in five of the nine settings (the smallest budget with all three panel sizes, and 108,100 reads with 200 and 500 genes). It loses 3% (108,100 reads, 50 genes), 28% (540,500 reads, 50 genes) and 15% (540,500 reads, 200 genes), and is level at 540,500 reads with 500 genes (`paired.tsv`, K against none).
- K with the expression filter loses 2% to 36% against no panel in all nine settings. Expression alone and uniform panels behave the same way. Panels of highly expressed genes spend on-target reads on genes that short reads already resolve: their panel genes start at an error of 0.0057, against 0.1735 for VoI panel genes (`panel_gene_gain.tsv`).
- At 540,500 reads and a panel of 50 genes, no panel (19.01) beats the value panel (20.05). Concentrating a large budget on 50 genes saturates them. The value panel wins in the other eight settings.
- The abundance-weighted relative error shows the same ordering with smaller gaps (Table 2 in `results/sim/summary_tables.md`). VoI against K with the filter: 5% to 6% at panel size 50, 17% at 200, 22% to 30% at 500 (`paired.tsv`, measure `wre`).

## Key number: value of information against K with an expression filter

Relative reduction of mean squared usage error by the VoI capacity-grid panel against K with the top-half expression filter. Paired over 40 replicates, 95% interval. Source: `results/sim/main/paired.tsv`, bootstrap check in `results/sim/main/bootstrap_check.tsv` (same intervals within 0.1 points).

| long reads | panel genes | vs K + expression filter (top half) | vs K | vs no panel | vs inferential variance | vs VoI, first read | vs VoI at true usage (simulated curves) |
|---|---|---|---|---|---|---|---|
| 21620 | 50 | 22.2% (21.3, 23.0) | 19.6% (18.6, 20.5) | 20.5% (19.6, 21.4) | 7.6% (6.9, 8.4) | 0.9% (0.4, 1.4) | -7.8% (-9.6, -6.0) |
| 21620 | 200 | 51.8% (50.8, 52.7) | 50.1% (49.0, 51.2) | 50.8% (49.8, 51.9) | 19.8% (18.6, 21.1) | 23.6% (21.6, 25.7) | -5.5% (-8.4, -2.6) |
| 21620 | 500 | 62.4% (61.5, 63.3) | 60.8% (59.9, 61.7) | 61.7% (60.7, 62.6) | 41.5% (40.2, 42.9) | 37.0% (35.1, 38.9) | -6.2% (-8.8, -3.7) |
| 108100 | 50 | 22.2% (21.4, 23.0) | 17.9% (17.1, 18.8) | 15.8% (14.7, 16.9) | 4.3% (3.7, 4.9) | 0.7% (0.2, 1.2) | -8.0% (-9.7, -6.3) |
| 108100 | 200 | 53.7% (52.6, 54.9) | 49.2% (47.8, 50.7) | 50.2% (48.8, 51.6) | 7.6% (7.0, 8.2) | 9.8% (8.3, 11.4) | -7.0% (-10.7, -3.3) |
| 108100 | 500 | 73.7% (73.0, 74.4) | 70.0% (69.2, 70.9) | 71.8% (71.0, 72.5) | 32.8% (31.2, 34.4) | 28.6% (26.7, 30.4) | -5.5% (-8.1, -2.9) |
| 540500 | 50 | 22.4% (21.6, 23.1) | 17.3% (16.5, 18.2) | -5.6% (-7.5, -3.6) | 3.2% (2.6, 3.7) | 0.5% (-0.0, 1.1) | -9.1% (-11.1, -7.2) |
| 540500 | 200 | 54.8% (53.7, 55.9) | 47.1% (45.7, 48.4) | 38.9% (37.0, 40.9) | 3.1% (2.7, 3.6) | 4.4% (3.3, 5.6) | -7.9% (-11.6, -4.3) |
| 540500 | 500 | 75.1% (74.3, 75.9) | 67.0% (65.8, 68.3) | 66.7% (65.5, 67.9) | 11.4% (10.6, 12.2) | 9.4% (8.1, 10.6) | -13.7% (-18.2, -9.2) |

Against the other filters (top 75% and top 25% of expression) the numbers differ by at most 1.2 points (`paired.tsv`, rows `K_expr25`, `K_expr75`). Against plain K the reduction is 17% to 70% (rows `K`).

## Three versions of every headline number

The headline stays the squared usage error with equal weight per gene (fixed before any result). Two other versions sit beside it: the same error inside each third of genes by short-read depth, and an expression-weighted mean (weights are the Rep3 short-read counts of each gene, so deep genes count more). The files are `results/sim/<variant>/scenarios_by_metric.tsv` and `paired_by_metric.tsv` (column `metric`: `equal`, `depth0`, `depth1`, `depth2`, `exprw`). Tables 1-`<metric>` and 3-`<metric>` in `results/sim/summary_tables.md` repeat Tables 1 and 3 for each version. Tables 4-metrics and 4-none repeat the sensitivity comparison for all variants. The thirds are the same as in `errors_by_group.tsv` (10 to 139, 139 to 520, more than 520 short reads).

VoI (capacity grid) against K + expression filter (top half), 108,100 long reads:

| panel genes | all genes, equal weight (headline) | shallowest third | middle third | deepest third | expression-weighted |
|---|---|---|---|---|---|
| 50 | 22.2% (21.4, 23.0) | 26.7% (25.8, 27.7) | 1.5% (0.5, 2.6) | -1.4% (-2.2, -0.6) | 3.7% (3.1, 4.4) |
| 200 | 53.7% (52.6, 54.9) | 63.9% (62.5, 65.2) | 7.9% (6.2, 9.5) | -8.1% (-9.1, -7.0) | 10.8% (10.0, 11.6) |
| 500 | 73.7% (73.0, 74.4) | 84.7% (83.9, 85.4) | 28.0% (25.7, 30.3) | -7.8% (-8.9, -6.7) | 22.2% (21.4, 23.0) |

VoI (capacity grid) against no panel, 108,100 long reads:

| panel genes | all genes, equal weight (headline) | shallowest third | middle third | deepest third | expression-weighted |
|---|---|---|---|---|---|
| 50 | 15.8% (14.7, 16.9) | 21.5% (20.2, 22.7) | -13.3% (-15.9, -10.7) | -10.6% (-12.1, -9.0) | -5.5% (-6.7, -4.4) |
| 200 | 50.2% (48.8, 51.6) | 61.3% (59.8, 62.8) | -3.8% (-6.8, -0.8) | -10.6% (-12.1, -9.0) | 5.2% (4.0, 6.5) |
| 500 | 71.8% (71.0, 72.5) | 83.6% (82.8, 84.3) | 19.7% (17.2, 22.2) | -10.1% (-11.7, -8.5) | 17.6% (16.5, 18.7) |

Squared usage error times 1000 at 108,100 reads, no panel / VoI / K with filter:

| metric version | no panel | VoI, 50 genes | VoI, 200 | VoI, 500 | K + filter, 50 | K + filter, 200 | K + filter, 500 |
|---|---|---|---|---|---|---|---|
| all genes, equal weight (headline) | 25.99 | 21.87 | 12.93 | 7.32 | 28.11 | 27.96 | 27.93 |
| shallowest third | 61.66 | 48.41 | 23.87 | 10.10 | 66.04 | 66.04 | 66.04 |
| middle third | 10.06 | 11.37 | 10.41 | 8.03 | 11.56 | 11.31 | 11.22 |
| deepest third | 3.26 | 3.60 | 3.60 | 3.59 | 3.55 | 3.33 | 3.33 |
| expression-weighted | 3.31 | 3.49 | 3.13 | 2.72 | 3.62 | 3.51 | 3.50 |

What the three versions say:

- The sign of the gain depends on the version. In the shallowest third the VoI panel gains 27% to 85% against K with the filter in all nine settings (Table 3-depth0), and 21.5% to 83.6% against no panel in eight of nine. The exception is 540,500 reads with 50 genes (0.7%).
- In the deepest third the VoI panel is worse than no panel in all nine settings (4% to 27% in `main/paired_by_metric.tsv`). Genes outside the panel receive only the 20% off-target reads, so deep genes get fewer long reads than without a panel. The middle third is mixed: worse than no panel at 50 genes (13%) and 200 genes (4%) and better at 500 genes (20%) at 108,100 reads.
- The expression-weighted version keeps the sign of the headline against K with the filter (2% to 22%, all positive in all nine settings) but the size shrinks to about a fifth of the headline. Against no panel it ranges from 23% worse to 18% better. It is negative at 50 genes for 108,100 and 540,500 reads and at 200 genes for 540,500 reads (Table 3-exprw).
- K with the filter loses to no panel in the headline and in the shallowest third. It stays close to no panel in the other versions (its errors in the table above, 3.50 to 3.62 against 3.31 expression-weighted).
- Use of the paper: the claim that survives all three versions is that VoI beats K with the filter. The claim that VoI beats no panel holds in the headline and the shallowest third only. At 540,500 reads and 50 genes it holds in neither.

### Does the gain in the shallowest third depend on the prior or on the design replicate?

The check repeats the main comparison with prior excess 0.005 and 0.5 (main run: 0.05) and with the design taken from Rep4 while the truth stays Rep3. The prior enters both the estimator and the design, as in the sensitivity runs. Source: `results/sim/prior_check_shallow.tsv` (all eight policies, three panel sizes) and Table 5 in `results/sim/summary_tables.md`. The main run has 40 replicates and each variant 16, so errors are not exactly comparable, but the order is.

VoI (capacity grid) against K with the filter in the shallowest third, percent reduction of squared error (`paired_by_metric.tsv`, metric `depth0`):

| long reads | panel genes | main (a=0.05) | prior_lo (a=0.005) | prior_hi (a=0.5) | design_rep4 |
|---|---|---|---|---|---|
| 21620 | 50 | 26.6 | 20.7 | 24.7 | 11.7 |
| 21620 | 200 | 61.8 | 58.7 | 58.5 | 29.5 |
| 21620 | 500 | 73.0 | 67.7 | 72.7 | 35.8 |
| 108100 | 50 | 26.7 | 20.9 | 24.4 | 12.0 |
| 108100 | 200 | 63.9 | 56.8 | 61.2 | 31.7 |
| 108100 | 500 | 84.7 | 80.4 | 85.3 | 49.8 |
| 540500 | 50 | 27.0 | 21.5 | 24.9 | 12.5 |
| 540500 | 200 | 65.1 | 58.1 | 62.9 | 33.7 |
| 540500 | 500 | 85.1 | 84.5 | 89.5 | 54.8 |

- The policy order does not change. At 108,100 reads the VoI capacity-grid panel has the lowest error among the eight policies in the shallowest third for all three panel sizes and all four settings (rank 1 in Table 5). The order of the eight policies has Kendall tau 0.93 (50 and 200 genes) and 1.00 (500 genes) against the main run for the three other settings. Every swap is between two close policies: inferential variance against first-read VoI (50 genes under the high prior and the cross-replicate design, 200 genes in all three settings) and no panel against K at 50 genes under the low prior.
- Across the nine budget and panel combinations, VoI has the lowest shallowest-third error among the eight policies in 9 of 9 cases in the main run and under the high prior, and in 8 of 9 under the low prior and the cross-replicate design. The exception in both is 540,500 reads with 50 genes, where no panel is best.
- The size of the gain depends on the setting. Against K with the filter, the low prior lowers the gain by 0.6 to 7.0 points, the high prior changes it by -3.3 to +4.4 points, and the design from another replicate lowers it by 14.4 to 37.2 points. The gain against K with the filter stays at least 11.7% in the shallowest third in all four settings. Against no panel the cross-replicate design gives 6% at 108,100 reads and 50 genes, 28% at 200 and 47% at 500, and 17% worse at 540,500 reads and 50 genes.
- Reading: the order is stable and the size is not. The shallowest-third gain falls by about half when the design comes from another replicate, and moves by at most 7 points over two orders of magnitude of the prior.

## Where the gain comes from

Source: `results/sim/main/gain_by_stratum.tsv`, `errors_by_group.tsv`, `panel_gene_gain.tsv`, `panels.tsv`. Figure: `results/sim/figures/gain_sources_main.png`.

- Depth. The lowest third of genes by short-read depth (10 to 139 reads) holds 95% to 100% of the total reduction in all nine settings. In the middle third (139 to 520 reads) value of information is worse than no panel in five of nine settings and better in four (change from 42% worse to 20% better, `errors_by_group.tsv`). In the top third it is worse than no panel in all nine settings (4% to 27%). At 108,100 reads and 200 genes the numbers are 10.41 against 10.06 (middle) and 3.60 against 3.26 (top), times 1e-3. K with the filter loses to no panel in the middle third as well (11.31).
- What the panel picks. At 108,100 reads and 200 genes the VoI panel has a median of 26 short reads and 5 isoforms per gene. The K-with-filter panel has a median of 731 short reads and 17 isoforms. The two panels share 0.1% of their genes (`panels.tsv`).
- What the long reads do there. In VoI panel genes the squared error falls from 0.1735 with short reads alone to 0.0033, a 98% drop (`panel_gene_gain.tsv`). In K-with-filter panel genes it falls from 0.0057 to 0.0026.
- Rank deficiency. The 258 rank-deficient genes (12% of the universe) give 15% of the reduction at 108,100 reads and 200 genes (`gain_by_stratum.tsv`), so they contribute in proportion to their number. Their panel genes lose 93% (our matrix) and 99% (code only) of their error. The effect is real but it is not the main source.
- Truncation. Genes whose value rank moves with the full-length share (the ranking flag, 115 genes, 5%) give 8% of the reduction. This is slightly more than their share of genes. The full-length share changes the final error very little: 12.91 at 5% against 12.60 at 70% (`results/sim/ff05_aligned`, `ff70_aligned`).
- Isoform count. The reduction is spread over all isoform-count bins, with the smallest share (11%) in the bin of 17 or more isoforms.
- Inferential variance. Ranking by current posterior variance, which uses depth and structure but not the read model, gets close: VoI is better by 4% (panel 50), 8% (200) and 33% (500) at 108,100 reads (Table 4 below), and by 20% and 42% at the smallest budget with 200 and 500 genes (`paired.tsv`). The first-read value ranking is within 1% of the capacity-grid panel at panel size 50 and 9% to 37% worse at 500.

## Value variants that do not rest on the Fisher form

The capacity-grid panel was also built from curves obtained by simulation instead of the Fisher form. For each gene, 10 draws (short reads, then 10, 100 and 1000 long reads, nested) from the design usage give the mean squared-error gain, and a two-term curve is fitted to it. This is `voi_capacity_mc`. Its true-usage twin `oracle_mc` uses 30 draws from the true usage and depth, computed once.

- `voi_capacity_mc` is worse than the Fisher-form panel by 7% to 21% (`paired.tsv`, policy `voi_capacity_mc` against `voi_capacity`). Ten draws are noisy. The Fisher form is not the bottleneck for these panels.
- `oracle_mc` has 5% to 12% lower error than the Fisher-form VoI panel (`paired.tsv`: VoI is 5.5% to 13.7% above it). That bounds what better inputs and a better value model can add in this setting.
- The Fisher-form design at the true usage (`oracle`) is worse than the same design at the estimated usage: 17.63 against 12.93 at 108,100 reads and 200 genes. This is not a bug. Section "Oracle arms" below defines every oracle arm and gives the evidence.
- Free allocation at true usage and depth (`oracle_free`) is not a bound on realised error. It optimises the Fisher form, and some panels beat it (7.32 for VoI at 500 genes against 10.17).

## Model values of ranking against simulation

Source: `results/sim/model_check.tsv`, `model_check_summary.tsv`, figure `results/sim/figures/model_check.png`. For all 2,162 genes at the true usage and real depth, 100 replicates, the predicted reduction of tr(J^-1) (Fisher form with the Dirichlet prior of the estimator) against the simulated reduction of mean squared error after 10, 100 and 1000 long reads.

| Group | Genes | Median simulated over predicted, 100 reads | Spearman, 100 reads | Total simulated over total predicted, 100 reads |
| --- | --- | --- | --- | --- |
| Inside, max sd/theta < 0.2 | 113 | 0.99 | 0.97 | 1.02 |
| Outside | 2,049 | 1.19 | 0.80 | 1.81 |
| All | 2,162 | 1.18 | 0.82 | 1.81 |

- Inside the regime the prediction is accurate. Outside it ranks genes well (Spearman 0.80) but understates the gain: some genes gain far more than predicted (ratio up to 2.6e7). Of the 59 genes with simulated gain above 0.01 and predicted gain below 1e-4, 58 have one dominant isoform (usage 0.99 or more, about 4 expected by chance; last row of `model_check_summary.tsv`). The Fisher form at the boundary of the simplex does not describe these genes.
- The predicted top 100 and top 500 genes by gain at 100 reads share 49 and 396 genes with the simulated top lists (chance 4.6 and 116).
- The rankings' own first-read value `voi1_expr` (prior precision 1) has Spearman 0.82 with the simulated gain at 10 reads (0.75 inside its regime, 0.81 outside) (`model_check_summary.tsv`, rows `ranking_voi1_expr_vs_sim_gain10`).
- Only 113 of the 2,162 genes are inside the regime, similar to the genome-wide rankings (526 of 12,498).

## Oracle arms

Short answer: the arm called `oracle` is the Fisher-form design at the true usage, not an upper bound on realised error, and it does worse than the plug-in value rule because the local Fisher form at the truth gives almost no value to genes with one dominant isoform, while the estimator fails badly in those genes. No bug was found. The oracle maximises its own objective, and its predicted gain matches its realised gain within 15% at 200 genes. All numbers below come from `results/sim/diag_oracle/` (script `sim/diag_oracle.py`, post hoc on the 40 stored main replicates) and from the new variant `design_indep` (config committed before the run).

### Definitions

All oracle arms use the true inputs of the simulation: the Rep3 plug-in usage (floor 0.001), the true mean short-read depth of each gene (not the realised draw), the true molecule shares, and the true capture efficiency. The estimator is the same for every arm.

| Arm (file name) | Exact definition | Capture and panel size k respected |
|---|---|---|
| `oracle` | Design object from the true inputs. Risk curve R_g(n) = tr((J0 + n I_L)^-1), the Fisher form, with J0 = prior curvature at the true usage plus the short-read information at the true depth. Panel by the same `voi_capacity` algorithm (capacity grid at on-target budget 0.8 B, panel-size limit, local search) as VoI | Yes |
| `oracle_mc` | Same inputs. R_g(n) is not the Fisher form: the squared error of the MAP estimate is simulated (30 draws of short reads at the true depth, then 10, 100 and 1000 nested long reads), and a two-term curve is fitted. Computed once. Same panel algorithm | Yes |
| `oracle_free` | Water-filling of the Fisher form at the true inputs: minimise the sum over all genes of R_g(n_g) with the sum of n_g equal to B and n_g at least 0 (S4.1, unit cost), then integer rounding. No panel, no capture, no k | No. It is not a bound on realised error |
| `voi_capacity` (for comparison) | The same algorithm as `oracle`, with usage and depth taken from the short-read MAP estimate of the replicate and the observed depth, and uniform molecule shares from the observed counts | Yes |

### Oracle rows beside the other policies

Squared usage error times 1000, all genes with equal weight, mean over 40 replicates (95% interval). Source: `results/sim/main/scenarios.tsv` (rows `none`, `oracle_free`, `oracle`, `oracle_mc`, `voi_capacity`) and `results/sim/main/paired.tsv` (relative reduction of VoI against each oracle arm; negative means the arm is better). Table 1 in `results/sim/summary_tables.md` and Table 3 now carry the oracle columns.

| long reads | panel genes | no panel | free allocation at true usage | Fisher form at true usage (`oracle`) | simulated curves at true usage (`oracle_mc`) | VoI, capacity grid | VoI vs `oracle` | VoI vs `oracle_mc` |
|---|---|---|---|---|---|---|---|---|
| 21620 | 50 | 28.25 (27.68, 28.82) | 13.62 (13.22, 14.02) | 24.71 (24.21, 25.21) | 20.83 (20.52, 21.14) | 22.45 (21.96, 22.93) | 9.1% (8.0, 10.2) | -7.8% (-9.6, -6.0) |
| 21620 | 200 | 28.25 (27.68, 28.82) | 13.62 (13.22, 14.02) | 18.70 (18.23, 19.17) | 13.17 (12.96, 13.39) | 13.87 (13.52, 14.22) | 25.6% (23.9, 27.3) | -5.5% (-8.4, -2.6) |
| 21620 | 500 | 28.25 (27.68, 28.82) | 13.62 (13.22, 14.02) | 16.72 (16.29, 17.15) | 10.19 (9.99, 10.40) | 10.80 (10.57, 11.04) | 35.1% (33.5, 36.8) | -6.2% (-8.8, -3.7) |
| 108100 | 50 | 25.99 (25.46, 26.52) | 10.17 (9.77, 10.57) | 23.93 (23.41, 24.45) | 20.24 (19.94, 20.55) | 21.87 (21.38, 22.36) | 8.6% (7.6, 9.6) | -8.0% (-9.7, -6.3) |
| 108100 | 200 | 25.99 (25.46, 26.52) | 10.17 (9.77, 10.57) | 17.63 (17.14, 18.12) | 12.12 (11.89, 12.35) | 12.93 (12.52, 13.34) | 26.5% (24.5, 28.5) | -7.0% (-10.7, -3.3) |
| 108100 | 500 | 25.99 (25.46, 26.52) | 10.17 (9.77, 10.57) | 13.15 (12.73, 13.56) | 6.94 (6.83, 7.06) | 7.32 (7.15, 7.48) | 43.9% (42.1, 45.8) | -5.5% (-8.1, -2.9) |
| 540500 | 50 | 19.01 (18.63, 19.40) | 6.29 (5.94, 6.65) | 21.75 (21.24, 22.25) | 18.38 (18.06, 18.71) | 20.05 (19.59, 20.52) | 7.7% (6.6, 8.9) | -9.1% (-11.1, -7.2) |
| 540500 | 200 | 19.01 (18.63, 19.40) | 6.29 (5.94, 6.65) | 15.68 (15.23, 16.12) | 10.76 (10.55, 10.98) | 11.58 (11.23, 11.93) | 25.9% (24.0, 27.8) | -7.9% (-11.6, -4.3) |
| 540500 | 500 | 19.01 (18.63, 19.40) | 6.29 (5.94, 6.65) | 10.80 (10.42, 11.17) | 5.58 (5.46, 5.70) | 6.32 (6.10, 6.53) | 41.1% (39.0, 43.2) | -13.7% (-18.2, -9.2) |

By metric version at 108,100 reads (source `results/sim/main/scenarios_by_metric.tsv`, `paired_by_metric.tsv`). The whole gap between `oracle` and VoI sits in the shallowest third:

| metric version (108,100 reads) | panel genes | no panel | `oracle` | VoI | VoI vs `oracle` |
|---|---|---|---|---|---|
| equal | 50 | 25.99 | 23.93 | 21.87 | 8.6% (7.6, 9.6) |
| equal | 200 | 25.99 | 17.63 | 12.93 | 26.5% (24.5, 28.5) |
| equal | 500 | 25.99 | 13.15 | 7.32 | 43.9% (42.1, 45.8) |
| depth0 | 50 | 61.66 | 54.19 | 48.41 | 10.6% (9.4, 11.8) |
| depth0 | 200 | 61.66 | 37.44 | 23.87 | 36.0% (33.5, 38.5) |
| depth0 | 500 | 61.66 | 26.69 | 10.10 | 61.6% (59.5, 63.8) |
| depth1 | 50 | 10.06 | 11.51 | 11.37 | 1.1% (-0.1, 2.3) |
| depth1 | 200 | 10.06 | 10.24 | 10.41 | -1.8% (-3.4, -0.2) |
| depth1 | 500 | 10.06 | 8.10 | 8.03 | 0.3% (-2.3, 2.9) |
| depth2 | 50 | 3.26 | 3.56 | 3.60 | -1.1% (-2.2, -0.1) |
| depth2 | 200 | 3.26 | 3.56 | 3.60 | -1.1% (-2.2, -0.1) |
| depth2 | 500 | 3.26 | 3.51 | 3.59 | -2.0% (-3.2, -0.9) |
| exprw | 50 | 3.31 | 3.45 | 3.49 | -1.1% (-1.8, -0.3) |
| exprw | 200 | 3.31 | 3.17 | 3.13 | 1.1% (0.2, 2.0) |
| exprw | 500 | 3.31 | 2.78 | 2.72 | 2.2% (1.3, 3.1) |

### Why `oracle` does worse than VoI

1. The optimiser works. At the true design, the Fisher-form gain of the `oracle` panel is 9.41 (times 1e-3, 200 genes, 108,100 reads) and that of the VoI panel is 6.81. The oracle panel is better on the oracle's own objective (50 genes: 5.47 against 2.52; 500 genes: 11.63 against 10.69). The realised gain on the oracle's panel genes is 1.15 times its Fisher prediction at 200 genes (0.80 at 50, 1.33 at 500). For VoI panels the realised gain is 2.0 to 2.6 times the Fisher prediction at the truth (`fisher_gain_at_truth.tsv`). So the Fisher form at the truth predicts the oracle's own result and misses most of what VoI achieves.
2. The gap is the dominant-isoform genes. 148 genes (6.8%) have a top isoform with usage 0.99 or more after the floor. Contribution to the all-gene mean error at 108,100 reads and 200 genes (`error_by_dominance.tsv`, times 1e-3): these genes give 5.62 with no panel, 6.17 under `oracle` and under K with the filter (identical, because neither panel holds one, so the genes only lose reads to the panel), 1.06 under VoI and 0.64 under `oracle_mc`. The other 2,014 genes give 11.46 under `oracle`, 11.87 under VoI and 11.48 under `oracle_mc`. Oracle minus VoI is +5.11 (se 0.17) on dominant genes and -0.41 (se 0.15) on the others (`gap_by_dominance.tsv`; at 50 genes +3.70 and -1.64, at 500 genes +5.95 and -0.12). On the genes where the Fisher form is reliable, the oracle is slightly better than VoI, as expected.
3. The Fisher form at the truth is blind there. For dominant genes the realised short-read-only error is 0.0940, and the Fisher risk at the true usage is 0.0001 (`baseline_short_only.tsv`). Over all dominant genes the realised error is 1,337 times the Fisher value, against 1.34 times for the other genes (`model_check_dominant.tsv`). The simulated gain of 100 long reads is 2,240 times the Fisher gain for dominant genes, against 1.36 for the rest. At the estimated usage the genes look uncertain, because the MAP estimate spreads mass over minor isoforms, so the design at the estimates ranks them. This is information a real analyst has (the estimate), not leakage of the truth. `oracle_mc`, which also uses the true usage but simulates the estimator, sees these genes (21% of its 200-gene panel are dominant, 0.64 error) and its error is 5% to 12% below that of the Fisher-form VoI panel in the nine settings (VoI is 5.5% to 13.7% above it).
4. Selection on the realised short reads is real but small. The design in the main run reads the same short reads that are evaluated. In the variant `design_indep` the design sees an independent second draw of the short reads (same depth law, fresh seed, 16 replicates). At 108,100 reads the VoI error rises from 12.69 to 13.98 at 200 genes (difference 1.29, se 0.34), from 21.85 to 21.99 at 50 genes (0.15, se 0.18) and from 7.33 to 7.52 at 500 genes (0.19, se 0.12). VoI with independent short reads is still better than `oracle`: by 3.29 (se 0.26) at 200 genes and 5.32 at 500 genes (`diag_oracle/design_indep.tsv`). The leak explains 28% of the 200-gene gap between VoI (same reads) and `oracle`, 3% at 500 genes and 8% at 50 genes.
5. The location of the prior curvature is not the cause: 17.55, 17.16 and 17.24 (times 1e-3, 8 replicates, post hoc) for the curvature at the truth, at a uniform usage and at floor 0.02 (`results/sim/diag_oracle_prior.tsv`).
6. With a design from another replicate (`design_rep4`), VoI is worse than `oracle` (20.20 against 17.27). That design reads the Rep4 usage and counts. Its VoI panels hold 6.0% dominant genes at 200 genes, against 19.3% in the main run and 19.5% with independent short reads (`panels.tsv` of `design_rep4`, `main`, `design_indep`; `oracle` panels hold 0%). So it loses part of the dominant-gene gain, and the order flips.

### Consequences for the paper

- The gain against K with the filter is not a pure depth effect. Dominant-isoform genes supply 59% (50 genes), 34% (200 genes) and 29% (500 genes) of the VoI reduction against K with the filter at 108,100 reads (`error_by_dominance.tsv`: dominant-gene contribution of K with the filter minus that of VoI, over the total difference). The other genes give 2.54, 9.92 and 14.66 (times 1e-3). A statement that the gain "comes from the depth term" is supported only for the other genes, and only where the Fisher form is reliable. Where it is not, the simulated estimator error drives it.
- With independent short reads the gain against K with the filter at 108,100 reads is 20.9% (19.4, 22.4), 49.4% (48.2, 50.6) and 72.7% (71.7, 73.7) for 50, 200 and 500 genes, against 22.2%, 53.7% and 73.7% in the main run (`results/sim/design_indep/paired.tsv`, `main/paired.tsv`). Against no panel it is 15.0%, 46.0% and 70.9%. This is the conservative figure for a design that cannot see the evaluated short reads, and it is tighter than the Rep4 figure, which also changes the truth the design sees.
- The word "oracle" should not appear in the paper for the Fisher arm. Call it "Fisher form at true usage" and say it is not an upper bound. The best available reference is `oracle_mc` (true usage with simulated curves). The VoI error is 5.5% to 13.7% higher than the `oracle_mc` error in the nine settings (`paired.tsv`, relative reduction of VoI against `oracle_mc`: -5.5% to -13.7%).
- The dominant-gene effect depends on the plug-in truth (salmon usage collapses mass on one isoform in 148 genes) and on the MAP estimator failing there. It is a property of this simulation. The SG-NEx experiment cannot test it directly because it has no known usage.

## Which problem each policy solves

Notation: panel S with |S| at most k, on-target budget B_on = 0.8 B, weight w_g = e_g rho_g, n_g(S) = B_on w_g / W(S), W(S) = sum of w_g over S, Fisher-form risk R_g(n) = sum_i c_gi / (1 + n m_gi) built by `design.risk_curve` at the design usage, depth and prior. Source: `src/voilr/policies.py`.

| Policy | Problem solved | Exact? |
| --- | --- | --- |
| `voi_first` | max over S of the sum of Delta_1,g (S2.1 exact one-read decrement at current precision), |S| at most k | Yes (top k). Ignores capture weights and budget |
| `invvar` | max over S of the sum of R_g(0), |S| at most k | Yes (top k) |
| `voi_capacity` | max over S, |S| at most k, of G(S) = sum over g in S of [R_g(0) minus R_g(n_g(S))] | No. Heuristic, see below |
| `voi_capacity_mc` | the same problem with R_g from simulated gains (two-term fit) | No |
| `oracle`, `oracle_mc` | the same two problems with true usage, depth, expression and capture efficiency | No |
| `oracle_free` | min of the sum over g of R_g(n_g) with the sum of n_g equal to B, n_g at least 0 (S4.1, unit cost), then integer rounding | Yes up to bisection tolerance. No capture constraint, no k |

The limit k is not in S4.6. For each capacity C_j = w_min (1 + 0.05)^j, `voi_capacity` fills the panel in order of h_g/w_g and again in order of h_g (h_g evaluated at B_on / C_j, genes that do not fit are skipped, at most k genes), adds the best single gene, evaluates the exact G(S) of every candidate, keeps the best, and runs a local search (remove, add) on the exact G(S). The (1-eps)/(1+delta) guarantee of S4.6 does not apply to this procedure.

Distance to brute force (`results/sim/cardinality_check.tsv`, 150 instances of 12 real genes, k in 3, 5 and 8, 10, 50 and 250 reads per gene, 1,350 cases; optimum by enumeration of all sets of at most k genes):

| Rule | Mean fraction of the optimum | Minimum |
| --- | --- | --- |
| Capacity grid, no local search | 0.9998 | 0.985 |
| Capacity grid with local search (used) | 1.0000 | 0.9995 |
| Plain forward greedy (S4.8) | 0.9997 | 0.860 |
| Top k by the capture index at the full-set capacity | 0.805 | 0.037 |

These instances have 12 genes. They say nothing about 2,162 genes. At that size the search could miss better panels, and no bound is known. Tests in `tests/voilr/test_policies.py` repeat the check on 25 synthetic instances of 9 genes and on the S4.8 trap.

## Sensitivity

Table 4 gives the VoI capacity-grid panel (headline metric; the other versions are in Tables 4-metrics and 4-none of `results/sim/summary_tables.md`) against K with the filter, against no panel and against inferential variance at 108,100 reads. All variants have 16 replicates. Full tables for all budgets are in `results/sim/<variant>/paired.tsv`. Figure: `results/sim/figures/sensitivity.png`.

| variant | reps | reads | panel | VoI vs K + expression filter (top half) | VoI vs no panel | VoI vs inferential variance | error, no panel (1e-3) | error, VoI (1e-3) | error, K+filter (1e-3) |
|---|---|---|---|---|---|---|---|---|---|
| main | 40 | 108100 | 200 | 53.7% (52.6, 54.9) | 50.2% (48.8, 51.6) | 7.6% (7.0, 8.2) | 25.99 | 12.93 | 27.96 |
| main | 40 | 108100 | 50 | 22.2% (21.4, 23.0) | 15.8% (14.7, 16.9) | 4.3% (3.7, 4.9) | 25.99 | 21.87 | 28.11 |
| main | 40 | 108100 | 500 | 73.7% (73.0, 74.4) | 71.8% (71.0, 72.5) | 32.8% (31.2, 34.4) | 25.99 | 7.32 | 27.93 |
| cap_unknown | 16 | 108100 | 200 | 53.5% (51.5, 55.6) | 50.3% (48.1, 52.5) | 13.8% (12.4, 15.3) | 25.90 | 12.85 | 27.68 |
| cap_unknown | 16 | 108100 | 50 | 21.4% (20.3, 22.6) | 15.6% (14.2, 17.0) | 5.6% (4.6, 6.6) | 25.90 | 21.86 | 27.82 |
| cap_unknown | 16 | 108100 | 500 | 71.3% (69.8, 72.8) | 69.3% (67.7, 70.9) | 38.1% (35.5, 40.6) | 25.90 | 7.93 | 27.75 |
| cap_known | 16 | 108100 | 200 | 53.6% (51.8, 55.5) | 50.4% (48.4, 52.4) | 14.0% (12.6, 15.4) | 25.90 | 12.83 | 27.68 |
| cap_known | 16 | 108100 | 50 | 21.4% (20.2, 22.5) | 15.5% (14.1, 17.0) | 5.5% (4.5, 6.5) | 25.90 | 21.87 | 27.82 |
| cap_known | 16 | 108100 | 500 | 73.0% (71.7, 74.3) | 71.1% (69.8, 72.4) | 41.7% (39.6, 43.8) | 25.90 | 7.45 | 27.75 |
| ot50 | 16 | 108100 | 200 | 53.6% (51.6, 55.5) | 51.9% (50.0, 53.8) | 10.1% (8.8, 11.4) | 25.90 | 12.43 | 26.81 |
| ot50 | 16 | 108100 | 50 | 21.5% (20.4, 22.5) | 18.4% (17.0, 19.8) | 4.6% (3.7, 5.6) | 25.90 | 21.14 | 26.91 |
| ot50 | 16 | 108100 | 500 | 71.7% (70.4, 73.0) | 70.7% (69.4, 72.0) | 37.7% (35.2, 40.3) | 25.90 | 7.56 | 26.84 |
| ot100 | 16 | 108100 | 200 | 54.1% (52.2, 56.1) | 49.5% (47.2, 51.8) | 6.5% (5.4, 7.5) | 25.90 | 13.06 | 28.51 |
| ot100 | 16 | 108100 | 50 | 21.7% (20.7, 22.7) | 13.2% (11.8, 14.6) | 3.5% (2.9, 4.2) | 25.90 | 22.48 | 28.71 |
| ot100 | 16 | 108100 | 500 | 74.1% (72.8, 75.3) | 71.5% (70.1, 72.9) | 28.5% (26.1, 30.9) | 25.90 | 7.35 | 28.46 |
| ff05_aligned | 16 | 108100 | 200 | 53.5% (51.6, 55.4) | 50.6% (48.6, 52.5) | 9.8% (7.9, 11.8) | 26.15 | 12.91 | 27.79 |
| ff05_aligned | 16 | 108100 | 50 | 21.5% (20.4, 22.6) | 16.1% (14.7, 17.4) | 5.2% (4.0, 6.3) | 26.15 | 21.94 | 27.95 |
| ff05_aligned | 16 | 108100 | 500 | 71.7% (70.5, 72.9) | 69.9% (68.7, 71.2) | 34.9% (32.9, 36.9) | 26.15 | 7.83 | 27.77 |
| ff70_aligned | 16 | 108100 | 200 | 54.3% (52.4, 56.2) | 50.8% (48.8, 52.9) | 6.7% (5.7, 7.7) | 25.66 | 12.60 | 27.60 |
| ff70_aligned | 16 | 108100 | 50 | 21.5% (20.4, 22.7) | 15.1% (13.5, 16.8) | 3.3% (2.6, 3.9) | 25.66 | 21.78 | 27.76 |
| ff70_aligned | 16 | 108100 | 500 | 75.1% (74.2, 76.1) | 73.3% (72.3, 74.3) | 33.8% (32.0, 35.6) | 25.66 | 6.82 | 27.57 |
| ff05_mis | 16 | 108100 | 200 | 53.5% (51.6, 55.4) | 50.5% (48.5, 52.6) | 9.8% (7.9, 11.8) | 26.15 | 12.92 | 27.79 |
| ff05_mis | 16 | 108100 | 50 | 21.4% (20.3, 22.6) | 16.0% (14.7, 17.3) | 5.1% (3.9, 6.3) | 26.15 | 21.96 | 27.95 |
| ff05_mis | 16 | 108100 | 500 | 71.6% (70.2, 73.0) | 69.8% (68.3, 71.3) | 34.7% (32.6, 36.8) | 26.15 | 7.85 | 27.77 |
| ff70_mis | 16 | 108100 | 200 | 54.3% (52.3, 56.3) | 50.8% (48.7, 53.0) | 6.7% (5.7, 7.7) | 25.66 | 12.61 | 27.60 |
| ff70_mis | 16 | 108100 | 50 | 21.5% (20.4, 22.6) | 15.1% (13.4, 16.7) | 3.2% (2.6, 3.8) | 25.66 | 21.79 | 27.76 |
| ff70_mis | 16 | 108100 | 500 | 74.6% (73.5, 75.7) | 72.7% (71.6, 73.8) | 32.3% (30.2, 34.5) | 25.66 | 6.98 | 27.57 |
| prior_lo | 16 | 108100 | 200 | 48.7% (47.2, 50.1) | 45.4% (43.5, 47.3) | 15.1% (13.6, 16.6) | 27.99 | 15.27 | 29.76 |
| prior_lo | 16 | 108100 | 50 | 17.6% (16.0, 19.2) | 11.8% (9.5, 14.1) | 6.7% (5.4, 7.9) | 27.99 | 24.68 | 29.93 |
| prior_lo | 16 | 108100 | 500 | 71.0% (69.3, 72.8) | 69.2% (67.3, 71.1) | 36.1% (32.4, 39.8) | 27.99 | 8.57 | 29.74 |
| prior_hi | 16 | 108100 | 200 | 53.0% (52.1, 53.9) | 49.9% (48.9, 50.8) | 7.5% (6.7, 8.4) | 32.49 | 16.29 | 34.65 |
| prior_hi | 16 | 108100 | 50 | 20.9% (20.2, 21.5) | 15.2% (14.3, 16.1) | 1.0% (0.7, 1.4) | 32.49 | 27.55 | 34.82 |
| prior_hi | 16 | 108100 | 500 | 75.6% (75.1, 76.2) | 74.0% (73.5, 74.6) | 17.4% (16.1, 18.8) | 32.49 | 8.43 | 34.65 |
| pilot10 | 16 | 108100 | 200 | 39.7% (37.7, 41.7) | 35.7% (33.7, 37.8) | -1.6% (-4.1, 1.0) | 25.90 | 16.61 | 27.62 |
| pilot10 | 16 | 108100 | 50 | 15.4% (13.9, 16.9) | 9.2% (7.7, 10.6) | 2.5% (0.4, 4.7) | 25.90 | 23.50 | 27.81 |
| pilot10 | 16 | 108100 | 500 | 60.0% (58.6, 61.4) | 57.4% (56.1, 58.7) | 4.6% (0.8, 8.4) | 25.90 | 11.01 | 27.61 |
| design_rep4 | 16 | 108100 | 200 | 26.8% (25.1, 28.6) | 22.0% (20.5, 23.6) | 3.8% (3.3, 4.4) | 25.90 | 20.20 | 27.60 |
| design_rep4 | 16 | 108100 | 50 | 9.7% (8.8, 10.6) | 3.1% (1.7, 4.5) | 2.0% (1.4, 2.7) | 25.90 | 25.10 | 27.79 |
| design_rep4 | 16 | 108100 | 500 | 44.2% (42.1, 46.4) | 40.6% (38.2, 43.0) | 11.7% (10.0, 13.4) | 25.90 | 15.41 | 27.61 |

- Capture efficiency that varies by gene (log-normal, sigma 0.7), known or unknown to the design, the on-target share (50% and 100% against 80% in the main run) and the full-length share (5% and 70%, with the design aligned or not) change the gain against K with the filter by at most 4.1 points in any of the nine settings (`results/sim/cap_known` and the other variant folders).
- A prior excess of 0.005 lowers the gain at panel size 50 (18% against 22%). An excess of 0.5 raises the error of every policy and the gain of the largest panel (80% at 540,500 reads and 500 genes).
- A pilot of 10% of the short reads for the design lowers the gain against K with the filter to 15% to 16% (50 genes), 38% to 40% (200) and 48% to 62% (500). That is 14 points less at 200 genes (13.8 to 14.4). These numbers come from the rerun of 2026-12-11, in which the pilot fit starts from the default start and not from the fit to all short reads; the first run gave 17%, 43% to 46% and 56% to 71%.
- Design from Rep4 while truth comes from Rep3 gives the smallest gains: 10% (50 genes), 25% to 28% (200), 31% to 49% (500) against K with the filter, Against no panel at 108,100 reads the gain is 3% (50 genes), 22% (200) and 41% (500). At 540,500 reads the value panel with 50 genes is 21% worse than no panel. This is the conservative estimate, because the design no longer sees the realised noise of the short reads that are evaluated.

## Numbers to quote

- Item 19 (shares by depth third). Source `results/sim/gain_share_by_third.tsv` (computed from `main/scenarios_by_metric.tsv`; the K-reference column equals `main/gain_by_stratum.tsv`). Against K with the filter, the shallowest third (10 to 139 short reads, 760 genes) holds 95.4% to 100.7% of the total reduction in the nine settings (middle third -0.1% to 5.0%, deepest third -1.0% to 0.1%). Against no panel the shallowest-third share is 96.9% to 113.0% in eight of nine settings and has no meaning at 540,500 reads with 50 genes, where the total reduction is negative (-1.04e-3). Quote it as "95% to 101% of the reduction against K with the filter", and say that against no panel the deeper thirds lose.
- Item 20 (stopping numbers by panel size). Source `results/stopping/regret_by_rule.tsv`, targets 20 to 600 (Table S2):

| rule | 50 genes | 200 genes | 500 genes |
|---|---|---|---|
| batch rule, Fisher regret | 0.51% to 2.15% | 0.17% to 0.34% | 0.03% to 0.36% |
| planned from pilot, Fisher regret | 0.84% to 1.81% | 0.12% to 0.21% | 0.03% to 0.04% |
| derivative rule, Fisher regret | 1.36% to 2.81% | 0.94% to 1.06% | 0.31% to 0.95% |
| derivative rule, median N / N* | 1.17 to 1.47 | 1.11 to 1.24 | 1.04 to 1.12 |
| batch rule, median N / N* | 1.01 to 1.37 | 1.00 to 1.05 | 1.03 to 1.11 |

  The quote "0.1% to 0.4% for 200 genes" becomes "0.17% to 0.34% (batch rule) and 0.12% to 0.21% (planned stop)". "The derivative rule loses about 1%" holds for 200 genes only. State the panel size with every range.
- Item 21 (median of medians). The quoted values (707, 2,963, 4,909 short reads) are SG-NEx numbers (`results/sgnex`, column `median_short_reads` of `sgnex/analyze.py`), not simulation files, so the check belongs to the SG-NEx experiment. The wording fix is "mean over the six configurations of the per-configuration median". The simulation has the same structure: `results/sim/main/panels.tsv` column `median_short_reads` is the mean over 40 replicates of the per-replicate panel median. At 108,100 reads it is 17.0, 26.4 and 39.6 for VoI and 701.1, 731.1 and 707.4 for K with the filter (50, 200, 500 genes).
- Item 22 (strata). The universe design has 45 cells (5 isoform-count bins by 3 K terciles by 3 expression terciles). 43 are non-empty: the two cells with the largest isoform bin, lowest K tercile and the two upper expression terciles are empty. 34 cells hold the cap of 50 genes, the smallest cell holds 2, and the 43 cells sum to 1,904 genes (`results/sim/universe.tsv`, stratum `grid`). Quote: "from 43 non-empty cells of a 45-cell grid".
- Item 23 (nominal against realised oracle stop). Source `results/stopping/calibration.tsv`. Realised mean N* over the 30 replicates divided by the nominal value:

| nominal reads per panel gene | 50 genes | 200 genes | 500 genes |
|---|---|---|---|
| 5 | 0.20 | 0.56 | 0.94 |
| 20 | 0.41 | 0.75 | 0.90 |
| 60 | 0.58 | 0.82 | 0.89 |
| 200 | 0.67 | 0.86 | 0.89 |
| 600 | 0.70 | 0.87 | 0.88 |

  The ratio is below 1 because the replicate's own panel (chosen from its short reads) differs from the oracle panel used for the calibration. Quote the realised mean N* (`calibration.tsv`, column `N_star_mean`) next to each nominal level, or label the levels as nominal and give the table.

## Limits

- The truth is a plug-in from one replicate of one cell line. Usage is concentrated: the median top-isoform usage is 0.58, and 148 genes have one isoform at 0.99 or more after the floor. Gene models and expression come from Ensembl 91 and Rep3, so values for other samples will differ.
- The class model is the same in the simulator and the estimator. The read-level check (below) shows that the class matrices match read-level definitions, but real reads add mapping error, indels and unannotated isoforms. None of these is simulated.
- Squared error of usage with equal weight per gene is dominated by shallow genes. The lowest depth third has a mean squared error of 0.067 with short reads alone, against 0.004 in the top third (`errors_by_group.tsv`). The key number depends on this metric. If the paper cares only about genes with at least about 140 short reads, value of information gives no consistent gain over no panel in this simulation (see Where the gain comes from). The paper keeps the equal-weight metric as headline and reports the depth thirds and the expression-weighted version beside it. The section on three versions above has the numbers.
- The main run designs from the same short reads that are later evaluated. This helps VoI by 0.15 to 1.29 (times 1e-3) at 108,100 reads (section "Oracle arms", test with independent short reads), and the Rep4 variant is the conservative reading.
- Panel sizes are scaled to a 2,162-gene universe. The relation to a 12,498-gene transcriptome is a proportion, not a simulation of one.
- Capture is idealised: efficiency 1 in the main run, 20% off-target reads that follow expression, no gene-specific probe failure other than the log-normal variant.
- K is miniQuant's own K from its released code on Ensembl 91 (`results/rankings/miniquant_code/`). The K policies use annotation only, as in the paper. The expression filter is ours. It cuts at the median, with 25% and 75% as variants.
- The Fisher-form value rests on an approximation that is accurate inside the regime (113 genes) and understates gains outside it. The simulated-curve variant is noisy (10 draws).
- 40 replicates (16 in variants) give narrow intervals for a fixed universe and truth. They do not cover the choice of truth or universe.
- The estimator is MAP with one prior family. The prior excess is varied 0.005 to 0.5 together with the design, not separately.
- Panel search is a heuristic (see above). The read-level check covers 40 genes with at most 120,000 bases of transcripts in total.
- Ranking values used an isotropic prior precision of 1. The design here uses the Dirichlet curvature of the estimator's prior, so ranking values and the values here differ by construction.

## Read-level check of the class model

Source: `results/sim/readlevel_check.tsv`, code `sim/readlevel_check.py`. For 40 random genes (2 to 24 isoforms, at most 120,000 transcript bases in total), reads were generated from transcript coordinates and classified without `src/voilr/matrices.py`. Short reads: fragment sequence along the transcript. Long reads: contiguity of every base, checked per isoform. The exact class probabilities differ from `A phi` and `B theta` by at most 1.1e-16 for all 40 genes. For 200,000 sampled reads per gene and type, chi-square tests give p below 0.01 for 0 of 40 short-read sets and 1 of 40 long-read sets (smallest p 0.0068, about 0.4 expected by chance). The check tests the class matrices. It does not test an aligner.

## Files

`sim/config.json` (settings), `sim/build_universe.py`, `sim/run_sim.py`, `sim/analyze.py`, `sim/model_check.py`, `sim/analyze_model_check.py`, `sim/readlevel_check.py`, `sim/cardinality_check.py`, `sim/diag_oracle_prior.py` (post hoc), `sim/diag_oracle.py` (post hoc), variant `design_indep`, `sim/make_summary_tables.py`, figure scripts `sim/fig_*.py`. Results: `results/sim/main/` and one folder per variant (`scenarios.tsv`, `paired.tsv`, `errors_by_group.tsv`, `gain_by_stratum.tsv`, `panel_gene_gain.tsv`, `panels.tsv`, `bootstrap_check.tsv`), `results/sim/summary_tables.md`, `results/sim/figures/`. Raw shards (81 MB for the main run) stay in the work directory and are not in the repository. The inputs are the SG-NEx Ensembl 91 GTF and the K562 `salmon_sr` rows of `combinedExpressionDataTranscript_19June2023.rds` (manifest rows `sgnex_ensembl91_gtf`, `sgnex_manuscript_transcript_expr`). No data files are added to the repository, and no new manifest row was needed.

Interfaces used by the SG-NEx experiment: `voilr.policies` (`Design`, `pol_*`, `voi_capacity`), `voilr.design.gene_design`, `voilr.estimate.estimate_gene`. The only change after SG-NEx started is the optional argument `prior_theta` of `gene_design`.
