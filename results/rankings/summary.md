# Genome-wide rankings (summary)

Status: 2026-12-10. Every number below comes from the file named next to it.
Code: `src/voilr/` (package), `python -m voilr.rankings run` (per-gene computation, sharded and restartable),
`python -m voilr.analyze` (tables, figures). Tests: `tests/voilr/` (26 pass, agree with `theory/checks/genemodel.py`).

## Short answer

The two rankings agree on average but not at the top, and expression is what pulls them far apart. Headline K is
miniQuant's own K from its released code (`SR_generalized_condition_number`, read length 150), for GENCODE v50
(`miniquant_code/gencode_v50_kvalues_gene.tsv.gz`) and for Ensembl 91 (`miniquant_code/ensembl91_kvalues_gene.tsv.gz`).

- **Annotation only (GENCODE v50, 35,205 genes):** K against the structure-only first-read value has Spearman 0.911;
  6 of the top 100 genes are shared, 107 of the top 500, 762 of the top 2000 (chance 0.3, 7.1, 113.6).
- **With expression (Ensembl 91, K562 replicate 3, 12,498 expressed genes):** K against the expression-aware
  first-read value has Spearman 0.206 (14 of the top 100 shared); against the capture index 0.115. Half of the genes
  (48.9% and 52.9%) move by 0.25 or more in percentile rank.
- **Our Note-2 K** agrees with the code K at Spearman 0.958 (GENCODE) and 0.968 (expressed Ensembl 91 genes). Using
  either K does not change the picture.
- **Facts from computation (no model needed):** K values, the share of genes with a rank-deficient short-read matrix
  (12.8% by our matrix, 15.1% by the code's), the K-bin shapes against miniQuant's published counts.
- **Model values that still need simulation before any claim:** every value-of-information number (the ranks, the gap
  to K, the expression-aware and capture-index rankings, the divergence shares and regime labels). They are Fisher-form
  and first-read model quantities at our chosen prior, full-length share and capture efficiency; only 526 of 12,498
  expressed genes lie in the regime where the Fisher form is reliable (see the numerical checks). Whether the value ranking gives lower
  quantification error than K at equal budget is not tested here; that is the simulation.

## What was computed

| Item | Choice | Where |
| --- | --- | --- |
| Annotation, main | GENCODE v50 comprehensive GTF, md5 verified (`data_manifest.tsv`), 35,215 genes with two or more transcripts | `gencode50_structure.tsv.gz` |
| Annotation, expression | Ensembl 91 GTF from the SG-NEx bucket (md5 in manifest), 22,163 multi-isoform genes | `ensembl91_k562rep3_expression.tsv.gz` |
| Expression | SG-NEx `combinedExpressionDataTranscript_19June2023.rds`, method `salmon_sr`, run `GIS_K562_Illumina_Rep3-Run1` (one Illumina replicate of one cell line). `estimates` is the read count per transcript | manifest rows `sgnex_manuscript_transcript_expr`, `sgnex_ensembl91_gtf` |
| Short reads | length L = 150 (miniQuant default), sensitivity L = 100 and 250 | `agreement.tsv` rows `gencode50_sensitivity` |
| K-value, headline (GENCODE v50) | miniQuant's released `cal_K_value` code, default read length 150, run as described in `miniquant_code/README.md` | column `K_mq_code` |
| K-value, second version | Note-2 K: miniQuant regions as fragment combinations (supplement Note 2), A from start-site counts, K = largest over smallest positive singular value (relative tolerance 1e-9). Used for Ensembl 91 and for the read-length sensitivity | columns `K_L100`, `K_L150`, `K_L250` |
| Value of information, structure only | first-read value Delta_1 (S2.1), W = I, prior precision 1 on the tangent coordinates, flat usage, 1000 reference short reads for every gene, 30% full-length long reads, other long reads start uniformly with at least 100 bases | columns `voi1_L150_f30_n1000`, `voiD_*` (derivative form) |
| Value of information, expression-aware | same, with usage from the replicate (counts divided by effective length, floor 0.001) and depth = the gene's read count; genes with fewer than 10 reads dropped | columns `voi1_expr`, `n_S_expr_used` |
| Capture index | `h_g(mu)/w_g` (S4.3, S4.7) with w_g the gene's share of molecules, capture efficiency 1, and mu set so that a gene of median expression gets 10, 100 or 1000 long reads | columns `capture_idx_n10`, `_n100`, `_n1000` |
| Baselines | expression only (`w`), K among expressed genes (the K ranking on the expressed set) | `agreement.tsv` |
| Sensitivity | L in {100, 150, 250}; full-length share {5%, 30%, 70%}; reference depth {100, 1000, 10000} (one factor at a time) | `agreement.tsv`, `gencode50_structure.tsv.gz` |

Genes with a transcript shorter than L lose that transcript for the matrices at that L (7 genes are left with one
transcript at L = 150, 3 have no K; `counts.tsv`: `g_T1_after_L`, `g_K_na`). 158 genes have identical exon chains for
two or more transcripts (`counts.tsv`: `g_dup`); they are kept and show up as rank deficient.

## Agreement, annotation only (GENCODE v50, 35,205 genes with K and value defined)

From `agreement.tsv` (sets `gencode50_multi_isoform`, `gencode50_K_versions*`, `gencode50_note2_K`),
`agreement_by_isoform_count.tsv`, `regimes.tsv`, `counts.tsv`.

| Comparison | Spearman | Kendall | Top 100 shared | Top 500 shared | Top 2000 shared |
| --- | --- | --- | --- | --- | --- |
| Code K vs first-read value | 0.911 | 0.742 | 6 (chance 0.3) | 107 (chance 7.1) | 762 (chance 113.6) |
| Code K vs derivative-form value | 0.925 | 0.763 | 14 | 174 | 987 |
| Note-2 K vs first-read value | 0.942 | 0.794 | 6 | 142 | 996 |
| Code K vs Note-2 K | 0.958 | 0.841 | 19 | 178 | 1042 |

- The two K versions: Spearman 0.958 over all genes, 0.962 for genes where our matrix is full rank, 0.740 for the
  4,514 genes where it is rank deficient (`gencode50_K_versions_*` rows). The ratio code K over Note-2 K has median
  0.65, 5th percentile 0.05, 95th percentile 1.15 (`counts.tsv`: `k_versions_ratio_*`). The code's matrix has the same
  number of columns as ours in all but 3 genes (those with no transcript of 150 bases or more), so the code did not merge
  identical-structure isoforms in this run (`counts.tsv`: `mq_merged_isoform_genes` = 0, column `mq_T`).
- Rank-deficient genes in the code: it still reports a finite K (largest over smallest positive singular value) and sets
  its regular condition number to infinity. That flag is infinite for 5,333 genes (15.1%) against 4,514 (12.8%) for our
  matrix; 4,513 genes are in both sets, 1 only in ours and 820 only in the code's (`counts.tsv`:
  `mq_rank_deficient_regular_inf`, `note2_rankdef_and_mq_inf_both`, `note2_rankdef_mq_full`, `note2_full_mq_rankdef`). The code
  uses fewer regions than Note 2, so it loses rank more often. K = 1 for 26 multi-isoform genes in the code
  (`mq_K_eq1_multi`), 9 in ours.
- Sensitivity of the value ranking to read length, full-length share and depth was computed against the Note-2 K
  (`agreement.tsv`, set `gencode50_sensitivity`): Spearman stays between 0.932 and 0.944.
- Both K and the value grow with isoform count. Inside strata of isoform count, code K against value has Spearman 0.72 (2
  isoforms), 0.76 (3), 0.81 (4 to 5), 0.86 (6 to 9), 0.74 (10 to 19), 0.60 (20 or more)
  (`agreement_by_isoform_count.tsv`). The overall 0.91 is partly an isoform-count effect.
- The gap is large at the top. The five genes with the largest code K (ZBTB20, EPN1, TMC6, ZNF133, PCBP2) sit at
  value ranks 2011, 2015, 662, 4342 and 695 (`gencode50_structure.tsv.gz`, columns `rank_K`, `rank_voi_structure`).
- Divergence regimes with the headline K (`regimes.tsv`; our operational labels; a gene diverges when its percentile
  rank differs by at least the threshold between the two rankings; "rank deficient" is our Note-2 matrix's flag):

| Threshold | Diverging genes | Rank deficient | Full rank, truncation sensitive | Other |
| --- | --- | --- | --- | --- |
| 0.10 | 11,950 (33.9%) | 1,825 | 870 | 9,255 |
| 0.25 | 1,819 (5.2%) | 578 | 170 | 1,071 |

  At the strict threshold the value ranks a gene higher than K does in 1,354 of 1,819 cases and lower in 465. Rank
  deficiency covers 578 (32%) of the diverging genes and truncation sensitivity (percentile rank of the value moves by
  0.10 or more between 5% and 70% full-length reads) another 170 (9%); 1,071 (59%) fit neither label. The depth
  regime cannot appear here, because every gene gets the same depth. Under the Note-2 K the same table was 919 genes
  with 653 rank deficient, so the label shares depend on the K version.
- Rank deficiency (S3.4): 4,514 of 35,215 genes (12.8%) have a rank-deficient short-read matrix at L = 150 under
  our Note-2 matrix (`counts.tsv`: `g_rankdef_all`). It rises with isoform count (4,325 of the 4,514 have 12 or more
  isoforms; `gencode50_structure.tsv.gz`). Of the 35,205 main genes, 151 stay unidentifiable even with long reads at the
  base setting (`counts.tsv`: `g_joint_unid`; no prior, 100 long reads).
- The rank threshold is not fragile: in a sample of 1,500 genes no singular value lies between 1e-13 and 1e-6 of the
  largest (`rank_gap_check.tsv`).

## Agreement with expression (Ensembl 91, K562 replicate 3, 12,498 expressed genes, code K as headline)

From `agreement.tsv` (set `ensembl91_expressed_k562_rep3`, `ensembl91_expressed_K_versions`, `ensembl91_expressed_note2_K`),
`regimes.tsv`, `counts.tsv`.

| Ranking pair | Spearman | Top 100 shared | Top 500 shared | Top 2000 shared (chance 320) |
| --- | --- | --- | --- | --- |
| K vs structure-only value | 0.783 | 22 | 204 | 1195 |
| K vs expression-aware first-read value | 0.206 | 14 | 88 | 512 |
| K vs capture index (100 reads at median expression) | 0.115 | 10 | 80 | 507 |
| K vs expression only | 0.125 | 0 | 19 | 342 |
| Structure-only value vs expression-aware first-read value | 0.261 | 38 | 147 | 647 |
| Expression only vs capture index (100 reads) | -0.876 | 0 | 0 | 3 |

- Code K against Note-2 K on these genes: Spearman 0.968 (39, 313, 1629 shared in the top 100, 500, 2000). With Note-2
  K the first two rows were 0.793 and 0.224.
- The capture index is strongly negatively related to expression, because it measures gain per unit of capture
  weight and a low-expression gene needs few reads to move its variance a lot. This follows from S4.7 and is the
  reason a panel cannot be chosen by expression alone.
- Share of genes whose percentile rank differs by 0.25 or more (`regimes.tsv`): K against structure-only value 16.9%;
  K against expression-aware first-read value 48.9%; K against capture index 52.9%. Between structure-only and
  expression-aware value (the depth effect) 46.3%. For the comparisons that include expression, almost all
  diverging genes fall in the "other" column, which for these pairs is the depth regime by construction. Only 16 to
  38 diverging genes are rank deficient under our matrix, because only 75 of the 12,498 expressed genes are (122 of
  22,163 in all of Ensembl 91; column `rank_deficient`). The code's matrix is rank deficient for 258 expressed genes
  (`counts.tsv`: `e_mq_rankdef_regular_inf`).
- K among expressed genes against K among all 22,137 multi-isoform Ensembl 91 genes with K: 64 of the top 100, 357 of
  the top 500, 1443 of the top 2000 are shared, so an expression filter on K changes the top list substantially.
- Sign of the gap: among expressed genes diverging by 0.25 or more, the two directions are about equally common
  (K against structure-only value: 1,172 value-higher, 937 K-higher). On GENCODE alone the gap is one-sided (see above).

## Regime check from the numerical checks (Fisher form reliable only when max sd/theta < 0.2)

Added after the numerical checks in `tests/theory/RESULTS.md`. Columns `sdr_<config>` (structure-only) and
`sdr_expr` give max over isoforms of sd_t/theta_t from the Fisher form at that gene's depth. The headline value used
above (`voi1_*`) is the exact one-read decrement of S2.1 in the working model; the derivative form is `voiD_*`.
Both are in every table. Numbers from `agreement.tsv` and `counts.tsv`.

- GENCODE v50 at 1000 reference reads: 12,643 of 35,205 genes are inside the regime (`counts.tsv`: `g_in_regime`).
  Code K against the first-read value: Spearman 0.753 inside (top 100 shared 32, top 500 shared 238), 0.744 outside
  (top 100 shared 6, top 500 shared 107). The derivative form gives the same inside (0.754). Spearman is no better
  inside the regime, but the top of the K list is shared much less outside it.
- Ensembl 91, K562 replicate 3: only 526 of 12,498 expressed genes are inside the regime (`e_in_regime`). Most
  expressed genes have too few reads for their isoform count, so the Fisher form is not reliable for them, and the
  ranking there rests on the exact S2.1 quantity and the prior (precision 1).
  - Exact against derivative form on all expressed genes: Spearman 0.886 (top 100 shared 57); inside the regime 1.000.
  - K against expression-aware first-read value: 0.206 on all expressed genes. Inside the regime it is -0.318 on 526 genes.
    The inside-regime genes are the deeply covered, low-isoform-count ones, so this is a selected subset and not
    evidence about all genes. Top-500 and top-2000 overlaps are meaningless on 526 genes and are not used.
  - Using the derivative form for K against value gives 0.269 (all expressed genes) against 0.206 for the exact form,
    so the form matters for the expression-aware ranking, as the numerical checks warned.
- Consequence: the expression-aware agreement numbers above are model values at a prior of precision 1 for most genes.
  They should be confirmed by simulation before they are used as a claim.

## Cross-check of K against miniQuant

- The supplement has no per-gene K table. Supplementary Tables 1 to 3 give counts of genes in K bins per sample.
  `kbin_comparison.tsv` puts those proportions next to ours. For expressed genes the code K on Ensembl 91 (K562,
  L = 150) gives bin shares 10.7%, 10.2%, 15.4%, 14.9%, 17.6%, 18.4%, 12.9% against miniQuant's K562 10.1%, 9.0%,
  13.8%, 13.3%, 16.1%, 19.6%, 18.1% (GENCODE v39 filtered, read length median 76). The shapes are close; the top bin
  (K above 25) is lower in ours. Note-2 K on the same genes has 22.5% in the top bin. Over all GENCODE v50 genes the
  K above 25 share is 44.1% for the code K and 51.7% for Note-2 K, because v50 (comprehensive) has more transcripts per
  gene (median 9) than a filtered v39.
- This is a comparison of shapes, not of per-gene values: the annotation, the read length, the region definition and
  the set of genes differ. No claim of per-gene agreement with miniQuant's published values is made.

## Which K (read before using the K column)

The supplement archive (`41587_2025_2633_MOESM4_ESM.zip`, manifest row `miniquant_supplement_zip`) contains miniQuant
source code. I read it; the differences from supplement Notes 1 and 2 are:

- `construct_feature_matrix.py`: `construct_isoform_region_matrix` builds a 0/1 region-by-isoform matrix. With
  `sr_design_matrix = weight` (default of `cal_K_value`), `cal_weight_region` replaces each 1 by the region's effective
  length from `calculate_eff_length` (one-exon region: length minus L plus 1; two-exon region: L minus 1; junction
  region: L minus `READ_JUNC_MIN_MAP_LEN`). With `normalize_sr_A` true (default of `cal_K_value`) columns are then
  rescaled to sum to one. This is Note 1's A up to the region set and the effective-length rule.
- `parse_annotation_main.py`: with `sr_region_selection = read_length` (default of `cal_K_value`),
  `filter_regions_read_length` keeps regions of exon and junction types that a read of length L can cover. It does not
  use all fragment combinations as Note 2 describes.
- `same_struc_isoform_handling` defaults to `merge` in the command line (isoforms with identical structure are merged); `config.py` says `keep`.
- `get_condition_number` in `construct_feature_matrix.py` returns several values. `generate_output.py` writes
  `SR_generalized_condition_number` (largest over smallest positive singular value, computed from A^T A) to
  `kvalues.out` as the K-value, and also writes `SR_k_value`, which equals (sigma_max - sigma_min)/sigma_max for full-rank
  A. The first matches the paper's definition.

So our Note-2 K is the version in the supplement text, not what the released code computes. Both are labelled in the
tables; the Note-2 column is `K_L150`. The column `K_mq_code` is the code's value for GENCODE v50 (79 batches, read length 150;
see `miniquant_code/README.md`); it is merged by `python -m voilr.analyze --mq-k PATH` and is the headline K for GENCODE.
In that run the code did not merge identical-structure isoforms, so the `merge` default noted above did not apply
(measured, `counts.tsv`: `mq_merged_isoform_genes`). The code ran in batches of 1000 genes and was not compared with a
single whole-file run.

## Limits

- Value of information here is the Fisher-form and first-read quantity (S2.1), exact only in the Gaussian working
  model (S2.1); S2.6 and S2.8 are open in `theory/STATUS.md`. No simulation has been run, so "value" is a model
  quantity, not yet a measured improvement.
- The choices of prior precision, W = I, 30% full-length share, minimum long-read length 100, and the reference depth
  are ours. Sensitivity covers read length, full-length share and depth, not prior precision or W.
- One Illumina replicate of one cell line. Expression and usage in other samples will change the expression-aware
  ranking. Usage comes from salmon counts divided by an approximate effective length (transcript length minus
  149), not from salmon's own TPM. Illumina read length of that run was not checked; L = 150 is assumed.
- Capture efficiency is 1 for all genes. Real panels vary.
- The Ensembl 91 expression rankings use Ensembl 91 gene models, the GENCODE rankings use v50. The two cannot be merged per
  gene without an ID mapping, and none was built.
- The regime labels (rank deficient, truncation sensitive, other) are operational: the share of "truncation" is a
  lower bound of how often 5'-end differences matter, because the label needs the percentile rank to move by 0.10 between
  two full-length shares.
- The identical-exon-chain genes (158) are kept by both our code and, as measured, the miniQuant code run.
- The code K for Ensembl 91 was run in the same way as for GENCODE (`miniquant_code/README.md`); expressed genes all have a code K.
- The code's own pinned versions (Python 3.9, numpy 1.17) were not used; it ran on Python 3.13 and numpy 2.5.3.
