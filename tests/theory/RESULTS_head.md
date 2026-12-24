Raw tables are in `results/theory_check/raw/` (not committed,
about 15 MB; rebuilt by the commands below). `results/theory_check/summary.tsv` holds the table below in machine form.
`tests/theory/make_results.py` builds both files from the raw tables and from seeded check functions, so each number here traces to code.

## Summary

- **Mismatches with the theory statements: none for any statement marked PROVED in `theory/STATUS.md`.** Every such statement has a numerical
  test in the table below and passes. The three REFUTED claims (S2.7, S3.8b, S4.7b) and the two refuted-by-example claims in S4.4 were
  reproduced with a counterexample. The OPEN statements S2.6, S2.8 and S4.5b show no violation, and this is not a verdict on any proof.
- **Second round (S5 and S2.8).** Every PROVED S5 statement passed. Two things went back to the theory:
  (i) S5.1(b): the text said equality holds throughout in the scalar family, but the integrated form is strict (v=a=b=1, n1=0, n2=1:
  1/Delta(1) - 1/Delta(0) = 3 against 2(n2-n1)/R(n1) = 2). (ii) S2.8 is refuted: the theory's instance reproduces. The first run found nothing
  because such violations are rare, about 1 in 1,200 random instances in the family the first run used, so 300 cases had a 78% chance of seeing none.
  S5.7d is confirmed by exact DP. The one-step loss is at most 0.13% in the cases scanned (S5.7e stays open, no verdict). S5.7b is proof only;
  examples with a closed stop set agree with it.
- **Third round.** The four revised statements pass as now written. S5.1: concavity, (a) and the
  differential form are equalities in the scalar family, (b) is strict (exact rational check, gap = b (n2-n1)^2/v). S2.8: with the full-precision
  inputs the file's numbers are reproduced to every printed digit (second difference -8.996565); B = I still shows no violation in 20000 more instances.
  S5.8(c): no violation in 5000 random nonincreasing step functions (ties and boundary cases included) and in 300 cases built from the rate equation.
  S5.4(e): the per-type bound holds in exact binomial tails; whole-run miss rates are far below delta. S5.3f is now a remark and is not tested.
  Not tested in any round: the unequal-length short-read case of S5.4 (a remark), the fluid-limit reading of G in S5.8 (a remark).
- **Mismatches with the conjectures**: each one has a minimal example below:
  1. P3. The lower side of the conjectured two-sided bound (`p_min K^2 / sigma_max^2`, no `c_A^2`) is false in general: 1189 of 200000
     random class matrices violate it, and the worst has `lambda_max` at 0.67 of the bound. It fails by a relative 3.4e-6 on one real gene.
     The theory says the same in S3.3. The upper side holds in every case.
  2. P4b. The cross-gene scaling "Delta(0) ~ K^4" is not a regression slope. Slope 2.06 (95% bootstrap 1.92 to 2.22), Spearman 0.77.
     The K^4/n_S^2 sandwich of S3.5 is valid, but its upper to lower ratio is at least 6.6e3 on every gene, median 5e12.
  3. P2 and P2b. The derivative form of the value of a long read overstates the exact expected one-read decrement when information is
     weak (in the worst case found, n_S = 10, the exact decrement is 5e-9 of the derivative form). Inside the regime
     "max sd_t/theta_t < 0.2" the exact decrement is within 4% of it. The Fisher risk with a flat prior over-states the exact Bayes
     preposterior variance at n_S below about 100 (ratio 0.80 at n_S = 10).
  4. P1. The Fisher form predicts the Monte Carlo error of the EM fit only in the same regime (mean ratio 1.001 over 278 cases).
     Outside it the ratio reaches 15.
  5. P3b. The two-sided bound needs `A U` of full column rank. With a rank-deficient short-read matrix the worst-direction variance is
     infinite while the positive-only K stays finite (54 rows).
- **Open points that the numbers raise**: K and the value ranking disagree on 11.4% of random gene pairs (S3.6
  run); the K-ranking and the Delta(0) ranking have Kendall tau 0.59 at equal depth and 0.37 when log depth has sd 3 (`c4_scaling.py`, not in the table).

## What was built

All code is in `tests/theory/`, independent of `theory/checks/` (no import, no copy). Python with numpy and scipy. Seeds are fixed in each script.

- `lib/genes.py`. Random genes: 2 to 12 isoforms, from a master exon chain with skipped exons, alternative first and last exons,
  retained introns and alternative splice sites. Real genes: GENCODE v50 (`data_manifest.tsv` row `gencode_v50_gtf`, md5 verified
  as `2d273848c6068682fabea72fae4896a9`, file not committed), protein-coding genes, isoforms of 250 to 15000 nt, stratified by isoform count
  (2, 3, 4, 5-6, 7-9, 10-12, 13-20), 42 genes per stratum, 294 in all (`results/theory_check/real_gene_sample.tsv`). Random set: 80 genes, seed 1.
- `lib/classes.py`. Class matrices from the exon structure. The choices (ours, written down because the model text came late):
  elementary segments between all exon boundaries; a read is observed as the ordered tuple of segments it touches;
  short reads are paired-end (r = 100, fragment length truncated normal, mean 250, sd 50) in the conjectures and single-end (r = 50, start uniform on
  `l - r + 1` positions) in the S1 to S4 tests, which follows the statements (M2); long reads are 3'-anchored with full-length
  fraction phi = 0.5 and uniform truncation of the 5' end (minimum covered length 200 nt); `phi` of the statements is the full-length fraction
  of the harness, and `phi(theta)` is the nucleotide fraction. All class probabilities are exact for the coarsened classes.
- `lib/fisher.py`, `lib/tmodel.py`, `lib/quantities.py`. Per-read Fisher information on the simplex in tangent coordinates, risk `tr(W J^-1)`,
  one-read decrement, singular values and K. In `tmodel.py` the Fisher information is built by complex-step differentiation of
  `theta -> (p^S, p^L)`, so S1.3 and S1.4 are tested against a computation that does not use the statements' formulas.
- `lib/mc.py`. Batched EM for the MLE and for the Dirichlet-MAP fit, with Monte Carlo standard errors.
- Scenarios. Abundance profiles: flat, skewed (geometric 0.5^rank, random order), near-zero (flat with one isoform at relative 1e-3). Depths: 10 to 1e5
  short reads (`c1`, `c2`) and up to 1e7 (`s3b`). Rank-deficient short-read matrices come from the single-end setting (54 of 1122 gene-profile rows).
- Tolerances were set before the runs: identity checks 1e-5 (closed form against score covariance), algebraic inequalities 1e-9
  relative, observed-information finite differences 1e-3, Monte Carlo agreement 3 standard errors, asymptotic regime flag `max_t sd_t/theta_t < 0.2`.
  No tolerance was changed to make a test pass. Three times a check failed because of the check itself, and the check was changed, not the tolerance:
  a finite-difference step that was too large near the simplex boundary (C1 identity, 1e-2 error), a finite-difference step that was too small
  for the second difference (S2.2 R'', error up to 32), and an absolute floor missing in a null-direction inequality (C3, rank-deficient rows).
  Complex-step differentiation replaced finite differences in `tmodel.py`.

## Reproduce

```
bash env/setup.sh                                  # about 90 s
cd tests/theory
python3 c1_fisher.py full                          # Monte Carlo, about 1 h on 2 threads, checkpointed
python3 c2_value.py; python3 c3_kbound.py          # a few minutes each
python3 s1_model.py; python3 s2_voi.py; python3 s2b_bayes.py; python3 s3_klink.py; python3 s3b_pairs.py; python3 s4_alloc.py; python3 s5_stopping.py; python3 c4_scaling.py
python3 make_results.py                            # rebuilds this file and results/theory_check/summary.tsv
python3 -m pytest -q                               # about 6 min, smaller subsets of the same checks
```
