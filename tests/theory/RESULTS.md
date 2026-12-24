# Numerical checks of the theory: results

Raw tables are in `results/theory_check/raw/` (not committed,
about 15 MB; rebuilt by the commands below). `results/theory_check/summary.tsv` holds the table below in machine form.
`tests/theory/make_results.py` builds both files from the raw tables and from seeded check functions, so each number here traces to code.

## Summary

- **Mismatches with the theory statements: none for any statement marked PROVED in `theory/STATUS.md`.** Every such statement has a numerical
  test in the table below and passes. The three REFUTED claims (S2.7, S3.8b, S4.7b) and the two refuted-by-example claims in S4.4 were
  reproduced with a counterexample. The OPEN statements S2.6, S2.8 and S4.5b show no violation, and this is not a verdict on any proof.
- **Update (2026-12-11).** `tests/theory/exact_examples.py` (output `results/theory_checks/exact_examples.tsv`): S2.8 REFUTED also for B = I (exact rational second difference -4.669383); S3.8b refuted again with a pair that meets the premise (equal n_S and I_L); S4.5b PROVED by a Subset Sum reduction for the scalar Fisher form (6,469 instances, 321,639 panels, 0 violations).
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

## Conjectures

| ID | Claim | Status | Cases | Worst case found | Command |
| --- | --- | --- | --- | --- | --- |
| P3 | Conjectured form of S3.3 lower side: p_min K^2/sigma_1^2 <= lambda_max (no c_A^2) | FAIL | 202022 | random class matrices: 1189 of 200000 violate it, worst lambda_max / bound = 0.67; GENCODE and random genes: 2 of 2022 violate it, by a relative amount of at most 3.36e-06 (gene ENSG00000162399.10) . the upper side of the conjectured formula holds. This agrees with the theory's remark in S3.3 | `python3 -c "import s3_klink as s; print(s.plan_lower_search())" (in tests/theory)` |
| P1 | Fisher form I = G' diag(p)^-1 G gives the variance of the fitted usage (tr J^-1) | PASS ONLY UNDER (max sd_t/theta_t < 0.2) | 630 | MLE in the regime: mean ratio MC/formula = 1.001, sd 0.059, range 0.80 to 1.21 over 278 cases; |z| > 3 in 2; MAP sandwich: mean 0.995, range 0.84 to 1.16 over 352; outside the regime (442 MLE cases): mean ratio 1.02, max 15.0 . regime flag fixed before the runs; outside it the formula under-states the error (small n, one isoform near zero) | `python3 tests/theory/c1_fisher.py full` |
| P1b | closed-form I equals the score covariance (finite differences) | PASS | 180 | max relative difference 6.67e-07 (tolerance 1e-05 fixed in advance; 30 genes x 3 profiles x 2 read types) | `python3 tests/theory/c1_fisher.py full` |
| P2 | Delta(n) = tr(W J^-1 I_L J^-1) = -dR/dn and the exact one-read decrement | PASS ONLY UNDER (max sd_t/theta_t < 0.2) | 67320 | derivative form vs finite difference of R: max rel dev 0.000166 (17 of 67320 above 1e-5, all in T >= 15 near-zero cases, roundoff); convexity sandwich failures: 0; exact expected posterior decrement / Delta: all <= 1, in the regime min 0.962, outside it min 5e-09 | `python3 tests/theory/c2_value.py` |
| P2b | Laplace/Fisher risk vs exact Bayes preposterior variance, two-isoform genes | PASS ONLY UNDER (n_S >= 1000) | 216 | exact/formula mean ratio by n_S (n_L = 0): 10: 0.802; 30: 0.928; 100: 0.975; 1000: 0.998 . the formula has a flat prior (Lam0 = 0), the exact posterior is bounded by it, so small n gives ratio < 1 | `python3 tests/theory/c2_value.py` |
| P3b | worst-direction variance between p_min K^2/sigma_max^2 and p_max K^2/sigma_max^2 (K on the tangent space) | PASS ONLY UNDER (A U has full column rank) | 2244 | default model (paired-end r=100): 1122 of 1122 hold; single-end r=50: 1068 of 1122 hold, the failures are exactly the 54 rank-deficient rows (variance infinite, K_pos finite) . tightness: p_max K^2/sigma_max^2 over the true variance has median 42, max 6.68e+05; the lower bound is below the truth by a median factor of 3.9e+04 | `python3 tests/theory/c3_kbound.py` |
| P4a | Delta(0) scales as 1/depth^2 | PASS ONLY UNDER (I_S has no near-zero eigenvalue) | 374 | slope of log Delta(0) vs log n_S between 1e5 and 1e6: median -2.0000; 1.9% of genes have slope above -1.9 (prior still dominates a weakly identified direction) | `python3 tests/theory/c4_scaling.py` |
| P4b | Delta(0) scales as K^4 (cross-gene) | FAIL (as a slope); holds only as a bound with large slack (S3.5) | 373 | log-log slope of Delta(0) on K at n_S = 1e4: 2.06 (95% bootstrap 1.92 to 2.22), Spearman 0.77 . other factors (long-read information, p_min, p_max, T) move Delta(0) as much as K does | `python3 tests/theory/c4_scaling.py` |
| P5 | water-filling rule | PASS | 300 | same checks as S4.1 | `python3 tests/theory/s4_alloc.py` |

## Statements of theory/statements.md (S1 to S4)

| ID | Claim | Status | Cases | Worst case found | Command |
| --- | --- | --- | --- | --- | --- |
| S1.1 | column sums of A and B equal 1 | PASS | 2244 | max |colsum-1| = 1.75e-13 | `python3 tests/theory/s1_model.py` |
| S1.2a | ker A contained in 1-perp | PASS | 108 | max |1'v| over null vectors = 5.61e-14 . 108 of 2244 rows have rank A < T (single-end r=50 short reads) | `python3 tests/theory/s1_model.py` |
| S1.2b | identifiable from short reads iff rank A = T | PASS | 2244 | mismatches = 0 | `python3 tests/theory/s1_model.py` |
| S1.2c | J PD iff ker(A U Mj) and ker(B U) intersect trivially | PASS | 5244 | mismatches = 0 . real and random genes: J always PD; 3000 synthetic matrices with deficient A and B, of which 202 are non-PD, all agree | `python3 tests/theory/s1_model.py` |
| S1.3 | I = E[score score'], observed information = h_c h_c' | PASS | 2244 | score: 5.76e-16; observed Hessian: 0.0002 (finite difference, truncation-limited) | `python3 tests/theory/s1_model.py` |
| S1.4 | I_S^theta = Mj' I_S^phi Mj; Mj = I for equal lengths | PASS | 2244 | info: 2.15e-10; Mj vs complex-step Jacobian: 1.28e-15; equal lengths: 1.78e-15 | `python3 tests/theory/s1_model.py` |
| S1.5 | splitting classes leaves I unchanged, K changes | PASS | 2244 | info change max = 2.06e-15; K changed in 99.6% of cases | `python3 tests/theory/s1_model.py` |
| S2.1 | exact one-read decrement formula and bounds Delta/(1+max q) <= Delta_1 <= Delta | PASS | 26928 | formula vs direct inversion: 3.43e-07; bound violations: 0 | `python3 tests/theory/s2_voi.py` |
| S2.2 | R nonincreasing, convex; R' = -Delta; R'' formula; strict convexity; n^2 Delta -> tr(W I_L^-1) | PASS | 26928 | R'' formula vs finite difference of Delta: 1.15e-05; limit (n=1e9) rel dev: 0.00012 over 1122 cases; R' vs finite difference of R: see P2 | `python3 tests/theory/s2_voi.py` |
| S2.3 | E tr(W (J0 + S_n)^-1) >= R(n) | PASS | 28368 | exact n=1: violations 0; exact n=2: violations 0 of 6888; Monte Carlo (n=5,20,100): 0 of 1440 below R(n) by more than 3 SE . median relative Jensen gap at n_S=100, n=1: 0.213; at n_S=10000: 0.000496 | `python3 tests/theory/s2_voi.py` |
| S2.4 | Bayes risk >= van Trees bound (Dirichlet alpha > 2) | PASS | 444 | min ratio B/bound = 1.06; cases below bound by more than 3 SE: 0 . T = 2 and 3 genes only (exact grid posterior) | `python3 tests/theory/s2b_bayes.py` |
| S2.5a | Bayes risk nonincreasing in n | PASS | 384 | largest paired difference B(n+1)-B(n) in SE units = -66.3 (all negative) | `python3 tests/theory/s2b_bayes.py` |
| S2.5b | Dirichlet closed form B(n) = B(0) a0/(a0+n) | PASS | 53 | exact enumeration worst rel err = 4.87e-15; Monte Carlo max |z| = 2.24 | `python3 tests/theory/s2b_bayes.py` |
| S2.6 | OPEN. N*B -> tr(W(omega I_S + (1-omega) I_L)^-1) | NO VIOLATION FOUND (trend only) | 128 | ratio N*MSE/limit, mean (min, max): N=100: 0.974 (0.71, 1.38); N=1000: 1.001 (0.92, 1.07); N=10000: 1.006 (0.94, 1.09); N=100000: 1.000 (0.92, 1.07) . T = 2 genes, fixed truth, posterior-mean estimator with Dirichlet(3,3) prior; no verdict on the proof | `python3 tests/theory/s2b_bayes.py` |
| S2.7 | REFUTED claim: pathwise diminishing returns of a rank-one update | REFUTATION CONFIRMED | 200000 | largest violation lhs-rhs = -61.5 (d=2) . example in tests/theory/test_s2_voi.py::test_s27_counterexample_exists_and_s28_no_violation | `python3 tests/theory/s2_voi.py` |
| S2.8 | REFUTED in general (S5 counterexample): n -> E tr(W (J0+S_n)^-1) is not always discretely convex, even with W = I (text: four stable digits 112.55, 80.49, 39.44, second difference about -9.00); OPEN for B = I | REFUTATION CONFIRMED (B = I: no violation found) | 56002 | the theory's instance with the full-precision inputs of stopping_examples.tsv (T = 4, C = 3 classes, J0 eigenvalues 0.011, 0.0483, 1.45, condition 132): E R(0), E R(1), E R(2) = 112.554464, 80.498256, 39.445482, second difference -8.996565 (their file: 112.554464, 80.49825588, 39.44548248, -8.996565309); tangent basis = left singular vectors of the centring matrix. Random search, exact enumeration n <= 2, W = I: first_run: diag J0, dense B, C>=T: 5 of 6000; full J0, dense B, C>=T: 1 of 6000; full J0, dense B, C<T: 0 of 6000; full J0 ill-conditioned, sparse B, C<T: 1 of 6000; diag J0 ill-conditioned, sparse B, C<T: 6 of 6000; B = I (open case), full J0 ill-conditioned: 0 of 6000. Extra B = I search with W = I, T = 2..5, 20000 instances: 0 violations . round 3: with full-precision inputs the file's numbers are reproduced to the printed digits (round 2 used 6-decimal inputs, which move the fifth digit because J0 is ill-conditioned). Why the first run missed it (0 of 300 cases): violations are rare, about 0.08% in the first-run family (diagonal J0, dense B, C >= T), so 300 cases had a 78% chance of seeing none | `python3 tests/theory/s5_stopping.py; python3 tests/theory/s5_round3.py` |
| S3.0 | phi_min min r_s <= p_min <= p_max <= phi_max max r_s | PASS | 2244 | violations = 0 | `python3 tests/theory/s3_klink.py` |
| S3.1 | Loewner sandwich G/p_max <= I_S <= G/p_min; risk sandwich | PASS | 4380 | violations = 0 | `python3 tests/theory/s3_klink.py` |
| S3.2 | sigma_T <= sigma_min(AU) <= min(sigma_{T-1}, c_A sigma_T); sigma_1 <= sqrt(max r_s) | PASS | 4044 | violations = 0 . S3.2 needs full rank and sigma_T^2 S < T: 2022 of 2244 rows satisfy it | `python3 tests/theory/s3_klink.py` |
| S3.3 | (p_min/c_A^2) K^2/(sigma_1^2 n_S) <= lambda_max <= p_max K^2/(sigma_1^2 n_S) | PASS | 2022 | upper violations = 0; lower (with c_A^2) violations = 0 | `python3 tests/theory/s3_klink.py` |
| S3.4 | rank A < T: lambda_max(J^-1) = 1/lambda0, Delta(0) >= lmin(W) v'I_L v / lambda0^2, K finite | PASS | 109 | genes: lambda_max violations = 0, Delta bound violations = 0 over 108 rank-deficient rows; toy gene 'combo' rebuilt: rank 3, K = 6.64, Delta(0) at n_S = 1e2, 1e4, 1e6: 2.3644, 2.3634, 2.3634 . our K for 'combo' is not the statement's 8.19 because K depends on the region definition (S1.5); exon lengths of A to D are our assumption. In real rank-deficient genes Delta(0) still falls with n_S in the identified directions (median Delta(1e5)/Delta(10) = 0.35) | `python3 tests/theory/s3_klink.py; python3 tests/theory/s3b_pairs.py` |
| S3.5 | L K^4/n_S^2 <= Delta(0) <= U K^4/n_S^2 (and the prior versions) | PASS (bounds valid, extremely loose) | 2022 | violations = 0; slack Q = U/L: median 5.02e+12, min 6.61e+03, max 3.31e+41 . the K^4/n_S^2 sandwich has a ratio U/L of at least 6.61e+03 on every gene tested, so it cannot rank genes by itself | `python3 tests/theory/s3_klink.py` |
| S3.6 | pair rules (a), (b), (c) | PASS | 59855 | antecedent met: (a) 3328, (b) 161, (c) 364; violations: 0, 0, 0 . at equal depth the K and Delta(0) rankings disagree on 11.4% of random gene pairs (n_S random in 1e2..1e7, so depth also differs) | `python3 tests/theory/s3b_pairs.py` |
| S3.7a | n_S x10 gives Delta ratio exactly 100 (no prior) | PASS | 55 | max rel dev from 100 = 2.22e-14 | `python3 tests/theory/s3b_pairs.py` |
| S3.7b | exists K_1 > K_2, equal n_S, Delta_1 < Delta_2 (truncation family) | CONFIRMED (own toy genes) | 360000 | 139428 of 360000 (alt5, alt3) toy pairs with K1 > K2 and Delta1 < Delta2; the first has K = 2.86 vs 2.39, Delta = 1.8e-06 vs 7.28e-06 . own toy genes (2 isoforms, 5% full-length reads, lambda0 = 1, n_S = 1000), not the theory's numbers (K 21.84 vs 9.02) | `python3 tests/theory/s3b_pairs.py` |
| S3.8a | scalar model: rankings agree iff (K1-K2)(K1^2/n1 - K2^2/n2) > 0 | PASS | 200000 | mismatches = 0 | `python3 tests/theory/s3b_pairs.py` |
| S3.8b | REFUTED claim: equal depth and equal per-read long-read information implies agreement | REFUTATION CONFIRMED | 1 | 1 toy pairs with K1 > K2, Delta1 < Delta2 and long-read information b within 1%: b = 2.053 vs 2.044, K = 1.510 vs 1.468 | `python3 tests/theory/s3b_pairs.py` |
| S4.1 | KKT / water-filling, scalar closed form | PASS | 330 | scalar: closed form not worse than SLSQP by more than 5.17e-16, KKT residual 7.63e-16; matrix risks (real genes): KKT point not worse than SLSQP by more than 2.95e-14 | `python3 tests/theory/s4_alloc.py` |
| S4.2a | unit costs: one-at-a-time greedy is optimal | PASS | 400 | violations = 0 (brute force over all allocations, G = 2..4, N <= 9) | `python3 tests/theory/s4_alloc.py` |
| S4.2b | rounding down costs at most sum Delta_g(floor n_g*) | PASS | 400 | violations = 0 | `python3 tests/theory/s4_alloc.py` |
| S4.3 | max_S G(S) = max_C KP(C); G(S) >= sum h_g(B/C) when W(S) <= C | PASS | 150 | max_S G vs max_C KP worst rel gap = 0; lower-bound violations = 0 . brute force, G <= 8 | `python3 tests/theory/s4_alloc.py` |
| S4.4a | G is not monotone: G({1,2}) = 1.6667 > G({0,1,2}) = 0.1883 | PASS | 1 | recomputed G({1,2}) = 1.6667, G({0,1,2}) = 0.1883 | `python3 tests/theory/s4_alloc.py` |
| S4.4b,c | G neither submodular nor supermodular | CONFIRMED | 20000 | violating instances: non-submodular 5036, non-supermodular 14964, non-monotone 6764 . random scalar-family instances, G = 3..6 | `python3 tests/theory/s4_alloc.py` |
| S4.5a | Subset Sum reduction to two-piece linear convex risks | PASS | 300 | mismatches between 'max G >= gamma' and 'subset sums to tau' = 0 . reduction as stated in the manuscript; checks the reduction only, not NP-hardness | `python3 tests/theory/s4_alloc.py` |
| S4.5b | OPEN. complexity of the Fisher-form family | NO VERDICT (exploration only) | 300 | on random scalar Fisher instances (G = 3..8) forward greedy reached the exact optimum in 298, worst ratio 0.846; best threshold set over a capacity grid reached it in 300, worst ratio 1.000 . small instances say nothing about complexity | `python3 tests/theory/s4_alloc.py` |
| S4.6 | (1-eps)/(1+delta) scheme, 1/(2(1+delta)) ratio rule, pseudo-polynomial DP | PASS | 120 | worst ratio exact per-capacity 0.9175 (bound 0.80); worst ratio rule 0.9175 (bound 0.40); DP mismatches 0; delta = 0.25 | `python3 tests/theory/s4_alloc.py` |
| S4.7a | fixed C: LP relaxation solved by threshold on h_g(B/C)/w_g | PASS | 400 | mismatches against scipy linprog = 0 | `python3 tests/theory/s4_alloc.py` |
| S4.7b | REFUTED claim: exact optimum is a threshold set of h_g(mu*)/w_g | REFUTATION CONFIRMED | 400 | 1 of 400 random instances have an optimum that is not a threshold set (rare) | `python3 tests/theory/s4_alloc.py` |
| S4.8 | forward greedy has no constant factor | PASS | 4 | m=4: greedy 3.600 vs optimum 3.636; m=8: greedy 5.199 vs optimum 7.273; m=16: greedy 6.944 vs optimum 14.545; m=32: greedy 8.476 vs optimum 29.091 . matches the numbers in statements.md to 3 decimals | `python3 tests/theory/s4_alloc.py` |
| S5.1 | 1/R concave: R R'' >= 2 R'^2; (a) R(n) >= R(0)^2/(R(0)+n Delta(0)); (b) 1/Delta(n2) - 1/Delta(n1) >= 2(n2-n1)/R(n1). Scalar family (text of round 3): equality in R R'' = 2 R'^2, (1/Delta)' = 2/R and (a); (b) strict for n2 > n1 | PASS (round 3 text agrees) | 7750 | inequality violations: concavity 0, (a) 0, (b) 0, GENCODE/random genes 0 of 250. Scalar family, 4000 random cases: concavity and (a) are equalities (worst relative deviation 4.12e-16, 5.78e-16); the differential form d(1/Delta)/dn = 2/R is an equality (deviation 4.99e-07 by finite differences); (b) is strict in 4000 of 4000 cases with n2 > 1.5 n1 (smallest relative gap 2.48e-10) and, in exact rational arithmetic, gap = b (n2-n1)^2/v > 0 in 500 of 500 cases (own algebra); example v=a=b=1, n1=0, n2=1: 3 against 2 . round 2 flagged the old text ('equality throughout'); the corrected text matches the numbers. For n2 close to n1 the float gap is below roundoff, which is why the strictness test is exact there | `python3 tests/theory/s5_stopping.py; python3 tests/theory/s5_round3.py` |
| S5.2 | oracle stopping point: F convex, Delta(n*) = lambda c, batch rule optimal on the grid, scalar formula, multi-gene = S4.1 | PASS | 700 | violations: argmin 0, lambda c n* <= R(0)-R(n*) 0, n* nonincreasing in lambda c 0, batch rule 0, scalar closed form 0, multi-gene vs water-filling 0 | `python3 tests/theory/s5_stopping.py` |
| S5.3a | fixed panel: run stops when the share-weighted mean of Delta_g equals lambda c | PASS | 300 | violations = 0 . scalar Fisher family, G = 2..7 | `python3 tests/theory/s5_stopping.py` |
| S5.3b | F_S(N*) >= sum F_g(n_g*), equality iff n_g*/w_g constant; else under- and over-sequenced genes | PASS | 300 | violations = 0; equality case violations 0, flag violations 0, strict inequality seen in 46 unequal-weight cases . scalar Fisher family, G = 2..7 | `python3 tests/theory/s5_stopping.py` |
| S5.3d | nested panels reach n_g* with sum n_g* reads | PASS | 300 | violations = 0 . scalar Fisher family, G = 2..7 | `python3 tests/theory/s5_stopping.py` |
| S5.3e | best next-batch panel = max_C KP(C) with incremental gains | PASS | 300 | violations = 0 . scalar Fisher family, G = 2..7; brute force over all subsets | `python3 tests/theory/s5_stopping.py` |
| S5.3c | price of capture sqrt(W sum u/w)/sum sqrt(u) >= 1, equality iff w ~ sqrt(u); published factors | PASS | 300 | formula vs numerical minimisation: 0 deviations above 0.2%; equality at w = sqrt(u): 0 violations; 10 equal genes with weights geometric from 1 to s: s=10 gives 1.2924, s=100 gives 2.4818 (the 1.29x and 2.48x of the theory) . weight spread taken as geometric (an arithmetic spread gives 1.269 and 2.508) | `python3 tests/theory/s5_stopping.py` |
| S5.3f | remark after S5.3 (open question, number and schedule of redesigns with a fixed cost per panel); no longer a statement | NOT TESTABLE (remark) | 0 | - | `-` |
| S5.4a | Loewner sandwich of the Fisher information under a plug-in estimate | PASS | 282 | violations = 0; smallest eigenvalue slack / lambda_max(I) = 4.36e-06 | `python3 tests/theory/s5_stopping.py` |
| S5.4b | regret <= (1-a) R(n^) + (b-1) R(n*) | PASS | 400 | violations = 0; closest approach (regret - bound)/F(n*) = -0.00325 | `python3 tests/theory/s5_stopping.py` |
| S5.4c | sequential batch rule: use estimate k if n^ <= n*, else k-1 | PASS | 900 | violations = 0 of 900 simulated runs (6 genes of the check model, 150 runs each, 2000 short reads, batches of 50 long reads, MAP-EM estimates); closest approach -0.000169 | `python3 tests/theory/s5_stopping.py` |
| S5.4d | Loewner factors give relative regret <= 2 eps/(1-eps) | PASS | 400 | violations: relative to F(n*) 0, relative to R(n*) 0; closest approach (regret/base - bound): -0.0409 and -0.0409 . the statement does not name the base of 'relative'; both bases hold | `python3 tests/theory/s5_stopping.py` |
| S5.4e | per type: P(max_c |p~_c/p_c - 1| <= eps) >= 1 - delta, eps = sqrt(3 log(2C/delta)/(N p_min)) <= 1; whole run: eps = max over short and long with 4 C K/delta; each read type linear in the loss coordinates (long reads; short reads with equal effective lengths) | PASS | 127242 | exact binomial tails for the worst class: 3242 (C, delta, p, N) cases with eps <= 1, tail <= delta/C in all but 0, largest tail / allowed 0.066. Multinomial draws on 40 (gene, read type) pairs (long reads, and single-end short reads whose class frequencies are linear in theta), delta = 0.1, 3000 draws each: largest miss rate 0.0003. Whole run (K = 5 decisions, short reads once, long reads cumulative k m), 20 genes, 200 runs each: largest miss rate 0.0000 (allowed 0.1). Information with empirical frequencies stays within Loewner factors [1/(1+eps), 1/(1-eps)] in 12000 of 12000 draws . the bound is very conservative (miss rates far below delta). The unequal-length short-read case is a remark in the statement and is not tested. With the paired-end Gaussian fragment lengths, p_min of the short classes is 1e-17 and the bound is void; single-end classes were used | `python3 tests/theory/s5_round3.py` |
| S5.5 | second-order regret at the planned stopping point; scalar interval for Delta^/Delta | PASS | 2600 | violations: first bound 0, eta^2/2 bound 0, scalar interval 0 | `python3 tests/theory/s5_stopping.py` |
| S5.6 | the exact one-read rule stops at n_1 <= n*, regret <= q^2 R(n_1)/2; B = I gives q_t = (sd_t/theta_t)^2 | PASS | 350 | order violations 0, regret violations 0 over 150 gene-depth cases (n_1 found by root-finding on the continuous curve); B = I identity: max relative error 5.97e-16 . an early version of the test used a grid for n_1 and falsely flagged 30 cases; the grid step was the cause | `python3 tests/theory/s5_stopping.py` |
| S5.7a | Dirichlet, full length: the myopic Bayes rule continues while rho/(alpha0+m) >= lambda c | PASS | 12 | exact enumeration of E rho after m = 1, 2, 3 reads: worst relative error 3.77e-15 | `python3 tests/theory/s5_stopping.py` |
| S5.7b | monotone case (closed stop set): the one-step rule is optimal (proof only in the table) | NO VIOLATION FOUND | 11 | 11 DP cases whose stop set is closed: one-step cost differs from the optimum in 0 . the closedness check is along reachable states; this is a check on examples, not a test of the proof | `python3 tests/theory/s5_stopping.py` |
| S5.7c | stop set not closed: Dirichlet (10,1) -> (10,2); working-model instance | PASS | 4001 | Dirichlet one-read values 0.00114784 (10,1) and 0.00164366 (10,2) (theory file: 0.00114784, 0.00164366); working model: Delta_1 rises after some observed read in 296 of 4000 random instances (own search, W = I) | `python3 tests/theory/s5_stopping.py` |
| S5.7d | REFUTED: the one-step Bayes rule is optimal | REFUTATION CONFIRMED | 39 | exact DP reproduces the 7 published (optimal, one-step, best fixed n) triples to a relative 3.55e-06 (rounding of the published digits); in a scan of 32 cases the one-step cost is strictly above the optimum in 14 . example: alpha (10,1), lambda c = 1e-4, horizon 300: optimal 0.00633469, one-step 0.00633634, best fixed 0.006685 | `python3 tests/theory/s5_stopping.py` |
| S5.7e | OPEN: bound on the loss of the one-step rule | NO VERDICT (exploration only) | 32 | largest relative loss of the one-step rule in the scan: 0.132% at alpha (10, 1), lambda c 0.0003, horizon 120 . Dirichlet, full-length reads, W = I, m = 1 | `python3 tests/theory/s5_stopping.py` |
| S5.8a,b | adaptive sampling: accept iff v/t >= r*, r* the root of the rate equation, monotone in v_g | PASS | 300 | violations: optimal rate = root 0, threshold structure 0, monotonicity 0 (brute force over all accept sets, G = 2..9) | `python3 tests/theory/s5_stopping.py` |
| S5.8c | r*(t) nonincreasing on [0,Tmax]: G(T) = int_0^T (r* - lambda') dt is maximised at T* = inf{t : r*(t) < lambda'} | PASS | 5300 | 5000 random nonincreasing step functions (1 to 8 steps, 1269 with an exact tie r* = lambda', 2370 with T* = 0 or Tmax); G is piecewise linear, so its maximum is taken exactly over the breakpoints: violations 0, largest G(best) - G(T*) = 0. r*(t) from the rate equation with values falling as v/(1+kt)^2, 300 cases on a grid of 801 times: r* nonincreasing in all but 0, stopping rule optimal in all but 0. Delimiting check, not a test of the statement: with non-monotone r* the rule is not optimal in 162 of about 490 random cases . the fluid-limit reading of G is a remark in the text and was not tested | `python3 tests/theory/s5_round3.py` |

## Notes and limits

- The gene sets are single-gene. Cross-gene statements (S3.6, S3.8, S4) use the scalar family or pairs of the real genes; there is no
  capture-panel simulation here. That belongs to the simulation.
- `K` in the S3 tests is the K of our region-like class matrix (S1.5 says K depends on the region definition). The cross-check of K with
  miniQuant's own code is for the rankings.
- S2.4, S2.5a and S2.6 use exact grid posteriors, so they cover T = 2 and T = 3 genes only.
- S2.3 by Monte Carlo is weak at n_S = 1e4: the Jensen gap is about 5e-4 of the risk, and the Monte Carlo noise is of the same order.
  The exact enumeration (n = 1 and 2) is the strong test.
- S4.5a checks the reduction on 300 small Subset Sum instances. It does not check NP-hardness, and it does not check the Subset Sum reference.
- S4.6 was run with delta = 0.25 and exact per-capacity knapsacks, plus the ratio rule. A knapsack FPTAS was not run.
- The toy genes of S3.7b are ours (2 isoforms, 5% full-length reads, lambda0 = 1, n_S = 1000). Their K values differ from the statement's 21.84 and 9.02,
  because the exon lengths were not in `statements.md`. The existence claim is confirmed, the numbers are not reproduced.
- `c4_scaling.py` prints the Kendall tau values for the K ranking against the Delta(0) ranking when log depth has sd 0 to 3. They are not in the table.
