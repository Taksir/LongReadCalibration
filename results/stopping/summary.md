# Stopping-rule replay on the simulation (summary)

Status: 2026-12-10. Every number below names the file it comes from. Settings and seeds are in `sim/stopping_config.json` and `sim/stopping_lambda.json`. Both were committed before the first replicate ran. Code: `src/voilr/stopping.py`, `sim/run_stopping.py`, `sim/analyze_stopping.py`, `sim/make_stopping_tables.py`, `sim/fig_stopping.py`. Tests: `tests/voilr/test_stopping.py` (5 pass). Full tables: `results/stopping/summary_tables.md`. Figure: `results/stopping/figures/regret.png`.

## Short answer

On a fixed panel the batch rule and the planned stop lose 0.03% to 0.4% of the Fisher-form loss once the oracle stop is at least 20 reads per panel gene, and they stop at a median of 0.97 to 1.11 times the oracle stop (`regret_by_rule.tsv`, panels of 200 and 500 genes). Below that, the pilot batch is the limit: when the oracle stop lies under the pilot (10 reads per panel gene), every rule stops at the pilot and loses 5% to 47% (`regret_by_rule.tsv`, target 5). The second-order bound of S5.5 held in all 450 replicate-by-setting cases, and its median ratio of regret to bound was 0.21 to 0.50. The first-order bound of S5.4(c) held in all 450 cases too, but it is too loose to inform (`bound_check.tsv`). Two results go against the theory's reading. The exact one-read-value rule of S5.6 does not improve the realised loss and is worse than the Fisher rule where the oracle stop is small (`regret_by_rule.tsv`, rule `derivative_hybrid`). A best fixed depth chosen on other replicates matches the adaptive rules when the oracle stop is large, so adaptivity pays only at small oracle stops, and only on the Fisher loss.

## What was replayed

| Item | Choice | File |
| --- | --- | --- |
| Setting | Main simulation run (2,162 genes, K562 Rep3 plug-in truth, same short reads and seeds as replicate r of the main run). 30 replicates | `sim/stopping_config.json` |
| Panel | VoI capacity-grid panel (`voi_capacity`), designed at the reference budget of 108,100 reads from the replicate's short reads. Sizes 50, 200 (primary) and 500 | `sim/stopping_config.json` |
| Reads | On-target reads only. Each read picks a panel gene with probability proportional to the true weight, then a class from the gene's truncation-aware class distribution. A gene's reads are a prefix of one stream, so batches are nested. Off-target reads are not simulated and cost nothing | `sim/run_stopping.py` |
| Batches | Pilot of 10 reads per panel gene on average, then each batch is 1.25 times the previous total, 23 decision points, the last at about 1,355 reads per panel gene (`stopping_config.json` allows 1,500) | `sim/stopping_config.json` |
| Estimate | After every batch, joint MAP of every panel gene from all reads so far (same estimator as the simulation). The plug-in risk curve is the Fisher form at that estimate with the observed short-read depth. Shares are the realised read shares | `sim/run_stopping.py` |
| Price | lambda*c, the price of one on-target read in units of squared usage error summed over panel genes. Five levels per panel size, set so that the Fisher oracle stop on the true curves of the oracle panel is 5, 20, 60, 200 and 600 reads per panel gene. The levels come from the true design only, not from any replicate | `sim/stopping_lambda.json` |
| Loss | Fisher loss F(N) = sum over panel genes of R_g(N s_g) at the true usage, plus lambda*c*N (the object of S5.2 to S5.6). Realised loss: squared usage error of the MAP estimate summed over panel genes, plus lambda*c*N | `sim/analyze_stopping.py` |

The target names a nominal cost level. The panel of a replicate differs from the oracle panel, so the realised oracle stop N* differs. Mean N* over replicates is 0.2 to 0.94 times the nominal value (`calibration.tsv`, Table S1). All regrets below use the replicate's own N*.

## Rules and comparators

| Name in files | Rule | Theory |
| --- | --- | --- |
| `batch_fisher` | After batch j, stop if the plug-in risk falls by less than lambda*c times the size of the next batch: R^(N_j) - R^(N_{j+1}) < lambda*c (N_{j+1} - N_j) | S5.2(b), S5.3, S5.4(c) |
| `derivative_fisher` | Stop when the share-weighted plug-in marginal value sum_g s_g Delta_g(n_g) falls below lambda*c | S5.3(a) |
| `derivative_hybrid` | Same, with the exact one-read value of S2.1 in genes where max sd/theta exceeds 0.2 at the current information, derivative elsewhere | S5.6 |
| `plan_from_pilot` | Solve sum_g s_g Delta_g(N s_g) = lambda*c once from the pilot estimate and run to that N (never below the pilot) | S5.5 |
| `pilot_only`, `run_to_end` | Stop at the pilot, or at 1,500 reads per gene | reference |
| `fixed_best_loo` | One fixed depth for all replicates, chosen on the realised loss of the other 29 replicates | reference |
| `fixed_best_insample` | Same, chosen on all 30 replicates (optimistic) | reference |
| `fisher_oracle_stop` | N* of the true curves, continuous | S5.2, S5.3(a) |
| `fisher_oracle_grid` | Best point of the batch grid on the true Fisher loss | grid floor |
| `hindsight_best_grid` | Best point of the grid on the replicate's realised loss (not achievable) | reference |

## Regret against the oracle stop

Relative Fisher regret is (F(N^) - F(N*)) / F(N*). Mean over 30 replicates with 95% interval. Source: `results/stopping/regret_by_rule.tsv`, Table S2 in `summary_tables.md`. The pilot has 2,000 reads for 200 genes.

Panel of 200 genes:

| target | oracle on the grid (floor) | batch rule | derivative rule | exact one-read rule | planned from pilot | best fixed depth |
|---|---|---|---|---|---|---|
| 5 | 15.42% | 15.42% (14.41, 16.44) | 15.42% | 15.42% | 15.42% | 15.42% |
| 20 | 0.06% | 0.17% (0.06, 0.29) | 0.94% (0.63, 1.25) | 1.10% (0.78, 1.41) | 0.21% (0.12, 0.30) | 9.56% (8.13, 10.99) |
| 60 | 0.08% | 0.34% (0.15, 0.54) | 1.01% (0.80, 1.22) | 0.18% (0.05, 0.31) | 0.12% (0.06, 0.19) | 1.21% (1.01, 1.42) |
| 200 | 0.17% | 0.18% (0.11, 0.25) | 1.06% (0.62, 1.50) | 0.21% (0.12, 0.29) | 0.14% (0.07, 0.20) | 0.21% (0.12, 0.29) |
| 600 | 0.20% | 0.20% (0.12, 0.28) | 0.94% (0.52, 1.37) | 0.42% (0.15, 0.69) | 0.17% (0.09, 0.25) | 0.23% (0.13, 0.33) |

Findings:

- The batch rule and the planned stop lose 0.1% to 0.4% of the Fisher loss at targets from 20 to 600 for 200 genes. For 500 genes the values are 0.03% to 0.36% (Table S2-500). For 50 genes they are 0.5% to 2.2% for the batch rule and 0.8% to 1.8% for the planned stop (Table S2-50). The floor from the grid and the pilot is 0.08% to 1.04% there, so part of the loss is estimation error: the pilot has 10 reads per gene.
- At large targets the batch rule's regret equals the regret of the oracle restricted to the batch grid (0.18% against 0.17% at target 200, 200 genes). The geometric grid with factor 1.25 sets this floor, not the estimation error. The planned stop is not tied to the grid and goes below it.
- The derivative rule stops 11% to 24% late (median N / N* of 1.11 to 1.24 at 200 genes, targets 20 to 600) and loses about 1% at every target. It compares the marginal value at a grid point with the price. The batch rule compares the value of the whole next step, so it lands between two grid points.
- When the oracle stop is under the pilot (target 5, and 83% of replicates at target 20 for 50 genes), every rule stops at the pilot. The regret is then the cost of the pilot, 15.4% (200 genes), 46.5% (50 genes) and 5.1% (500 genes). The pilot is a design choice, and S5.4(e) already says it adds at most lambda*c times the batch size.
- Stopping at the pilot or running to the largest depth is worse than any rule at targets from 20 up. For 200 genes the pilot loses 2.3%, 49.6%, 248% and 821% at targets 20, 60, 200 and 600, and the largest depth loses 2,812%, 1,038%, 275% and 46% (Table S2-200).

Realised loss (squared usage error from the estimator, one data set per replicate) gives a weaker, noisier picture. The batch rule's realised loss is within 2 points of the realised loss at the oracle stop in every cell with target 60 or more, and every 95% interval contains zero (Table S2). At target 20 the realised loss at the Fisher stop is above the realised optimum: mean hindsight-best stop is 5,055 reads against a Fisher N* of 2,988 (200 genes, `regret_by_rule.tsv`). This agrees with the simulation model check, where the Fisher form understates the gain of reads in genes outside the regime (`results/sim/model_check_summary.tsv`).

## Exact one-read value (S5.6)

The exact value of the first read stops earlier, as S5.6 predicts (median N / N* of 0.79 at 200 genes, target 20; 0.86 at 500 genes, `regret_by_rule.tsv`). In this replay it does not lower the realised loss. At target 20 it is worse than the oracle stop by 9.0% (5.8, 12.2) for 200 genes and 6.2% for 500 genes, and at target 60 for 50 genes by 19.1% (`regret_by_rule.tsv`, `real_rel_vs_oracle_mean`). The Fisher regret of the same rule at 200 genes is 0.2% to 1.1%. It is lower than the batch rule's only at target 60 (0.18% against 0.34%) and higher at targets 20 (1.10% against 0.17%), 200 and 600. A likely reason, not tested here, is that realised reads are worth more than the Fisher form says in low-depth genes, and the exact one-read value is smaller still, so the rule stops too early.

The regime condition of S5.6 is almost never met in this panel. At the stop, 89% to 100% of panel genes have max sd/theta above 0.2 and use the exact value (`regret_by_rule.tsv`, column `frac_exact_value_genes`, rule `derivative_hybrid`). Panel genes are the low-depth genes, so the setting is the low-depth regime of the theory throughout. The Fisher-form bounds are formally void there, and the next section shows what they do.

## Regret bounds

Source: `results/stopping/bound_check.tsv`, Table S3. Fisher regret in absolute units against the bound at the true curves.

- S5.5 (second order, planned stop): regret did not exceed R(min(N^, N*)) e^2 / (2 lambda c Delta(N^)) in any of 450 replicate-by-setting cases (30 replicates, 15 settings). The median regret over bound is 0.21 to 0.50. The same holds for the looser form with eta^2/2 (`frac_holds_eta_form`). The median eta at the planned point is 0.03 to 0.34, and the maximum is 2.43 (50 genes, target 5), where the relative form of the bound is not valid for eta above sqrt 2 but the absolute form still holds. This is the clearest support for the second-order result: the bound is within a factor 2 to 5 of the realised regret.
- S5.4(c) (first order, batch rule, sandwich constants a and b measured from the plug-in curves at the decision points, against the grid oracle): the regret was below the bound in every case where the theorem applies. The bound is not informative. The mean bound ranges from 0.045 to 459 (absolute units) while the mean regret is at most 0.038, and the median regret over bound is at most 0.0025. The sandwich constants are set by the worst class ratio over the decision set, which at low depth is far from 1. All 30 replicates were covered in every setting (`n_cover`).
- S5.6 has no bound check here. The bound is for one gene, and the replay uses a run-level objective.

## Best fixed depth

A fixed depth for all replicates is a strong comparator in this setting. The replicates share one universe and one truth, so N* varies by about 5% (500 genes) to 40% (50 genes) around its mean (`calibration.tsv`, min and max). A fixed depth chosen on other replicates reaches the adaptive rules' Fisher regret at targets of 200 and 600 (0.21% and 0.23% against 0.18% and 0.20% at 200 genes). At target 20 and 60 it loses 9.6% and 1.2% of the Fisher loss for 200 genes, 21.3% and 8.3% for 50 genes, and 5.8% and 0.9% for 500 genes, against at most 2.2% for the batch rule (Table S2).

On the realised loss the order reverses at target 20. The fixed depth chosen on realised losses is 5.3% (2.2, 8.5) below the realised loss at the Fisher oracle stop for 200 genes, against 1.3% (0.4, 2.2) below for the batch rule. The fixed depth knows the realised optimum from other replicates, which is later than the Fisher stop. A real run has no other replicates of the same panel. Table S4 (`fixed_depth.tsv`) lists the fixed depths.

## Observation on the theory (no change made to `theory/`)

S5.1 (1/R concave) is stated for one gene. The run objective is R_S(N) = sum_g R_g(N s_g), and S5.5 is applied to it here. The inequality R R'' >= 2 R'^2 carries over to the share-weighted sum. Proof: R_S'' = sum s_g^2 R_g'' >= 2 sum (s_g R_g')^2 / R_g by S5.1 for each gene, and (sum s_g R_g')^2 <= sum R_g times sum (s_g R_g')^2 / R_g by Cauchy-Schwarz. So R_S R_S'' >= 2 R_S'^2. A numerical check on 200 random instances passes (`tests/voilr/test_stopping.py`, `test_run_level_one_over_R_is_concave`). This could be added as a corollary to S5.3 or S5.5, because the run-level use of S5.5 depends on it.

## Limits

- The replay is a simulation from the same class model that the estimator uses. It says nothing about mapping error, unannotated isoforms or probe failure.
- Only on-target reads are replayed. Off-target reads and the cost of capture are outside the loss. The panel is fixed. Redesigns between batches (S5.3(d), S5.3(e)) are not replayed.
- The price lambda*c is known and fixed. Nothing here tests a wrong price.
- The five cost levels were chosen from the true design and are nominal. The realised oracle stop differs by replicate (Table S1). Cost levels with N* under the pilot show only the cost of the pilot, not the quality of a rule.
- The batch grid has factor 1.25 and 23 to 24 points. A finer grid would lower the floor of 0.03% to 1.04% at targets of 20 and above (`fisher_oracle_grid` rows) and would raise the number of EM fits.
- Realised losses are single-realisation squared errors over panel genes. The intervals use 30 replicates, with one universe and one truth. They do not cover the choice of truth.
- The fixed-depth comparator uses other replicates of the same simulated universe. It is not available in a real run.
- The Fisher loss and the realised loss disagree at low oracle stops. The Fisher regret is the quantity of the theory. The realised loss is closer to the aim of the experiment. The paper should report both.

## Numbers to quote

By panel size, targets 20 to 600 (`regret_by_rule.tsv`):

| rule | 50 genes | 200 genes | 500 genes |
|---|---|---|---|
| batch rule, Fisher regret | 0.51% to 2.15% | 0.17% to 0.34% | 0.03% to 0.36% |
| planned from pilot, Fisher regret | 0.84% to 1.81% | 0.12% to 0.21% | 0.03% to 0.04% |
| derivative rule, Fisher regret | 1.36% to 2.81% | 0.94% to 1.06% | 0.31% to 0.95% |
| derivative rule, median N / N* | 1.17 to 1.47 | 1.11 to 1.24 | 1.04 to 1.12 |
| batch rule, median N / N* | 1.01 to 1.37 | 1.00 to 1.05 | 1.03 to 1.11 |

The price levels are nominal. Realised mean N* divided by the nominal value (`calibration.tsv`, `N_star_mean` over `N_star_calibration`), for nominal 5, 20, 60, 200 and 600 reads per panel gene: 50 genes 0.20, 0.41, 0.58, 0.67, 0.70; 200 genes 0.56, 0.75, 0.82, 0.86, 0.87; 500 genes 0.94, 0.90, 0.89, 0.89, 0.88. The realised oracle stop differs from the nominal one because the replicate's own panel, chosen from its short reads, differs from the oracle panel used for the calibration.

## Files

`sim/stopping_config.json`, `sim/stopping_lambda.json`, `sim/stopping_calibrate.py`, `sim/run_stopping.py`, `sim/analyze_stopping.py`, `sim/make_stopping_tables.py`, `sim/fig_stopping.py`, `src/voilr/stopping.py`, `tests/voilr/test_stopping.py`. Results in `results/stopping/`: `regret_by_rule.tsv`, `bound_check.tsv`, `fixed_depth.tsv`, `calibration.tsv`, `run_info.json`, `summary_tables.md`, `figures/regret.png`. Raw replicate shards (30 files) stay in the work directory. Rerun: `python3 sim/stopping_calibrate.py`, `python3 sim/run_stopping.py`, then the analysis scripts. The replay took about 46 seconds per replicate on one core (`run_info.json`).
