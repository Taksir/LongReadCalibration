# Theory status

Proof status of each statement. `statements.md` gives the statements in the form the numerical checks test. The
written proofs are part of the manuscript and are not in this repository. Checks: `theory/checks/` and `tests/theory/`.

| Statement | Status | Open points |
| --- | --- | --- |
| S1.1 column sums | PROVED | |
| S1.2 identifiability, ker A in 1-perp | PROVED | converse of (c) for the joint nonlinear model not claimed |
| S1.3 Fisher information per read (known, IQSeq) | PROVED | setup only |
| S1.4 theta/phi change of coordinates | PROVED | |
| S1.5 K depends on class granularity, information does not | PROVED | |
| S2.1 exact one-read decrement (Gaussian working model) | PROVED | exact only inside the working model |
| S2.2 Fisher-form risk nonincreasing and convex in n | PROVED | |
| S2.3 Fisher form <= expected observed-update risk | PROVED | |
| S2.4 van Trees lower bound on the Bayes risk | PROVED | needs a prior that vanishes on the boundary |
| S2.5 Bayes risk nonincreasing; Dirichlet closed form | PROVED | |
| S2.6 Bayes risk ~ Fisher form as reads grow | NOT PROVED | BvM gives TV convergence; variance convergence (uniform integrability) not proved |
| S2.7 no pathwise diminishing returns | PROVED (refutes stronger claim) | |
| S2.8 discrete convexity under observed updates | REFUTED, also for B = I (2026-12-11 exact instance, second difference -4.669383) | fails at n = 0 even with W = I (8 of 20000 random class matrices; worst second difference about -9.00, relative -0.080, stable to 4 significant digits since cond(J0) = 132); reproduced by numerical-check round 2; no violation for B = I or the toy genes |
| S3.1 Loewner sandwich with p_min, p_max | PROVED | |
| S3.2 tangent singular value vs sigma_T(A) | PROVED | needs sigma_T^2 S < T |
| S3.3 worst-direction variance vs K, depth, abundance | PROVED | conjectured formula: upper side right, lower side needs 1/c_A^2 |
| S3.4 rank-deficient A: K finite, value of information does not decay | PROVED | |
| S3.5 K^4 / depth^2 scaling with slack Q | PROVED | Q can be large; lower bound void if long reads miss a direction |
| S3.6 pairwise agreement and disagreement conditions | PROVED | |
| S3.7 three divergence families (depth, truncation, rank) | PROVED | (b) shown by exact computation on toy genes |
| S3.8a scalar rule n1/n2 vs (K1/K2)^2 | PROVED (scalar model) | |
| S3.8b same rule for matrices | REFUTED | proof replaced 2026-12-11: genes A/B with equal n_S and I_L (the alt5/alt3 pair did not meet the premise) |
| S4.1 water-filling (KKT) | PROVED | |
| S4.2 integer reads: greedy optimal for unit costs; rounding bound | PROVED | |
| S4.3 panel = max over capacities of knapsacks | PROVED | |
| S4.4 panel gain not monotone, not sub- or supermodular | PROVED (counterexamples) | |
| S4.5a NP-hard for two-piece linear convex risks | PROVED | Subset Sum reference to verify at writing |
| S4.5b complexity for the Fisher family | PROVED (weakly NP-hard, scalar Fisher form; 2026-12-11) | Subset Sum reduction, exact check on 6,469 instances |
| S4.6 (1-eps)/(1+delta) scheme, 1/(2(1+delta)) ratio rule, pseudo-poly DP | PROVED | knapsack FPTAS reference to verify at writing |
| S4.7a threshold rule for the relaxation | PROVED | |
| S4.7b threshold structure of the exact panel | REFUTED | |
| S4.8 forward greedy has no constant factor | PROVED | |
| S5.1 1/R concave (R R'' >= 2 R'^2), hyperbolic envelope | PROVED | text corrected after numerical-check round 2: in the scalar family (b) is strict, only the differential forms and (a) are equalities; no later result used the wrong form |
| S5.1c run-level shape lemma (R_S R_S'' >= 2 R_S'^2 for a fixed-share sum) | PROVED | proof from the stopping replay, checked and recorded; makes S5.2, S5.4, S5.5 valid at run level |
| S5.2 oracle stopping point (continuous, batch grid, scalar closed form, free allocation = S4.1 with priced budget) | PROVED | |
| S5.3a-e capture: share-weighted run stop; run vs gene stop agree iff n_g*/w_g constant; price of capture; nested panels; myopic redesign = knapsack family | PROVED | (c) closed form only for a_g = 0; (d) assumes free redesigns |
| redesigns with a fixed cost (remark after S5.3) | open question, no statement | not testable as phrased, so moved from S5.3(f) to a remark |
| S5.4 first-order plug-in regret (any decision set; sequential rule; Chernoff depth bound) | PROVED | bound is of order one at the regime boundary sd/theta = 0.2; (e) now states its scope: read types linear in the loss coordinates (short reads only with equal effective lengths); unequal lengths are a remark |
| S5.5 second-order regret at the planned point, eta^2 R / 2 | PROVED | explicit eta only in the scalar family; general genes rely on simulation |
| S5.6 Delta_1 rule stops earlier by a second-order amount, q^2 R / 2 | PROVED | |
| S5.7a-c Bayes one-step rule: Dirichlet closed form; monotone-case lemma; stop set not closed | PROVED | |
| S5.7d one-step Bayes rule is optimal | REFUTED | exact DP; loss small (worst 2.6e-4 relative) |
| S5.7e bound on the loss of the one-step Bayes rule | OPEN | |
| S5.8 adaptive sampling accept rule (v_g/t_g >= r*) and run stop (r* < lambda') | PROVED | value of a rejected prefix taken as 0; (c) now a precise statement about the integral, the fluid-limit reading is a remark |
| S6.1 risk and value of n long reads when the short-read estimate has squared error b and weight kappa | PROVED | exact in the working model (full-length reads, fixed weight); the experiments use tempered counts in a joint fit |
| S6.2 best weight is v/b, capped by v/beta at any short-read depth | PROVED | |
| S6.3 when long reads lower the error; monotone iff b >= v/(2 kappa); h(n)/n nonincreasing iff b >= 2v/(3 kappa) | PROVED | |
| S6.4 knapsack reduction of S4.3 holds for the bias value with any b > 0; grid bound of S4.6(a) if b >= 2v/(3 kappa) | PROVED | the search in `src/voilr/bias.py` fills each knapsack greedily, so it has no proved factor |
| S6.5 value vanishes with short-read depth without bias, stays positive with it | PROVED | |
| S6.6 error of the calibrated usage with weight w: (1+1/n){(1-w)^2 C + w^2 E} + L/n, free of the shared offset; best weight C/(C+E) | PROVED | independent changes and errors, one offset per study; clipping at zero and rescaling are not covered |
| S6.7 weight 1/2 beats copying iff E <= 3C and full correction iff C <= 3E, and is then within 4/3 of the best | PROVED | bound on the first term of S6.6 |
