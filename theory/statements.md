# Statements for numerical testing

Version: 2026-12-10. All of S1 to S4. The written proofs are part of the manuscript. The theory's own
checks are in `theory/checks/run_checks.py`; independent tests are in in `tests/theory/`.

## Common symbols

- Gene with T isoforms. `theta` = molecule usage (simplex). `phi = D theta / (l~^T theta)`, `D = diag(l~)`,
  `l~_t = l_t - L + 1` (short-read effective length, read length L).
- `A` (C_S x T): short-read class matrix (C_S rows; renamed from S, which now names only a capture panel), `A[s,t] = P(class s | isoform t)`. miniQuant regions or compatibility
  classes. `B` (C x T): long-read class matrix, truncation-aware. Columns of A and B sum to 1.
- `p^S = A phi`, `p^L = B theta`.
- `U` (T x (T-1)): orthonormal basis of `{v : 1^T v = 0}`. Tangent coordinates `xi`.
- One-read Fisher information for a linear multinomial `p = M x`: `I(M, x) = (M U)^T diag(p)^-1 (M U)`.
  `I_S = I(A, phi)` (in phi coordinates), `I_L = I(B, theta)` (in theta coordinates).
- `K(A) = sigma_max(A) / sigma_r(A)`, sigma_r = smallest positive singular value (miniQuant definition).
- `J` = current precision (prior precision + n_S I_S), positive definite. `W` PSD loss weight.
- `R(n) = tr(W (J0 + n I_L)^-1)`, `Delta(n) = tr(W J_n^-1 I_L J_n^-1)`, `J_n = J0 + n I_L`.

## S1. Model (setup)

| ID | Statement | Assumptions | Test |
| --- | --- | --- | --- |
| S1.1 | `1^T A = 1^T`, `1^T B = 1^T` | class matrices built from annotation | equality |
| S1.2a | `ker A` is contained in `1-perp` | S1.1 | for rank-deficient A, every null vector v has `1^T v = 0` |
| S1.2b | phi (and theta) locally identifiable from short reads iff `rank A = T` | interior phi | rank vs smallest eigenvalue of I_S |
| S1.2c | `J = n_S I_S^theta + n I_L` is PD iff `ker(A U M) ∩ ker(B U) = {0}` (M = tangent Jacobian of phi(theta)) | interior theta | equality of the two conditions |
| S1.3 | `I(M,x) = E[score score^T]`; observed info of one read in class c is `h_c h_c^T`, `h_c = (MU)_c / p_c` | p linear in xi | equality |
| S1.4 | `I_S^theta = Mj^T I_S^phi Mj`, `Mj = U^T (1/(l~^T theta)) (I - phi 1^T) D U`; `Mj = I` if all `l~_t` equal | interior | equality, finite differences |
| S1.5 | splitting a class into rows proportional with fractions `a_j` leaves `I` unchanged; K changes in general | none | equality; K before/after |

## S2. Result 1: value of one more long read

| ID | Statement | Assumptions | Test |
| --- | --- | --- | --- |
| S2.1 | Expected one-read decrement under `J -> J + h_c h_c^T`, `c ~ p^L`: `Delta_1(J) = sum_c p_c (h_c^T J^-1 W J^-1 h_c) / (1 + h_c^T J^-1 h_c)`. Bounds: `Delta(J)/(1 + max_c q_c) <= Delta_1(J) <= Delta(J)`, `q_c = h_c^T J^-1 h_c`, `Delta(J) = tr(W J^-1 I_L J^-1)` | J PD, W PSD | direct computation vs formula; inequalities |
| S2.2 | `R(n)` nonincreasing, convex on n >= 0; `R'(n) = -Delta(n)`; `R''(n) = 2 tr(W J^-1 I_L J^-1 I_L J^-1)`; strict convexity if W PD and I_L nonzero; if I_L PD then `n^2 Delta(n) -> tr(W I_L^-1)` | J0 PD | finite differences; limit |
| S2.3 | `E tr(W (J0 + S_n)^-1) >= R(n)`, `S_n = sum_{i<=n} h_{c_i} h_{c_i}^T`, c_i iid p^L | J0 PD | exact enumeration or Monte Carlo |
| S2.4 | Bayes risk `B(n) >= tr(W (n_S Ibar_S + n Ibar_L + J_pi)^-1)`, `Ibar = E_prior I(xi)`, `J_pi` prior Fisher information | prior C^1, zero on boundary, finite J_pi (e.g. Dirichlet, all alpha > 2); finite prior-averaged information Ibar_S, Ibar_L (Dirichlet: all alpha > 1) | Monte Carlo of exact posterior variance (small T, small n) vs bound |
| S2.5a | `B(n+1) <= B(n)` | any | Monte Carlo |
| S2.5b | Full-length long reads only (B = I), no short reads, W = I, Dirichlet(alpha) prior: `B(n) = B(0) alpha0/(alpha0 + n)`, `B(0) = sum_t alpha_t (alpha0 - alpha_t) / (alpha0^2 (alpha0 + 1))` | as stated | Monte Carlo; exact |
| S2.6 | OPEN. `N * B -> tr(W (omega I_S + (1-omega) I_L)^-1)` as N grows, `n_S = omega N`, `n = (1-omega) N` | interior truth, J PD | Monte Carlo trend only |
| S2.7 | FALSE claim (refuted): `tr(W J^-1) - tr(W (J+H)^-1) >= tr(W (J+K)^-1) - tr(W (J+K+H)^-1)` for all PSD rank-one H, K. Printed instance: W = I, J = [[0.95, 1.444], [1.444, 2.316]], k = (1.002, 0.347), h = (-0.604, -0.939); gain of H 0.121899 at J, 0.184966 at J + K | — | `theory/checks/counterexamples.py` |
| S2.8 | REFUTED in general (the stopping-rule theory): `n -> E tr(W (J0 + S_n)^-1)` is not always discretely convex, even with W = I. Also REFUTED for B = I (exact instance, 2026-12-11) | J0 PD | `theory/checks/stopping_checks.py`; counterexample in `results/theory_checks/stopping_examples.tsv` |

## S3. Result 2: K-value and value of information

Coordinates: phi-tangent (short reads linear). `I_S = (A U)^T diag(p)^-1 (A U)`, `p = A phi`. `G = U^T A^T A U`.
`sigma_1 >= ... >= sigma_T` singular values of A, `K = sigma_1 / sigma_T` (full rank). `p_min`, `p_max` over classes
with nonzero rows. `r_s` = row sums of A. `c_A = (1 + sigma_1 sqrt(C_S/T)) / sqrt(1 - sigma_T^2 C_S/T)`.
I_L and W in the same phi-tangent coordinates. `Delta(0) = tr(W J^-1 I_L J^-1)`.

| ID | Statement | Assumptions | Test |
| --- | --- | --- | --- |
| S3.0 (eq. pbounds in 03) | `phi_min min_s r_s <= p_min <= p_max <= phi_max max_s r_s` | interior phi | inequality |
| S3.1 | `G / p_max <= I_S <= G / p_min` (Loewner); `p_min tr(W G^-1) <= tr(W I_S^-1) <= p_max tr(W G^-1)` | full rank for the second part | eigenvalues of differences >= 0 |
| S3.2 | `sigma_T <= sigma_min(A U) <= min(sigma_{T-1}, c_A sigma_T)`; `sigma_1 <= sqrt(max_s r_s)` | full rank, `sigma_T^2 C_S < T` | inequality |
| S3.3 | `(p_min / c_A^2) K^2 / (sigma_1^2 n_S) <= lambda_max((n_S I_S)^-1) <= p_max K^2 / (sigma_1^2 n_S)` | as S3.2 | inequality |
| S3.4 | rank A < T, `J = lambda0 I + n_S I_S`: `lambda_max(J^-1) = 1/lambda0` for all n_S, and `Delta(0) >= lambda_min(W) v^T I_L v / lambda0^2` for unit v in ker(AU); K finite | rank deficient | toy gene "combo" (4 isoforms AC, AD, BC, BD; 1000 bp middle exon; L = 150): rank 3, K = 8.19; Delta(0) flat in n_S |
| S3.5 | `L K^4 / n_S^2 <= Delta(0) <= U K^4 / n_S^2`, `L = lmin(W) lmin(I_L) p_min^2 / (c_A^4 sigma_1^4)`, `U = (T-1) lmax(W) lmax(I_L) p_max^2 / sigma_1^4` | full rank, `sigma_T^2 C_S < T`, J = n_S I_S (no prior). With prior: upper bound holds; lower bound `lmin(W) lmin(I_L) / (lmax(Lambda0) + n_S lmin(I_S))^2` | inequality |
| S3.6 | Pair rules: (a) `L_1 K_1^4/n_1^2 > U_2 K_2^4/n_2^2` implies `Delta_1 > Delta_2`; (b) `K_1 > K_2` and `U_1 K_1^4/n_1^2 < L_2 K_2^4/n_2^2` implies the rankings disagree; (c) equal n_S, `Q_g = U_g/L_g <= Q`: same order whenever `K_1/K_2 > (Q max U / min U)^(1/4)` | as S3.5 | random pairs |
| S3.7a | Same A, I_L, W, phi; `n_S2 = 10 n_S1`, no prior: `Delta_1(0)/Delta_2(0) = 100` exactly, K equal | no prior | equality |
| S3.7b | There exist genes with `K_1 > K_2`, equal n_S, and `Delta_1(0) < Delta_2(0)` (truncation family) | toy genes alt5 vs alt3, 5% full-length reads, lambda0 = 1, n_S = 1000 | recompute: K 21.84 vs 9.02, Delta 1.406e-5 vs 1.575e-5 |
| S3.7c | = S3.4 | | |
| S3.8a | Scalar model `R_g(n) = w/(a_g + b n)`, `a_g = n_S,g c / K_g^2`: rankings agree on a pair iff `(K_1 - K_2)(K_1^2/n_1 - K_2^2/n_2) > 0` | equal w, b, c | algebra |
| S3.8b | REFUTED: "equal depth and equal per-read long-read information implies the K and value rankings agree" (matrix case) | | S3.7b |

## S4. Result 3: allocation

Scalar Fisher family where used: `R_g(n) = v_g / (a_g + b_g n)`. Capture panel: weights `w_g = e_g rho_g`,
`n_g(S) = B w_g / W(S)`, `W(S) = sum_{h in S} w_h`, `h_g(mu) = R_g(0) - R_g(mu w_g)`, gain `G(S) = sum_{g in S} h_g(B/W(S))`.
`KP(C) = max { sum_{g in S} h_g(B/C) : W(S) <= C }`.

| ID | Statement | Assumptions | Test |
| --- | --- | --- | --- |
| S4.1 | Free allocation, costs c_g, budget: optimum iff KKT: `n_g > 0 => Delta_g(n_g) = lambda c_g`, `n_g = 0 => Delta_g(0) <= lambda c_g`; scalar: `n_g = max(0, sqrt(v_g/(lambda c_g b_g)) - a_g/b_g)` | R_g convex nonincreasing | compare with a numerical solver |
| S4.2a | Unit costs, integer reads: one-at-a-time greedy on the largest marginal decrement is optimal | R_g convex | brute force |
| S4.2b | Rounding the continuous optimum down costs at most `sum_g Delta_g(floor(n_g*))` | R_g convex | inequality |
| S4.3 | `max_S G(S) = max_C KP(C)`; any S with `W(S) <= C` has `G(S) >= sum_{g in S} h_g(B/C)` | h_g nondecreasing | brute force |
| S4.4a | G not monotone: `w = (100,1,1)`, `v = a = (1,1,1)`, `b = (0.001,1,1)`, `B = 10`: `G({1,2}) = 1.6667 > G({0,1,2}) = 0.1883` | scalar family | recompute |
| S4.4b,c | G is neither submodular nor supermodular. Printed instances (A = {0}, A' = {0,1}, add gene 2): (b) w = (3.834, 8.157, 9.828), v = (1.414, 1.17, 1.855), a = (2.031, 2.274, 1.826), b = (0.152, 1.369, 1.726), B = 30.108: 0.756064 < 0.820727; (c) w = (1.581, 7.585, 5.05), v = (0.226, 0.898, 1.4), a = (2.887, 2.275, 0.843), b = (1.64, 0.706, 1.289), B = 24.657: 1.592020 > 1.513836 | scalar family | `theory/checks/counterexamples.py` |
| S4.5a | Deciding `max G >= gamma` is NP-hard for two-piece linear convex R_g (Subset Sum reduction) | | check the reduction on small Subset Sum instances |
| S4.5b | PROVED (2026-12-11): weakly NP-hard for the scalar Fisher form (Supplement Proposition S4-5b) | scalar family | exact check in `tests/theory/exact_examples.py` |
| S4.6 | Grid `C_j = w_min (1+delta)^j`; best of per-capacity solutions with `value >= beta KP(C_j)` is a `beta/(1+delta)` approximation; ratio rule gives `1/(2(1+delta))`; integer weights: exact DP in `O(G W_all^2)` | R_g convex nonincreasing | brute force, random instances |
| S4.7a | Fixed C: LP relaxation solved by threshold on `h_g(B/C)/w_g` | | fractional knapsack |
| S4.7b | REFUTED: exact optimum is a threshold set of `h_g(mu*)/w_g`. Printed instance: w = (19.007, 11.474, 2.091, 11.558, 3.171), v = (1.684, 1.64, 1.129, 1.24, 1.991), a = (0.712, 2.036, 2.826, 2.266, 2.216), b = (0.918, 0.052, 0.137, 0.645, 0.334), B = 29.048; optimum {0,1,3,4} (gain 2.934124); gene 2 (index 0.01168) out, gene 1 (0.01112) in | scalar family | `theory/checks/counterexamples.py` |
| S4.8 | Forward greedy ratio <= 12.1*11/(10 m) on: gene 0 `w=m^2, v=2.1, a=1, b=1/B`; genes 1..m `w=1, v=a=1, b=10m/B` | scalar family | m = 4, 8, 16, 32: greedy 3.600, 5.199, 6.944, 8.476 vs 3.636, 7.273, 14.545, 29.091 |

## S5. Result 4: stopping rule (the stopping-rule theory, stopping rule)

Added 2026-12-10. Own checks: `theory/checks/stopping_checks.py` (writes `results/theory_checks/stopping_checks.tsv`,
`stopping_examples.tsv`, `stopping_sim.tsv`).

Symbols: `F(n) = R(n) + lambda c n` (c cost per long read, lambda exchange rate). Oracle knows theta. Plug-in uses
the Fisher form at the estimate: `R^(n) = tr(W (J0^ + n I_L^)^-1)`, `Delta^ = -R^'`. Regret `F(n^) - F(n*)` under the
true theta. Capture: weights `w_g`, panel S, `n_g = N w_g / W(S)`.

| ID | Statement | Assumptions | Test |
| --- | --- | --- | --- |
| S5.1 | `R R'' >= 2 R'^2` (1/R concave); (a) `R(n) >= R(0)^2/(R(0) + n Delta(0))`; (b) `1/Delta(n2) - 1/Delta(n1) >= 2 (n2 - n1)/R(n1)`. Scalar family: equality in `R R'' = 2 R'^2`, `(1/Delta)' = 2/R` and (a); (b) strict for n2 > n1 (corrected after the numerical-check round 2 check) | as S2.2 | random (J0, I_L, W) |
| S5.1c | Run level: for `R_S(N) = sum_g R_g(N s_g)` (fixed shares, R_g > 0), `R_S R_S'' >= 2 R_S'^2`; S5.1(a), (b) hold with R_S, Delta_S. Proof: S5.1 per gene, then Cauchy-Schwarz (first given in `results/stopping/summary.md`) | as S5.1, s_g >= 0 fixed | random panels |
| S5.2 | Oracle: F convex; `n* = 0` if `Delta(0) <= lambda c`, else `Delta(n*) = lambda c`; batch rule (first k with `R(km) - R((k+1)m) < lambda c m`) is the grid optimum; scalar `n* = max(0, (sqrt(v b/(lambda c)) - a)/b)`; several genes, free allocation: `Delta_g(n_g*) = lambda c_g` = S4.1 with budget `sum c_g n_g*` | as S2.2, I_L nonzero | brute force on grids |
| S5.3a | Fixed panel: run stops at `sum_g (w_g/W) Delta_g(N* w_g/W) = lambda c` | R_g Fisher form | grid minimisation |
| S5.3b | `F_S(N*) >= sum_g F_g(n_g*)`; run stop = gene stops iff `n_g*/w_g` constant on S; a gene with `Delta_g(0) <= lambda c` breaks agreement unless all panel genes have `n_g* = 0` (corrected after review); else some genes under-, some over-sequenced | R_g strictly convex | random instances |
| S5.3c | Scalar, `a_g = 0`, `u_g = v_g/b_g`: price of capture `sqrt(W sum u_g/w_g) / sum sqrt(u_g) >= 1`, equality iff `w_g ~ sqrt(u_g)` | as stated | closed form vs numeric |
| S5.3d | Nested panels dropped in order of `n_g*/w_g` attain `n_g*` exactly with `sum n_g*` reads | free redesigns, fluid | exact |
| S5.3e | Best next-batch panel = `max_C KP(C)` with incremental gains `h_g(mu) = R_g(n_g) - R_g(n_g + mu w_g)` | as S4.3 | brute force |
| (remark after S5.3) | Open question, not a statement: schedule and number of nested panels when each redesign has a fixed cost | | not testable |
| S5.4a | `min_c r_c I <= I^ <= max_c r_c I`, `r_c = p_c/p^_c` (linear model); `p^_c/p_c` within isoform ratios | linear model | eigenvalues |
| S5.4b,c | `F(n^) - F(n*) <= (1-a) R(n^) + (b-1) R(n*)` when `a R <= R^ <= b R`; sequential rule: use estimate k (n^ <= n*) or k-1 (n^ > n*); n* is the oracle on the decision grid (any increasing grid) | any decision set containing n* | random perturbations; sequential simulation on toy genes |
| S5.4d,e | Loewner factors `1/(1 +- eps)` give relative regret `<= 2 eps/(1 - eps)`; empirical class frequencies: per type, `P(max_c abs(p~_c/p_c - 1) <= sqrt(3 log(2C/delta)/(N p_min))) >= 1 - delta`; whole run: `eps = max(sqrt(3 log(4 C_S K/delta)/(n_S p_min^S)), sqrt(3 log(4 C_L K/delta)/(m p_min^L)))` w.p. `1 - delta` | pilot batch; information evaluated at the empirical class frequencies; n* the grid oracle; each read type linear in the loss coordinates (long reads; short reads only with equal effective lengths). Unequal lengths and the MAP plug-in (used in the replay): remarks; no rate proved for the MAP plug-in | Monte Carlo coverage; simulation |
| S5.5 | Planned point `Delta^(n^) = lambda c`: regret `<= R(min(n^, n*)) e^2/(2 lambda c Delta(n^)) <= eta^2 R(min)/2`, `e = abs(lambda c - Delta(n^))`, `eta = max(Delta^/Delta, Delta/Delta^)(n^) - 1`; scalar: `Delta^/Delta in [r-/r+^2, r+/r-^2]` | continuous n | random instances |
| S5.6 | `Delta_1` rule stops at `n_1 <= n*`; `F(n_1) - F(n*) <= q^2 R(n_1)/2`, `q = max_c h_c' J_{n_1}^-1 h_c`; `B = I`: `q_t = (sd_t/theta_t)^2` | as S2.1 | toy genes |
| S5.7a | Dirichlet, full length, W = I: myopic Bayes rule continues while `rho(alpha)/(alpha0 + m) >= lambda c` | as S2.5b | exact enumeration |
| S5.7b | Monotone case (closed stop set) implies one-step rule optimal (finite horizon) | | proof only |
| S5.7c | Stop set not closed: alpha (10,1) -> (10,2); working-model instance | | recompute |
| S5.7d | REFUTED: one-step Bayes rule is optimal (exact DP gives a lower cost) | | exact DP |
| S5.7e | OPEN: bound on the loss of the one-step Bayes rule | | |
| S5.8 | (a) Adaptive sampling: accept iff `v_g/t_g >= r*`, `r*` root of `sum pi_g (v_g - r t_g)_+ = r tau0`; (b) `r*` nondecreasing in each v_g; (c) if `r*(t)` is nonincreasing on `[0, Tmax]`, `G(T) = int_0^T (r*(t) - lambda') dt` is maximised at `T* = inf{t : r*(t) < lambda'}` (Tmax if empty). Fluid-limit reading of G is a remark | tau0 > 0 | brute force over accept sets; step functions for (c) |
| S6.1 | `theta^ = (kappa q + N)/(kappa + n)`, `N ~ Mult(n, theta)`, `E|q - theta|^2 = b`: `e(n) = (kappa^2 b + n v)/(kappa + n)^2`, `h(n) = n (b (2 kappa + n) - v)/(kappa + n)^2`, `v = 1 - sum theta^2` | full-length reads, q independent of N | Monte Carlo and exact enumeration |
| S6.2 | `argmin_kappa e(n) = v/b` for every n >= 1, minimum `b v/(v + n b)`; with `b = beta + s/m` it is at most `v/beta` | b > 0 | grid minimisation |
| S6.3 | (a) `h(n) > 0` iff `n > v/b - 2 kappa`; (b) e nonincreasing iff `b >= v/(2 kappa)`; (c) `h(n)/n` nonincreasing iff `b >= 2 v/(3 kappa)`; (d) `h(n) -> b` | | grids on both sides of each threshold |
| S6.4 | S4.3 holds for the bias value with any `b_g > 0` (h_g > 0 only beyond n_0, where it is nondecreasing); S4.6(a) if all `b_g >= 2 v_g/(3 kappa)` | as S4.3, empty panel allowed | brute force |
| S6.5 | No bias: value tends to 0 with short-read depth; bias beta: value with the best weight `>= n beta^2/(v + n beta)` | | closed form |
| S6.6 | `u = mean(l_i) + w (q_0 - mean(q_i))` over n lines, `q_i = theta_i + delta + eps_i`, `theta_i = mu + tau_i`, `l_i = theta_i + eta_i`: `E|u - theta_0|^2 = (1+1/n)((1-w)^2 C + w^2 E) + L/n`, best `w = C/(C+E)` | tau, eps, eta independent, mean zero, total variances C, E, L | Monte Carlo |
| S6.7 | w = 1/2 beats w = 0 iff `E <= 3C` and w = 1 iff `C <= 3E`; first term then at most 4/3 of its minimum | C, E > 0 | grid |
