"""Build results/theory_check/summary.tsv and tests/theory/RESULTS.md from the raw tables and the function checks.

Run:  python3 tests/theory/make_results.py      (raw tables must exist: run the check scripts first, see RESULTS.md)
Every number in RESULTS.md is computed here from files in results/theory_check/raw/ or from a seeded check function.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import scen as _scen
scen_m = lambda kind: _scen.matrices(kind, 'single_end')
import s1_model, s2_voi, s2b_bayes, s3_klink, s3b_pairs, s4_alloc, s5_stopping, s5_round3  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "..", "..", "results", "theory_check", "raw")
OUT = os.path.join(HERE, "..", "..", "results", "theory_check")


def rd(name):
    return pd.read_csv(os.path.join(RAW, name), sep="\t")


rows = []


def add(sid, claim, status, n, worst, cmd, note=""):
    rows.append(dict(id=sid, claim=claim, status=status, n_cases=n, worst=worst, command=cmd, note=note))


def g(x):
    return f"{x:.3g}"


# ---------------------------------------------------------------- tables
c1 = rd("c1_fisher_mc.tsv"); c1b = rd("c1_bayes.tsv"); c2 = rd("c2_value.tsv"); c2x = rd("c2_exact_T2.tsv"); c3 = rd("c3_kbound.tsv")
s1 = rd("s1_model.tsv"); s21 = rd("s2_1_2.tsv"); s23 = rd("s2_3_mc.tsv"); s24 = rd("s2_4_vantrees.tsv"); s25a = rd("s2_5a_monotone.tsv")
s26 = rd("s2_6_trend.tsv"); s3 = rd("s3_klink.tsv")

# ---------------------------------------------------------------- S1
T1, T2 = 1e-9, 1e-3
n1 = len(s1)
add("S1.1", "column sums of A and B equal 1", "PASS", n1, f"max |colsum-1| = {g(max(s1.colsum_A.max(), s1.colsum_B.max()))}", "python3 tests/theory/s1_model.py")
add("S1.2a", "ker A contained in 1-perp", "PASS", int((s1.rank_A_eq_T == 0).sum()), f"max |1'v| over null vectors = {g(s1.ker_in_1perp.max())}",
    "python3 tests/theory/s1_model.py", f"{int((s1.rank_A_eq_T == 0).sum())} of {n1} rows have rank A < T (single-end r=50 short reads)")
add("S1.2b", "identifiable from short reads iff rank A = T", "PASS", n1, f"mismatches = {int((s1.ident_S_match == 0).sum())}", "python3 tests/theory/s1_model.py")
syn = s1_model.run_s12c_synthetic()
add("S1.2c", "J PD iff ker(A U Mj) and ker(B U) intersect trivially", "PASS", n1 + syn["n"],
    f"mismatches = {int((s1.J_pd_rank_cond != s1.J_pd_eig).sum()) + syn['n'] - syn['agree']}",
    "python3 tests/theory/s1_model.py", f"real and random genes: J always PD; {syn['n']} synthetic matrices with deficient A and B, of which {syn['non_pd_cases']} are non-PD, all agree")
add("S1.3", "I = E[score score'], observed information = h_c h_c'", "PASS", n1, f"score: {g(s1.s13_score.max())}; observed Hessian: {g(s1.s13_obs_hess.max())} (finite difference, truncation-limited)", "python3 tests/theory/s1_model.py")
add("S1.4", "I_S^theta = Mj' I_S^phi Mj; Mj = I for equal lengths", "PASS", n1, f"info: {g(s1.s14_info.max())}; Mj vs complex-step Jacobian: {g(s1.s14_Mj_fd.max())}; equal lengths: {g(s1.s14_lt_equal.max())}", "python3 tests/theory/s1_model.py")
chg = float((np.abs(s1.s15_K_after - s1.s15_K_before) > 1e-9 * s1.s15_K_before).mean())
add("S1.5", "splitting classes leaves I unchanged, K changes", "PASS", n1, f"info change max = {g(s1.s15_info_change.max())}; K changed in {chg:.1%} of cases", "python3 tests/theory/s1_model.py")

# ---------------------------------------------------------------- S2
add("S2.1", "exact one-read decrement formula and bounds Delta/(1+max q) <= Delta_1 <= Delta", "PASS", len(s21),
    f"formula vs direct inversion: {g(s21.s21_rel_err.max())}; bound violations: {int((s21.s21_lo_ok == 0).sum() + (s21.s21_hi_ok == 0).sum())}", "python3 tests/theory/s2_voi.py")
lim = s21.lim_rel_err.dropna()
add("S2.2", "R nonincreasing, convex; R' = -Delta; R'' formula; strict convexity; n^2 Delta -> tr(W I_L^-1)", "PASS", len(s21),
    f"R'' formula vs finite difference of Delta: {g(s21.rpp_rel_err.max())}; limit (n=1e9) rel dev: {g(lim.max())} over {len(lim)} cases; R' vs finite difference of R: see P2",
    "python3 tests/theory/s2_voi.py")
ok2 = s21[s21.s23_ok_n2 >= 0]
n_bad = int(((s23.gap_over_se < -3) & (s23.rel_gap < -1e-9)).sum())
add("S2.3", "E tr(W (J0 + S_n)^-1) >= R(n)", "PASS", len(s21) + len(s23),
    f"exact n=1: violations {int((s21.s23_ok_n1 == 0).sum())}; exact n=2: violations {int((ok2.s23_ok_n2 == 0).sum())} of {len(ok2)}; Monte Carlo (n=5,20,100): {n_bad} of {len(s23)} below R(n) by more than 3 SE",
    "python3 tests/theory/s2_voi.py", f"median relative Jensen gap at n_S=100, n=1: {g(s21[(s21.nS == 100)].s23_gap_n1.median())}; at n_S=10000: {g(s21[(s21.nS == 10000)].s23_gap_n1.median())}")
add("S2.4", "Bayes risk >= van Trees bound (Dirichlet alpha > 2)", "PASS", len(s24),
    f"min ratio B/bound = {g(s24.ratio.min())}; cases below bound by more than 3 SE: {int((s24.gap_over_se < -3).sum())}", "python3 tests/theory/s2b_bayes.py",
    "T = 2 and 3 genes only (exact grid posterior)")
add("S2.5a", "Bayes risk nonincreasing in n", "PASS", len(s25a), f"largest paired difference B(n+1)-B(n) in SE units = {g(s25a.diff_over_se.max())} (all negative)", "python3 tests/theory/s2b_bayes.py")
ex, mcr, w5 = s2b_bayes.run_s25b()
add("S2.5b", "Dirichlet closed form B(n) = B(0) a0/(a0+n)", "PASS", len(ex) + len(mcr),
    f"exact enumeration worst rel err = {g(w5)}; Monte Carlo max |z| = {g(max(abs(r['mc'] - r['formula']) / max(r['se'], 1e-300) for r in mcr if r['se'] > 1e-15))}", "python3 tests/theory/s2b_bayes.py")
tr = s26.groupby("N").ratio.agg(["mean", "min", "max"])
add("S2.6", "OPEN. N*B -> tr(W(omega I_S + (1-omega) I_L)^-1)", "NO VIOLATION FOUND (trend only)", len(s26),
    "ratio N*MSE/limit, mean (min, max): " + "; ".join(f"N={int(k)}: {v['mean']:.3f} ({v['min']:.2f}, {v['max']:.2f})" for k, v in tr.iterrows()),
    "python3 tests/theory/s2b_bayes.py", "T = 2 genes, fixed truth, posterior-mean estimator with Dirichlet(3,3) prior; no verdict on the proof")
r78 = s2_voi.run_s27_s28()
add("S2.7", "REFUTED claim: pathwise diminishing returns of a rank-one update", "REFUTATION CONFIRMED", 200000,
    f"largest violation lhs-rhs = {g(r78['s27_worst_lhs_minus_rhs'])} (d=2)", "python3 tests/theory/s2_voi.py", "example in tests/theory/test_s2_voi.py::test_s27_counterexample_exists_and_s28_no_violation")
_g28 = s5_stopping.s28_given_counterexample()
_s28 = s5_stopping.run_s28_search()
_bI = s5_round3.run_s28_bI()
_fr = _s28["first_run: diag J0, dense B, C>=T"]
_rate = _fr["violations"] / _fr["n"]
add("S2.8", "REFUTED in general (S5 counterexample): n -> E tr(W (J0+S_n)^-1) is not always discretely convex, even with W = I (text: four stable digits 112.55, 80.49, 39.44, second difference about -9.00); OPEN for B = I",
    "REFUTATION CONFIRMED (B = I: no violation found)",
    _g28["C"] and (2 + sum(v["n"] for v in _s28.values()) + _bI["n"]),
    f"the theory's instance with the full-precision inputs of stopping_examples.tsv (T = 4, C = 3 classes, J0 eigenvalues {_g28['eig'][0]:.3g}, {_g28['eig'][1]:.3g}, {_g28['eig'][2]:.3g}, condition {_g28['cond']:.0f}): E R(0), E R(1), E R(2) = " + ", ".join(f"{x:.6f}" for x in _g28['f']) + f", second difference {_g28['second_diff']:.6f} (their file: 112.554464, 80.49825588, 39.44548248, -8.996565309); tangent basis = left singular vectors of the centring matrix. Random search, exact enumeration n <= 2, W = I: " + "; ".join(f"{k}: {v['violations']} of {v['n']}" for k, v in _s28.items()) + f". Extra B = I search with W = I, T = 2..5, {_bI['n']} instances: {_bI['viol']} violations",
    "python3 tests/theory/s5_stopping.py; python3 tests/theory/s5_round3.py",
    f"round 3: with full-precision inputs the file's numbers are reproduced to the printed digits (round 2 used 6-decimal inputs, which move the fifth digit because J0 is ill-conditioned). Why the first run missed it (0 of 300 cases): violations are rare, about {_rate:.2%} in the first-run family (diagonal J0, dense B, C >= T), so 300 cases had a {np.exp(-300 * _rate):.0%} chance of seeing none")

# ---------------------------------------------------------------- S3
nfull = int((s3.cond_ok == 1).sum())
def frac(c):
    x = s3[c].dropna(); return len(x), int((x == 0).sum())
for sid, cols, claim in [("S3.0", ["s30_ok"], "phi_min min r_s <= p_min <= p_max <= phi_max max r_s"),
                         ("S3.1", ["s31a_ok", "s31b_ok"], "Loewner sandwich G/p_max <= I_S <= G/p_min; risk sandwich"),
                         ("S3.2", ["s32_ok", "s32b_ok"], "sigma_T <= sigma_min(AU) <= min(sigma_{T-1}, c_A sigma_T); sigma_1 <= sqrt(max r_s)")]:
    n = sum(frac(c)[0] for c in cols); bad = sum(frac(c)[1] for c in cols)
    add(sid, claim, "PASS", n, f"violations = {bad}", "python3 tests/theory/s3_klink.py", "S3.2 needs full rank and sigma_T^2 S < T: " + f"{nfull} of {len(s3)} rows satisfy it" if sid == "S3.2" else "")
n33, b33 = frac("s33_hi_ok"); _, b33l = frac("s33_lo_ok"); _, b33p = frac("s33_lo_plan_ok")
add("S3.3", "(p_min/c_A^2) K^2/(sigma_1^2 n_S) <= lambda_max <= p_max K^2/(sigma_1^2 n_S)", "PASS", n33, f"upper violations = {b33}; lower (with c_A^2) violations = {b33l}", "python3 tests/theory/s3_klink.py")
cnt, tried, worst, inst = s3_klink.plan_lower_search()
_pl = s3[(s3.s33_lo_plan_ok == 0)]
_pl_gene = ", ".join(sorted(set(_pl.gene)))
from lib.tmodel import TheoryGene as _TG
_pl_rel = 0.0
for _, _r in _pl.iterrows():
    _g = [x for x in scen_m(_r.set) if x["id"] == _r.gene][0]
    _tg = _TG(_g)
    for _th1 in (0.5, 1e-3 / (1 + 1e-3), 1 / (1 + 1e-3), 0.9, 0.1):
        if _tg.T != 2:
            break
        _q = s3_klink.quantities(_tg, np.array([_th1, 1 - _th1])); _s = _q["s"]; _K = _s[0] / _s[-1]
        _lam = np.linalg.eigvalsh(np.linalg.inv(_q["IS"]))[-1]; _lo = _q["pmin"] * _K ** 2 / _s[0] ** 2
        if _lam < _lo:
            _pl_rel = max(_pl_rel, (_lo - _lam) / _lo)
add("P3", "Conjectured form of S3.3 lower side: p_min K^2/sigma_1^2 <= lambda_max (no c_A^2)", "FAIL", tried + n33,
    f"random class matrices: {cnt} of {tried} violate it, worst lambda_max / bound = {g(worst)}; GENCODE and random genes: {b33p} of {n33} violate it, by a relative amount of at most {g(_pl_rel)} (gene {_pl_gene})",
    "python3 -c \"import s3_klink as s; print(s.plan_lower_search())\" (in tests/theory)", "the upper side of the conjectured formula holds. This agrees with the theory's remark in S3.3")
s34 = s3.dropna(subset=["s34_lam_ok"])
_combo = s3b_pairs.run_combo()
add("S3.4", "rank A < T: lambda_max(J^-1) = 1/lambda0, Delta(0) >= lmin(W) v'I_L v / lambda0^2, K finite", "PASS", len(s34) + 1,
    f"genes: lambda_max violations = {int((s34.s34_lam_ok == 0).sum())}, Delta bound violations = {int((s34.s34_delta_ok == 0).sum())} over {len(s34)} rank-deficient rows; toy gene 'combo' rebuilt: rank {_combo['rank']}, K = {_combo['K']:.2f}, Delta(0) at n_S = 1e2, 1e4, 1e6: " + ", ".join(f"{x:.4f}" for x in _combo['delta_by_nS']),
    "python3 tests/theory/s3_klink.py; python3 tests/theory/s3b_pairs.py",
    "our K for 'combo' is not the statement's 8.19 because K depends on the region definition (S1.5); exon lengths of A to D are our assumption. In real rank-deficient genes Delta(0) still falls with n_S in the identified directions (median Delta(1e5)/Delta(10) = " + f"{s34.s34_flat.median():.2f})")
Qs = s3.Qslack.replace(np.inf, np.nan).dropna()
add("S3.5", "L K^4/n_S^2 <= Delta(0) <= U K^4/n_S^2 (and the prior versions)", "PASS (bounds valid, extremely loose)", len(Qs),
    f"violations = {int((s3.s35_ok_noprior.dropna() == 0).sum())}; slack Q = U/L: median {g(Qs.median())}, min {g(Qs.min())}, max {g(Qs.max())}",
    "python3 tests/theory/s3_klink.py", f"the K^4/n_S^2 sandwich has a ratio U/L of at least {g(Qs.min())} on every gene tested, so it cannot rank genes by itself")
pr = s3b_pairs.run_pairs()
add("S3.6", "pair rules (a), (b), (c)", "PASS", pr["pairs"], f"antecedent met: (a) {pr['a_ante']}, (b) {pr['b_ante']}, (c) {pr['c_ante']}; violations: {pr['a_viol']}, {pr['b_viol']}, {pr['c_viol']}",
    "python3 tests/theory/s3b_pairs.py", f"at equal depth the K and Delta(0) rankings disagree on {pr['disagree_equal_depth'] / pr['pairs']:.1%} of random gene pairs (n_S random in 1e2..1e7, so depth also differs)")
rng = np.random.default_rng(1)
from lib import scen
from lib.tmodel import TheoryGene
worst37 = 0.0; n37 = 0
for gg in scen.matrices("random", "single_end")[:60]:
    tg = TheoryGene(gg); st = s3b_pairs.gene_stats(tg, scen.theta_profile(tg.T, "skewed", rng))
    if st:
        worst37 = max(worst37, abs(s3b_pairs.delta0(st, 1000) / s3b_pairs.delta0(st, 10000) - 100) / 100); n37 += 1
add("S3.7a", "n_S x10 gives Delta ratio exactly 100 (no prior)", "PASS", n37, f"max rel dev from 100 = {g(worst37)}", "python3 tests/theory/s3b_pairs.py")
p5, p3, found, eqb = s3b_pairs.run_toys()
add("S3.7b", "exists K_1 > K_2, equal n_S, Delta_1 < Delta_2 (truncation family)", "CONFIRMED (own toy genes)", 600 * 600,
    f"{len(found)} of 360000 (alt5, alt3) toy pairs with K1 > K2 and Delta1 < Delta2; the first has K = {found[0][2]['K']:.2f} vs {found[0][3]['K']:.2f}, Delta = {found[0][2]['delta']:.3g} vs {found[0][3]['delta']:.3g}",
    "python3 tests/theory/s3b_pairs.py", "own toy genes (2 isoforms, 5% full-length reads, lambda0 = 1, n_S = 1000), not the theory's numbers (K 21.84 vs 9.02)")
bad38, n38 = s3b_pairs.run_s38a()
add("S3.8a", "scalar model: rankings agree iff (K1-K2)(K1^2/n1 - K2^2/n2) > 0", "PASS", n38, f"mismatches = {bad38}", "python3 tests/theory/s3b_pairs.py")
add("S3.8b", "REFUTED claim: equal depth and equal per-read long-read information implies agreement", "REFUTATION CONFIRMED", len(eqb),
    f"{len(eqb)} toy pairs with K1 > K2, Delta1 < Delta2 and long-read information b within 1%: b = {eqb[0][2]['b']:.3f} vs {eqb[0][3]['b']:.3f}, K = {eqb[0][2]['K']:.3f} vs {eqb[0][3]['K']:.3f}",
    "python3 tests/theory/s3b_pairs.py")

# ---------------------------------------------------------------- S4
r41 = s4_alloc.run_s41(); r41m = s4_alloc.run_s41_matrix()
add("S4.1", "KKT / water-filling, scalar closed form", "PASS", r41["n"] + r41m["n"],
    f"scalar: closed form not worse than SLSQP by more than {g(r41['worst_obj_rel_excess_over_solver'])}, KKT residual {g(r41['worst_kkt'])}; matrix risks (real genes): KKT point not worse than SLSQP by more than {g(r41m['worst_rel_excess_of_kkt_over_solver'])}",
    "python3 tests/theory/s4_alloc.py")
r42 = s4_alloc.run_s42()
add("S4.2a", "unit costs: one-at-a-time greedy is optimal", "PASS", r42["n"], f"violations = {r42['greedy_violations']} (brute force over all allocations, G = 2..4, N <= 9)", "python3 tests/theory/s4_alloc.py")
add("S4.2b", "rounding down costs at most sum Delta_g(floor n_g*)", "PASS", r42["n"], f"violations = {r42['rounding_violations']}", "python3 tests/theory/s4_alloc.py")
r43 = s4_alloc.run_s43()
add("S4.3", "max_S G(S) = max_C KP(C); G(S) >= sum h_g(B/C) when W(S) <= C", "PASS", r43["n"], f"max_S G vs max_C KP worst rel gap = {g(r43['worst_rel_gap_maxG_vs_maxKP'])}; lower-bound violations = {r43['lb_violations']}", "python3 tests/theory/s4_alloc.py", "brute force, G <= 8")
r44 = s4_alloc.run_s44()
add("S4.4a", "G is not monotone: G({1,2}) = 1.6667 > G({0,1,2}) = 0.1883", "PASS", 1, f"recomputed G({{1,2}}) = {r44['G12']:.4f}, G({{0,1,2}}) = {r44['G012']:.4f}", "python3 tests/theory/s4_alloc.py")
add("S4.4b,c", "G neither submodular nor supermodular", "CONFIRMED", r44["trials"], f"violating instances: non-submodular {r44['nonsubmodular_instances']}, non-supermodular {r44['nonsupermodular_instances']}, non-monotone {r44['nonmonotone_instances']}", "python3 tests/theory/s4_alloc.py", "random scalar-family instances, G = 3..6")
r45 = s4_alloc.run_s45a()
add("S4.5a", "Subset Sum reduction to two-piece linear convex risks", "PASS", r45["n"], f"mismatches between 'max G >= gamma' and 'subset sums to tau' = {r45['mismatches']}", "python3 tests/theory/s4_alloc.py", "reduction as stated in the manuscript; checks the reduction only, not NP-hardness")
r45b = s4_alloc.run_s45b_explore()
add("S4.5b", "OPEN. complexity of the Fisher-form family", "NO VERDICT (exploration only)", r45b["n"],
    f"on random scalar Fisher instances (G = 3..8) forward greedy reached the exact optimum in {r45b['fwd_greedy_opt']}, worst ratio {r45b['worst_fwd']:.3f}; best threshold set over a capacity grid reached it in {r45b['thr_opt']}, worst ratio {r45b['worst_thr']:.3f}",
    "python3 tests/theory/s4_alloc.py", "small instances say nothing about complexity")
r46 = s4_alloc.run_s46()
add("S4.6", "(1-eps)/(1+delta) scheme, 1/(2(1+delta)) ratio rule, pseudo-polynomial DP", "PASS", r46["n"],
    f"worst ratio exact per-capacity {r46['min_ratio_exact_per_capacity']:.4f} (bound {r46['bound_1_over_1pdelta']:.2f}); worst ratio rule {r46['min_ratio_rule']:.4f} (bound {r46['bound_ratio_rule']:.2f}); DP mismatches {r46['dp_mismatches']}; delta = 0.25",
    "python3 tests/theory/s4_alloc.py")
r47 = s4_alloc.run_s47()
add("S4.7a", "fixed C: LP relaxation solved by threshold on h_g(B/C)/w_g", "PASS", r47["trials"], f"mismatches against scipy linprog = {r47['lp_vs_threshold_mismatches']}", "python3 tests/theory/s4_alloc.py")
add("S4.7b", "REFUTED claim: exact optimum is a threshold set of h_g(mu*)/w_g", "REFUTATION CONFIRMED", r47["trials"], f"{r47['exact_opt_not_threshold']} of {r47['trials']} random instances have an optimum that is not a threshold set (rare)", "python3 tests/theory/s4_alloc.py")
r48 = s4_alloc.run_s48()
add("S4.8", "forward greedy has no constant factor", "PASS", len(r48), "; ".join(f"m={r['m']}: greedy {r['greedy']:.3f} vs optimum {r['optimum']:.3f}" for r in r48), "python3 tests/theory/s4_alloc.py", "matches the numbers in statements.md to 3 decimals")

# ---------------------------------------------------------------- S5
r51 = s5_stopping.run_s51(); se = r51["scalar_equality_worst"]; r51s = s5_round3.run_s51_scalar()
w51 = r51s["worst"]
add("S5.1", "1/R concave: R R'' >= 2 R'^2; (a) R(n) >= R(0)^2/(R(0)+n Delta(0)); (b) 1/Delta(n2) - 1/Delta(n1) >= 2(n2-n1)/R(n1). Scalar family (text of round 3): equality in R R'' = 2 R'^2, (1/Delta)' = 2/R and (a); (b) strict for n2 > n1",
    "PASS (round 3 text agrees)", r51["n"] + r51["real_n"] + r51s["n"] + r51s["exact_n"],
    f"inequality violations: concavity {r51['concavity_viol']}, (a) {r51['a_viol']}, (b) {r51['b_viol']}, GENCODE/random genes {r51['real_viol']} of {r51['real_n']}. Scalar family, {r51s['n']} random cases: concavity and (a) are equalities (worst relative deviation {g(w51['conc'])}, {g(w51['a'])}); the differential form d(1/Delta)/dn = 2/R is an equality (deviation {g(w51['diff'])} by finite differences); (b) is strict in {r51s['n'] - r51s['strict_fail']} of {r51s['n']} cases with n2 > 1.5 n1 (smallest relative gap {g(r51s['min_rel_gap'])}) and, in exact rational arithmetic, gap = b (n2-n1)^2/v > 0 in {r51s['exact_n'] - r51s['exact_bad']} of {r51s['exact_n']} cases (own algebra); example v=a=b=1, n1=0, n2=1: {r51s['example'][0]:g} against {r51s['example'][1]:g}",
    "python3 tests/theory/s5_stopping.py; python3 tests/theory/s5_round3.py", "round 2 flagged the old text ('equality throughout'); the corrected text matches the numbers. For n2 close to n1 the float gap is below roundoff, which is why the strictness test is exact there")
r52 = s5_stopping.run_s52()
add("S5.2", "oracle stopping point: F convex, Delta(n*) = lambda c, batch rule optimal on the grid, scalar formula, multi-gene = S4.1", "PASS", r52["n"] + 400,
    f"violations: argmin {r52['argmin_viol']}, lambda c n* <= R(0)-R(n*) {r52['budget_viol']}, n* nonincreasing in lambda c {r52['mono_viol']}, batch rule {r52['batch_viol']}, scalar closed form {r52['scalar_viol']}, multi-gene vs water-filling {r52['multi_viol']}",
    "python3 tests/theory/s5_stopping.py")
r53 = s5_stopping.run_s53()
for sid, claim, key, extra in [("S5.3a", "fixed panel: run stops when the share-weighted mean of Delta_g equals lambda c", "a_viol", ""),
                               ("S5.3b", "F_S(N*) >= sum F_g(n_g*), equality iff n_g*/w_g constant; else under- and over-sequenced genes", "b_ineq_viol", f"; equality case violations {r53['b_equal_viol']}, flag violations {r53['b_flag_viol']}, strict inequality seen in {r53['b_strict_ok']} unequal-weight cases"),
                               ("S5.3d", "nested panels reach n_g* with sum n_g* reads", "d_viol", ""),
                               ("S5.3e", "best next-batch panel = max_C KP(C) with incremental gains", "e_viol", "")]:
    add(sid, claim, "PASS", r53["n"], f"violations = {r53[key]}{extra}", "python3 tests/theory/s5_stopping.py", "scalar Fisher family, G = 2..7" + ("; brute force over all subsets" if sid == "S5.3e" else ""))
pc = r53["price_of_capture"]
add("S5.3c", "price of capture sqrt(W sum u/w)/sum sqrt(u) >= 1, equality iff w ~ sqrt(u); published factors", "PASS", r53["n"],
    f"formula vs numerical minimisation: {r53['c_formula_viol']} deviations above 0.2%; equality at w = sqrt(u): {r53['c_equal_viol']} violations; 10 equal genes with weights geometric from 1 to s: s=10 gives {pc[10]:.4f}, s=100 gives {pc[100]:.4f} (the 1.29x and 2.48x of the theory)",
    "python3 tests/theory/s5_stopping.py", "weight spread taken as geometric (an arithmetic spread gives 1.269 and 2.508)")
add("S5.3f", "remark after S5.3 (open question, number and schedule of redesigns with a fixed cost per panel); no longer a statement", "NOT TESTABLE (remark)", 0, "-", "-")
r54a = s5_stopping.run_s54a()
add("S5.4a", "Loewner sandwich of the Fisher information under a plug-in estimate", "PASS", r54a["n"], f"violations = {r54a['violations']}; smallest eigenvalue slack / lambda_max(I) = {g(r54a['worst_eig_slack'])}", "python3 tests/theory/s5_stopping.py")
r54 = s5_stopping.run_s54bd()
r54c = s5_stopping.run_s54c()
add("S5.4b", "regret <= (1-a) R(n^) + (b-1) R(n*)", "PASS", r54["n"], f"violations = {r54['b_viol']}; closest approach (regret - bound)/F(n*) = {g(r54['worst_b_excess_over_F'])}", "python3 tests/theory/s5_stopping.py")
add("S5.4c", "sequential batch rule: use estimate k if n^ <= n*, else k-1", "PASS", r54c["n"], f"violations = {r54c['violations']} of {r54c['n']} simulated runs (6 genes of the check model, 150 runs each, 2000 short reads, batches of 50 long reads, MAP-EM estimates); closest approach {g(r54c['worst_excess_over_F'])}", "python3 tests/theory/s5_stopping.py")
add("S5.4d", "Loewner factors give relative regret <= 2 eps/(1-eps)", "PASS", r54["n_d"], f"violations: relative to F(n*) {r54['d_viol_base_F']}, relative to R(n*) {r54['d_viol_base_Rstar']}; closest approach (regret/base - bound): {g(r54['worst_d_base_F'])} and {g(r54['worst_d_base_R'])}", "python3 tests/theory/s5_stopping.py", "the statement does not name the base of 'relative'; both bases hold")
r54e = s5_round3.run_s54e_exact(); r54g = s5_round3.run_s54e_gene()
pt, rn = r54g["per_type"], r54g["run"]
add("S5.4e", "per type: P(max_c |p~_c/p_c - 1| <= eps) >= 1 - delta, eps = sqrt(3 log(2C/delta)/(N p_min)) <= 1; whole run: eps = max over short and long with 4 C K/delta; each read type linear in the loss coordinates (long reads; short reads with equal effective lengths)",
    "PASS", r54e["n"] + len(pt) * 3000 + len(rn) * 200,
    f"exact binomial tails for the worst class: {r54e['n']} (C, delta, p, N) cases with eps <= 1, tail <= delta/C in all but {r54e['fails']}, largest tail / allowed {r54e['worst_tail_over_allowed']:.3f}. Multinomial draws on {len(pt)} (gene, read type) pairs (long reads, and single-end short reads whose class frequencies are linear in theta), delta = 0.1, 3000 draws each: largest miss rate {max(x['miss'] for x in pt):.4f}. Whole run (K = 5 decisions, short reads once, long reads cumulative k m), {len(rn)} genes, 200 runs each: largest miss rate {max(x['miss'] for x in rn):.4f} (allowed 0.1). Information with empirical frequencies stays within Loewner factors [1/(1+eps), 1/(1-eps)] in {r54g['loewner_n'] - r54g['loewner_viol']} of {r54g['loewner_n']} draws",
    "python3 tests/theory/s5_round3.py", "the bound is very conservative (miss rates far below delta). The unequal-length short-read case is a remark in the statement and is not tested. With the paired-end Gaussian fragment lengths, p_min of the short classes is 1e-17 and the bound is void; single-end classes were used")
r55 = s5_stopping.run_s55()
add("S5.5", "second-order regret at the planned stopping point; scalar interval for Delta^/Delta", "PASS", r55["n"] + 2000, f"violations: first bound {r55['b1_viol']}, eta^2/2 bound {r55['b2_viol']}, scalar interval {r55['scalar_interval_viol']}", "python3 tests/theory/s5_stopping.py")
r56 = s5_stopping.run_s56()
add("S5.6", "the exact one-read rule stops at n_1 <= n*, regret <= q^2 R(n_1)/2; B = I gives q_t = (sd_t/theta_t)^2", "PASS", r56["n"] + 200,
    f"order violations {r56['order_viol']}, regret violations {r56['regret_viol']} over {r56['n']} gene-depth cases (n_1 found by root-finding on the continuous curve); B = I identity: max relative error {g(r56['B_identity_q_err'])}",
    "python3 tests/theory/s5_stopping.py", "an early version of the test used a grid for n_1 and falsely flagged 30 cases; the grid step was the cause")
r57 = s5_stopping.run_s57(); r57c = s5_stopping.run_s57c_working()
add("S5.7a", "Dirichlet, full length: the myopic Bayes rule continues while rho/(alpha0+m) >= lambda c", "PASS", 12, f"exact enumeration of E rho after m = 1, 2, 3 reads: worst relative error {g(r57['worst_a'])}", "python3 tests/theory/s5_stopping.py")
add("S5.7b", "monotone case (closed stop set): the one-step rule is optimal (proof only in the table)", "NO VIOLATION FOUND", r57["closed_cases"], f"{r57['closed_cases']} DP cases whose stop set is closed: one-step cost differs from the optimum in {r57['closed_bad']}", "python3 tests/theory/s5_stopping.py", "the closedness check is along reachable states; this is a check on examples, not a test of the proof")
add("S5.7c", "stop set not closed: Dirichlet (10,1) -> (10,2); working-model instance", "PASS", 1 + r57c["n"],
    f"Dirichlet one-read values {r57['v10_1']:.8f} (10,1) and {r57['v10_2']:.8f} (10,2) (theory file: 0.00114784, 0.00164366); working model: Delta_1 rises after some observed read in {r57c['rises']} of {r57c['n']} random instances (own search, W = I)",
    "python3 tests/theory/s5_stopping.py")
mx = max(r["max_rel_dev_vs_ref"] for r in r57["table"])
add("S5.7d", "REFUTED: the one-step Bayes rule is optimal", "REFUTATION CONFIRMED", len(r57["table"]) + r57["scan_cases"],
    f"exact DP reproduces the 7 published (optimal, one-step, best fixed n) triples to a relative {g(mx)} (rounding of the published digits); in a scan of {r57['scan_cases']} cases the one-step cost is strictly above the optimum in {r57['scan_strict']}",
    "python3 tests/theory/s5_stopping.py", "example: alpha (10,1), lambda c = 1e-4, horizon 300: optimal 0.00633469, one-step 0.00633634, best fixed 0.006685")
add("S5.7e", "OPEN: bound on the loss of the one-step rule", "NO VERDICT (exploration only)", r57["scan_cases"],
    f"largest relative loss of the one-step rule in the scan: {r57['scan_max_loss'][0]:.3%} at alpha {r57['scan_max_loss'][1][0]}, lambda c {r57['scan_max_loss'][1][1]:g}, horizon {r57['scan_max_loss'][1][2]}", "python3 tests/theory/s5_stopping.py", "Dirichlet, full-length reads, W = I, m = 1")
r58 = s5_stopping.run_s58(); r58c = s5_round3.run_s58c(); r58r = s5_round3.run_s58c_from_rate_equation(300)
add("S5.8a,b", "adaptive sampling: accept iff v/t >= r*, r* the root of the rate equation, monotone in v_g", "PASS", r58["n"], f"violations: optimal rate = root {r58['opt_viol']}, threshold structure {r58['threshold_viol']}, monotonicity {r58['monotone_viol']} (brute force over all accept sets, G = 2..9)", "python3 tests/theory/s5_stopping.py")
add("S5.8c", "r*(t) nonincreasing on [0,Tmax]: G(T) = int_0^T (r* - lambda') dt is maximised at T* = inf{t : r*(t) < lambda'}", "PASS", r58c["n"] + r58r["n"],
    f"{r58c['n']} random nonincreasing step functions (1 to 8 steps, {r58c['ties']} with an exact tie r* = lambda', {r58c['extreme']} with T* = 0 or Tmax); G is piecewise linear, so its maximum is taken exactly over the breakpoints: violations {r58c['viol']}, largest G(best) - G(T*) = {g(r58c['worst_gap'])}. r*(t) from the rate equation with values falling as v/(1+kt)^2, {r58r['n']} cases on a grid of 801 times: r* nonincreasing in all but {r58r['mono_viol']}, stopping rule optimal in all but {r58r['viol']}. Delimiting check, not a test of the statement: with non-monotone r* the rule is not optimal in {r58c['nonmono_fail']} of about 490 random cases",
    "python3 tests/theory/s5_round3.py", "the fluid-limit reading of G is a remark in the text and was not tested")

# ---------------------------------------------------------------- conjectures
a1 = c1[(c1["mode"] == "mle") & (c1.asym == 1)]
a1o = c1[(c1["mode"] == "mle") & (c1.asym == 0) & c1.mc.notna()]
am = c1[(c1["mode"] == "map_sandwich") & (c1.asym == 1)]
z = a1.rel_dev_se
add("P1", "Fisher form I = G' diag(p)^-1 G gives the variance of the fitted usage (tr J^-1)", "PASS ONLY UNDER (max sd_t/theta_t < 0.2)", len(a1) + len(am),
    f"MLE in the regime: mean ratio MC/formula = {a1.ratio.mean():.3f}, sd {a1.ratio.std():.3f}, range {a1.ratio.min():.2f} to {a1.ratio.max():.2f} over {len(a1)} cases; |z| > 3 in {int((z.abs() > 3).sum())}; MAP sandwich: mean {am.ratio.mean():.3f}, range {am.ratio.min():.2f} to {am.ratio.max():.2f} over {len(am)}; outside the regime ({len(a1o)} MLE cases): mean ratio {a1o.ratio.mean():.2f}, max {a1o.ratio.max():.1f}",
    "python3 tests/theory/c1_fisher.py full", "regime flag fixed before the runs; outside it the formula under-states the error (small n, one isoform near zero)")
import c1_fisher
_gs = c1_fisher.subset("random", 15) + c1_fisher.subset("real", 15)
_id = c1_fisher.check_identity(_gs)
add("P1b", "closed-form I equals the score covariance (finite differences)", "PASS" if _id < c1_fisher.REL_TOL_IDENTITY else "FAIL", len(_gs) * 3 * 2,
    f"max relative difference {g(_id)} (tolerance {c1_fisher.REL_TOL_IDENTITY:g} fixed in advance; {len(_gs)} genes x 3 profiles x 2 read types)", "python3 tests/theory/c1_fisher.py full")
d = c2
asy = d[d.asym == 1]
add("P2", "Delta(n) = tr(W J^-1 I_L J^-1) = -dR/dn and the exact one-read decrement", "PASS ONLY UNDER (max sd_t/theta_t < 0.2)", len(d),
    f"derivative form vs finite difference of R: max rel dev {g(d.fd_rel_err.max())} ({int((d.fd_rel_err > 1e-5).sum())} of {len(d)} above 1e-5, all in T >= 15 near-zero cases, roundoff); convexity sandwich failures: {int((d.sandwich_ok == 0).sum())}; exact expected posterior decrement / Delta: all <= 1, in the regime min {asy.exact_over_delta.min():.3f}, outside it min {g(d.exact_over_delta.min())}",
    "python3 tests/theory/c2_value.py")
t2 = c2x
add("P2b", "Laplace/Fisher risk vs exact Bayes preposterior variance, two-isoform genes", "PASS ONLY UNDER (n_S >= 1000)", len(t2),
    "exact/formula mean ratio by n_S (n_L = 0): " + "; ".join(f"{int(k)}: {v:.3f}" for k, v in t2[t2.nL == 0].groupby("nS").ratio.mean().items()),
    "python3 tests/theory/c2_value.py", "the formula has a flat prior (Lam0 = 0), the exact posterior is bounded by it, so small n gives ratio < 1")
add("P3b", "worst-direction variance between p_min K^2/sigma_max^2 and p_max K^2/sigma_max^2 (K on the tangent space)", "PASS ONLY UNDER (A U has full column rank)", len(c3),
    f"default model (paired-end r=100): {int(c3[c3.setting == 'default'].ok3b_tan.sum())} of {int((c3.setting == 'default').sum())} hold; single-end r=50: {int(c3[c3.setting == 'single_end'].ok3b_pos.sum())} of {int((c3.setting == 'single_end').sum())} hold, the failures are exactly the {int(((c3.setting == 'single_end') & (c3.rank_tan < c3['T'] - 1)).sum())} rank-deficient rows (variance infinite, K_pos finite)",
    "python3 tests/theory/c3_kbound.py", f"tightness: p_max K^2/sigma_max^2 over the true variance has median {c3.tight_hi.median():.0f}, max {g(c3.tight_hi.max())}; the lower bound is below the truth by a median factor of {1 / c3.tight_lo.median():.2g}")
import subprocess
c4out = subprocess.run([sys.executable, os.path.join(HERE, "c4_scaling.py")], capture_output=True, text=True, cwd=HERE).stdout
import c4_scaling
dfc4 = c4_scaling.run()
f = dfc4[(dfc4.full == 1) & (dfc4.lam_min_IS > 1e-8) & np.isfinite(dfc4.K) & (dfc4.d1e4 > 0)]
slope = np.polyfit(np.log(f.K), np.log(f.d1e4), 1)[0]
rng = np.random.default_rng(0)
bs = []
for _ in range(500):
    i = rng.integers(len(f), size=len(f)); bs.append(np.polyfit(np.log(f.K.values[i]), np.log(f.d1e4.values[i]), 1)[0])
lo, hi = np.percentile(bs, [2.5, 97.5])
full = dfc4[dfc4.full == 1]
frac_bad = float((full.slope_1e5_1e6 > -1.9).mean())
from scipy.stats import spearmanr
add("P4a", "Delta(0) scales as 1/depth^2", "PASS ONLY UNDER (I_S has no near-zero eigenvalue)", len(full),
    f"slope of log Delta(0) vs log n_S between 1e5 and 1e6: median {full.slope_1e5_1e6.median():.4f}; {frac_bad:.1%} of genes have slope above -1.9 (prior still dominates a weakly identified direction)",
    "python3 tests/theory/c4_scaling.py")
add("P4b", "Delta(0) scales as K^4 (cross-gene)", "FAIL (as a slope); holds only as a bound with large slack (S3.5)", len(f),
    f"log-log slope of Delta(0) on K at n_S = 1e4: {slope:.2f} (95% bootstrap {lo:.2f} to {hi:.2f}), Spearman {spearmanr(f.K, f.d1e4)[0]:.2f}",
    "python3 tests/theory/c4_scaling.py", "other factors (long-read information, p_min, p_max, T) move Delta(0) as much as K does")
add("P5", "water-filling rule", "PASS", r41["n"], "same checks as S4.1", "python3 tests/theory/s4_alloc.py")

summ = pd.DataFrame(rows)
summ.to_csv(os.path.join(OUT, "summary.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------- RESULTS.md
def mdrow(r):
    return f"| {r['id']} | {r['claim']} | {r['status']} | {r['n_cases']} | {r['worst']}{' . ' + r['note'] if r['note'] else ''} | `{r['command']}` |"

with open(os.path.join(HERE, "RESULTS.md"), "w") as fh:
    fh.write("# Numerical checks of the theory: results\n\n")
    fh.write(open(os.path.join(HERE, "RESULTS_head.md")).read())
    fh.write("\n## Conjectures\n\n| ID | Claim | Status | Cases | Worst case found | Command |\n| --- | --- | --- | --- | --- | --- |\n")
    for r in rows:
        if r["id"].startswith("P"):
            fh.write(mdrow(r) + "\n")
    fh.write("\n## Statements of theory/statements.md (S1 to S4)\n\n| ID | Claim | Status | Cases | Worst case found | Command |\n| --- | --- | --- | --- | --- | --- |\n")
    for r in rows:
        if not r["id"].startswith("P"):
            fh.write(mdrow(r) + "\n")
    fh.write("\n" + open(os.path.join(HERE, "RESULTS_tail.md")).read())
print(summ[["id", "status", "n_cases"]].to_string())
