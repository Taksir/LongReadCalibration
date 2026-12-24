import numpy as np

import s5_stopping as s


def test_s51_concavity_and_bounds():
    r = s.run_s51(n=400)
    assert r["concavity_viol"] == 0 and r["a_viol"] == 0 and r["b_viol"] == 0 and r["real_viol"] == 0
    se = r["scalar_equality_worst"]
    assert se["concavity"] < 1e-9 and se["a"] < 1e-9 and se["b_differential"] < 1e-5
    assert se["b_integrated"] > 0.1        # the integrated form (b) is strict in the scalar family: the 'equality' claim fails as written
    assert se["example_v1_a1_b1"] == (3.0, 2.0)


def test_s52_oracle():
    r = s.run_s52(n=60)
    assert all(r[k] == 0 for k in ("argmin_viol", "budget_viol", "mono_viol", "batch_viol", "scalar_viol", "multi_viol"))


def test_s53_capture():
    r = s.run_s53(n=40)
    for k in ("a_viol", "b_ineq_viol", "b_equal_viol", "b_flag_viol", "c_formula_viol", "c_equal_viol", "d_viol", "e_viol"):
        assert r[k] == 0, k
    assert abs(r["price_of_capture"][10] - 1.2924) < 1e-4 and abs(r["price_of_capture"][100] - 2.4818) < 1e-4


def test_s54_regret_bounds():
    assert s.run_s54a()["violations"] == 0
    r = s.run_s54bd(n=80)
    assert r["b_viol"] == 0 and r["d_viol_base_F"] == 0 and r["d_viol_base_Rstar"] == 0


def test_s54c_sequential_rule():
    r = s.run_s54c(reps=15)
    assert r["violations"] == 0


def test_s55_s56():
    r = s.run_s55(n=100)
    assert r["b1_viol"] == 0 and r["b2_viol"] == 0 and r["scalar_interval_viol"] == 0
    r = s.run_s56(n_genes=15)
    assert r["order_viol"] == 0 and r["regret_viol"] == 0 and r["B_identity_q_err"] < 1e-9


def test_s57_dp_reproduces_published_costs_and_refutes_one_step_optimality():
    o, one, fixed, closed = s.dp_costs((10, 1), 1e-4, 300)
    assert abs(o - 0.00633469) < 1e-7 and abs(one - 0.00633634) < 1e-7 and abs(fixed - 0.006685) < 1e-7
    assert one > o * (1 + 1e-5)                      # S5.7d: exact DP beats the one-step rule
    assert abs(s.rho((10, 1)) / 12 - 0.00114784) < 1e-8 and abs(s.rho((10, 2)) / 13 - 0.00164366) < 1e-8


def test_s57c_working_model_rise():
    assert s.run_s57c_working(n=800)["rises"] > 0


def test_s58_accept_rule():
    r = s.run_s58(n=60)
    assert r["opt_viol"] == 0 and r["threshold_viol"] == 0 and r["monotone_viol"] == 0


def test_s28_given_counterexample_and_rarity():
    g = s.s28_given_counterexample()
    assert g["second_diff"] < -1.0 and g["C"] < 4
    r = s.run_s28_search(n_per=600)
    assert r["B = I (open case), full J0 ill-conditioned"]["violations"] == 0


def test_round3_s51_scalar_strict():
    import s5_round3 as r3
    r = r3.run_s51_scalar(n=300)
    assert r["worst"]["conc"] < 1e-9 and r["worst"]["a"] < 1e-9 and r["worst"]["diff"] < 1e-5
    assert r["strict_fail"] == 0 and r["exact_bad"] == 0 and r["example"] == (3.0, 2.0)


def test_round3_s58c():
    import s5_round3 as r3
    r = r3.run_s58c(n=500)
    assert r["viol"] == 0 and r["nonmono_fail"] > 0       # the claim needs the monotonicity hypothesis
    assert r3.run_s58c_from_rate_equation(n=30)["viol"] == 0


def test_round3_s54e():
    import s5_round3 as r3
    e = r3.run_s54e_exact()
    assert e["fails"] == 0
    g = r3.run_s54e_gene(reps=300)
    assert all(x["miss"] <= 0.1 for x in g["per_type"]) and all(x["miss"] <= 0.1 for x in g["run"]) and g["loewner_viol"] == 0


def test_round3_s28_full_precision_and_B_identity():
    import s5_round3 as r3
    g = s.s28_given_counterexample()
    assert abs(g["second_diff"] - (-8.996565309)) < 1e-6
    assert r3.run_s28_bI(n=500)["viol"] == 0
