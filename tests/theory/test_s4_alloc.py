import numpy as np

import s4_alloc as s


def test_s41_waterfilling():
    r = s.run_s41(n_inst=60)
    assert r["worst_obj_rel_excess_over_solver"] < 1e-9 and r["worst_kkt"] < 1e-9 and r["worst_budget"] < 1e-9
    assert s.run_s41_matrix(n_trials=5)["worst_rel_excess_of_kkt_over_solver"] < 1e-9


def test_s42_integer():
    r = s.run_s42(n_inst=100)
    assert r["greedy_violations"] == 0 and r["rounding_violations"] == 0


def test_s43_reformulation():
    r = s.run_s43(n_inst=40)
    assert r["kp_exceeds_G"] == 0 and r["lb_violations"] == 0 and r["worst_rel_gap_maxG_vs_maxKP"] < 1e-9


def test_s44_counterexamples():
    r = s.run_s44()
    assert abs(r["G12"] - 1.6666667) < 1e-6 and abs(r["G012"] - 0.18828) < 1e-4
    assert r["nonsubmodular_instances"] > 0 and r["nonsupermodular_instances"] > 0 and r["nonmonotone_instances"] > 0


def test_s45a_reduction():
    assert s.run_s45a(n_inst=80)["mismatches"] == 0


def test_s46_scheme():
    r = s.run_s46(n_inst=30)
    assert r["min_ratio_exact_per_capacity"] >= r["bound_1_over_1pdelta"] and r["min_ratio_rule"] >= r["bound_ratio_rule"]
    assert r["dp_mismatches"] == 0


def test_s47_lp_threshold_and_refuted_exact_threshold():
    r = s.run_s47(n_inst=400)
    assert r["lp_vs_threshold_mismatches"] == 0
    assert r["exact_opt_not_threshold"] >= 1      # S4.7b is refuted: the exact optimum is not always a threshold set


def test_s48_greedy_gap():
    rows = {r["m"]: r for r in s.run_s48()}
    assert abs(rows[4]["greedy"] - 3.600) < 1e-3 and abs(rows[32]["optimum"] - 29.091) < 1e-3
    assert abs(rows[8]["greedy"] - 5.199) < 1e-3 and abs(rows[16]["greedy"] - 6.944) < 1e-3
