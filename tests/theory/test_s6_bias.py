import s6_bias as s


def test_s61_risk():
    assert s.run_s61() < 1e-10 and s.run_s61_random_q() < 4


def test_s62_best_weight():
    gap, gmin = s.run_s62()
    assert gap < 1e-3 and gmin < 1e-6


def test_s63_thresholds():
    assert s.run_s63() == [0, 0, 0, 0]


def test_s64_panels():
    r = s.run_s64()
    assert r["gap_large_b"] < 1e-9 and r["gap_small_b"] < 1e-9 and r["small_b_genes_not_monotone"] > 500
    assert r["worst_grid_ratio"] >= r["grid_bound"]


def test_s65_depth():
    assert s.run_s65()


def test_s66_calibration_error():
    assert s.run_s66() < 4


def test_s67_half_weight():
    assert s.run_s67() == [0, 0, 0, 0]
