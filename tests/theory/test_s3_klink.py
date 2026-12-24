import numpy as np
import pytest

import s3_klink, s3b_pairs


@pytest.fixture(scope="module")
def df():
    return s3_klink.run(name="t_s3.tsv")


def test_s30_to_s33(df):
    for c in ["s30_ok", "s31a_ok", "s31b_ok", "s32_ok", "s32b_ok", "s33_hi_ok", "s33_lo_ok"]:
        assert df[c].dropna().min() == 1, c


def test_s33_plan_lower_side_can_fail():
    """The conjectured lower side p_min K^2/sigma_1^2 (no c_A^2) fails on random class matrices and, marginally, on a real gene."""
    cnt, tried, worst, inst = s3_klink.plan_lower_search(n=30000, seed=123)
    assert cnt > 0 and worst < 1.0


def test_s35_bounds_hold_prior_free(df):
    assert df.s35_ok_noprior.dropna().min() == 1
    assert df.s35_prior_hi_ok.dropna().min() == 1 and df.s35_prior_lo_ok.dropna().min() == 1


def test_s34_rank_deficient(df):
    x = df.s34_lam_ok.dropna()
    assert len(x) > 0 and x.min() == 1 and df.s34_delta_ok.dropna().min() == 1


def test_s36_pair_rules_no_violation():
    r = s3b_pairs.run_pairs(n_pairs=5000, max_genes=40)
    assert r["a_viol"] == 0 and r["b_viol"] == 0 and r["c_viol"] == 0


def test_s37_s38():
    assert s3b_pairs.run_s38a(n=20000)[0] == 0
    p5, p3, found, eqb = s3b_pairs.run_toys(n=800)
    assert len(found) > 0          # S3.7b / S3.8b: K1 > K2 but Delta1 < Delta2 exists
