import numpy as np
import pytest

import s1_model


@pytest.fixture(scope="module")
def df():
    import lib.runner as r
    return s1_model.run(name="t_s1.tsv", max_genes=10)


def test_s11_column_sums(df):
    assert df.colsum_A.max() < 1e-10 and df.colsum_B.max() < 1e-10


def test_s12_kernel_in_one_perp_and_identifiability(df):
    assert df.ker_in_1perp.max() < 1e-9
    assert (df.ident_S_match == 1).all()
    assert (df.J_pd_rank_cond == df.J_pd_eig).all()


def test_s13_fisher_is_score_covariance_and_observed_info(df):
    assert df.s13_score.max() < 1e-9
    assert df.s13_obs_hess.max() < 1e-3


def test_s14_change_of_coordinates(df):
    assert df.s14_info.max() < 1e-8 and df.s14_Mj_fd.max() < 1e-9 and df.s14_lt_equal.max() < 1e-12


def test_s15_split_leaves_information_unchanged_but_changes_K(df):
    assert df.s15_info_change.max() < 1e-9
    assert (np.abs(df.s15_K_after - df.s15_K_before) > 1e-9 * df.s15_K_before).mean() > 0.9


def test_s12c_synthetic_rank_deficient_both():
    r = s1_model.run_s12c_synthetic(n=600)
    assert r["agree"] == r["n"] and r["non_pd_cases"] > 20
