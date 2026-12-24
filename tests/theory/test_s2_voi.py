import numpy as np
import pytest

import s2_voi, s2b_bayes


@pytest.fixture(scope="module")
def df():
    return s2_voi.run_s21_s22(name="t_s2.tsv", max_genes=6)


def test_s21_formula_and_bounds(df):
    assert df.s21_rel_err.max() < 1e-5
    assert (df.s21_lo_ok == 1).all() and (df.s21_hi_ok == 1).all()


def test_s22_monotone_convex_derivatives(df):
    assert (df.r_mono == 1).all() and (df.r_convex == 1).all() and (df.strict_convex == 1).all()
    assert np.nanmax(df.lim_rel_err) < 1e-3
    assert df.rpp_rel_err.quantile(0.99) < 1e-3


def test_s23_jensen_exact(df):
    assert (df.s23_ok_n1 == 1).all() and (df[df.s23_ok_n2 >= 0].s23_ok_n2 == 1).all()


def test_s24_s25_dirichlet_closed_form():
    ex, mc, worst = s2b_bayes.run_s25b()
    assert worst < 1e-10
    for r in mc:
        assert abs(r["mc"] - r["formula"]) < 4 * r["se"] + 1e-12


def test_s24_van_trees_bound_small():
    d = s2b_bayes.run_s24(name="t_s24.tsv", R=1500, n_genes=2)
    assert (d.gap_over_se > -3).all()


def test_s25a_monotone_small():
    d = s2b_bayes.run_s25a(name="t_s25a.tsv", R=2000, n_genes=2)
    assert (d.diff_over_se < 3).all()


def test_s27_counterexample_exists_and_s28_no_violation():
    r = s2_voi.run_s27_s28(n_search=20000)
    assert r["s27_worst_lhs_minus_rhs"] < -1e-3       # the false claim S2.7 is violated: refutation confirmed
    assert r["s28_violations"] == 0                   # S2.8 (OPEN): none found
