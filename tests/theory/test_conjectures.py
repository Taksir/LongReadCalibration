"""Tests of the conjectures of the theory outline: C1 Fisher form, C2 value of a long read,
C3 two-sided bound with K, C4 K^4/depth^2 scaling. Tolerances were fixed before looking at the data."""
import numpy as np
import pytest

import c1_fisher, c2_value, c3_kbound
from lib import scen


def test_c1_closed_form_equals_score_covariance():
    gs = c1_fisher.subset("random", 6) + c1_fisher.subset("real", 6)
    assert c1_fisher.check_identity(gs) < c1_fisher.REL_TOL_IDENTITY


def test_c1_monte_carlo_matches_cramer_rao_in_asymptotic_regime():
    gs = c1_fisher.subset("random", 3) + c1_fisher.subset("real", 3)
    df = c1_fisher.run_mc(gs, "t_c1.tsv", R=200, depths=(1000, 100000))
    a = df[(df["mode"] == "mle") & (df.asym == 1)]
    assert len(a) >= 8
    # pooled mean ratio within 3 pooled standard errors + 2 %
    se = np.sqrt((a.se ** 2 / a.formula ** 2).sum()) / len(a)
    assert abs(a.ratio.mean() - 1) < 3 * se + 0.02


def test_c2_derivative_form_and_convexity_sandwich():
    df = c2_value.run(kinds=("random",), name="t_c2.tsv", max_genes=5)
    assert df.fd_rel_err.max() < 1e-3          # finite differences; roundoff-limited in ill-conditioned cases
    assert (df.sandwich_ok == 1).all()
    assert df.exact_over_delta.max() <= 1 + 1e-9  # Jensen: exact one-read decrement <= derivative form
    a = df[df.asym == 1]
    assert a.exact_over_delta.min() > 0.9        # in the asymptotic regime the derivative form is within 10 %


def test_c2_derivative_form_overstates_at_small_n():
    df = c2_value.run(kinds=("random",), name="t_c2b.tsv", max_genes=8)
    assert df[df.nS == 10].exact_over_delta.min() < 0.5


def test_c3_two_sided_bound_full_rank():
    df = c3_kbound.run(kinds=("random", "real"), settings=("default",), name="t_c3.tsv", max_genes=8)
    assert (df.ok3a == 1).all() and (df.ok3b_tan == 1).all()


def test_c3_bound_fails_without_full_column_rank():
    df = c3_kbound.run(kinds=("real",), settings=("single_end",), name="t_c3b.tsv")
    deficient = df[df.rank_tan < df["T"] - 1]
    assert len(deficient) > 0
    assert np.isinf(deficient.var_worst).all()      # variance infinite, K_pos finite: the bound cannot hold
    assert (deficient.ok3b_pos == 0).all()


def test_c4_cross_gene_slope_is_not_four():
    import c4_scaling
    df = c4_scaling.run()
    f = df[(df.full == 1) & (df.lam_min_IS > 1e-8) & np.isfinite(df.K) & (df.d1e4 > 0)]
    b = np.polyfit(np.log(f.K), np.log(f.d1e4), 1)[0]
    assert 0.5 < b < 3.5   # the conjectured K^4 is an envelope, not a cross-gene slope
