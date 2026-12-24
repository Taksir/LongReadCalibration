"""Tests for design.py, estimate.py and policies.py (the simulation)."""
import itertools
import os
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from voilr import long_read_components, short_region_matrix, tangent_basis  # noqa: E402
from voilr import policies as P  # noqa: E402
from voilr.design import combine_long, gene_design, prior_precision, risk_curve  # noqa: E402
from voilr.estimate import estimate_gene, log_posterior  # noqa: E402
from voilr.info import first_read_value, fisher_form_risk, fisher_long, fisher_short_theta  # noqa: E402

L = 150
GENES = {
    "alt5": [[(0, 120), (300, 2300)], [(150, 270), (300, 2300)]],
    "three": [[(0, 500), (600, 700), (800, 1300)], [(0, 500), (800, 1300)], [(0, 500), (600, 700), (750, 1300)]],
    "combo": [[(0, 200), (300, 400), (700, 1700), (1800, 1900), (2200, 2400)],
              [(0, 200), (300, 400), (700, 1700), (2000, 2100), (2200, 2400)],
              [(0, 200), (500, 600), (700, 1700), (1800, 1900), (2200, 2400)],
              [(0, 200), (500, 600), (700, 1700), (2000, 2100), (2200, 2400)]],
}


def mats(name, ff=0.3):
    isos = GENES[name]
    A, eff, _ = short_region_matrix(isos, L)
    Bf, Bt, _ = long_read_components(isos, 100)
    return A, eff, combine_long(Bf, Bt, ff)


def test_risk_curve_matches_inverse():
    rng = np.random.default_rng(1)
    for _ in range(20):
        n = 6
        X = rng.normal(size=(n, n))
        J0 = X @ X.T + np.eye(n)
        Y = rng.normal(size=(n, 3))
        IL = Y @ Y.T
        c, m = risk_curve(J0, IL)
        for k in (0, 1, 7.5, 300):
            assert np.isclose((c / (1 + k * m)).sum(), np.trace(np.linalg.inv(J0 + k * IL)), rtol=1e-9)


@pytest.mark.parametrize("name", list(GENES))
def test_gene_design_consistent_with_info(name):
    A, eff, B = mats(name)
    T = A.shape[1]
    th = np.linspace(1, 2, T)
    th /= th.sum()
    d = gene_design(A, eff, B, th, 500, 0.05)
    U = tangent_basis(T)
    IS = fisher_short_theta(A, th, eff, U)
    IL, p, GL = fisher_long(B, th, U)
    J0 = prior_precision(th, 0.05, U) + 500 * IS
    assert np.isclose(d["R0"], fisher_form_risk(J0), rtol=1e-9)
    assert np.isclose(d["delta1"], first_read_value(J0, B, th, U, GL, p)[0], rtol=1e-9)
    n = 40.0
    assert np.isclose((d["c"] / (1 + n * d["m"])).sum(), fisher_form_risk(J0 + n * IL), rtol=1e-8)


def make_design(G, rng, Tmax=4):
    cs, ms = [], []
    for _ in range(G):
        T = rng.integers(1, Tmax + 1)
        cs.append(rng.uniform(0.1, 5, T) * 10 ** rng.uniform(-3, 0))
        ms.append(rng.uniform(0.001, 3, T) * 10 ** rng.uniform(-3, 1))
    C, M = P.pack_curves(cs, ms)
    R0 = C.sum(1)
    rho = rng.dirichlet(np.ones(G) * 0.5)
    rho = rho + 1e-4
    rho /= rho.sum()
    K = rng.uniform(1, 30, G)
    return P.Design(K=K, rho=rho, cap=np.ones(G), R0=R0, c=C, m=M, delta1=(C * M).sum(1))


def test_topk_policies():
    rng = np.random.default_rng(0)
    d = make_design(30, rng)
    assert set(P.pol_K(d, 5)) == set(np.argsort(-d.K)[:5])
    assert set(P.pol_expr(d, 5)) == set(np.argsort(-d.rho)[:5])
    assert set(P.pol_invvar(d, 5)) == set(np.argsort(-d.R0)[:5])
    S = P.pol_K_expr(d, 5, 0.5)
    assert (d.rho[S] >= np.quantile(d.rho, 0.5)).all()
    best = np.argsort(-d.K)
    best = [g for g in best if d.rho[g] >= np.quantile(d.rho, 0.5)][:5]
    assert set(S) == set(best)
    u1 = P.pol_uniform(d, 7, np.random.default_rng(5))
    u2 = P.pol_uniform(d, 7, np.random.default_rng(5))
    assert (u1 == u2).all() and len(set(u1)) == 7


def brute(d, k, B):
    best = (-1, None)
    for r in range(1, k + 1):
        for S in itertools.combinations(range(d.G), r):
            g = P.panel_gain(d, np.array(S), B)
            if g > best[0]:
                best = (g, S)
    return best


def test_voi_capacity_vs_bruteforce():
    ratios = []
    for seed in range(25):
        rng = np.random.default_rng(seed)
        d = make_design(9, rng)
        k = int(rng.integers(2, 6))
        B = 10 ** rng.uniform(1, 4)
        S, info = P.voi_capacity(d, k, B, return_info=True)
        g = P.panel_gain(d, S, B)
        gb, Sb = brute(d, k, B)
        assert len(S) <= k
        assert np.isclose(info["gain"], g)
        assert g <= gb * (1 + 1e-9)
        ratios.append(g / gb)
    assert min(ratios) >= 0.9 and np.mean(ratios) >= 0.99, ratios


def test_voi_capacity_beats_forward_greedy_counterexample():
    # S4.8: a heavy gene with modest value traps forward greedy; the capacity grid does not fall in.
    m = 8
    B = 100.0
    # R_g(n) = v/(a + b n) = c/(1 + n m) with c = v/a, m = b/a
    cs = [2.1] + [1.0] * m
    ms = [1 / B] + [10 * m / B] * m
    C, M = P.pack_curves([np.array([c]) for c in cs], [np.array([x]) for x in ms])
    rho = np.array([m**2] + [1.0] * m, float)
    rho /= rho.sum()
    d = P.Design(K=np.ones(m + 1), rho=rho, cap=np.ones(m + 1), R0=C.sum(1), c=C, m=M, delta1=(C * M).sum(1))
    S = P.voi_capacity(d, m + 1, B)
    assert P.panel_gain(d, S, B) >= 0.9 * P.panel_gain(d, np.arange(1, m + 1), B)
    assert 0 not in set(S)


def test_free_allocation_kkt():
    rng = np.random.default_rng(3)
    d = make_design(25, rng)
    B = 500.0
    n = P.free_allocation(d, B)
    assert np.isclose(n.sum(), B, rtol=1e-6)
    delta = (d.c * d.m / (1 + n[:, None] * d.m) ** 2).sum(1)
    pos = n > 1e-9
    lam = delta[pos]
    assert np.allclose(lam, lam[0], rtol=1e-4)
    assert (delta[~pos] <= lam[0] * (1 + 1e-4)).all()
    # not worse than uniform or proportional-to-expression allocation
    risk = d.risk(n).sum()
    assert risk <= d.risk(np.full(d.G, B / d.G)).sum()
    assert risk <= d.risk(B * d.rho).sum()
    ni = P.round_allocation(n, B)
    assert ni.sum() == 500


@pytest.mark.parametrize("name", list(GENES))
def test_estimator_matches_direct_map(name):
    from scipy.optimize import minimize
    A, eff, B = mats(name)
    T = A.shape[1]
    rng = np.random.default_rng(11)
    th = rng.dirichlet(np.ones(T) * 2)
    phi = th * eff / (eff @ th)
    y = rng.multinomial(400, A @ phi).astype(float)
    z = rng.multinomial(60, B @ th).astype(float)
    a = 0.3
    est, _ = estimate_gene(A, eff, B, y, z, a)
    assert abs(est.sum() - 1) < 1e-9 and (est > 0).all()

    def nlp(x):
        t = np.exp(x - x.max())
        t /= t.sum()
        return -log_posterior(A, eff, B, y, z, a, t) - a * 0  # same posterior; softmax Jacobian ignored on purpose

    # compare log posterior value to a generic optimiser started from the EM solution and from uniform
    lp_em = log_posterior(A, eff, B, y, z, a, est)
    for x0 in (np.log(est), np.zeros(T)):
        r = minimize(lambda x: -log_posterior(A, eff, B, y, z, a, np.exp(x) / np.exp(x).sum()), x0, method="BFGS")
        tt = np.exp(r.x) / np.exp(r.x).sum()
        assert log_posterior(A, eff, B, y, z, a, tt) <= lp_em + 1e-6


def test_estimator_short_only_equals_closed_form_when_no_prior():
    A, eff, B = mats("three")
    rng = np.random.default_rng(2)
    th = np.array([0.5, 0.3, 0.2])
    phi = th * eff / (eff @ th)
    y = rng.multinomial(100000, A @ phi).astype(float)
    est, _ = estimate_gene(A, eff, B, y, None, 1e-9)
    assert np.abs(est - th).max() < 0.02


def test_estimator_consistent_with_many_long_reads():
    A, eff, B = mats("combo")        # short reads cannot identify this gene (rank 3)
    th = np.array([0.4, 0.3, 0.2, 0.1])
    rng = np.random.default_rng(4)
    phi = th * eff / (eff @ th)
    y = rng.multinomial(2000, A @ phi).astype(float)
    z = rng.multinomial(200000, B @ th).astype(float)
    est, _ = estimate_gene(A, eff, B, y, z, 0.01)
    assert np.abs(est - th).max() < 0.02
