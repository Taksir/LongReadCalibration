import numpy as np

from voilr.bias import bias_value, capacity_panel, panel_depth, temper


def test_temper_caps_total_weight():
    y = np.array([30.0, 70.0])
    assert np.isclose(temper(y, 10).sum(), 10) and np.allclose(temper(y, 10), y / 10)
    assert np.allclose(temper(y, 1000), y)
    assert temper(np.zeros(2), 10).sum() == 0


def test_bias_value_matches_simulated_shrinkage_error():
    rng = np.random.default_rng(1)
    theta, guess, kappa = np.array([0.6, 0.3, 0.1]), np.array([0.2, 0.3, 0.5]), 10.0
    b, v = ((guess - theta) ** 2).sum(), 1 - (theta**2).sum()
    for n in (1, 5, 40):
        z = rng.multinomial(n, theta, size=200_000)
        err = (((kappa * guess + z) / (kappa + n) - theta) ** 2).sum(1).mean()
        assert abs((b - err) - bias_value(n, b, v, kappa)) < 2e-3


def test_capacity_panel_is_close_to_an_upper_bound():
    """Bound: a panel of total abundance C has value sum v_g(B w_g / C), at most the relaxed knapsack optimum at C."""
    from scipy.optimize import linprog
    rng = np.random.default_rng(2)
    for _ in range(3):
        G, k, B = 400, 40, 400.0
        w = rng.lognormal(0, 1.5, G)
        w /= w.sum()
        b, v = rng.gamma(0.5, 0.5, G), rng.uniform(0, 0.6, G)

        def value(lam):
            return bias_value(lam, b, v, 10.0)

        S = capacity_panel(value, w, B, k)
        got = value(panel_depth(S, B, w, G))[S].sum()
        edges = np.geomspace(np.sort(w)[:k].sum() / 2, w.sum(), 60)
        bound = 0.0
        for lo, hi in zip(edges[:-1], edges[1:]):
            c = np.max([value(B / C * w) for C in np.linspace(lo, hi, 5)], axis=0)
            r = linprog(-c, A_ub=np.vstack([w, np.ones(G)]), b_ub=[hi, k], bounds=(0, 1), method="highs")
            bound = max(bound, -r.fun)
        assert len(set(S)) == len(S) <= k
        assert got >= 0.9 * bound, got / bound
