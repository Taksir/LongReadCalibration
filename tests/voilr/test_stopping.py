import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from voilr import stopping as ST  # noqa: E402


def _inst(rng, k=6, T=4):
    C = rng.uniform(0.05, 2.0, (k, T))
    M = 10 ** rng.uniform(-4, -1, (k, T))
    s = rng.dirichlet(np.ones(k))
    return C, M, s


def test_solve_stop_is_root_and_minimiser():
    rng = np.random.default_rng(1)
    for _ in range(20):
        C, M, s = _inst(rng)
        lam = ST.run_delta(C, M, s, 300.0) * rng.uniform(0.3, 3)
        N = ST.solve_stop(C, M, s, lam)
        if N > 0:
            assert abs(ST.run_delta(C, M, s, N) - lam) < 1e-9 * max(lam, 1)
        grid = np.linspace(0, max(5 * N, 10), 2001)
        F = [ST.objective(C, M, s, x, lam) for x in grid]
        assert ST.objective(C, M, s, N, lam) <= min(F) + 1e-9


def test_zero_when_value_below_price():
    rng = np.random.default_rng(2)
    C, M, s = _inst(rng)
    lam = 2 * ST.run_delta(C, M, s, 0.0)
    assert ST.solve_stop(C, M, s, lam) == 0.0


def test_s55_bound_holds_on_random_perturbations():
    rng = np.random.default_rng(3)
    worst = 0.0
    for _ in range(300):
        C, M, s = _inst(rng)
        lam = ST.run_delta(C, M, s, 200.0) * rng.uniform(0.2, 2)
        Ns = ST.solve_stop(C, M, s, lam)
        Mh = M * np.exp(rng.normal(0, 0.4, M.shape))
        Ch = C * np.exp(rng.normal(0, 0.4, C.shape))
        Nh = ST.solve_stop(Ch, Mh, s, lam)
        if Nh <= 0:
            continue
        reg = ST.objective(C, M, s, Nh, lam) - ST.objective(C, M, s, Ns, lam)
        b1, b2, eta = ST.bound_s55(C, M, s, lam, Nh, Ns)
        assert reg <= b1 * (1 + 1e-9) + 1e-12
        assert b1 <= b2 * (1 + 1e-9) + 1e-12
        if b1 > 0:
            worst = max(worst, reg / b1)
    assert worst <= 1.0


def test_run_delta_is_minus_derivative():
    rng = np.random.default_rng(4)
    C, M, s = _inst(rng)
    N, h = 500.0, 1e-3
    d = -(ST.run_risk(C, M, s, N + h) - ST.run_risk(C, M, s, N - h)) / (2 * h)
    assert abs(d - ST.run_delta(C, M, s, N)) < 1e-8


def test_run_level_one_over_R_is_concave():
    """S5.1 for the share-weighted sum R_S(N) = sum_g R_g(N s_g): R R'' >= 2 R'^2 (Cauchy-Schwarz over genes)."""
    rng = np.random.default_rng(5)
    for _ in range(200):
        C, M, s = _inst(rng, k=int(rng.integers(2, 9)), T=int(rng.integers(1, 6)))
        N = 10 ** rng.uniform(0, 5)
        n = (N * s)[:, None]
        R = np.sum(C / (1 + n * M))
        R1 = -np.sum(s[:, None] * C * M / (1 + n * M) ** 2)
        R2 = 2 * np.sum(s[:, None] ** 2 * C * M**2 / (1 + n * M) ** 3)
        assert R * R2 >= 2 * R1**2 * (1 - 1e-10)
